# research/investigations/ub_composition/other_assays/code/class_overlay.py
"""Joint class x DiffBind-overlay shares, to ask where within a class the share changes.

For every library (pairs route) and the primary's adult H2AK119ub fragments, count unique MAPQ>=30
fragments in each (class, overlay) cell, overlay 0 none, 1 ub-up, 2 ub-down, 3 ub-invariant, with the
same readable denominator as the class analysis. Reports per numbered pair the log2 mutant/control
share of each cell and the closure term: the log2 change that every class would show if only the
H3K27me3-only class changed (log2 of the ratio of 1 - s_me3_only between mutant and control).
"""
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

HERE = Path(__file__).resolve().parents[1]
LABELS = "/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz"
REF_FRAGS = Path("/data2/codex/work/retained/fragments")
META = "/data2/codex/research/investigations/fragments/results/public_metadata.tsv"
CLASSES = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only", "unreadable"]
OVL = ["none", "up", "down", "invariant"]
BIN = 50


def libraries():
    libs = []
    for m in ["RING1B_adult_pairs", "H2AK119ub_P12_pairs", "H3K27me3_adult_pairs", "H3K27me3_P12_pairs"]:
        man = pd.read_csv(HERE / f"manifests/{m}.tsv", sep="\t", dtype=str)
        libs += [dict(assay=r.assay, sample=r.sample, genotype=r.genotype, pair=r.pair, path=r.path) for r in man.itertuples()]
    meta = pd.read_csv(META, sep="\t", dtype=str)
    ref = meta[meta.public_name.str.match(r"^H2AK119ubLate(Ctrl|Mut)\d$")]
    libs += [dict(assay="H2AK119ub_adult_reference", sample=r.public_name, genotype="mut" if "Mut" in r.public_name else "ctrl",
                  pair=f"{r.collection_date}_p{r.public_name[-1]}", path=str(REF_FRAGS / f"{r.run_accession}.parquet"))
             for r in ref.itertuples()]
    return libs


def main():
    z = np.load(LABELS)
    lab = {i: z[f"lab_chr{i}"] for i in range(1, 20)}
    ovl = {i: z[f"ovl_chr{i}"] for i in range(1, 20)}
    terr = np.zeros((8, 4), np.int64)
    for i in range(1, 20):
        terr += np.bincount(lab[i].astype(np.int64) * 4 + ovl[i], minlength=32).reshape(8, 4)
    rows = []
    for L in libraries():
        t = pq.read_table(L["path"], columns=["ch", "left", "span", "mapq"]).to_pandas()
        t = t[t.mapq >= 30].drop_duplicates(["ch", "left", "span"])
        cnt = np.zeros(32, np.int64)
        for i in range(1, 20):
            sub = t[t.ch == i]
            mid = np.minimum((sub.left.to_numpy(np.int64) + sub.span.to_numpy(np.int64) // 2) // BIN, lab[i].size - 1)
            cnt += np.bincount(lab[i][mid].astype(np.int64) * 4 + ovl[i][mid], minlength=32)
        cnt = cnt.reshape(8, 4)
        readable = cnt[:7].sum()
        rec = {k: v for k, v in L.items() if k != "path"}
        rec["readable_total"] = int(readable)
        for a, c in enumerate(CLASSES[:7]):
            for b, o in enumerate(OVL):
                rec[f"n_{c}__{o}"] = int(cnt[a, b])
        rows.append(rec)
        print(L["sample"], readable, flush=True)
    S = pd.DataFrame(rows)
    S.to_csv(HERE / "results/class_overlay_counts.tsv", sep="\t", index=False)
    tr = terr[:7].sum()
    T = pd.DataFrame([{"class": c, "overlay": o, "bp": int(terr[a, b]) * BIN, "territory_share": terr[a, b] / tr}
                      for a, c in enumerate(CLASSES[:7]) for b, o in enumerate(OVL)])
    T.to_csv(HERE / "results/class_overlay_territory.tsv", sep="\t", index=False, float_format="%.6g")
    cells = [c for c in S.columns if c.startswith("n_")]
    sh = S[cells].div(S.readable_total, axis=0)
    sh.columns = [c[2:] for c in cells]
    sh = pd.concat([S[["assay", "sample", "genotype", "pair"]], sh], axis=1)
    sh["me3_only"] = sh[[f"me3_only__{o}" for o in OVL]].sum(axis=1)
    out = []
    for (a, p), sub in sh.groupby(["assay", "pair"]):
        c, m = sub[sub.genotype == "ctrl"].iloc[0], sub[sub.genotype == "mut"].iloc[0]
        r = {"assay": a, "pair": p, "closure_me3_only": np.log2((1 - m.me3_only) / (1 - c.me3_only))}
        for col in [x for x in sh.columns if "__" in x]:
            r[col] = np.log2(m[col] / c[col]) if c[col] > 0 and m[col] > 0 else np.nan
            r[f"ctrl_share__{col}"] = c[col]
        out.append(r)
    P = pd.DataFrame(out)
    P.to_csv(HERE / "results/class_overlay_pair_effects.tsv", sep="\t", index=False, float_format="%.5g")
    show = ["closure_me3_only", "active__up", "active__invariant", "active__none", "active__down", "ub_other__up",
            "ub_other__invariant", "ub_other__down", "me3_only__down", "me3_only__invariant", "me3_only__none", "me3_only__up",
            "bivalent__down", "bivalent__none", "quiet_inter__none", "quiet_genic__none", "flank__none"]
    pd.set_option("display.width", 250)
    for a, sub in P.groupby("assay"):
        print(f"\n=== {a}")
        print(sub[["pair"] + show].round(3).to_string(index=False))
        print("mean", sub[show].mean().round(3).to_dict())
    print("\nterritory (% of readable) by cell")
    print(T.pivot(index="class", columns="overlay", values="territory_share").mul(100).round(3).to_string())


if __name__ == "__main__":
    main()
