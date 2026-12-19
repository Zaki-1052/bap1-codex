# research/reviews/opus_audit/upstream/code/cre_exclusion.py
"""Audit check (upstream unit, item 6): are the Math1-Cre artifact regions excluded from the
O1 composition classes, and does excluding them change the O1 class shares by collection date?

Reuses the 50 bp class labels built by investigations/ub_composition/code/composition.py
(work/retained/opus/ub_composition/labels_50bp.npz) and the same fragment rule
(MAPQ>=30, drop duplicate (ch,left,span), midpoint bin). Two passes per library:
  orig  : labels as built (must reproduce results/counts_<mark>.tsv exactly)
  nocre : bins overlapping any interval of mariner_hi-c/tads/cre_artifact_blacklist.bed
          relabelled 'unreadable' (removed from every share denominator and the overlays)
Also reports, per library, fragments (and territory) inside each Cre interval by class.
Outputs (results/): cre_counts_<mark>.tsv, cre_region_counts_<mark>.tsv, cre_date_effects_<mark>.tsv
Usage: python cre_exclusion.py --pattern '^H2AK119ubLate' --mark H2AK119ubLate
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

BIN = 50
CHROMS = [f"chr{i}" for i in range(1, 20)]
CLASSES = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only", "unreadable"]
READABLE = CLASSES[:-1]
CODE = {c: i for i, c in enumerate(CLASSES)}
LABELS = "/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz"
CRE = "/data2/codex/repos/mariner_hi-c/tads/cre_artifact_blacklist.bed"
META = "/data2/codex/research/investigations/fragments/results/public_metadata.tsv"
FRAG_DIR = Path("/data2/codex/work/retained/fragments")
OUT = Path(__file__).resolve().parents[1] / "results"
GROUPS = READABLE + ["quiet", "outside_peaks", "ov_up", "ov_down", "ov_invariant"]


def load(mask_beds=(CRE,)):
    z = np.load(LABELS)
    lab = {c: z[f"lab_{c}"] for c in CHROMS}
    ovl = {c: z[f"ovl_{c}"] for c in CHROMS}
    cre = pd.concat([pd.read_csv(b, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"])
                     for b in mask_beds], ignore_index=True)
    cre = cre[cre.chrom.isin(CHROMS)].reset_index(drop=True)
    if len(mask_beds) == 1 and str(mask_beds[0]) == CRE:
        cre["name"] = pd.read_csv(CRE, sep="\t", header=None, usecols=[3])[3].to_numpy()
    else:
        cre["name"] = [f"{c}:{s}-{e}" for c, s, e in zip(cre.chrom, cre.start, cre.end)]
    creid = {c: np.zeros(lab[c].size, dtype=np.int32) for c in CHROMS}  # 0 none, k = row k+1
    for k, r in cre.iterrows():
        b0, b1 = r.start // BIN, (r.end - 1) // BIN + 1
        creid[r.chrom][b0:b1] = k + 1
    return lab, ovl, cre, creid


def count(path, lab, ovl, creid, ncre):
    t = pq.read_table(path, columns=["ch", "left", "span", "mapq"]).to_pandas()
    t = t[t.mapq >= 30].drop_duplicates(["ch", "left", "span"])
    res = {"orig": np.zeros(len(CLASSES), np.int64), "nocre": np.zeros(len(CLASSES), np.int64),
           "ov_orig": np.zeros(4, np.int64), "ov_nocre": np.zeros(4, np.int64),
           "cre": np.zeros((ncre + 1, len(CLASSES)), np.int64), "n_unique": len(t)}
    for ch, sub in t.groupby("ch"):
        c = f"chr{int(ch)}"
        mid = (sub.left.to_numpy(np.int64) + sub.span.to_numpy(np.int64) // 2) // BIN
        mid = np.minimum(mid, lab[c].size - 1)
        L = lab[c][mid]
        O = ovl[c][mid]
        K = creid[c][mid]
        res["orig"] += np.bincount(L, minlength=len(CLASSES))
        res["ov_orig"] += np.bincount(O, minlength=4)
        L2 = L.copy()
        L2[K > 0] = CODE["unreadable"]
        O2 = O.copy()
        O2[K > 0] = 0
        res["nocre"] += np.bincount(L2, minlength=len(CLASSES))
        res["ov_nocre"] += np.bincount(O2, minlength=4)
        for k in range(1, ncre + 1):
            res["cre"][k] += np.bincount(L[K == k], minlength=len(CLASSES))
    return res


def shares(df, tag):
    tot = df[[f"{tag}_{c}" for c in READABLE]].sum(axis=1)
    s = pd.DataFrame({"public_name": df.public_name, "date": df.date, "genotype": df.genotype})
    for c in READABLE:
        s[c] = df[f"{tag}_{c}"] / tot
    s["quiet"] = s.quiet_inter + s.quiet_genic
    s["outside_peaks"] = s.quiet + s.flank
    for k in ["up", "down", "invariant"]:
        s[f"ov_{k}"] = df[f"{tag}_ov_{k}"] / tot
    return s


def date_effects(s):
    rows = []
    for d, sub in s.groupby("date"):
        if set(sub.genotype) != {"ctrl", "mut"}:
            continue
        r = {"date": d}
        for g in GROUPS:
            r[g] = np.log2(sub.loc[sub.genotype == "mut", g]).mean() - np.log2(sub.loc[sub.genotype == "ctrl", g]).mean()
        rows.append(r)
    e = pd.DataFrame(rows)
    e["me3_only_minus_quiet"] = e.me3_only - e.quiet
    return e


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pattern", required=True)
    ap.add_argument("--mark", required=True)
    ap.add_argument("--mask", nargs="+", default=[CRE], help="BED files to exclude (default: Cre artifact BED)")
    ap.add_argument("--tag", default="", help="suffix for output names when --mask is not the default")
    a = ap.parse_args()
    lab, ovl, cre, creid = load(tuple(a.mask))
    a.mark = a.mark + a.tag
    terr = {}
    for tag in ["orig", "nocre"]:
        for cl, i in CODE.items():
            n = 0
            for c in CHROMS:
                L = lab[c].copy()
                if tag == "nocre":
                    L[creid[c] > 0] = CODE["unreadable"]
                n += int((L == i).sum())
            terr[f"{tag}_bp_{cl}"] = n * BIN
    for k, r in cre.iterrows():
        for cl, i in CODE.items():
            terr[f"cre_{r['name']}_bp_{cl}"] = int(((creid[r.chrom] == k + 1) & (lab[r.chrom] == i)).sum()) * BIN
    pd.Series(terr).to_csv(OUT / f"cre_territory_{a.mark}.tsv", sep="\t", header=False)
    meta = pd.read_csv(META, sep="\t", dtype=str)
    meta = meta[meta.public_name.str.contains(a.pattern, regex=True)]
    recs, regs = [], []
    for _, r in meta.iterrows():
        p = FRAG_DIR / f"{r.run_accession}.parquet"
        if not p.exists():
            raise FileNotFoundError(p)
        res = count(p, lab, ovl, creid, len(cre))
        g = "mut" if "Mut" in r.public_name else "ctrl"
        rec = {"srr": r.run_accession, "public_name": r.public_name, "date": r.collection_date, "sex": r.sex,
               "genotype": g, "n_unique": res["n_unique"]}
        for tag in ["orig", "nocre"]:
            rec.update({f"{tag}_{c}": int(res[tag][i]) for i, c in enumerate(CLASSES)})
            rec.update({f"{tag}_ov_{k}": int(res[f"ov_{tag}"][j]) for j, k in [(1, "up"), (2, "down"), (3, "invariant")]})
        recs.append(rec)
        for k, rr in cre.iterrows():
            row = {"public_name": r.public_name, "date": r.collection_date, "genotype": g, "region": rr["name"]}
            row.update({c: int(res["cre"][k + 1][i]) for i, c in enumerate(CLASSES)})
            row["total"] = int(res["cre"][k + 1].sum())
            row["frac_of_readable_total"] = row["total"] / sum(rec[f"orig_{c}"] for c in READABLE)
            regs.append(row)
        print(r.public_name, rec["n_unique"], file=sys.stderr, flush=True)
    df = pd.DataFrame(recs)
    df.to_csv(OUT / f"cre_counts_{a.mark}.tsv", sep="\t", index=False)
    pd.DataFrame(regs).to_csv(OUT / f"cre_region_counts_{a.mark}.tsv", sep="\t", index=False)
    out = []
    for tag in ["orig", "nocre"]:
        e = date_effects(shares(df, tag))
        e.insert(0, "version", tag)
        out.append(e)
    E = pd.concat(out)
    mean = E.groupby("version").mean(numeric_only=True).reset_index()
    mean.insert(1, "date", "mean_over_dates")
    E = pd.concat([E, mean])
    E.to_csv(OUT / f"cre_date_effects_{a.mark}.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    print(E.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
