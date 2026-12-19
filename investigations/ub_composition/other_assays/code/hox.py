# research/investigations/ub_composition/other_assays/code/hox.py
"""Share of unique MAPQ>=30 fragments in the four Hox clusters (a lab example of RING1B loss).

Hox cluster = GENCODE vM25 span of HoxN genes (Hoxa1-a13, b1-b13, c4-c13, d1-d13) +/- 10 kb, mm10.
Shares use the same readable denominator as the class analysis (fragments whose midpoint bin is not
'unreadable'), so they are directly comparable with the class shares. The excess-share ratio
R_hox = (s_mut - t_hox) / (s_ctrl - t_hox) is compared with R_quiet from snr_diagnostic.py.
"""
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

HERE = Path(__file__).resolve().parents[1]
LABELS = "/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz"
GENES = "/data2/codex/repos/mariner_hi-c/biomodal/downstream/modality/mm10/gencode.vM25.mouse.genes.annotation.bed.gz"
REF_FRAGS = Path("/data2/codex/work/retained/fragments")
META = "/data2/codex/research/investigations/fragments/results/public_metadata.tsv"
PAD = 10_000
BIN = 50


def hox_regions():
    g = pd.read_csv(GENES, sep="\t")
    g = g[g.Name.str.fullmatch(r"Hox[abcd]\d+")]
    rows = []
    for cl, sub in g.groupby(g.Name.str[3]):
        assert sub.Chromosome.nunique() == 1
        rows.append({"cluster": f"Hox{cl.upper()}", "ch": int(sub.Chromosome.iloc[0]),
                     "start": int(sub.Start.min()) - PAD, "end": int(sub.End.max()) + PAD, "n_genes": len(sub)})
    return pd.DataFrame(rows)


def main():
    z = np.load(LABELS)
    reg = hox_regions()
    readable_total = sum(int((z[f"lab_chr{i}"] != 7).sum()) for i in range(1, 20)) * BIN
    terr = 0
    for r in reg.itertuples():
        lab = z[f"lab_chr{r.ch}"][r.start // BIN:(r.end - 1) // BIN + 1]
        terr += int((lab != 7).sum()) * BIN
    t_hox = terr / readable_total
    reg.to_csv(HERE / "results/hox_regions.tsv", sep="\t", index=False)
    libs = []
    for m in ["RING1B_adult_pairs", "H2AK119ub_P12_pairs", "H3K27me3_adult_pairs", "H3K27me3_P12_pairs"]:
        man = pd.read_csv(HERE / f"manifests/{m}.tsv", sep="\t", dtype=str)
        libs += [dict(assay=r.assay, sample=r.sample, genotype=r.genotype, pair=r.pair, path=r.path)
                 for r in man.itertuples()]
    meta = pd.read_csv(META, sep="\t", dtype=str)
    ref = meta[meta.public_name.str.match(r"^H2AK119ubLate(Ctrl|Mut)\d$")]
    libs += [dict(assay="H2AK119ub_adult_reference", sample=r.public_name,
                  genotype="mut" if "Mut" in r.public_name else "ctrl",
                  pair=f"{r.collection_date}_p{r.public_name[-1]}", path=str(REF_FRAGS / f"{r.run_accession}.parquet"))
             for r in ref.itertuples()]
    out = []
    for L in libs:
        if not Path(L["path"]).exists():
            print("missing", L["path"])
            continue
        t = pq.read_table(L["path"], columns=["ch", "left", "span", "mapq"]).to_pandas()
        t = t[t.mapq >= 30].drop_duplicates(["ch", "left", "span"])
        mid = t.left.to_numpy(np.int64) + t.span.to_numpy(np.int64) // 2
        ch = t.ch.to_numpy()
        readable = np.zeros(len(t), bool)
        for i in range(1, 20):
            sel = ch == i
            lab = z[f"lab_chr{i}"]
            readable[sel] = lab[np.minimum(mid[sel] // BIN, lab.size - 1)] != 7
        n_hox = 0
        for r in reg.itertuples():
            n_hox += int(((ch == r.ch) & (mid >= r.start) & (mid < r.end) & readable).sum())
        out.append({**{k: v for k, v in L.items() if k != "path"}, "n_readable": int(readable.sum()), "n_hox": n_hox,
                    "s_hox": n_hox / readable.sum(), "e_hox": n_hox / readable.sum() / t_hox})
        print(out[-1], flush=True)
    S = pd.DataFrame(out)
    S.to_csv(HERE / "results/hox_library_shares.tsv", sep="\t", index=False, float_format="%.6g")
    rows = []
    for (a, p), sub in S.groupby(["assay", "pair"]):
        c, m = sub[sub.genotype == "ctrl"], sub[sub.genotype == "mut"]
        if len(c) != 1 or len(m) != 1:
            continue
        sc, sm = c.s_hox.iloc[0], m.s_hox.iloc[0]
        rows.append({"assay": a, "pair": p, "e_ctrl": sc / t_hox, "e_mut": sm / t_hox, "log2_share_ratio": np.log2(sm / sc),
                     "R_hox": (sm - t_hox) / (sc - t_hox)})
    P = pd.DataFrame(rows)
    P.to_csv(HERE / "results/hox_pair_effects.tsv", sep="\t", index=False, float_format="%.5g")
    print(f"Hox territory share {t_hox:.6g} ({terr} readable bp)")
    print(P.round(3).to_string(index=False))
    print(P.groupby("assay")[["log2_share_ratio", "R_hox"]].mean().round(3))


if __name__ == "__main__":
    main()
