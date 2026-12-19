# research/reviews/opus_audit/gst_scale/code/genebody_pooled_variants.py
"""Decompose the section 65e pooled-track gene-body drop: percentile scale vs inclusion of the 260404 pair.
Pools (equal-weight mean of libraries per genotype, as MeCP2Ctrl/Mut.bw): rnorm 8v8 (= pooled tracks),
rnorm 7v7 (DiffBind's 14 libraries), norm (RPKM) 8v8 / 7v7, share 8v8 / 7v7. Median over genes of
log2(mut/ctrl) and fraction negative. Input: results/genebody_per_gene.tsv.gz. Output: results/genebody_pooled_variants.tsv"""
from pathlib import Path
import numpy as np, pandas as pd
RES = Path(__file__).resolve().parents[1] / "results"
V = pd.read_csv(RES / "genebody_per_gene.tsv.gz", sep="\t")
lib = pd.read_csv(RES / "lib_table.tsv", sep="\t", dtype={"batch": str})
ad = lib[lib.stage == "adult"]
rows = []
for kind in ("rnorm", "norm", "share"):
    for label, s in (("8v8_all_adult", ad), ("7v7_diffbind14", ad[ad.batch != "260404"])):
        c = V[[f"{t}__{kind}" for t in s[s.genotype == "ctrl"].track]].mean(axis=1)
        m = V[[f"{t}__{kind}" for t in s[s.genotype == "mut"].track]].mean(axis=1)
        with np.errstate(divide="ignore", invalid="ignore"):
            r = np.log2(m / c)
        r = r[np.isfinite(r)]
        rows.append(dict(kind=kind, pool=label, n_genes=len(r), median=float(r.median()), frac_negative=float((r < 0).mean())))
with np.errstate(divide="ignore", invalid="ignore"):
    r = np.log2(V.pooled_MeCP2Mut / V.pooled_MeCP2Ctrl)
r = r[np.isfinite(r)]
rows.append(dict(kind="pooled_bigwig", pool="MeCP2Ctrl/Mut.bw", n_genes=len(r), median=float(r.median()), frac_negative=float((r < 0).mean())))
o = pd.DataFrame(rows); o.to_csv(RES / "genebody_pooled_variants.tsv", sep="\t", index=False); print(o.round(4).to_string())
