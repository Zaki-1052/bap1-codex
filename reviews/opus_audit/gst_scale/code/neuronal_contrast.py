# research/reviews/opus_audit/gst_scale/code/neuronal_contrast.py
"""Neuronal (section 72 GO-derived set) versus other genes: gene-body GST log2 mut/ctrl on the share, RPKM and
percentile scales within each adult batch. The between-set difference is invariant to any per-library factor;
the within-set signs are not. Input: results/genebody_per_gene.tsv.gz. Output: results/neuronal_contrast.tsv"""
from pathlib import Path
import numpy as np, pandas as pd
RES = Path(__file__).resolve().parents[1] / "results"
NEU = "/data2/codex/repos/mariner_hi-c/biomodal/downstream/plots/visualizations/tables/72_neuronal_gene_set_go_derived.tsv"
V = pd.read_csv(RES / "genebody_per_gene.tsv.gz", sep="\t")
neu = set(pd.read_csv(NEU, sep="\t").gene)
V["neuronal"] = V.gene.isin(neu)
lib = pd.read_csv(RES / "lib_table.tsv", sep="\t", dtype={"batch": str})
rows = []
for batch, s in lib[lib.stage == "adult"].groupby("batch"):
    for kind in ("share", "norm", "rnorm"):
        c = V[[f"{t}__{kind}" for t in s[s.genotype == "ctrl"].track]].mean(axis=1)
        m = V[[f"{t}__{kind}" for t in s[s.genotype == "mut"].track]].mean(axis=1)
        with np.errstate(divide="ignore", invalid="ignore"):
            r = np.log2(m / c)
        ok = np.isfinite(r)
        a, b = r[ok & V.neuronal], r[ok & ~V.neuronal]
        rows.append(dict(batch=batch, scale=kind, n_neuronal=len(a), n_other=len(b), median_neuronal=a.median(),
                         median_other=b.median(), difference=a.median() - b.median(),
                         frac_neg_neuronal=(a < 0).mean(), frac_neg_other=(b < 0).mean()))
o = pd.DataFrame(rows); o.to_csv(RES / "neuronal_contrast.tsv", sep="\t", index=False); print(o.round(4).to_string())
print("neuronal genes in table:", int(V.neuronal.sum()), "of set", len(neu))
