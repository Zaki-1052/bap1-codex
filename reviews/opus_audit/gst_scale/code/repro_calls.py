# research/reviews/opus_audit/gst_scale/code/repro_calls.py
"""Agreement between the recount DESeq2 (diffbind_full, ~Condition, 14 libraries) and the lab's
MeCP2_annotated.txt calls on the 199,515 autosomal windows. Output: results/repro_calls.tsv"""
from pathlib import Path
import numpy as np, pandas as pd
RES = Path(__file__).resolve().parents[1] / "results"
SCR = Path("/data2/codex/work/scratch/opus_audit/gst_scale")
pk = pd.read_csv(RES / "peak_windows.tsv.gz", sep="\t")
r = pd.read_csv(SCR / "deseq_fall2025__diffbind_full__cond.tsv.gz", sep="\t")
assert (r.peak_id.values == pk.peak_id.values).all()
lab = np.where(pk.FDR < 0.05, np.where(pk.Fold > 0, "UP", "DOWN"), "NS")
me = np.where(r.padj < 0.05, np.where(r.log2FC > 0, "UP", "DOWN"), "NS")
T = pd.crosstab(pd.Series(lab, name="lab"), pd.Series(me, name="recount"))
print(T)
T.to_csv(RES / "repro_calls.tsv", sep="\t")
ok = np.isfinite(r.log2FC)
print("pearson recount MLE log2FC vs lab Conc_mut-Conc_ctrl:", np.corrcoef(r.log2FC[ok], (pk.Conc_mut - pk.Conc_ctrl)[ok])[0, 1])
print("spearman -log10 p:", pd.Series(-np.log10(r.pvalue)).corr(pd.Series(-np.log10(pk["p.value"])), method="spearman"))
