# research/reviews/opus_audit/gst_scale/verify/code/v_sec75.py
"""Independent check of section 75 gene-class medians (finding GS2).

Re-implements from the lab table (not from the auditor's code):
  - peak status: FDR < 0.05 and sign of Fold (section 75 lines ~90-95)
  - gene class per SYMBOL: any UP -> 'Has UP', else any DOWN -> 'Has DOWN only', else 'No sig'
  - gene value: Conc-weighted mean of Fold over that SYMBOL's windows (section 59 lines ~81-102)
  - restricted to genes present in 59_quadrant_master.tsv with non-NA mecp2_mean_fold (section 75 plot_df)
Then the same gene value with unshrunk Fold replaced by Conc_mut - Conc_ctrl (DiffBind's log2 normalized
concentrations; their difference is the unshrunk library-size-scale log2 fold).
Also counts UP/DOWN windows (all chromosomes and autosomes only).
Output: verify/results/v_sec75.tsv
"""
from pathlib import Path
import numpy as np, pandas as pd

OUT = Path(__file__).resolve().parents[1] / "results"
OUT.mkdir(exist_ok=True)
ANN = "/data2/codex/repos/mariner_hi-c/peaks/mecp2/MeCP2_annotated.txt"
QM = "/data2/codex/repos/mariner_hi-c/biomodal/downstream/plots/visualizations/tables/59_quadrant_master.tsv"

p = pd.read_csv(ANN, sep="\t", quoting=3, low_memory=False)
for c in ("Fold", "Conc", "Conc_mut", "Conc_ctrl", "FDR"):
    p[c] = pd.to_numeric(p[c], errors="coerce")
p["status"] = np.where(p.FDR < 0.05, np.where(p.Fold > 0, "UP", np.where(p.Fold < 0, "DOWN", "NS")), "NS")
aut = p.seqnames.isin([f"chr{i}" for i in range(1, 20)])
print("windows", len(p), "UP", int((p.status == "UP").sum()), "DOWN", int((p.status == "DOWN").sum()))
print("autosomal UP", int(((p.status == "UP") & aut).sum()), "DOWN", int(((p.status == "DOWN") & aut).sum()))
p["unshrunk"] = p.Conc_mut - p.Conc_ctrl
print("Fold vs unshrunk: pearson %.4f; median Fold %.4f, median unshrunk %.4f" %
      (p.Fold.corr(p.unshrunk), p.Fold.median(), p.unshrunk.median()))

s = p[p.SYMBOL.notna() & (p.SYMBOL != "")].copy()
cls = s.groupby("SYMBOL").status.agg(lambda x: "Has UP" if (x == "UP").any() else ("Has DOWN only" if (x == "DOWN").any() else "No sig"))
w = s[np.isfinite(s.Fold) & np.isfinite(s.Conc) & (s.Conc > 0)]
g = w.groupby("SYMBOL").apply(lambda d: pd.Series({
    "wfold": (d.Fold * d.Conc).sum() / d.Conc.sum(),
    "wunshrunk": (d.unshrunk * d.Conc).sum() / d.Conc.sum(),
    "mean_unshrunk": d.unshrunk.mean()}))
g["cls"] = cls
qm = pd.read_csv(QM, sep="\t", quoting=3)
qm = qm[qm.mecp2_mean_fold.notna()]
m = qm[["gene", "mecp2_mean_fold"]].merge(g, left_on="gene", right_index=True, how="inner")
print("quadrant genes with value", len(qm), "merged", len(m),
      "max |wfold - mecp2_mean_fold| %.3g" % np.nanmax(np.abs(m.wfold - m.mecp2_mean_fold)))
rows = []
for k in ("Has UP", "Has DOWN only", "No sig"):
    d = m[m.cls == k]
    rows.append(dict(gene_class=k, n=len(d), median_lab_fold=d.mecp2_mean_fold.median(),
                     median_recomputed_shrunk=d.wfold.median(), median_unshrunk_concweighted=d.wunshrunk.median(),
                     median_unshrunk_unweighted=d.mean_unshrunk.median(),
                     frac_neg_shrunk=(d.wfold < 0).mean(), frac_neg_unshrunk=(d.wunshrunk < 0).mean()))
r = pd.DataFrame(rows)
print(r.round(4).to_string())
r.to_csv(OUT / "v_sec75.tsv", sep="\t", index=False)
