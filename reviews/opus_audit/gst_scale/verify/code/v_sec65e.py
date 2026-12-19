# research/reviews/opus_audit/gst_scale/verify/code/v_sec65e.py
"""Section 65e group medians from my pyBigWig gene-body means of the pooled tracks (genes.bed order), by run-5
methylation status (q < 0.05 and sign of mod_difference). Output: verify/results/v_sec65e.tsv"""
from pathlib import Path
import numpy as np, pandas as pd
SCR = Path("/data2/codex/work/scratch/opus_audit/gst_scale_verify"); OUT = Path(__file__).resolve().parents[1] / "results"
g = pd.read_csv(SCR / "genes.bed", sep="\t", header=None, names=["chr", "start", "end", "gene", "meth"])
g["ctrl"] = np.load(SCR / "bw_pooled_ctrl.npy"); g["mut"] = np.load(SCR / "bw_pooled_mut.npy")
r = g.groupby("meth").agg(n=("gene", "size"), ctrl_median=("ctrl", "median"), mut_median=("mut", "median")).reset_index()
r.to_csv(OUT / "v_sec65e.tsv", sep="\t", index=False); print(r.round(4).to_string())
