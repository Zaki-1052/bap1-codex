# research/reviews/opus_audit/offset_consumers/code/q3_section67.py
"""Q3. Lab methylation project, biomodal section_67_mecp2_k119ub_unmethylated.R panel 67b (lines 252-300):
per-mark log2((mut+1e-4)/(ctrl+1e-4)) over gene bodies of the 356 'MeCP2-GST up, no methylation change'
genes, one-sample Wilcoxon vs 0, for H3K27me3, H3K27ac, ATAC from the merged SDSC tracks
(HISTONE_BIGWIGS: repos/sdsc/bigwigs/{H3K27me3,H3K27ac,ATAC}{Ctrl,Mut}.bw). The K119ub column comes
from k119ub_gene_signal.tsv, which preprocess_k119ub_bigwig.R already rescaled by the median non-zero
gene body (offset-invariant by construction; left unchanged here).
With a pseudocount of 1e-4 the log ratio shifts by exactly -offset wherever signal >> 1e-4, so the
offset-removed value is log2fc - offset. Offsets are the autosomal-total log2 ratios of those exact
files (results/offsets_by_mark.tsv). Input table: plots/visualizations/tables/67_mecp2_no_meth_multimark.tsv.
"""
import numpy as np, pandas as pd
from scipy import stats
from pathlib import Path
from datetime import datetime, timezone
HERE = Path(__file__).resolve().parents[1]
print("start", datetime.now(timezone.utc).isoformat(), flush=True)
T = pd.read_csv("/data2/codex/repos/mariner_hi-c/biomodal/downstream/plots/visualizations/tables/67_mecp2_no_meth_multimark.tsv", sep="\t")
S = pd.read_csv("/data2/codex/repos/mariner_hi-c/biomodal/downstream/plots/visualizations/tables/67_per_mark_summary.tsv", sep="\t").set_index("mark")
O = pd.read_csv(HERE / "results/offsets_by_mark.tsv", sep="\t")
off = {"K27me3": O.loc[O.mark.eq("bigwigs/H3K27me3Mut.bw"), "offset_log2"].item(),
       "K27ac": O.loc[O.mark.eq("bigwigs/H3K27acMut.bw"), "offset_log2"].item(),
       "ATAC": O.loc[O.mark.eq("bigwigs/ATACmut.bw"), "offset_log2"].item(), "K119ub": 0.0}
rows = []
for mark, o in off.items():
    v = T[mark].dropna()
    for scale, y in [("lab", v), ("depth", v - o)]:
        w = stats.wilcoxon(y)
        rows.append(dict(mark=mark, scale=scale, offset_removed=o if scale == "depth" else 0.0, n=len(y),
                         median=float(y.median()), n_pos=int((y > 0).sum()), n_neg=int((y < 0).sum()),
                         wilcoxon_p=float(w.pvalue), reported_median=float(S.loc[mark, "median"]),
                         reported_p=float(S.loc[mark, "p"])))
R = pd.DataFrame(rows)
# reproduction check on the lab scale
lab = R[R.scale.eq("lab")]
assert np.allclose(lab["median"], lab.reported_median, atol=1e-6), lab
R.to_csv(HERE / "results/q3_section67.tsv", sep="\t", index=False, float_format="%.5g")
print(R.to_string(), flush=True)
print("end", datetime.now(timezone.utc).isoformat(), flush=True)
