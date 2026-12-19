# research/reviews/opus_audit/offset_consumers/verify/code/v4_q4_section96.py
"""Independent check of finding OC-Q4 (early-modality section 96, 113 escaper peaks).

Route: re-extract mean signal per escaper peak directly from the merged SDSC bigWigs
(R GRanges start..end 1-based inclusive -> pyBigWig [start-1, end); missing bases = 0, as
rtracklayer coverage + viewMeans), compare with the section's cached table, then count
mut - ctrl signs with the mutant divided by 2^factor (this verification's own v1 merged-pair factors).
Spearman with RNA log2FC (one peak per gene, nearest TSS) is recomputed for each scale.
"""
import numpy as np, pandas as pd, pyBigWig
from scipy import stats
from pathlib import Path
from datetime import datetime, timezone
HERE = Path(__file__).resolve().parents[1]
EM = Path("/data2/codex/repos/early-modality")
BW = Path("/data2/codex/repos/sdsc/bigwigs")
print("start", datetime.now(timezone.utc).isoformat(), flush=True)
esc = pd.read_csv(EM / "escapers_FINAL.csv")
cache = pd.read_csv(EM / "plots/visualizations/tables/96_escaper_histone_signal.tsv", sep="\t")
assert (cache[["peak_chrom", "peak_start", "peak_end"]].to_numpy() == esc[["peak_chrom", "peak_start", "peak_end"]].to_numpy()).all()
F = pd.read_csv(HERE / "results/v1_factors.tsv", sep="\t").set_index("set").log2_factor
MARKS = {"MeCP2": ("MeCP2Ctrl.bw", "MeCP2Mut.bw"), "H2AK119ub": ("H2AK119ubCtrl.bw", "H2AK119ubMut.bw"),
         "H3K36me3": ("H3K36me3Ctrl.bw", "H3K36me3Mut.bw"), "H3K27ac": ("H3K27acCtrl.bw", "H3K27acMut.bw"),
         "H3K27me3": ("H3K27me3Ctrl.bw", "H3K27me3Mut.bw"), "ATAC": ("ATACctrl.bw", "ATACmut.bw")}

def means(path):
    b = pyBigWig.open(str(path))
    out = []
    for c, s, e in zip(esc.peak_chrom, esc.peak_start, esc.peak_end):
        v = b.stats(c, int(s) - 1, int(e), type="sum", exact=True)[0] or 0.0
        out.append(v / (int(e) - int(s) + 1))
    b.close()
    return np.array(out)

g = esc[esc.gene_symbol.notna() & (esc.gene_symbol != "") & esc.RNA_log2FC_KOvWT.notna()].copy()
g["absd"] = g.peak_dist_to_TSS.abs()
keep = g.sort_values(["gene_symbol", "absd"], kind="stable").groupby("gene_symbol").head(1).index
rows = []; agree = []
for mark, (cf, mf) in MARKS.items():
    c, m = means(BW / cf), means(BW / mf)
    agree.append(dict(mark=mark, max_abs_diff_ctrl=float(np.max(np.abs(c - cache[f"{mark}_ctrl"]))),
                      max_abs_diff_mut=float(np.max(np.abs(m - cache[f"{mark}_mut"])))))
    f = F[f"bigwigs/{mark}"]
    for scale, fac in [("lab", 0.0), ("factor_removed", f)]:
        d = m / 2 ** fac - c
        r = stats.spearmanr(esc.loc[keep, "RNA_log2FC_KOvWT"], d[keep])
        rows.append(dict(mark=mark, scale=scale, factor=f, n_peaks=len(d), n_pos=int((d > 0).sum()),
                         n_neg=int((d < 0).sum()), mean_delta=float(d.mean()), n_genes=len(keep),
                         spearman_rna=float(r.statistic)))
AG = pd.DataFrame(agree); print(AG.to_string(), flush=True)
AG.to_csv(HERE / "results/v4_q4_agreement.tsv", sep="\t", index=False, float_format="%.6g")
R = pd.DataFrame(rows); print(R.to_string(), flush=True)
R.to_csv(HERE / "results/v4_q4_section96.tsv", sep="\t", index=False, float_format="%.5f")
print("end", datetime.now(timezone.utc).isoformat(), flush=True)
