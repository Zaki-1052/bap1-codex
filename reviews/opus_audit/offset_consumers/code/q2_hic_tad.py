# research/reviews/opus_audit/offset_consumers/code/q2_hic_tad.py
"""Q2. Lab Hi-C paper, Figure 1 TAD table (/data2/rs_256/hic/cool/paper/Figure1_domain_remodeling/
scripts/fig1_compartment_tad.py lines 108-114): Pearson/Spearman of dPC1 (and dIR) against
d{mark} = mut - ctrl summed track signal per TAD span/anchor, from reference/tads/tad_signal.py on
/data2/rs_256/hic/ref_bigwigs/{H2AK119ub,H3K27ac,H3K27me3}{Ctrl,Mut}.bw.
These deltas are linear differences of percentile-scaled tracks, so a mutant-only factor f adds
(f-1)*mut to every delta. Here the mutant column is divided by 2^offset, where offset is the
log2 ratio of autosomal totals of that exact ref_bigwigs pair (results/offsets_by_mark.tsv), and
the correlations and sign counts are recomputed.
Input: f1_tad_pc1.csv (Jul 17 export; the paper's f1_correlations.csv is not on disk).
"""
import numpy as np, pandas as pd
from scipy import stats
from pathlib import Path
from datetime import datetime, timezone
HERE = Path(__file__).resolve().parents[1]
print("start", datetime.now(timezone.utc).isoformat(), flush=True)
M = pd.read_csv("/data2/rs_256/hic/cool/paper/Figure1_domain_remodeling/results/f1_tad_pc1.csv")
O = pd.read_csv(HERE / "results/offsets_by_mark.tsv", sep="\t")
off = {k: O.loc[O.mark.eq(f"ref_bigwigs/{f}Mut.bw"), "offset_log2"].item()
       for k, f in [("K119ub", "H2AK119ub"), ("K27ac", "H3K27ac"), ("K27me3", "H3K27me3")]}
print("offsets", off, flush=True)
rows = []
for mark, o in off.items():
    for scope in ["span", "anchor"]:
        c, m, dl = f"{mark}_{scope}_ctrl", f"{mark}_{scope}_mut", f"{mark}_{scope}_delta"
        assert np.allclose(M[m] - M[c], M[dl], atol=1e-3 * M[c].abs().max()), dl
        for scale, mut in [("lab", M[m]), ("depth", M[m] / 2 ** o)]:
            delta = mut - M[c]
            l2 = np.log2((mut + 1) / (M[c] + 1))
            for xname in ["delta_PC1", "dIR"]:
                dd = pd.DataFrame({"x": M[xname], "y": delta}).replace([np.inf, -np.inf], np.nan).dropna()
                r, p = stats.pearsonr(dd.x, dd.y); rs, ps = stats.spearmanr(dd.x, dd.y)
                rows.append(dict(mark=mark, scope=scope, scale=scale, offset=o, comparison=f"{xname} vs d{mark}",
                                 n=len(dd), pearson_r=r, pearson_p=p, spearman_rho=rs, spearman_p=ps,
                                 n_delta_pos=int((delta > 0).sum()), n_delta_neg=int((delta < 0).sum()),
                                 median_log2_ratio=float(np.nanmedian(l2))))
R = pd.DataFrame(rows)
R.to_csv(HERE / "results/q2_hic_tad.tsv", sep="\t", index=False, float_format="%.5g")
print(R.to_string(), flush=True)
print("end", datetime.now(timezone.utc).isoformat(), flush=True)
