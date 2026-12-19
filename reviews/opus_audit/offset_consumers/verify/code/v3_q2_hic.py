# research/reviews/opus_audit/offset_consumers/verify/code/v3_q2_hic.py
"""Independent check of finding OC-Q2 (Hi-C Figure 1 dPC1 vs dK119ub TAD correlation).

1. Spot-check: recompute K119ub span sums for 60 random TADs directly from the ref bigWigs
   (anchor1_end..anchor2_start, pyBigWig sum exact) and compare with f1_tad_pc1.csv.
2. Factor from this verification's own totals (v1_factors.tsv, ref_bigwigs/H2AK119ub pair).
3. Recompute Pearson/Spearman of delta_PC1 with dK119ub (span) for factor removal 0, own pair factor,
   6v6 date-paired mean, and a fine grid; locate where the TAD-majority direction flips.
"""
import numpy as np, pandas as pd, pyBigWig
from scipy import stats
from pathlib import Path
from datetime import datetime, timezone
HERE = Path(__file__).resolve().parents[1]
print("start", datetime.now(timezone.utc).isoformat(), flush=True)
M = pd.read_csv("/data2/rs_256/hic/cool/paper/Figure1_domain_remodeling/results/f1_tad_pc1.csv")
T = pd.read_csv("/data2/rs_256/hic/cool/paper/reference/tads/TAD_master_autosomes.tsv", sep="\t")
F = pd.read_csv(HERE / "results/v1_factors.tsv", sep="\t")
own = F.loc[F.set.eq("ref_bigwigs/H2AK119ub"), "log2_factor"].item()
six = F.loc[(F.set == "ub") & (F.pair == "mean_of_date_pairs"), "log2_factor"].item()
print("own ref-pair factor", own, "6v6 date-paired", six, flush=True)
# 1. spot-check sums
J = M[["TAD_name", "K119ub_span_ctrl", "K119ub_span_mut"]].merge(T, on="TAD_name", how="left", validate="one_to_one")
rng = np.random.default_rng(20261219)
idx = rng.choice(len(J), 60, replace=False)
bc = pyBigWig.open("/data2/rs_256/hic/ref_bigwigs/H2AK119ubCtrl.bw"); bm = pyBigWig.open("/data2/rs_256/hic/ref_bigwigs/H2AK119ubMut.bw")
chk = []
for i in idx:
    r = J.iloc[i]
    c, s, e = r.anchor1_chr, int(r.anchor1_end), int(r.anchor2_start)
    sc = bc.stats(c, s, e, type="sum", exact=True)[0] or 0.0
    sm = bm.stats(c, s, e, type="sum", exact=True)[0] or 0.0
    chk.append(dict(TAD=r.TAD_name, file_ctrl=r.K119ub_span_ctrl, bw_ctrl=sc, file_mut=r.K119ub_span_mut, bw_mut=sm))
C = pd.DataFrame(chk)
C["rel_ctrl"] = (C.bw_ctrl - C.file_ctrl).abs() / C.file_ctrl.abs().clip(lower=1)
C["rel_mut"] = (C.bw_mut - C.file_mut).abs() / C.file_mut.abs().clip(lower=1)
print("spot-check max rel diff ctrl", C.rel_ctrl.max(), "mut", C.rel_mut.max(), flush=True)
C.to_csv(HERE / "results/v3_q2_spotcheck.tsv", sep="\t", index=False, float_format="%.6g")
# 3. correlations
rows = []
grid = sorted(set([0.0, own, six] + list(np.round(np.arange(0, -0.401, -0.025), 3))))[::-1]
for o in grid:
    for scope in ["span", "anchor"]:
        d = M[f"K119ub_{scope}_mut"] / 2 ** o - M[f"K119ub_{scope}_ctrl"]
        ok = d.notna() & M.delta_PC1.notna() & np.isfinite(d)
        rows.append(dict(factor_removed=o, scope=scope, n=int(ok.sum()),
                         pearson=stats.pearsonr(M.delta_PC1[ok], d[ok])[0],
                         spearman=stats.spearmanr(M.delta_PC1[ok], d[ok])[0],
                         n_gain=int((d[ok] > 0).sum()), frac_gain=float((d[ok] > 0).mean())))
R = pd.DataFrame(rows)
R.to_csv(HERE / "results/v3_q2_hic.tsv", sep="\t", index=False, float_format="%.5f")
print(R.to_string(), flush=True)
print("end", datetime.now(timezone.utc).isoformat(), flush=True)
