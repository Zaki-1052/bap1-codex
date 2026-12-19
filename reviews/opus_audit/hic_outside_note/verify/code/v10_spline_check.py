# research/reviews/opus_audit/hic_outside_note/verify/code/v10_spline_check.py
"""Validate the intra-pair spline p-values used in v2 (approximate corrected -x All rerun) against FitHiC2's own output.
In the as-run adult-control file, intra pairs whose two bins both had NaN ICE weight carry bias 1.0 (inside [0.5, 2]),
so FitHiC2 computed real spline p-values for them: p = bdtrc(count-1, observedIntraInRangeSum, spline(d)*1*1) and
ExpCC = observedIntraInRangeSum * spline(d). Recompute both with v2's spline construction and compare."""
import re, sys, h5py, numpy as np, pandas as pd
from scipy.special import bdtrc
from scipy.interpolate import UnivariateSpline
from sklearn.isotonic import IsotonicRegression
EXTRACT, OUT = sys.argv[1], sys.argv[2]
D = "/data2/rs_256/hic/cool/exploratory/polycomb_loops_development/fithic_trans/ctrl_100_out"
COOL = "/data2/rs_256/hic/cool/cooltools/mark_saddle/adult/data/coolers/ctrl_100kb.cool"
autos = [f"chr{i}" for i in range(1, 20)]
txt = open(f"{D}/FitHiC.fithic.log").read()
s_intra = int(re.search(r"Observed, Intra-chr in range: pairs= \d+\s+totalCount= (\d+)", txt).group(1))
tab = pd.read_csv(f"{D}/FitHiC.fithic_pass1.res100000.txt", sep="\t")
x = tab.avgGenomicDist.to_numpy(float); y = tab.contactProbability.to_numpy(float)
ius = UnivariateSpline(x, y, s=min(y) ** 2)
# distances as in v2: start differences of all observed autosomal intra pixels
with h5py.File(COOL, "r") as f:
    ch = f["chroms/name"][:].astype(str)[f["bins/chrom"][:]]; st = f["bins/start"][:]
    auto = np.isin(ch, autos); ds = []
    nnz = f["pixels/bin1_id"].shape[0]
    for lo in range(0, nnz, 25_000_000):
        b1 = f["pixels/bin1_id"][lo:lo + 25_000_000]; b2 = f["pixels/bin2_id"][lo:lo + 25_000_000]
        k = auto[b1] & auto[b2] & (ch[b1] == ch[b2]); ds.append(np.unique(np.abs(st[b2[k]] - st[b1[k]])))
udist = np.unique(np.concatenate(ds))
splineX = udist[(udist >= x.min()) & (udist <= x.max())].astype(float)
splineY = IsotonicRegression(increasing=False).fit_transform(splineX, ius(splineX))
e = pd.read_csv(EXTRACT, sep="\t", header=None, names=["c1", "m1", "c2", "m2", "n", "p", "q", "b1", "b2", "exp"])
d = np.abs(e.m2 - e.m1).to_numpy(float)
idx = np.minimum(np.searchsorted(splineX, np.clip(d, x.min(), x.max()), side="left"), len(splineX) - 1)
prior = splineY[idx]
e["exp_re"] = s_intra * prior
e["p_re"] = bdtrc(e.n.values - 1, s_intra, prior)
nz = e.p > 0
rel_p = np.abs(e.p_re[nz] - e.p[nz]) / e.p[nz]
rel_e = np.abs(e.exp_re - e.exp) / e.exp.clip(lower=1e-12)
print(f"intra pairs with bias 1.0 x 1.0 in the as-run file: {len(e)}; p<1 in file {(e.p<1).sum()}")
print(f"ExpCC: median rel dev {np.median(rel_e):.2e}, 99th pct {np.quantile(rel_e,0.99):.2e}, max {rel_e.max():.2e}")
print(f"p (file p>0): median rel dev {np.median(rel_p):.2e}, 99th pct {np.quantile(rel_p,0.99):.2e}, max {rel_p.max():.2e}; "
      f"n with rel dev > 1e-3: {(rel_p>1e-3).sum()}")
print(f"calls p<1e-6: file {(e.p<1e-6).sum()} recomputed {(e.p_re<1e-6).sum()}")
worst = e.assign(rel_p=np.where(nz, np.abs(e.p_re - e.p) / e.p.where(nz, 1), np.nan)).sort_values("rel_p", ascending=False).head(10)
print(worst[["c1", "m1", "m2", "n", "p", "p_re", "exp", "exp_re"]].to_string(index=False))
e.to_csv(f"{OUT}/v10_spline_check.tsv.gz", sep="\t", index=False)
