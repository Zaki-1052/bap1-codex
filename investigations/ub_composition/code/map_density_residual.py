# research/investigations/ub_composition/code/map_density_residual.py
"""Does a genotype difference in enrichment over uniform background (a function of control density)
explain the 1 Mb quiet-chromatin ub map? Fit map(dates A) ~ spline(log control density from dates B),
then ask whether residuals replicate between disjoint date pairs."""
import itertools, numpy as np, pandas as pd
from scipy.stats import pearsonr
M = pd.read_csv("specific/results/regional_maps_1mb_by_date.tsv.gz", sep="\t")
ub = M[(M.mark == "H2AK119ubLate") & (M.quiet_bp >= 200000)].copy()
dates = sorted(ub.date.unique())
W = ub.pivot_table(index=["chrom", "mb"], columns="date", values="lr")
Cc = ub.pivot_table(index=["chrom", "mb"], columns="date", values="c")
Q = ub.groupby(["chrom", "mb"]).quiet_bp.first()
W = W.dropna(); Cc = Cc.loc[W.index]; Q = Q.loc[W.index]
def spline_fit(x, y, xn, k=8):
    knots = np.quantile(x, np.linspace(0, 1, k + 1)[1:-1])
    def basis(v):
        cols = [np.ones_like(v), v] + [np.clip(v - t, 0, None) ** 3 for t in knots]
        return np.column_stack(cols)
    beta, *_ = np.linalg.lstsq(basis(x), y, rcond=None)
    return basis(xn) @ beta, basis(x) @ beta
rows = []
for a in itertools.combinations(dates, 2):
    b = tuple(d for d in dates if d not in a)
    dens = np.log2((Cc[list(b)].sum(axis=1) + 1) / Q)          # control density from the other dates
    ya = W[list(a)].mean(axis=1).to_numpy(); yb = W[list(b)].mean(axis=1).to_numpy()
    pa, _ = spline_fit(dens.to_numpy(), ya, dens.to_numpy())
    dens_a = np.log2((Cc[list(a)].sum(axis=1) + 1) / Q)
    pb, _ = spline_fit(dens_a.to_numpy(), yb, dens_a.to_numpy())
    ra, rb = ya - pa, yb - pb
    rows.append({"map_dates": "+".join(a), "r_raw_maps": pearsonr(ya, yb)[0],
                 "R2_density_on_A": 1 - np.var(ra) / np.var(ya), "R2_density_on_B": 1 - np.var(rb) / np.var(yb),
                 "r_residuals_A_vs_B": pearsonr(ra, rb)[0], "n_bins": len(ya)})
R = pd.DataFrame(rows).drop_duplicates(subset=["r_residuals_A_vs_B"])
R.to_csv("results/map_density_residual.tsv", sep="\t", index=False)
print(R.round(3).to_string(index=False))
