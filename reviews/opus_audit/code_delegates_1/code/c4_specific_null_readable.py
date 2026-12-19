# research/reviews/opus_audit/code_delegates_1/code/c4_specific_null_readable.py
"""Audit check C4 (specific/code/specific.py, null_table): null quiet windows get readable_bp = L*50
(every quiet bin counted as fully readable), while domains get sum(rf)*50 over readable bins. Density
strata (density_strata, density_check part a) divide control counts by readable_bp, so null windows'
density is understated by their mean rf. Here the true non-N bp of each null window's quiet bins is
recomputed from labels_50bp.npz rf arrays, and the density-strata held-out excess (README item 5 table)
is recomputed with and without the correction. Also reports mean rf of quiet bins vs domain bins.
Read-only on originals; uses specific.py functions unchanged."""
import sys
from pathlib import Path
from types import SimpleNamespace
import numpy as np, pandas as pd
sys.path.insert(0, "/data2/codex/research/investigations/ub_composition/specific/code")
import specific as S  # noqa: E402

RES = Path("/data2/codex/research/investigations/ub_composition/specific/results")
OUT = Path("/data2/codex/research/reviews/opus_audit/code_delegates_1/results")
sh = pd.read_csv(RES / "date_shifts.tsv", sep="\t")
G = SimpleNamespace(Nm=sh.N_mut.to_numpy(float), Nc=sh.N_ctrl.to_numpy(float))
G.p = 1.0 / ((G.Nm + G.Nc) / 2)

z = np.load(S.LABELS)
excl = {}
for c in S.CHROMS:
    excl[c] = np.zeros(z[f"lab_{c}"].size, bool)
for p in (S.CRE, S.BLACKLIST):
    for c, s0, e0 in S.read_bed(p).itertuples(index=False):
        if c in excl:
            excl[c][s0 // S.BIN:(e0 - 1) // S.BIN + 1] = True
qrf = {}  # cumulative rf over quiet (0/1), non-excluded bins
rf_stats = {"quiet_q01": [0.0, 0], "readable_all": [0.0, 0]}
for c in S.CHROMS:
    lab, rf = z[f"lab_{c}"], z[f"rf_{c}"].astype(np.float64)
    q = ((lab == 0) | (lab == 1)) & ~excl[c]
    qrf[c] = np.concatenate([[0.0], np.cumsum(np.where(q, rf, 0.0))])
    rf_stats["quiet_q01"][0] += rf[q].sum(); rf_stats["quiet_q01"][1] += q.sum()
    rd = lab != 7
    rf_stats["readable_all"][0] += rf[rd].sum(); rf_stats["readable_all"][1] += rd.sum()
pk = pd.read_csv(RES / "peaks_me3.tsv.gz", sep="\t", low_memory=False)
print("mean rf: quiet q01 bins %.4f; all readable bins %.4f; me3 domains readable_bp/(50*readable bins) n/a"
      % (rf_stats["quiet_q01"][0] / rf_stats["quiet_q01"][1], rf_stats["readable_all"][0] / rf_stats["readable_all"][1]))
ub = pd.read_csv(RES / "peaks_ubconsensus.tsv.gz", sep="\t", usecols=["chrom", "start", "end"])
ubm = S.merge(ub)
rows, rfrows = [], []
for ref in ("q01", "local250"):
    keep = ((pk["T"] >= 10) & ~pk.cre & ~np.isnan(S.offs(pk, ref)).any(1)).to_numpy()
    P = pk[keep].reset_index(drop=True)
    pid = set(np.flatnonzero(keep))
    N = pd.read_csv(S.SCRATCH / f"null_v2_me3_{S.NULL_SPACE[ref]}_primary.tsv.gz", sep="\t")
    N = N[N.peak.isin(pid) & (N["T"] >= 10)]
    N = N[~np.isnan(S.offs(N, ref)).any(1)].reset_index(drop=True)
    true_rbp = np.array([(qrf[c][e // 50] - qrf[c][s // 50]) * 50 for c, s, e in zip(N.chrom, N.start, N.end)])
    rfrows.append(dict(ref=ref, n_windows=len(N), mean_true_over_nominal=float((true_rbp / N.readable_bp).mean()),
                       median=float(np.median(true_rbp / N.readable_bp)), p05=float(np.quantile(true_rbp / N.readable_bp, 0.05))))
    N["touch_ub"] = S.overlaps(N.chrom, N.start, N.end, ubm)
    Nc = N.copy(); Nc["readable_bp"] = true_rbp
    nd_orig = {"primary_all": (N, np.ones(len(N))), "primary_no_ub_peak": (N[~N.touch_ub].reset_index(drop=True), np.ones(int((~N.touch_ub).sum())))}
    nd_corr = {"primary_all": (Nc, np.ones(len(Nc))), "primary_no_ub_peak": (Nc[~Nc.touch_ub].reset_index(drop=True), np.ones(int((~Nc.touch_ub).sum())))}
    for tag, nd in [("original_nominal_bp", nd_orig), ("corrected_true_bp", nd_corr)]:
        for r in S.density_strata(G, P, nd, ref, dict(universe="me3", subset="me3_all", tmin=10)):
            r["readable_bp_version"] = tag
            rows.append(r)
pd.DataFrame(rfrows).to_csv(OUT / "c4_null_readable_ratio.tsv", sep="\t", index=False)
print(pd.DataFrame(rfrows).round(4).to_string(index=False))
d = pd.DataFrame(rows).dropna(subset=["held_set_excess"])
d.to_csv(OUT / "c4_density_strata_corrected.tsv", sep="\t", index=False)
s = d.groupby(["readable_bp_version", "ref", "set", "decile"]).agg(n=("n", "mean"), held=("held_set_excess", "mean")).reset_index()
s.to_csv(OUT / "c4_density_strata_corrected_summary.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print(s.pivot_table(index=["ref", "decile"], columns=["readable_bp_version", "set"], values="held").round(3).to_string())
print(s.pivot_table(index=["ref", "decile"], columns=["readable_bp_version", "set"], values="n").round(0).to_string())
