# /data2/codex/research/reviews/opus_audit/atac_counts/verify/code/v7_fit_sizefactors.py
# Recover the effective DiffBind size factors from the lab table itself.
# DiffBind (DESeq2, DBA_NORM_LIB): normalized count = count / s_i, s_i = lib_i / mean(lib);
# Conc_ctrl = log2 mean over the 6 controls of normalized counts (same for mut).
# Given an independent count matrix (featureCounts reads mode, v3), the 12 s_i are identifiable from
# the lab Conc_ctrl / Conc_mut columns across ~tens of thousands of peaks. Fitting them tells us which
# library-size definition reproduces the lab table, without assuming it.
import sys
import numpy as np, pandas as pd
from scipy.optimize import least_squares

V = "/data2/codex/research/reviews/opus_audit/atac_counts/verify"
FULL = "/data2/rs_256/hic/cool/mariner_hi-c/peaks/diffbind/ATAC_allATAC_diffbind_results_summit_appended_ap.txt"
libs = [f"ATACctrl{i}" for i in range(1, 7)] + [f"ATACmut{i}" for i in range(1, 7)]
lab = pd.read_csv(FULL, sep="\t")
res = {}
for mode in ["reads", "frags"]:
    fc = pd.read_csv(f"{V}/results/fc_{mode}.txt.gz", sep="\t", comment="#")
    M = fc.iloc[:, 6:18].to_numpy(float)
    assert all(l in c for l, c in zip(libs, fc.columns[6:18])), "library order"
    assert (fc.Geneid.to_numpy() == np.array([f"r{i}" for i in range(len(lab))])).all()
    use = (lab.Conc_ctrl > 4) & (lab.Conc_mut > 4) & (M.min(1) > 0)
    C, yc, ym = M[use], lab.Conc_ctrl[use].to_numpy(), lab.Conc_mut[use].to_numpy()
    def resid(logs):
        s = np.exp(logs)
        N = C / s
        return np.concatenate([np.log2(N[:, :6].mean(1)) - yc, np.log2(N[:, 6:].mean(1)) - ym])
    fit = least_squares(resid, np.zeros(12), method="lm")
    s = np.exp(fit.x)
    r = resid(fit.x)
    res[mode] = s
    print(f"{mode}: peaks used {use.sum()}; RMS residual {np.sqrt(np.mean(r**2)):.4f}; "
          f"median |resid| {np.median(np.abs(r)):.4f}; mean(s) {s.mean():.4f} (DiffBind: 1 if counts are the lab's)")
idx = pd.read_csv(f"{V}/results/idxstats_mapped.tsv", sep="\t")
aud = pd.read_csv("/data2/codex/research/reviews/opus_audit/atac_counts/results/libsizes.tsv", sep="\t")
out = pd.DataFrame({"library": libs, "s_fit_reads": res["reads"], "s_fit_frags": res["frags"]})
for name, v in [("idxstats_mapped", idx.mapped.to_numpy(float)), ("q15_all", aud.reads_q15_all.to_numpy(float)),
                ("q15_proper", aud.reads_q15_proper_all.to_numpy(float)),
                ("as_run_guess", np.where(np.arange(12) % 6 < 3, aud.reads_q15_all, aud.reads_q15_proper_all).astype(float))]:
    out[f"rel_{name}"] = v / v.mean()
# compare the shape (relative) of fitted factors with each definition
sfit = out.s_fit_reads / out.s_fit_reads.mean()
for c in [c for c in out.columns if c.startswith("rel_")]:
    d = np.log2(sfit / out[c])
    print(f"fitted (reads, rescaled) vs {c}: max |log2 diff| {np.abs(d).max():.3f}; per-library {np.round(d.to_numpy(),3).tolist()}")
d = np.log2(out.s_fit_reads / out.s_fit_frags)
print("log2(s_fit_reads / s_fit_frags) per library:", np.round(d.to_numpy(), 3).tolist(), " mean", round(d.mean(), 3))
out.to_csv(f"{V}/results/v7_fitted_sizefactors.tsv", sep="\t", index=False, float_format="%.5f")
print(out.round(4).to_string())
