# research/reviews/opus_audit/igg_new/verify/code/mb_shape_masked.py
"""Verifier (igg_new/verify): 1 Mb IgG shape in quiet chromatin (labels 0/1) with and without removal of
lab blacklist + Cre artifact bins, and with an additional 50 bp cap (99.99th pct of readable bins).
Reports SD of the log2 shape, IgG1-vs-IgG2 Pearson, and Pearson/Spearman vs the H2AK119ub mut/ctrl map
(regional_maps_1mb_by_date, mean over dates, quiet_bp >= 200 kb). Denominator: quiet bins per Mb.
"""
import numpy as np, pandas as pd
from scipy.stats import pearsonr, spearmanr
CH = [f"chr{i}" for i in range(1, 20)]; BIN = 50; MB = 1_000_000 // BIN
S = "/data2/codex/work/scratch/opus_audit/igg_new_verify/"
z = np.load("/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz"); c = np.load(S + "igg_bins50.npz")
def bedmask(path, ch, n):
    d = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"]); m = np.zeros(n, bool)
    for r in d[d.chrom == ch].itertuples(): m[r.start // BIN:(r.end - 1) // BIN + 1] = True
    return m
excl = {ch: bedmask("/data2/rs_256/workdir/Func_annotation_v2/250123blacklist.bed", ch, z[f"lab_{ch}"].size) |
            bedmask("/data2/codex/repos/mariner_hi-c/tads/cre_artifact_blacklist.bed", ch, z[f"lab_{ch}"].size) for ch in CH}
Mp = pd.read_csv("/data2/codex/research/investigations/ub_composition/specific/results/regional_maps_1mb_by_date.tsv.gz", sep="\t")
ub = Mp[(Mp.mark == "H2AK119ubLate") & (Mp.quiet_bp >= 200000)].groupby(["chrom", "mb"]).lr.mean()
out = []
for variant in ["quiet_all", "quiet_minus_bl_cre", "quiet_minus_bl_cre_cap9999"]:
    sh = {}
    for g in ["igg1", "igg2"]:
        cap = np.inf
        if "cap" in variant:
            allv = np.concatenate([c[f"{g}_{ch}"][(z[f"lab_{ch}"] < 7) & ~excl[ch]] for ch in CH]); cap = np.percentile(allv, 99.99)
        rec = {}
        for ch in CH:
            l = z[f"lab_{ch}"]; q = (l == 0) | (l == 1)
            if variant != "quiet_all": q &= ~excl[ch]
            x = np.minimum(c[f"{g}_{ch}"].astype(float), cap)
            s = np.bincount(np.arange(l.size)[q] // MB, weights=x[q], minlength=l.size // MB + 1)
            b = np.bincount(np.arange(l.size)[q] // MB, minlength=l.size // MB + 1)
            for k in range(s.size): rec[(ch, k)] = (s[k], b[k])
        tot_s = sum(v[0] for v in rec.values()); tot_b = sum(v[1] for v in rec.values())
        sh[g] = pd.Series({k: (v[0] / tot_s) / (v[1] / tot_b) if v[1] > 0 else np.nan for k, v in rec.items()})
    D = pd.concat([ub.rename("ubmap"), np.log2(sh["igg1"]).rename("l1"), np.log2(sh["igg2"]).rename("l2")], axis=1).dropna()
    D = D[np.isfinite(D.l1) & np.isfinite(D.l2)]
    D["lm"] = np.log2((2 ** D.l1 + 2 ** D.l2) / 2)
    out.append({"variant": variant, "n": len(D), "sd_l1": D.l1.std(), "sd_l2": D.l2.std(), "r_igg1_igg2": pearsonr(D.l1, D.l2)[0],
                "rho_igg1_igg2": spearmanr(D.l1, D.l2)[0], "r_mean_vs_map": pearsonr(D.lm, D.ubmap)[0], "rho_mean_vs_map": spearmanr(D.lm, D.ubmap)[0],
                "r_ratio21_vs_map": pearsonr(D.l2 - D.l1, D.ubmap)[0]})
O = pd.DataFrame(out); O.to_csv("results/mb_shape_masked.tsv", sep="\t", index=False); print(O.round(4).to_string(index=False))
