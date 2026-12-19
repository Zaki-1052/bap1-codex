# research/investigations/ub_composition/code/igg_background.py
"""O5: class shares of cerebellar IgG CUT&RUN (raw coverage tracks, provenance partly unknown) and what they
imply for the background fraction of H2AK119ub libraries; IgG mut/ctrl megabase map vs the ub map.
IgG tracks: /media/rs_256/anjali_tests/pearson_corr/IgG_aligned_reads_{ctrl,mut}.bw (ctrl identical in size to /media/rs_256/pearson_corr copy) (coverage; summed signal x bp per class).
"""
import numpy as np, pandas as pd, pyBigWig
from scipy.stats import pearsonr, spearmanr
R = "/data2/codex/research/investigations/ub_composition/"
CH = [f"chr{i}" for i in range(1, 20)]; BIN = 50; MB = 1_000_000 // BIN
CL = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only", "unreadable"]
z = np.load("/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz")
def per_bin(bw, c, n):
    out = np.zeros(n, dtype=np.float64); iv = bw.intervals(c)
    if iv is None: return out
    a = np.array(iv, dtype=np.float64); s, e, v = a[:, 0].astype(np.int64), a[:, 1].astype(np.int64), a[:, 2]
    b0 = s // BIN; b1 = (e - 1) // BIN; nb = b1 - b0 + 1
    idx = np.repeat(b0, nb) + (np.arange(nb.sum()) - np.repeat(np.cumsum(nb) - nb, nb))
    lo = np.maximum(np.repeat(s, nb), idx * BIN); hi = np.minimum(np.repeat(e, nb), (idx + 1) * BIN)
    np.add.at(out, np.minimum(idx, n - 1), np.repeat(v, nb) * (hi - lo))
    return out
shares, mbs = {}, {}
for g in ["ctrl", "mut"]:
    bw = pyBigWig.open(f"/media/rs_256/anjali_tests/pearson_corr/IgG_aligned_reads_{g}.bw")
    tot = np.zeros(8); mbq = []
    for c in CH:
        lab = z[f"lab_{c}"]; x = per_bin(bw, c, lab.size)
        tot += np.bincount(lab, weights=x, minlength=8)
        q = (lab == 0) | (lab == 1)
        mq = np.bincount(np.arange(lab.size)[q] // MB, weights=x[q], minlength=lab.size // MB + 1)
        mbq += [(c, k, v) for k, v in enumerate(mq)]
    readable = tot[:7].sum()
    shares[g] = pd.Series(tot[:7] / readable, index=CL[:7])
    mbs[g] = pd.DataFrame(mbq, columns=["chrom", "mb", g]).set_index(["chrom", "mb"])[g] / readable
    print(g, "readable signal", readable, flush=True)
terr = pd.Series({c: sum(int((z[f"lab_{ch}"] == i).sum()) for ch in CH) for i, c in enumerate(CL[:7])}); terr = terr / terr.sum()
L = pd.read_csv(R + "results/library_shares.tsv", sep="\t", dtype={"date": str}); L = L[L["mark"] == "H2AK119ubLate"]
ubc = L[L.genotype == "ctrl"][[f"s_{c}" for c in CL[:7]]].mean(); ubc.index = CL[:7]
ubm = L[L.genotype == "mut"][[f"s_{c}" for c in CL[:7]]].mean(); ubm.index = CL[:7]
T = pd.DataFrame({"territory": terr, "IgG_ctrl": shares["ctrl"], "IgG_mut": shares["mut"], "ub_ctrl": ubc, "ub_mut": ubm})
T["IgG_ctrl_enrich"] = T.IgG_ctrl / T.territory; T["ub_ctrl_enrich"] = T.ub_ctrl / T.territory
T.loc["quiet"] = T.loc[["quiet_inter", "quiet_genic"]].sum(); T.loc["quiet", ["IgG_ctrl_enrich", "ub_ctrl_enrich"]] = [T.loc["quiet", "IgG_ctrl"] / T.loc["quiet", "territory"], T.loc["quiet", "ub_ctrl"] / T.loc["quiet", "territory"]]
T["IgG_mut_vs_ctrl_log2"] = np.log2(T.IgG_mut / T.IgG_ctrl)
T.to_csv(R + "results/igg_class_shares.tsv", sep="\t"); print(T.round(4).to_string())
# bound on background fraction with IgG shape: b <= min_c ub_ctrl_c / IgG_ctrl_c
ratio = (T.ub_ctrl / T.IgG_ctrl).drop("quiet"); print("b bound (min ub/IgG share ratio):", ratio.round(3).to_dict(), "->", round(ratio.min(), 3))
# signal-fraction model with IgG background shape, same b in both genotypes (control) for a sweep of b
rows = []
for b in np.round(np.arange(0, min(ratio.min(), 0.999), 0.05), 2):
    sig_c = (T.ub_ctrl - b * T.IgG_ctrl) / (1 - b); sig_m = (T.ub_mut - b * T.IgG_ctrl) / (1 - b)
    if (sig_c.drop("quiet") <= 0).any() or (sig_m.drop("quiet") <= 0).any(): continue
    d = np.log2(sig_m / sig_c)
    rows.append({"b": b, "me3_only": d["me3_only"], "quiet": d["quiet"], "active": d["active"], "me3_minus_quiet": d["me3_only"] - d["quiet"]})
S = pd.DataFrame(rows); S.to_csv(R + "results/igg_background_sweep.tsv", sep="\t", index=False); print(S.round(3).to_string(index=False))
# megabase: IgG mut/ctrl in unmarked chromatin vs the ub map (mean over dates)
M = pd.read_csv(R + "specific/results/regional_maps_1mb_by_date.tsv.gz", sep="\t")
ub = M[(M.mark == "H2AK119ubLate") & (M.quiet_bp >= 200000)].groupby(["chrom", "mb"]).lr.mean()
ig = np.log2((mbs["mut"] + 1e-9) / (mbs["ctrl"] + 1e-9)); ig = ig - ig.median()
J = pd.concat([ub.rename("ub_map"), ig.rename("igg_map")], axis=1).dropna()
J = J[np.isfinite(J.igg_map)]
print("megabases", len(J), "Pearson", round(pearsonr(J.ub_map, J.igg_map)[0], 3), "Spearman", round(spearmanr(J.ub_map, J.igg_map)[0], 3))
J.to_csv(R + "results/igg_megabase_map.tsv", sep="\t")
