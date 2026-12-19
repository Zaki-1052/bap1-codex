# research/reviews/opus_audit/astra_unreviewed/code/cerebellar_dnmt_recompute.py
"""Blind recomputation of cerebellar_dnmt headline numbers (GSE67292, 2 flox vs 2 Nestin-Cre
Dnmt3a deletion; whole cerebellum 10-11 weeks).
Definitions (cerebellar_dnmt/README.md, methods.md):
- grid: lab common CpGs (sequence/chrN.npz pos); Gabel per-strand counts already placed on
  that grid (direction/gabel/GSM*.npz: rows x strand x [protected, total]).
- exact 8-mer identity flag: sequence/chrN_good9.npy (bit-packed; order checked against counts).
- windows: 500 bp bins (start = pos//500*500); gain/loss per screen from acquisition windows.parquet;
  stable = primary clean window with |adult - P12 control change| <= 5 (computed here from
  integer evoC counts of the screen's control pools).
- T per library: per strand 100*prot/total; average available strands within dyad; equal dyad
  weight over the group. Effect = mean(deletions) - mean(floxes), averaged over 4 screens.
- paired A slope: dyads with both strands in a library; OLS of (plus - minus) protected % on
  intercept + forward-minus-reverse A, B, TM, D1, A21, TM21 (unidirectional scores scaled to
  SD 1 over 4,096 flanks); deletion mean - control mean, averaged over screens;
  delete-one-autosome jackknife, t(18).
"""
import numpy as np, pandas as pd
from scipy import stats
R = "/data2/codex/research/investigations"; W = "/data2/codex/work/retained"
OUT = "/data2/codex/research/reviews/opus_audit/astra_unreviewed/results"
GSM = {"flox1": "GSM1643930", "flox2": "GSM1643931", "del1": "GSM1643932", "del2": "GSM1643933"}
SCREENS = {"11": ((0, 2), (8, 10)), "12": ((0, 2), (9, 11)), "21": ((1, 3), (8, 10)), "22": ((1, 3), (9, 11))}
LIB = pd.read_csv(f"{R}/acquisition/results/libraries.tsv", sep="\t")
order = list(LIB.sort_values("offset").sample_id)
sc = pd.read_csv(f"{R}/cerebellar_dnmt/results/scores.tsv.gz", sep="\t").sort_values("code").reset_index(drop=True)
for c in ["A", "B", "TM", "D1"]:
    sc[c + "_s"] = sc[c] / sc[c].std(ddof=0)
comp = sc.comp.values
def fr(col, codes):
    # correction after the first full run (rerun started 19:59:56Z): the frozen table's columns are already the
    # forward-minus-reverse strand difference in single-strand SD units (column[comp] == -column),
    # so they are used directly. The first run differenced again and rescaled by the column SD,
    # which multiplied the regressor by 2/1.6549 and shrank the A coefficient by 0.8275.
    return sc[col].values[codes]
win = pd.read_parquet(f"{R}/acquisition/results/windows.parquet")
chroms = [f"chr{i}" for i in range(1, 20)]
recs = []      # per chrom, screen, group, lib: sum of dyad T and count
dyad_rows = [] # paired dyads for slope fits
counts = []
for chrom in chroms:
    seq = np.load(f"{W}/sequence/{chrom}.npz")
    pos = seq["pos"]; codes = seq["codes"].astype(int); shifted = seq["shifted"].astype(int)
    good = {bo: np.unpackbits(np.load(f"{W}/sequence/{chrom}_good9.npy"), bitorder=bo)[:len(pos)].astype(bool) for bo in ("big", "little")}
    tiles = pd.read_parquet(f"{W}/acquisition/tiles/{chrom}.parquet", columns=["start", "n", "clean", "wide"])
    # control evoC window means from integer counts (common grid)
    # fix after the first run (19:48:08Z start, failed): the adult count release has a few extra covered sites, so the
    # grid is taken from the original 16-library tracks (cg rates >= 0 everywhere), which define the
    # sequence grid; control T for the screen uses those original per-mille rates (5mC + 5hmC).
    cg = np.load(f"{W}/cg/{chrom}.npz")
    full_pos = cg["pos"]; rates = cg["rates"]
    # second fix (third run started 19:50:36Z): the sequence grid (18,698,728 positions) is a subset of the 16-library
    # track-common positions (18,698,755); index the grid positions directly.
    gi = np.searchsorted(full_pos, pos)
    assert (full_pos[gi] == pos).all() and (rates[gi] >= 0).all(), chrom
    Tc = (rates[gi, :, 0].astype(float) + rates[gi, :, 1]) / 10.0
    b = pos // 500 * 500
    ub, inv = np.unique(b, return_inverse=True)
    nper = np.bincount(inv)
    wmean = np.stack([np.bincount(inv, weights=Tc[:, j]) / nper for j in range(16)], axis=1)
    tl = tiles.set_index("start").reindex(ub)
    prim_clean = (tl.clean.fillna(False).values.astype(bool)) & (nper >= 5)
    prim_wide = prim_clean & tl.wide.fillna(False).values.astype(bool)
    wc = win[win.chrom == chrom].set_index("start")
    labels = {}
    for s, (p12, ad) in SCREENS.items():
        change = wmean[:, list(ad)].mean(1) - wmean[:, list(p12)].mean(1)
        gain = wc.reindex(ub)["gain" + s].fillna(False).values.astype(bool)
        loss = wc.reindex(ub)["loss" + s].fillna(False).values.astype(bool)
        labels[s] = dict(gain=gain, loss=loss, stable_clean=prim_clean & (np.abs(change) <= 5),
                         stable_wide=prim_wide & (np.abs(change) <= 5), all_clean=prim_clean)
        for g, m in labels[s].items():
            counts.append(dict(chrom=chrom, screen=s, group=g, windows=int(m.sum()),
                               grid=int(m[inv].sum()), exact_big=int((m[inv] & good["big"]).sum()),
                               exact_little=int((m[inv] & good["little"]).sum())))
    gb = {k: np.load(f"{W}/direction/gabel/{v}.npz")[chrom] for k, v in GSM.items()}
    dA = fr("A", np.clip(codes, 0, None)); dB = fr("B", np.clip(codes, 0, None)); dTM = fr("TM", np.clip(codes, 0, None))
    dD1 = fr("D1", np.clip(codes, 0, None)); dA21 = fr("A", np.clip(shifted, 0, None)); dTM21 = fr("TM", np.clip(shifted, 0, None))
    okcode = (codes >= 0) & (shifted >= 0)
    for bo in ("big",):
        keep = good[bo] & okcode
        for s in SCREENS:
            for g in ("gain", "loss", "stable_clean", "stable_wide", "all_clean"):
                m = labels[s][g][inv] & keep
                for lib, arr in gb.items():
                    n = arr[:, :, 1].astype(float); p = arr[:, :, 0].astype(float)
                    with np.errstate(invalid="ignore", divide="ignore"):
                        f = 100 * p / n
                    obs = (n > 0)
                    dT = np.where(obs.any(1), np.nansum(np.where(obs, f, 0), 1) / np.maximum(obs.sum(1), 1), np.nan)
                    sel = m & obs.any(1)
                    recs.append(dict(chrom=chrom, screen=s, group=g, lib=lib, sumT=np.nansum(dT[sel]), n=int(sel.sum())))
                    if g == "gain":
                        both = m & obs.all(1)
                        y = f[both, 0] - f[both, 1]
                        dyad_rows.append(pd.DataFrame(dict(chrom=chrom, screen=s, lib=lib, y=y, A=dA[both], B=dB[both],
                                                           TM=dTM[both], D1=dD1[both], A21=dA21[both], TM21=dTM21[both])))
cnt = pd.DataFrame(counts).groupby(["screen", "group"])[["windows", "grid", "exact_big", "exact_little"]].sum()
cnt.to_csv(f"{OUT}/cerebellar_dnmt_counts.tsv", sep="\t")
print(cnt.loc["11"])
rec = pd.DataFrame(recs)
def effect(rec, drop=None):
    r = rec if drop is None else rec[rec.chrom != drop]
    t = r.groupby(["screen", "group", "lib"])[["sumT", "n"]].sum()
    T = (t.sumT / t.n).unstack("lib")
    eff = (T[["del1", "del2"]].mean(1) - T[["flox1", "flox2"]].mean(1)).unstack("screen")
    return T, eff.mean(1)
T, eff = effect(rec)
loo = pd.DataFrame({c: effect(rec, c)[1] for c in chroms})
k = loo.shape[1]; se = np.sqrt((k - 1) / k * ((loo.sub(loo.mean(1), axis=0)) ** 2).sum(1)); tq = stats.t.ppf(.975, k - 1)
res = pd.DataFrame(dict(effect=eff, lo=eff - tq * se, hi=eff + tq * se))
libmeans = T.groupby(level="group").mean()
print(libmeans.round(2)); print(res.round(2))
res.to_csv(f"{OUT}/cerebellar_dnmt_T.tsv", sep="\t", float_format="%.4f")
libmeans.to_csv(f"{OUT}/cerebellar_dnmt_libmeans.tsv", sep="\t", float_format="%.4f")
# gain minus stable
print("gain - stable_wide", round(eff["gain"] - eff["stable_wide"], 2), " gain - stable_clean", round(eff["gain"] - eff["stable_clean"], 2))
D = pd.concat(dyad_rows)
X = ["A", "B", "TM", "D1", "A21", "TM21"]
def slopes(D, drop=None):
    d = D if drop is None else D[D.chrom != drop]
    out = {}
    for (s, lib), g in d.groupby(["screen", "lib"]):
        M = np.column_stack([np.ones(len(g))] + [g[x].values for x in X])
        beta = np.linalg.lstsq(M, g.y.values, rcond=None)[0]
        out[(s, lib)] = beta[1]
    o = pd.Series(out).unstack()
    return o, (o[["del1", "del2"]].mean(1) - o[["flox1", "flox2"]].mean(1)).mean()
o, full = slopes(D)
loo = np.array([slopes(D, c)[1] for c in chroms])
se = np.sqrt((len(loo) - 1) / len(loo) * ((loo - loo.mean()) ** 2).sum())
print("per-library A (mean over screens):", o.mean().round(2).to_dict())
print("paired dyads per lib & screen:", D.groupby(["lib", "screen"]).size().unstack().to_string())
print(f"A slope deletion - control: {full:.2f} [{full - tq*se:.2f}, {full + tq*se:.2f}]")
pd.DataFrame(dict(per_screen_lib=[o.to_dict()], effect=full, lo=full - tq * se, hi=full + tq * se)).to_csv(f"{OUT}/cerebellar_dnmt_slope.tsv", sep="\t")
