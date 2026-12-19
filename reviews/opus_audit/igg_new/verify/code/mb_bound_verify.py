# research/reviews/opus_audit/igg_new/verify/code/mb_bound_verify.py
"""Verifier (igg_new/verify): O4 megabase bound with an IgG background shape instead of territory.
s_k = control H2AK119ub MAPQ>=30 unique fragment enrichment per 1 Mb window (O4 definition:
(window reads/readable reads)/(window readable bins/readable bins); windows >=55% readable; Cre regions
excluded). g_k = IgG enrichment on the same readable bins. Bound quantiles of s_k/g_k.
IgG variants: uncapped; 10 kb sums capped at their 99.9th percentile; 50 bp bins capped at 99.99th pct.
Also: megabase correlations of the 1 Mb IgG shape in quiet chromatin with the H2AK119ub maps.
"""
import numpy as np, pandas as pd, pyarrow.parquet as pq
from scipy.stats import pearsonr, spearmanr
CH = [f"chr{i}" for i in range(1, 20)]; BIN = 50; MB = 1_000_000 // BIN; TK = 10_000 // BIN
S = "/data2/codex/work/scratch/opus_audit/igg_new_verify/"
CRE = [("chr6", 64725000, 64735000), ("chr8", 49660000, 49835000), ("chr8", 30000000, 43000000)]
z = np.load("/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz"); c = np.load(S + "igg_bins50.npz")
lab = {}
for ch in CH:
    l = z[f"lab_{ch}"].copy()
    for cc, s, e in CRE:
        if cc == ch: l[s // BIN:e // BIN + 1] = 7
    lab[ch] = l
nw = {ch: lab[ch].size // MB + 1 for ch in CH}
terr = {ch: np.bincount(np.nonzero(lab[ch] < 7)[0] // MB, minlength=nw[ch]) for ch in CH}
nb = {ch: np.bincount(np.arange(lab[ch].size) // MB, minlength=nw[ch]) for ch in CH}
good = {ch: (terr[ch] >= 0.55 * nb[ch]) & (nb[ch] == MB) for ch in CH}
tot_terr = sum(terr[ch].sum() for ch in CH)
print("good windows", sum(int(good[ch].sum()) for ch in CH), flush=True)
def igg_windows(g, variant):
    x = {ch: np.where(lab[ch] < 7, c[f"{g}_{ch}"].astype(np.float64), 0.0) for ch in CH}
    if variant == "cap50bp_9999":
        allv = np.concatenate([x[ch][lab[ch] < 7] for ch in CH]); cap = np.percentile(allv, 99.99)
        x = {ch: np.minimum(x[ch], cap) for ch in CH}
    if variant == "cap10kb_999":
        tk = {ch: np.bincount(np.arange(lab[ch].size) // TK, weights=x[ch]) for ch in CH}
        tkr = {ch: np.bincount(np.arange(lab[ch].size) // TK, weights=(lab[ch] < 7).astype(float)) for ch in CH}
        allv = np.concatenate([tk[ch][tkr[ch] > 0] for ch in CH]); cap = np.percentile(allv, 99.9)
        # scale each 50 bp bin in a capped 10 kb window so the window sums to the cap
        for ch in CH:
            f = np.where(tk[ch] > cap, cap / np.maximum(tk[ch], 1e-12), 1.0)
            x[ch] = x[ch] * f[np.arange(lab[ch].size) // TK]
    tot = sum(x[ch].sum() for ch in CH)
    return {ch: (np.bincount(np.arange(lab[ch].size) // MB, weights=x[ch], minlength=nw[ch]) / tot) / (terr[ch] / tot_terr + 1e-300) for ch in CH}
G = {(g, v): igg_windows(g, v) for g in ["igg1", "igg2"] for v in ["uncapped", "cap10kb_999", "cap50bp_9999"]}
META = pd.read_csv("/data2/codex/research/investigations/fragments/results/public_metadata.tsv", sep="\t", dtype=str)
META = META[META.public_name.str.startswith("H2AK119ubLate")]
rows, win = [], []
senr = {}
for r in META.itertuples():
    t = pq.read_table(f"/data2/codex/work/retained/fragments/{r.run_accession}.parquet", columns=["ch", "left", "span", "mapq"]).to_pandas()
    t = t[t.mapq >= 30].drop_duplicates(["ch", "left", "span"])
    cnt = {}; readable = 0
    for chi, sub in t.groupby("ch"):
        ch = f"chr{int(chi)}"
        if ch not in lab: continue
        b = np.minimum((sub.left.to_numpy(np.int64) + sub.span.to_numpy(np.int64) // 2) // BIN, lab[ch].size - 1)
        ok = lab[ch][b] < 7; readable += int(ok.sum()); cnt[ch] = np.bincount(b[ok] // MB, minlength=nw[ch])
    senr[r.public_name] = {ch: (cnt[ch] / readable) / (terr[ch] / tot_terr + 1e-300) for ch in CH}
for name, se in senr.items():
    geno = "mut" if "Mut" in name else "ctrl"
    s = np.concatenate([se[ch][good[ch]] for ch in CH])
    rec = {"lib": name, "geno": geno, "n": s.size, "terr_p1": np.quantile(s, .01), "terr_p5": np.quantile(s, .05), "terr_p0.5": np.quantile(s, .005)}
    for (g, v), gg in G.items():
        q = s / np.concatenate([gg[ch][good[ch]] for ch in CH])
        rec[f"{g}_{v}_p1"] = np.quantile(q, .01); rec[f"{g}_{v}_p5"] = np.quantile(q, .05)
    rows.append(rec)
R = pd.DataFrame(rows); R.to_csv("results/mb_bound_verify.tsv", sep="\t", index=False)
pd.set_option("display.width", 300)
print(R.round(3).to_string(index=False))
print("control medians:\n", R[R.geno == "ctrl"].drop(columns=["lib", "geno"]).median().round(3).to_string())
# windows driving the uncapped IgG-shape low tail (control mean enrichment)
keys = [(ch, k) for ch in CH for k in np.nonzero(good[ch])[0]]
sm = np.array([np.mean([senr[n][ch][k] for n in senr if "Ctrl" in n]) for ch, k in keys])
for g in ["igg1", "igg2"]:
    gu = np.array([G[(g, "uncapped")][ch][k] for ch, k in keys]); gc = np.array([G[(g, "cap10kb_999")][ch][k] for ch, k in keys])
    q = sm / gu; o = np.argsort(q)[:15]
    print(f"\n{g}: 15 lowest s/g (uncapped) windows: chrom mb s_ctrl g_uncapped g_cap10kb s/g")
    for i in o: print("  ", keys[i][0], keys[i][1], round(sm[i], 3), round(gu[i], 2), round(gc[i], 2), round(q[i], 3))
for ch, k in [("chr14", 3), ("chr14", 4), ("chr14", 5), ("chr7", 59), ("chr8", 128), ("chr9", 37), ("chr17", 64)]:
    print(ch, k, "good" if good[ch][k] else "not_good", "readable_frac", round(terr[ch][k] / nb[ch][k], 3),
          "ub_ctrl enr", [round(senr[n][ch][k], 3) for n in senr if "Ctrl" in n],
          "ub_mut enr", [round(senr[n][ch][k], 3) for n in senr if "Mut" in n],
          "IgG1/2 uncapped", round(G[("igg1", "uncapped")][ch][k], 2), round(G[("igg2", "uncapped")][ch][k], 2))
# megabase IgG shape in quiet chromatin vs the ub map (O3/O5 definitions: quiet = labels 0/1 in original labels, >=200 kb quiet)
Mp = pd.read_csv("/data2/codex/research/investigations/ub_composition/specific/results/regional_maps_1mb_by_date.tsv.gz", sep="\t")
print("map columns:", list(Mp.columns), "marks:", Mp.mark.unique()[:10])
ub = Mp[(Mp.mark == "H2AK119ubLate") & (Mp.quiet_bp >= 200000)].groupby(["chrom", "mb"]).lr.mean()
qrows = []
tq = {}
for g in ["igg1", "igg2"]:
    tot = sum(c[f"{g}_{ch}"][z[f"lab_{ch}"] < 7].sum() for ch in CH)
    for ch in CH:
        l0 = z[f"lab_{ch}"]; q = (l0 == 0) | (l0 == 1)
        sq = np.bincount(np.arange(l0.size)[q] // MB, weights=c[f"{g}_{ch}"][q].astype(float), minlength=l0.size // MB + 1)
        bq = np.bincount(np.arange(l0.size)[q] // MB, minlength=l0.size // MB + 1)
        tq[(g, ch)] = (sq, bq)
allq = sum(tq[("igg1", ch)][1].sum() for ch in CH)
for ch in CH:
    for k in range(tq[("igg1", ch)][1].size):
        rec = {"chrom": ch, "mb": k, "quiet_bins": tq[("igg1", ch)][1][k]}
        for g in ["igg1", "igg2"]:
            totq = sum(tq[(g, cc)][0].sum() for cc in CH)
            rec[f"{g}_enr"] = (tq[(g, ch)][0][k] / totq) / (tq[(g, ch)][1][k] / allq) if tq[(g, ch)][1][k] > 0 else np.nan
        qrows.append(rec)
Q = pd.DataFrame(qrows).set_index(["chrom", "mb"])
J = pd.concat([ub.rename("ub_map"), Q], axis=1).dropna()
J = J[(J.igg1_enr > 0) & (J.igg2_enr > 0)]
J["l1"] = np.log2(J.igg1_enr); J["l2"] = np.log2(J.igg2_enr); J["lm"] = (J.l1 + J.l2) / 2; J["r21"] = J.l2 - J.l1
out = {"n": len(J), "pearson_mean_vs_map": pearsonr(J.lm, J.ub_map)[0], "spearman_mean_vs_map": spearmanr(J.lm, J.ub_map)[0],
       "pearson_igg1_vs_map": pearsonr(J.l1, J.ub_map)[0], "pearson_igg2_vs_map": pearsonr(J.l2, J.ub_map)[0],
       "pearson_ratio21_vs_map": pearsonr(J.r21, J.ub_map)[0], "pearson_igg1_vs_igg2": pearsonr(J.l1, J.l2)[0],
       "sd_log2_igg_mean": J.lm.std(), "sd_log2_igg1": J.l1.std()}
print(pd.Series(out).round(4).to_string())
pd.Series(out).to_csv("results/mb_map_corr_verify.tsv", sep="\t")
