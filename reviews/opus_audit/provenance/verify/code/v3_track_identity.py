# /data2/codex/research/reviews/opus_audit/provenance/verify/code/v3_track_identity.py
# Verifier check for PROV-6 (plotted H3K27me3 tracks 1 and 2 swapped relative to public numbering), by a method
# independent of the auditor's (whole-signal Pearson r on chr19 10 kb bins, where the best and runner-up differed by .007).
# Idea: a plotted lab track and its public counterpart are made from the same sequenced fragments, so they share the
# library's own sampling noise. After removing the shared biology (the per-bin mean of the same-genotype tracks,
# computed separately within the plotted set and within the public set, i.e. without using the disputed numbering),
# the residuals of the true pair should correlate clearly, and residuals of different libraries should not.
# Uses 1 kb bins on chr1-chr10, depth-normalized log1p values, bins with mean count >= 5 in the public set.
# Run for H3K27me3 (8 v 8) and, as an extension, H2AK119ub (12 v 12). Read-only on lab files.
# Usage: python -I v3_track_identity.py <mark>   mark in {H3K27me3, H2AK119ub}
import sys, glob, datetime, numpy as np, pandas as pd, pyBigWig, pyarrow.parquet as pq
B = 1000; CHS = list(range(1, 11))
mark = sys.argv[1]
META = pd.read_csv("/data2/codex/research/investigations/fragments/results/public_metadata.tsv", sep="\t", dtype=str)
print("UTC", datetime.datetime.now(datetime.timezone.utc).isoformat(), "mark", mark, flush=True)
if mark == "H3K27me3":
    plotted = {f"{g}{i}": f"/data/rs_256/genomewide_plots/H3K27me3{g}{i}.bw" for g in ["ctrl", "mut"] for i in range(1, 5)}
    pubdirs = ["/data2/codex/work/retained/opus/fragments_me3_adult"]
    pubmeta = META[META.public_name.str.startswith("H3K27me3Late")]
elif mark == "H3K27ac":
    # extension: same check for the plotted H3K27ac tracks (5 v 5), not covered by the auditor's correlation test
    plotted = {f"{g.lower()}{i}": f"/data/rs_256/genomewide_plots/H3K27ac{g}{i}.bw" for g in ["Ctrl", "Mut"] for i in range(1, 6)}
    pubdirs = ["/data2/codex/work/retained/fragments"]
    pubmeta = META[META.public_name.str.startswith("H3K27acLate")]
else:
    plotted = {f"{g.lower()}{i}": f"/data2/rs_256/genomewide_plots/H2AK119ub{g}{i}.bw" for g in ["Ctrl", "Mut"] for i in range(1, 7)}
    plotted = {k: v.replace("/data2/rs_256/", "/data/rs_256/") for k, v in plotted.items()}
    pubdirs = ["/data2/codex/work/retained/fragments"]
    pubmeta = META[META.public_name.str.startswith("H2AK119ubLate")]
lens = {}
bw0 = pyBigWig.open(next(iter(plotted.values())))
for c in CHS: lens[c] = bw0.chroms(f"chr{c}") // B
bw0.close()
offs = np.cumsum([0] + [lens[c] for c in CHS]); NB = int(offs[-1])

def bw_bins(path):
    # exact per-1 kb sums of value x bp from stored intervals (cumulative signal evaluated at bin edges)
    bw = pyBigWig.open(path); out = np.zeros(NB)
    for j, c in enumerate(CHS):
        a = np.array(bw.intervals(f"chr{c}"), dtype=float)
        s, e, v = a[:, 0], a[:, 1], a[:, 2]
        cum = np.concatenate([[0.0], np.cumsum(v * (e - s))])
        edges = np.arange(lens[c] + 1, dtype=float) * B
        k = np.searchsorted(s, edges, side="right") - 1          # interval starting at or before the edge
        kk = np.clip(k, 0, len(s) - 1)
        inside = (k >= 0) & (edges < e[kk])
        F = np.where(k >= 0, cum[np.clip(k, 0, None)] + np.where(inside, v[kk] * (edges - s[kk]), v[kk] * (e[kk] - s[kk])), 0.0)
        out[offs[j]:offs[j + 1]] = np.diff(F)
    bw.close(); return out

def frag_bins(path):
    t = pq.read_table(path, columns=["ch", "left", "span"]).to_pandas()
    out = np.zeros(NB)
    for j, c in enumerate(CHS):
        s = t[t.ch == c]
        m = (s.left.to_numpy(np.int64) + s.span.to_numpy(np.int64) // 2) // B
        m = m[m < lens[c]]
        out[offs[j]:offs[j + 1]] = np.bincount(m, minlength=lens[c])[:lens[c]]
    return out

P = {k: bw_bins(p) for k, p in plotted.items()}
print("plotted binned", flush=True)
Q = {}
for _, r in pubmeta.iterrows():
    f = None
    for d in pubdirs:
        cand = f"{d}/{r.run_accession}.parquet"
        if glob.glob(cand): f = cand
    if f is None: raise SystemExit(f"missing fragments for {r.public_name} {r.run_accession}")
    Q[f"{r.public_name}|{r.collection_date}"] = frag_bins(f)
print("public binned", flush=True)
keep = np.mean(np.vstack(list(Q.values())), axis=0) >= 5
for v in P.values(): keep &= np.isfinite(v)
print("bins kept", int(keep.sum()), "of", NB, flush=True)
def lognorm(d):
    return {k: np.log1p(v[keep] / v[keep].sum() * 1e6) for k, v in d.items()}
Pl, Ql = lognorm(P), lognorm(Q)
def resid(d, geno_of):
    out = {}
    for g in ["ctrl", "mut"]:
        ks = [k for k in d if geno_of(k) == g]
        mu = np.mean([d[k] for k in ks], axis=0)
        for k in ks: out[k] = d[k] - mu
    return out
Pr = resid(Pl, lambda k: "ctrl" if k.startswith("ctrl") else "mut")
Qr = resid(Ql, lambda k: "ctrl" if "Ctrl" in k else "mut")
rows = []
for a, va in Pr.items():
    for b, vb in Qr.items():
        rows.append((a, b, np.corrcoef(va, vb)[0, 1], np.corrcoef(Pl[a], Ql[b])[0, 1]))
D = pd.DataFrame(rows, columns=["plotted", "public", "resid_r", "raw_r"])
D.to_csv(f"results/v3_identity_{mark}.tsv", sep="\t", index=False)
pd.set_option("display.width", 300)
print(D.pivot(index="plotted", columns="public", values="resid_r").round(3).to_string())
best = D.loc[D.groupby("plotted").resid_r.idxmax()].copy()
best["runner_up"] = [D[(D.plotted == p)].resid_r.nlargest(2).iloc[1] for p in best.plotted]
print("\nbest residual match per plotted track (runner-up r alongside):")
print(best.round(4).to_string(index=False))
