# research/reviews/opus_audit/snp_blocks/verify/code/genome_scan.py
"""Independent genome-wide scan for genotype-associated non-B6 windows (verifier).
Inputs: mpileup counts at autosomal k>=6 sites (ALT in >=6 of 11 classical strains, REF in B6NJ/B10J, not N in the lab
reference) for all 62 libraries. 1 Mb windows; per-site depth capped at 20. r = alt fraction / (0.5*mean(k/11)).
Window call (fixed beforehand): carrier r >= 0.4, B6 r < 0.15, ambiguous otherwise, unmeasured if < 20 capped reads.
Animals: the auditor's animals.tsv grouping; per window the deepest measured library of an animal is used.
Linked-library check: for every multi-library animal, concordance of confident (carrier/B6) calls between its libraries.
Test: Fisher carrier vs genotype over animals (ambiguous = non-carrier), windows with >= 8 animals per genotype.
Family-wise: 200 genotype-label permutations of the genome-wide minimum p (seed 7).
Usage: python genome_scan.py <scratch_dir> <out_dir>
"""
import sys, time
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import fisher_exact
AUD = Path("/data2/codex/research/reviews/opus_audit/snp_blocks/results")
W, out = Path(sys.argv[1]), Path(sys.argv[2])
def log(*a): print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), *a, flush=True)
L = pd.read_csv(AUD / "libraries.tsv", sep="\t")
An = pd.read_csv(AUD / "animals.tsv", sep="\t")
lib2an = {l: r.animal for r in An.itertuples() for l in r.libraries.split(",")}
gt = dict(zip(L.lib, L.genotype))
U = pd.read_parquet(W / "sites_v.parquet", columns=["chrom", "pos1", "ref", "alt", "n_classical", "b6sub_alt", "labN"])
U = U[(U.n_classical >= 6) & ~U.b6sub_alt & ~U.labN & (U.chrom != "chrX")]
bi = {"A": 0, "C": 1, "G": 2, "T": 3}
parts = []
for lib in L.lib:
    d = pd.read_csv(W / "pile_genome_full" / f"{lib}.tsv.gz", sep="\t").merge(U, on=["chrom", "pos1"])
    M = d[["A", "C", "G", "T"]].to_numpy()
    nref = M[np.arange(len(d)), d.ref.map(bi)]; nalt = M[np.arange(len(d)), d.alt.map(bi)]
    n = nref + nalt; k = n > 0
    d = d[k]; nalt = nalt[k]; n = n[k]
    c = np.minimum(1.0, 20.0 / n)
    x = pd.DataFrame({"chrom": d.chrom.to_numpy(), "mb": (d.pos1.to_numpy() - 1) // 1_000_000, "a": nalt * c, "nn": n * c,
                      "nq": n * c * d.n_classical.to_numpy() / 11})
    g = x.groupby(["chrom", "mb"]).sum().reset_index(); g["lib"] = lib
    parts.append(g)
G = pd.concat(parts)
G["r"] = (G.a / G.nn) / (0.5 * G.nq / G.nn)
G["call"] = np.where(G.nn < 20, "unmeasured", np.where(G.r >= 0.4, "carrier", np.where(G.r < 0.15, "B6", "ambiguous")))
G["animal"] = G.lib.map(lib2an); G["genotype"] = G.lib.map(gt)
G.to_csv(out / "genome_window_calls.tsv.gz", sep="\t", index=False, float_format="%.4g")
log("library windows", len(G), "calls", G.call.value_counts().to_dict())
# linked-library concordance
rows = []
for r in An[An.n_libraries > 1].itertuples():
    libs = r.libraries.split(",")
    P = G[G.lib.isin(libs) & G.call.isin(["carrier", "B6"])].pivot_table(index=["chrom", "mb"], columns="lib", values="call", aggfunc="first")
    for i in range(len(libs)):
        for j in range(i + 1, len(libs)):
            if libs[i] in P and libs[j] in P:
                q = P[[libs[i], libs[j]]].dropna()
                nb6 = ((q[libs[i]] == "carrier") | (q[libs[j]] == "carrier")).sum()
                rows.append(dict(animal=r.animal, lib1=libs[i], lib2=libs[j], joint=len(q), carrier_either=int(nb6), discordant=int((q[libs[i]] != q[libs[j]]).sum())))
log("linked libraries (auditor's animals) concordance on my calls\n" + pd.DataFrame(rows).to_string())
# cross-genotype check: any pair of libraries with opposite genotype labels and near-identical carrier patterns?
Pv = G[G.call.isin(["carrier", "B6"])].pivot_table(index=["chrom", "mb"], columns="lib", values="call", aggfunc="first")
car = (Pv == "carrier").astype(float).where(Pv.notna())
libs = list(car.columns); best = []
for i, a in enumerate(libs):
    for b in libs[i + 1:]:
        q = car[[a, b]].dropna()
        ne = int(((q[a] + q[b]) > 0).sum())
        if ne >= 20:
            best.append(dict(lib1=a, lib2=b, carrier_either=ne, discordant=int((q[a] != q[b]).sum()), frac=(q[a] != q[b]).sum() / ne,
                             gt1=gt[a], gt2=gt[b]))
B = pd.DataFrame(best).sort_values("frac")
B.to_csv(out / "pairwise_identity_mine.tsv", sep="\t", index=False, float_format="%.4g")
log("closest library pairs on my calls (discordant share of carrier windows <= 0.15)\n" + B[B.frac <= 0.15].to_string())
# per-animal table and Fisher scan
A = G[G.genotype.isin(["ctrl", "mut"]) & (G.call != "unmeasured")].sort_values("nn", ascending=False).drop_duplicates(["animal", "chrom", "mb"])
A["car"] = (A.call == "carrier").astype(int)
tab = A.pivot_table(index=["chrom", "mb"], columns="animal", values="car", aggfunc="first")
an_gt = A.drop_duplicates("animal").set_index("animal").genotype.reindex(tab.columns).to_numpy()
cache = {}
def fp(t):
    kk = tuple(t)
    if kk not in cache: cache[kk] = fisher_exact([[t[0], t[1]], [t[2], t[3]]])[1]
    return cache[kk]
def scan(labels):
    res = []
    for v in tab.to_numpy():
        ok = ~np.isnan(v)
        m = ok & (labels == "mut"); c = ok & (labels == "ctrl")
        if m.sum() < 8 or c.sum() < 8: res.append(np.nan); continue
        res.append(fp((int(v[m].sum()), int(m.sum() - v[m].sum()), int(v[c].sum()), int(c.sum() - v[c].sum()))))
    return np.array(res)
p = scan(an_gt)
T = tab.reset_index()[["chrom", "mb"]].copy()
v = tab.to_numpy()
T["n_mut"] = [int((~np.isnan(r) & (an_gt == "mut")).sum()) for r in v]; T["n_ctrl"] = [int((~np.isnan(r) & (an_gt == "ctrl")).sum()) for r in v]
T["mut_carriers"] = [int(np.nansum(r[an_gt == "mut"])) for r in v]; T["ctrl_carriers"] = [int(np.nansum(r[an_gt == "ctrl"])) for r in v]
T["p"] = p
rng = np.random.default_rng(7)
mins = np.array([np.nanmin(scan(rng.permutation(an_gt))) for _ in range(200)])
T["fwer_perm"] = [(1 + (mins <= x).sum()) / 201 if not np.isnan(x) else np.nan for x in p]
T.to_csv(out / "genome_scan_tests.tsv.gz", sep="\t", index=False, float_format="%.4g")
log(f"animals: mut {int((an_gt == 'mut').sum())}, ctrl {int((an_gt == 'ctrl').sum())}; windows tested {int(np.isfinite(p).sum())};"
    f" permutation 5% quantile of min p {np.quantile(mins, 0.05):.3g}")
log("windows with fwer_perm < 0.05 by chromosome:", T[T.fwer_perm < 0.05].groupby("chrom").mb.agg(lambda x: f"{x.min()}-{x.max()} (n={len(x)})").to_dict())
o = T[T.chrom != "chr8"].sort_values("p").head(10)
log("best 10 windows outside chr8\n" + o.to_string())
