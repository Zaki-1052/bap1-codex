# research/reviews/opus_audit/meth_result5/verify/code/verify_extra.py
"""Extra skeptical checks on finding MR5-1 (MeCP2-GST Down vs Polycomb).

1. Peak-strength adjustment using control concentration only (Conc averages
   mutant and control and therefore partly conditions on the outcome).
2. Clustering: how many distinct reference H3K27me3 domains carry the 281
   Down peaks in Polycomb-like states; leave-domain-cluster bootstrap of the OR.
3. Gene-level section 30 2x2 (nearest-peak loss vs below threshold), using
   this verifier's own gene-body states and the corrected gene handoff table
   (research/reviews/audit_methylation/correct_gene_handoff.R output, as run
   by the auditor).
Usage: python verify_extra.py <verify results dir> <handoff table>
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy.stats import fisher_exact

RES = Path(sys.argv[1])
HANDOFF = Path(sys.argv[2])
REPO = Path("/data2/codex/repos/mariner_hi-c")
g = pd.read_csv(RES / "gst_peak_states_reimplemented.tsv.gz", sep="\t")
raw = pd.read_csv(REPO / "peaks/mecp2/MeCP2_annotated.txt", sep="\t", quoting=3,
                  usecols=["seqnames", "start", "end", "Conc_ctrl", "Conc_mut"])
assert (raw[["seqnames", "start", "end"]].to_numpy() == g[["seqnames", "start", "end"]].to_numpy()).all()
g["Conc_ctrl"] = raw["Conc_ctrl"].to_numpy()
g["pc"] = g.state.isin(["Repressed_Promoter", "Polycomb", "Bivalent_Promoter"]).astype(int)
t = g[g.cls.isin(["Down", "NS"])].assign(y=lambda x: (x.cls == "Down").astype(int))
for f in ("y ~ pc", "y ~ pc + bs(Conc_ctrl, df=6)", "y ~ pc + bs(Conc, df=6)"):
    m = smf.logit(f, t).fit(disp=0, maxiter=200)
    ci = np.exp(m.conf_int().loc["pc"])
    print(f"{f}: OR {np.exp(m.params['pc']):.3f} [{ci[0]:.3f}, {ci[1]:.3f}] (peaks as units)")
print("median Conc_ctrl Down / NS / pc NS / Unmarked NS:",
      t.loc[t.y == 1, "Conc_ctrl"].median(), t.loc[t.y == 0, "Conc_ctrl"].median(),
      t.loc[(t.y == 0) & (t.pc == 1), "Conc_ctrl"].median(),
      t.loc[(t.y == 0) & (t.state == "Unmarked"), "Conc_ctrl"].median())

# 2. clustering into H3K27me3 reference domains (closed-interval overlap, lab convention)
k = pd.read_csv(REPO / "peaks/beds/H3K27me3CerebellumLate1.bed", sep="\t", header=None,
                usecols=[0, 1, 2], names=["chr", "s", "e"])
k = k.sort_values(["chr", "s"]).reset_index(drop=True)
k["dom"] = np.arange(len(k))
# merge K27me3 peaks within 10 kb into clusters to approximate domains
k["clu"] = 0
cid = -1; last_c = None; last_e = -1
clu = np.empty(len(k), int)
for i, (c, s, e) in enumerate(zip(k.chr, k.s, k.e)):
    if c != last_c or s > last_e + 10000:
        cid += 1; last_e = e; last_c = c
    else:
        last_e = max(last_e, e)
    clu[i] = cid
k["clu"] = clu


def first_hit(chr_, s, e):
    out = np.full(len(chr_), -1)
    for c, idx in pd.Series(np.arange(len(chr_))).groupby(np.asarray(chr_)):
        r = k[k.chr == c]
        if r.empty:
            continue
        rs, re_, rc = r.s.to_numpy(), r.e.to_numpy(), r.clu.to_numpy()
        ii = idx.to_numpy()
        for j, qs, qe in zip(ii, np.asarray(s)[ii], np.asarray(e)[ii]):
            h = np.nonzero((rs <= qe) & (re_ >= qs))[0]
            if h.size:
                out[j] = rc[h[0]]
    return out


sub = g[g.pc == 1].copy()
sub["clu"] = first_hit(sub.seqnames.to_numpy(), sub.start.to_numpy(), sub.end.to_numpy())
dn = sub[sub.cls == "Down"]
print(f"Down peaks in Polycomb-like states: {len(dn)}; with an H3K27me3 hit: {(dn.clu >= 0).sum()}; "
      f"distinct 10kb-merged K27me3 clusters: {dn.loc[dn.clu >= 0, 'clu'].nunique()} "
      f"of {sub.loc[sub.clu >= 0, 'clu'].nunique()} clusters carrying any tested peak")
top = dn[dn.clu >= 0].groupby("clu").size().sort_values(ascending=False)
print("largest clusters by Down count:", top.head(8).to_dict(), "; share in top 10 clusters:",
      round(top.head(10).sum() / top.sum(), 3))
# cluster bootstrap: resample Polycomb clusters (with their Down/NS peaks) and,
# separately, resample non-Polycomb peaks by chromosome
rng = np.random.default_rng(20261219)
pcs = sub[sub.cls.isin(["Down", "NS"]) & (sub.clu >= 0)]
cell = pcs.groupby("clu").cls.agg(lambda x: ((x == "Down").sum(), (x == "NS").sum()))
cells = np.array(cell.tolist(), float)
oth = g[(g.pc == 0) & g.cls.isin(["Down", "NS"])]
b_, d_ = (oth.cls == "Down").sum(), (oth.cls == "NS").sum()
a0, c0 = cells.sum(0)
print(f"cluster-resolved 2x2: Down pc {a0:.0f}, NS pc {c0:.0f}, Down other {b_}, NS other {d_}; "
      f"OR {(a0 * d_) / (c0 * b_):.3f}")
ors = []
for _ in range(2000):
    s = cells[rng.integers(0, len(cells), len(cells))].sum(0)
    ors.append((s[0] * d_) / (s[1] * b_))
print("cluster bootstrap 95% (Polycomb side only):", np.round(np.quantile(ors, [.025, .975]), 3))

# 3. gene-level section 30 logic with own gene states
gm = pd.read_csv(RES / "gene_states_reimplemented.tsv", sep="\t").drop_duplicates("gene")
ho = pd.read_csv(HANDOFF, sep="\t")
u = gm.merge(ho, on="gene", how="inner")
u["pc"] = u.state.isin(["Repressed_Promoter", "Polycomb", "Bivalent_Promoter"])
print("gene universe (state and assigned GST peak):", len(u))
for lab, case, comp in (
        ("nearest loss vs nearest below threshold", u.GST_nearest_direction == "loss", u.GST_nearest_direction == "below_threshold"),
        ("any loss (loss_only|both) vs below threshold", u.GST_any_direction.isin(["loss_only", "both"]), u.GST_any_direction == "below_threshold")):
    a = int((case & u.pc).sum()); b = int((case & ~u.pc).sum()); c = int((comp & u.pc).sum()); d = int((comp & ~u.pc).sum())
    o, p = fisher_exact([[a, b], [c, d]])
    print(f"gene-level {lab}: {a}/{a+b} vs {c}/{c+d} OR {o:.3f} p {p:.2g}")
    # logistic adjustment for number of assigned peaks (log) instead of quintile MH
    t = u[case | comp].assign(y=case[case | comp].astype(int), pcf=lambda x: x.pc.astype(int),
                              lnp=lambda x: np.log(x.mecp2_n_peaks))
    m = smf.logit("y ~ pcf + bs(lnp, df=4)", t).fit(disp=0, maxiter=200)
    print(f"   adjusted for log n assigned peaks (spline): OR {np.exp(m.params['pcf']):.3f}")
