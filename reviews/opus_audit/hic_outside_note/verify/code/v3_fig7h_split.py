# research/reviews/opus_audit/hic_outside_note/verify/code/v3_fig7h_split.py
"""Fig 7H (484 RING1B+ adult trans edges): split by which genotype's FitHiC2 call set contains each edge,
using only the lab's published CSVs. Also the Fig 7C (dev) and S9 adult composition by call set,
using the same norm() pair keying as trans_dOE_dPC1_panels.py."""
import numpy as np, pandas as pd
T2 = "/data2/rs_256/hic/cool/paper/Figure7_ring1b/results/trans_v2"
F7 = "/data2/rs_256/hic/cool/paper/Figure7_ring1b/results"
R = 100000; autos = [f"chr{i}" for i in range(1, 20)]
MASK = [("chr6", 64725000, 64735000), ("chr8", 49660000, 49835000), ("chr8", 30000000, 43000000)]
def masked(c, p): return any(c == mc and ms <= p <= me for mc, ms, me in MASK)
def key(c1, m1, c2, m2): return tuple(sorted([(c1, int(m1) // R), (c2, int(m2) // R)]))
def keys(df): return set(key(r.chr1, r.fragmentMid1, r.chr2, r.fragmentMid2) for r in df.itertuples())
def normset(df):
    out = set()
    for r in df.itertuples():
        c1, m1, c2, m2 = r.chr1, int(r.fragmentMid1), r.chr2, int(r.fragmentMid2)
        if c1 not in autos or c2 not in autos or c1 == c2 or masked(c1, m1) or masked(c2, m2): continue
        out.add(key(c1, m1, c2, m2))
    return out

e = pd.read_csv(f"{F7}/ring1b_circos_edges.csv")
ac = keys(pd.read_csv(f"{T2}/adult/ctrl_100_sig_anchor_trans.csv")); am = keys(pd.read_csv(f"{T2}/adult/mut_100_sig_anchor_trans.csv"))
e["k"] = [key(r.chr1, r.fragmentMid1, r.chr2, r.fragmentMid2) for r in e.itertuples()]
e["in_ctrl"] = e.k.isin(ac); e["in_mut"] = e.k.isin(am)
print(f"Fig 7H edges {len(e)}: weakened (log2<0) {(e.log2<0).sum()} strengthened (>0) {(e.log2>0).sum()} zero {(e.log2==0).sum()}")
rows = []
for name, m in [("all", np.ones(len(e), bool)), ("in ctrl call set", e.in_ctrl), ("in cKO call set", e.in_mut),
                ("ctrl only", e.in_ctrl & ~e.in_mut), ("cKO only", ~e.in_ctrl & e.in_mut), ("both", e.in_ctrl & e.in_mut)]:
    s = e[m]
    rows.append(dict(set=name, n=len(s), weakened=int((s.log2 < 0).sum()), strengthened=int((s.log2 > 0).sum()),
                     frac_weakened=round(float((s.log2 < 0).mean()), 3) if len(s) else np.nan,
                     median_log2=round(float(s.log2.median()), 3) if len(s) else np.nan,
                     log2_ratio_of_summed_OE=round(float(np.log2(s.oe_ko.sum() / s.oe_wt.sum())), 3) if len(s) else np.nan,
                     median_count=float(s.contactCount.median()) if len(s) else np.nan))
t = pd.DataFrame(rows); print(t.to_string(index=False))
t.to_csv("results/v3_fig7h_split.tsv", sep="\t", index=False)

# Fig 7C dev set composition and S9 adult composition (row order of the published CSVs follows set iteration,
# which is not reproducible across Python runs, so only counts are checked here)
dev = normset(pd.read_csv(f"{T2}/adult/ctrl_100_sig_anchor_trans.csv")) | normset(pd.read_csv(f"{T2}/P13/ctrl_100_sig_anchor_trans.csv"))
dA = normset(pd.read_csv(f"{T2}/adult/ctrl_100_sig_anchor_trans.csv")); dP = normset(pd.read_csv(f"{T2}/P13/ctrl_100_sig_anchor_trans.csv"))
print(f"Fig 7C dev set {len(dev)} (published F7C rows {len(pd.read_csv(f'{F7}/F7C_trans_dev.csv'))}): P13-only {len(dP-dA)} adult-only {len(dA-dP)} both {len(dA&dP)}")
adset = normset(pd.read_csv(f"{T2}/adult/union_100_sig_anchor_trans.csv"))
print(f"S9 adult set {len(adset)}: ctrl-only {len(adset & normset(pd.read_csv(f'{T2}/adult/ctrl_100_sig_anchor_trans.csv')) - normset(pd.read_csv(f'{T2}/adult/mut_100_sig_anchor_trans.csv')))}")
