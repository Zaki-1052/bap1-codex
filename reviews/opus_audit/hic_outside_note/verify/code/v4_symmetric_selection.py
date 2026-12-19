# research/reviews/opus_audit/hic_outside_note/verify/code/v4_symmetric_selection.py
"""Selection-symmetric estimate of the adult cKO-vs-control change at RING1B+ trans anchor pairs (Fig 7H population).

Population: adult trans_v2 anchor bins (anchors_100kb.bed) whose bin midpoint lies within +-50 kb of an adult control
RING1B consensus peak (same rule as ring1b_circos.py at_ring). All inter-chromosomal pixel pairs between two such bins.
Selection: pooled raw count (ctrl + cKO) >= t. Under a null of no genotype difference, the split of a pixel's
pooled count between genotypes, given the pooled count, does not depend on t, so the direction of the change among
selected pixels is free of the winner's curse that genotype-specific calling creates.
Score: single-pixel trans O/E (balanced / cooltools expected_trans balanced.avg), as in ring1b_circos.py; log2(cKO/ctrl)
with the same clip at 1e-3 and +-2. Also the ratio of summed O/E and the raw-count share vs. the depth share.
Also reproduces Fig 7H's 484 published edges' log2 from the coolers as a check.
Uses h5py only (cooler's import needs a writable /dev/shm, absent in this sandbox). expected_trans is recomputed
as cooltools defines balanced.avg: sum of balanced counts in the chromosome-pair block / (n valid bins_i * n valid bins_j);
checked by reproducing the published Fig 7H log2 values."""
import sys, h5py, numpy as np, pandas as pd
OUT = sys.argv[1]
autos = [f"chr{i}" for i in range(1, 20)]; R = 100000
COOL = {g: f"/data2/rs_256/hic/cool/cooltools/mark_saddle/adult/data/coolers/{g}_100kb.cool" for g in ["ctrl", "mut"]}
RB = "/data2/rs_256/hic/cool/paper/reference/peaks/consensus/Epi/adult_ctrl_Ring1B.bed"
ANCH = "/data2/rs_256/hic/cool/paper/Figure7_ring1b/results/trans_v2/adult/anchors_100kb.bed"
EDGES = "/data2/rs_256/hic/cool/paper/Figure7_ring1b/results/ring1b_circos_edges.csv"

rb = pd.read_csv(RB, sep="\t", header=None).iloc[:, :3]; rb.columns = ["chrom", "start", "end"]; rb = rb[rb.chrom.isin(autos)]
byc = {c: s for c, s in rb.groupby("chrom")}
def at_ring(c, mid, w=50000):
    s = byc.get(c); return s is not None and bool(((s.start < mid + w) & (s.end > mid - w)).any())

def load_bins(path):
    with h5py.File(path, "r") as f:
        names = f["chroms/name"][:].astype(str)
        b = pd.DataFrame({"chrom": names[f["bins/chrom"][:]], "start": f["bins/start"][:], "end": f["bins/end"][:], "weight": f["bins/weight"][:]})
    return b
bins = load_bins(COOL["ctrl"]); bm = load_bins(COOL["mut"])
assert (bins[["chrom", "start", "end"]].values == bm[["chrom", "start", "end"]].values).all()
an = pd.read_csv(ANCH, sep="\t", header=None, names=["c", "s", "e"])
bins["mid"] = (bins.start + bins.end) // 2
akeys = set(zip(an.c, an.s // R))
isanc = np.array([(c, s // R) in akeys for c, s in zip(bins.chrom, bins.start)])
ring = np.array([isanc[i] and at_ring(str(bins.chrom.iat[i]), int(bins.mid.iat[i])) for i in range(len(bins))])
idx = np.where(ring)[0]
print(f"anchor bins {isanc.sum()}; RING1B+ anchor bins {len(idx)}", flush=True)
chrom_all = bins.chrom.values.astype(str)
cidx = {c: k for k, c in enumerate(autos)}
ccode = np.array([cidx.get(c, -1) for c in chrom_all])
exp, wt, cnt = {}, {}, {}
sel = np.zeros(len(bins), bool); sel[idx] = True
for g in COOL:
    w = (bins if g == "ctrl" else bm).weight.values
    wt[g] = w
    valid = np.isfinite(w)
    nvalid = np.bincount(ccode[(ccode >= 0) & valid], minlength=19).astype(float)
    bsum = np.zeros((19, 19)); d = {}
    with h5py.File(COOL[g], "r") as f:
        nnz = f["pixels/bin1_id"].shape[0]
        for lo in range(0, nnz, 25_000_000):
            b1 = f["pixels/bin1_id"][lo:lo + 25_000_000]; b2 = f["pixels/bin2_id"][lo:lo + 25_000_000]; c = f["pixels/count"][lo:lo + 25_000_000]
            c1, c2 = ccode[b1], ccode[b2]
            k = (c1 >= 0) & (c2 >= 0) & (c1 != c2)
            bal = c[k] * w[b1[k]] * w[b2[k]]
            ok = np.isfinite(bal)
            bsum += np.bincount(c1[k][ok] * 19 + c2[k][ok], weights=bal[ok], minlength=361).reshape(19, 19)
            ks = sel[b1] & sel[b2]
            for x, y, z in zip(b1[ks], b2[ks], c[ks]): d[(int(x), int(y))] = int(z)
    bsum = bsum + bsum.T
    exp[g] = {}
    for a in range(19):
        for b in range(19):
            if a != b: exp[g][(autos[a], autos[b])] = bsum[a, b] / (nvalid[a] * nvalid[b])
    cnt[g] = d
    print(f"{g}: expected done, {len(d)} anchor-anchor pixels (cis+trans)", flush=True)

chrom = chrom_all
rows = []
for a in range(len(idx)):
    for b in range(a + 1, len(idx)):
        i, j = int(idx[a]), int(idx[b])
        if chrom[i] == chrom[j]: continue
        cc = cnt["ctrl"].get((i, j), 0); cm = cnt["mut"].get((i, j), 0)
        rows.append((i, j, cc, cm))
df = pd.DataFrame(rows, columns=["i", "j", "c_ctrl", "c_mut"])
for g, col in [("ctrl", "c_ctrl"), ("mut", "c_mut")]:
    e = np.array([exp[g].get((chrom[i], chrom[j]), np.nan) for i, j in zip(df.i, df.j)])
    df[f"oe_{g}"] = df[col] * wt[g][df.i] * wt[g][df.j] / e
df["log2"] = np.clip(np.log2(np.clip(df.oe_mut, 1e-3, None) / np.clip(df.oe_ctrl, 1e-3, None)), -2, 2)
df = df[np.isfinite(df.oe_ctrl) & np.isfinite(df.oe_mut)].copy()
df["pooled"] = df.c_ctrl + df.c_mut
tot = {g: sum(v for (i, j), v in cnt[g].items() if chrom[i] != chrom[j]) for g in cnt}
# genome-wide autosomal trans depth share (from FitHiC logs: 227,688,806 ctrl, 209,416,504 mut)
share0 = 227688806 / (227688806 + 209416504)
print(f"trans RING1B+ anchor pairs scored {len(df)}; genome trans depth share ctrl {share0:.4f}", flush=True)
df.to_csv(f"{OUT}/v4_ring_anchor_pixels.tsv.gz", sep="\t", index=False)

out = []
for t in [10, 15, 20, 25, 30, 40, 60]:
    s = df[df.pooled >= t]
    if not len(s): continue
    out.append(dict(pooled_min=t, n=len(s), weakened=int((s.log2 < 0).sum()), strengthened=int((s.log2 > 0).sum()),
                    frac_weakened=round(float((s.log2 < 0).mean()), 3), median_log2=round(float(s.log2.median()), 3),
                    log2_sum_OE=round(float(np.log2(s.oe_mut.sum() / s.oe_ctrl.sum())), 3),
                    raw_share_ctrl=round(float(s.c_ctrl.sum() / s.pooled.sum()), 4), depth_share_ctrl=round(share0, 4)))
res = pd.DataFrame(out); print(res.to_string(index=False))
res.to_csv(f"{OUT}/v4_symmetric_selection.tsv", sep="\t", index=False)
# genotype-specific calling analogue on the same pixels: raw count >= 12 in one genotype (as-run FitHiC2 adult threshold)
for name, m in [("ctrl>=12 or cKO>=12 (as-run union analogue)", (df.c_ctrl >= 12) | (df.c_mut >= 12)),
                ("ctrl>=12 and cKO>=12", (df.c_ctrl >= 12) & (df.c_mut >= 12))]:
    s = df[m]
    print(f"{name}: n {len(s)} weakened {(s.log2<0).sum()} strengthened {(s.log2>0).sum()} frac {(s.log2<0).mean():.3f} median {s.log2.median():.3f}")
# check: published 484 edges' log2 reproduced from these pixels
e = pd.read_csv(EDGES)
key = {(chrom[i], (int(bins.start.iat[i]) // R)): i for i in idx}
pub = []
for r in e.itertuples():
    i = key.get((r.chr1, int(r.fragmentMid1) // R)); j = key.get((r.chr2, int(r.fragmentMid2) // R))
    if i is None or j is None: pub.append(np.nan); continue
    a, b = min(i, j), max(i, j); m = df[(df.i == a) & (df.j == b)]
    pub.append(float(m.log2.iat[0]) if len(m) else np.nan)
pub = np.array(pub)
print(f"published 484: matched {np.isfinite(pub).sum()}, max |log2 diff| {np.nanmax(np.abs(pub - e.log2.values)):.2e}")
