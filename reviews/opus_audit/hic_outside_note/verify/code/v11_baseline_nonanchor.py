# research/reviews/opus_audit/hic_outside_note/verify/code/v11_baseline_nonanchor.py
"""Baseline for v4: the same pooled-count (ctrl + cKO >= t) selection-symmetric statistic on adult trans pixels
whose bins are NOT trans_v2 anchors. Tells whether "cKO lower at high-count trans pixels" is specific to the
Polycomb-hub / RING1B+ anchor pairs or a general property of strong trans pixels.
Pixels with pooled >= 10 need a count >= 5 in at least one genotype, so each cooler is streamed keeping count >= 5,
then the partner genotype's count is looked up for the union. Expected = cooltools balanced.avg per chromosome pair,
recomputed as in v4_symmetric_selection.py."""
import sys, h5py, numpy as np, pandas as pd
OUT = sys.argv[1]
autos = [f"chr{i}" for i in range(1, 20)]
COOL = {g: f"/data2/rs_256/hic/cool/cooltools/mark_saddle/adult/data/coolers/{g}_100kb.cool" for g in ["ctrl", "mut"]}
ANCH = "/data2/rs_256/hic/cool/paper/Figure7_ring1b/results/trans_v2/adult/anchors_100kb.bed"
R = 100000
with h5py.File(COOL["ctrl"], "r") as f:
    chrom = f["chroms/name"][:].astype(str)[f["bins/chrom"][:]]; start = f["bins/start"][:]
nb = len(chrom)
an = pd.read_csv(ANCH, sep="\t", header=None, names=["c", "s", "e"]); akeys = set(zip(an.c, an.s // R))
isanc = np.array([(c, s // R) in akeys for c, s in zip(chrom, start)])
cidx = {c: k for k, c in enumerate(autos)}; cc = np.array([cidx.get(c, -1) for c in chrom])
# Cre/haplotype artifact mask used by the panels
MASK = [("chr6", 64725000, 64735000), ("chr8", 49660000, 49835000), ("chr8", 30000000, 43000000)]
masked = np.zeros(nb, bool)
for mc, ms, me in MASK: masked |= (chrom == mc) & (start + R > ms) & (start < me)
W, EXP, HI = {}, {}, {}
for g in COOL:
    with h5py.File(COOL[g], "r") as f:
        w = f["bins/weight"][:]; W[g] = w
        valid = np.isfinite(w); nv = np.bincount(cc[(cc >= 0) & valid], minlength=19).astype(float)
        bsum = np.zeros(361); keep = []
        nnz = f["pixels/bin1_id"].shape[0]
        for lo in range(0, nnz, 25_000_000):
            b1 = f["pixels/bin1_id"][lo:lo + 25_000_000]; b2 = f["pixels/bin2_id"][lo:lo + 25_000_000]; c = f["pixels/count"][lo:lo + 25_000_000]
            k = (cc[b1] >= 0) & (cc[b2] >= 0) & (cc[b1] != cc[b2])
            b1, b2, c = b1[k], b2[k], c[k]
            bal = c * w[b1] * w[b2]; ok = np.isfinite(bal)
            bsum += np.bincount(cc[b1][ok] * 19 + cc[b2][ok], weights=bal[ok], minlength=361)
            h = c >= 5
            keep.append(pd.DataFrame({"i": b1[h], "j": b2[h], g: c[h]}))
    bs = bsum.reshape(19, 19); bs = bs + bs.T
    EXP[g] = bs / np.outer(nv, nv)
    HI[g] = pd.concat(keep, ignore_index=True)
    print(g, "high pixels", len(HI[g]), flush=True)
cand = pd.concat([HI["ctrl"][["i", "j"]], HI["mut"][["i", "j"]]]).drop_duplicates()
# look up both genotypes' counts for the candidate pixels (row-wise via bin1_offset)
for g in COOL:
    m = cand.merge(HI[g], on=["i", "j"], how="left")
    miss = m[g].isna().values
    with h5py.File(COOL[g], "r") as f:
        off = f["indexes/bin1_offset"][:]
        need = m.loc[miss, ["i", "j"]].reset_index(drop=True)
        vals = np.zeros(len(need), dtype=np.int64)
        for r, grp in need.groupby("i"):
            b2 = f["pixels/bin2_id"][off[r]:off[r + 1]]; c = f["pixels/count"][off[r]:off[r + 1]]
            if len(b2) == 0: continue
            pos = np.minimum(np.searchsorted(b2, grp.j.values), len(b2) - 1)
            vals[grp.index.values] = np.where(b2[pos] == grp.j.values, c[pos], 0)
    m.loc[miss, g] = vals
    cand = m
cand["pooled"] = cand.ctrl + cand.mut
for g in COOL:
    e = EXP[g][cc[cand.i], cc[cand.j]]
    cand[f"oe_{g}"] = cand[g] * W[g][cand.i] * W[g][cand.j] / e
cand = cand[np.isfinite(cand.oe_ctrl) & np.isfinite(cand.oe_mut) & ~masked[cand.i] & ~masked[cand.j]].copy()
cand["log2"] = np.clip(np.log2(np.clip(cand.oe_mut, 1e-3, None) / np.clip(cand.oe_ctrl, 1e-3, None)), -2, 2)
cand["anchor_bins"] = isanc[cand.i].astype(int) + isanc[cand.j].astype(int)
rows = []
for name, sel in [("neither bin an anchor", cand.anchor_bins == 0), ("both bins anchors", cand.anchor_bins == 2)]:
    for t in [10, 15, 20, 25]:
        s = cand[sel & (cand.pooled >= t)]
        if not len(s): continue
        rows.append(dict(set=name, pooled_min=t, n=len(s), frac_weakened=round(float((s.log2 < 0).mean()), 3),
                         median_log2=round(float(s.log2.median()), 3), log2_sum_OE=round(float(np.log2(s.oe_mut.sum() / s.oe_ctrl.sum())), 3),
                         raw_share_ctrl=round(float(s.ctrl.sum() / s.pooled.sum()), 4)))
r = pd.DataFrame(rows); print(r.to_string(index=False))
r.to_csv(f"{OUT}/v11_baseline_nonanchor.tsv", sep="\t", index=False)
