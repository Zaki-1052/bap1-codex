# research/reviews/opus_audit/hic_outside_note/verify/code/v6_replicate_direction.py
"""Per-animal direction check for the selection-symmetric RING1B+ trans set (v4).
Pixels are selected on the MERGED pooled raw count (ctrl + cKO >= t). Given the pooled count, the split among the six
replicate libraries does not depend on selection under a null of no genotype effect, so per-replicate summed O/E is
free of the winner's curse. O/E per replicate = ICE-balanced count / (that replicate's autosomal trans balanced mean
over valid bin pairs; a single genome-wide trans expected, not per chromosome pair)."""
import glob, sys, h5py, numpy as np, pandas as pd
OUT = sys.argv[1]
autos = [f"chr{i}" for i in range(1, 20)]
MERGED = "/data2/rs_256/hic/cool/cooltools/mark_saddle/adult/data/coolers/ctrl_100kb.cool"
REPS = sorted(glob.glob("/data2/rs_256/hic/cool/cooltools/mark_saddle/dev_comparison/data/replicate_validation/coolers/100kb/adult/*.cool"))
px = pd.read_csv(f"{OUT}/v4_ring_anchor_pixels.tsv.gz", sep="\t")
with h5py.File(MERGED, "r") as f:
    mch = f["chroms/name"][:].astype(str)[f["bins/chrom"][:]]; mst = f["bins/start"][:]
def bins_of(f):
    return f["chroms/name"][:].astype(str)[f["bins/chrom"][:]], f["bins/start"][:]
rows = []
for path in REPS:
    lib = path.split("/")[-1].split(".")[0]
    with h5py.File(path, "r") as f:
        ch, st = bins_of(f); w = f["bins/weight"][:]
        lut = {(c, s): k for k, (c, s) in enumerate(zip(ch, st))}
        ri = np.array([lut[(mch[i], mst[i])] for i in px.i]); rj = np.array([lut[(mch[j], mst[j])] for j in px.j])
        auto = np.isin(ch, autos); valid = auto & np.isfinite(w)
        cc = np.array([autos.index(c) if c in autos else -1 for c in ch])
        nv = np.bincount(cc[valid], minlength=19).astype(float)
        npairs = (nv.sum() ** 2 - (nv ** 2).sum()) / 2
        bal_sum = 0.0; raw_sum = 0
        want = {}
        sel_rows = set(np.minimum(ri, rj).tolist())
        off = f["indexes/bin1_offset"][:]
        nnz = f["pixels/bin1_id"].shape[0]
        for lo in range(0, nnz, 25_000_000):
            b1 = f["pixels/bin1_id"][lo:lo + 25_000_000]; b2 = f["pixels/bin2_id"][lo:lo + 25_000_000]; c = f["pixels/count"][lo:lo + 25_000_000]
            k = auto[b1] & auto[b2] & (cc[b1] != cc[b2])
            raw_sum += int(c[k].sum())
            bal = c[k] * w[b1[k]] * w[b2[k]]; bal_sum += float(np.nansum(bal))
        exp = bal_sum / npairs
        d = {}
        for r in sorted(sel_rows):
            p1 = f["pixels/bin2_id"][off[r]:off[r + 1]]; pc = f["pixels/count"][off[r]:off[r + 1]]
            for b, c in zip(p1, pc): d[(r, int(b))] = int(c)
        a, b = np.minimum(ri, rj), np.maximum(ri, rj)
        cnt = np.array([d.get((x, y), 0) for x, y in zip(a, b)])
        oe = cnt * w[ri] * w[rj] / exp
    for t in [10, 15, 20]:
        m = (px.pooled >= t).values & np.isfinite(oe)
        rows.append(dict(lib=lib, geno=lib.split("_")[0], pooled_min=t, n=int(m.sum()), trans_raw=raw_sum,
                         raw_share_per_M=cnt[m].sum() / raw_sum * 1e6, mean_OE=float(oe[m].mean())))
    print(lib, "done", flush=True)
r = pd.DataFrame(rows); print(r.to_string(index=False))
r.to_csv(f"{OUT}/v6_replicate_direction.tsv", sep="\t", index=False)
for t in [10, 15, 20]:
    s = r[r.pooled_min == t]
    c = s[s.geno == "ctrl"].mean_OE.values; m = s[s.geno == "mut"].mean_OE.values
    print(f"t>={t}: ctrl mean O/E {np.round(c,3)} cKO {np.round(m,3)}; log2(mean cKO/mean ctrl) {np.log2(m.mean()/c.mean()):+.3f}; "
          f"all 9 cKO<ctrl pairs: {int(sum(x < y for x in m for y in c))}/9")
