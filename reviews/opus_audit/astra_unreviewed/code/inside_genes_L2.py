# research/reviews/opus_audit/astra_unreviewed/code/inside_genes_L2.py
"""L2 spot check of inside_genes block means: recompute every chr18/chr19 block in dna.parquet
from integer evoC counts (common CpGs in all 16 pools; plus C inside the retained pieces of
polycomb/results/me1_blocks_parts.tsv.gz; T/M/H over num_modC + num_C)."""
import numpy as np, pandas as pd
R = "/data2/codex/research/investigations"; W = "/data2/codex/work/retained"
OUT = "/data2/codex/research/reviews/opus_audit/astra_unreviewed/results"
parts = pd.read_csv(f"{R}/polycomb/results/me1_blocks_parts.tsv.gz", sep="\t")
d = pd.read_parquet(f"{R}/inside_genes/results/dna.parquet")
LIB = pd.read_csv(f"{R}/acquisition/results/libraries.tsv", sep="\t")
order = list(LIB.sort_values("offset").sample_id)
rows = []
for chrom in ["chr18", "chr19"]:
    pos = np.load(f"{W}/cg/{chrom}.npz")["pos"]
    raw = {}
    for st in ("adult", "P12"):
        z = np.load(f"{W}/quant/{st}/{chrom}.npz")
        for i, s in enumerate(z["sample_id"]):
            raw[s] = z["raw"][:, i, :]
    arr = np.stack([raw[s] for s in order], axis=1)
    den = arr[:, :, 2] + arr[:, :, 3]
    common = (den > 0).all(axis=1)
    pc = parts[parts.chrom == chrom]
    for (gid, blk), g in pc.groupby(["id", "block"]):
        m = np.zeros(len(pos), bool)
        for r in g.itertuples():
            m |= (pos >= r.start) & (pos < r.end)
        idx = np.where(m & common)[0]
        ref = d[(d.id == gid) & (d.block == blk)]
        if len(ref) != 1 or len(idx) == 0:
            continue
        ref = ref.iloc[0]
        dd = den[idx].astype(float)
        T = (100 * arr[idx, :, 2] / dd).mean(0); M = (100 * arr[idx, :, 0] / dd).mean(0); H = (100 * arr[idx, :, 1] / dd).mean(0)
        rows.append(dict(id=gid, block=blk, n_mine=len(idx), n_ref=ref.n,
                         dT=np.abs(T - ref[[f"T{i}" for i in range(16)]].astype(float).values).max(),
                         dM=np.abs(M - ref[[f"M{i}" for i in range(16)]].astype(float).values).max(),
                         dH=np.abs(H - ref[[f"H{i}" for i in range(16)]].astype(float).values).max()))
res = pd.DataFrame(rows)
res.to_csv(f"{OUT}/inside_genes_L2.tsv", sep="\t", index=False)
print("blocks", len(res), "n equal", (res.n_mine == res.n_ref).mean(), "max abs diff", res[["dT", "dM", "dH"]].max().max())
