# research/reviews/opus_audit/astra_unreviewed/verify/code/v_local_rna_split541.py
"""Follow-up to v_local_rna.py. The first script computed the batch split of the DNA effect on the
536 tiles defined by '+/-2 kb of tile edges', whereas the study's 541 use '+/-2 kb of the tile center'
(the center definition reproduces 541, 308 and 170 exactly). This reruns the batch split on the 541,
reading the per-tile integer-count means (tile_T_L2.tsv.gz) written by v_local_rna.py.
"""
import gzip, glob, numpy as np, pandas as pd
R = "/data2/codex/research/investigations"
OUT = "/data2/codex/research/reviews/opus_audit/astra_unreviewed/verify/results"
d = pd.read_parquet(f"{R}/acquisition/results/windows.parquet"); d["row"] = np.arange(len(d))
pop = d[(d.gain11) & (d.distal) & (~d.ring_tested) & (d.flag_k4) & (d.flag_ring)].copy()
genes = []
with gzip.open("/data2/codex/repos/mariner_hi-c/abc/reference/gencode.vM25.annotation.gtf.gz", "rt") as fh:
    for line in fh:
        if line[0] == "#":
            continue
        f = line.split("\t", 8)
        if f[2] == "gene":
            genes.append((f[0], int(f[3]) - 1, int(f[4])))
g = pd.DataFrame(genes, columns=["chrom", "start", "end"])
far = []
for r in pop.itertuples():
    gg = g[g.chrom == r.chrom]
    c = r.start + 250
    far.append(not np.any((gg.start.values < c + 2000) & (gg.end.values > c - 2000)))
pop = pop[np.array(far)]
assert len(pop) == 541, len(pop)
base4 = np.zeros(len(d), np.int64)
for p in sorted(glob.glob(f"{R}/local_rna/results/tile_arrays/RNAseqLate*.npz")):
    base4 += np.load(p)["b"].sum(axis=(1, 2))
pop["base4"] = base4[pop.row.values]
T = pd.read_csv(f"{OUT}/tile_T_L2.tsv.gz", sep="\t").set_index("row").loc[pop.row.values]
b2 = ((T.T13 - T.T9) + (T.T15 - T.T11)).values / 2
b1 = ((T.T12 - T.T8) + (T.T14 - T.T10)).values / 2
screen = ((T.T8 + T.T10) - (T.T0 + T.T2)).values / 2
print("max |b2 - study total_adult11| on 541:", np.max(np.abs(b2 - pop.total_adult11.values)))
print("min selecting screen (adult b1 ctrl - P12 s1 ctrl) on 541:", screen.min())
z = pop.base4.values == 0
rows = []
for name, m in (("all_541", np.ones(len(pop), bool)), ("zero_4kb_170", z)):
    rows.append(dict(set=name, n=int(m.sum()), held_out_batch2=b2[m].mean(), selecting_batch1=b1[m].mean(),
                     all_four_pairs=((b1 + b2) / 2)[m].mean(),
                     per_pool_b1_F=(T.T12 - T.T8).values[m].mean(), per_pool_b1_M=(T.T14 - T.T10).values[m].mean(),
                     per_pool_b2_F=(T.T13 - T.T9).values[m].mean(), per_pool_b2_M=(T.T15 - T.T11).values[m].mean()))
res = pd.DataFrame(rows)
res.to_csv(f"{OUT}/local_rna_batch_split_541.tsv", sep="\t", index=False)
print(res.round(3).T.to_string())
