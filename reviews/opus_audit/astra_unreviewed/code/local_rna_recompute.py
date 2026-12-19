# research/reviews/opus_audit/astra_unreviewed/code/local_rna_recompute.py
"""Blind recomputation of local_rna tile headline numbers (L1 from archived per-library RNA
arrays + windows panel; L2 recount of the DNA outcome from integer evoC counts).
Definitions (local_rna/README.md, methods.md; acquisition/methods.md):
 population: gain11 & distal & flag_both & ~ring_tested -> 1,517; subset all_body >= 2000 -> 541
 zero core: n (fragments, both strands) == 0 in all 14 adult RNA libraries
 zero 4 kb: b (aligned bases, both strands, 16 x 250 bp bins) == 0 in all 14
 DNA: total_adult11 = held-out adult batch-2 mutant minus control (selection used batch 1 + P12 s1)
"""
import glob, numpy as np, pandas as pd
from scipy import stats
R = "/data2/codex/research/investigations"; W = "/data2/codex/work/retained"
OUT = "/data2/codex/research/reviews/opus_audit/astra_unreviewed/results"
w = pd.read_parquet(f"{R}/acquisition/results/windows.parquet")
files = sorted(glob.glob(f"{R}/local_rna/results/tile_arrays/RNAseqLate*.npz"))
assert len(files) == 14, files
n = np.stack([np.load(f)["n"].sum(axis=1) for f in files], axis=1)
b = np.stack([np.load(f)["b"].sum(axis=(1, 2)) for f in files], axis=1)
w["zero_core"] = (n == 0).all(axis=1)
w["zero_4kb"] = (b == 0).all(axis=1)
pop = (w.gain11 == True) & (w.distal == True) & (w.flag_both == True) & (w.ring_tested == False)
far = pop & (w.all_body >= 2000)
def jk(vals, chrom, fn):
    full = fn(vals, np.ones(len(vals), bool))
    cs = sorted(set(chrom)); loo = np.array([fn(vals, chrom != c) for c in cs]); k = len(loo)
    se = np.sqrt((k - 1) / k * ((loo - loo.mean()) ** 2).sum()); t = stats.t.ppf(.975, k - 1)
    return full, full - t * se, full + t * se
rows = []
for label, mask in [("distal_outside_both_1517", pop), ("far_from_gene_541", far)]:
    sub = w[mask].reset_index(drop=True)
    for z in ["zero_core", "zero_4kb"]:
        y = sub.total_adult11.values; c = sub.chrom.values; sel = sub[z].values
        mean_sel = jk(y, c, lambda v, k: v[k & sel].mean())
        mean_oth = jk(y, c, lambda v, k: v[k & ~sel].mean())
        frac = jk(y, c, lambda v, k: v[k & sel].sum() / v[k].sum())
        rows.append(dict(population=label, n=len(sub), zero=z, n_zero=int(sel.sum()),
                         mean_zero=mean_sel[0], mz_lo=mean_sel[1], mz_hi=mean_sel[2],
                         mean_nonzero=mean_oth[0], fraction_of_net=frac[0], fr_lo=frac[1], fr_hi=frac[2]))
res = pd.DataFrame(rows)
res.to_csv(f"{OUT}/local_rna_L1.tsv", sep="\t", index=False, float_format="%.4f")
print(res.round(3).to_string())
w.loc[far, ["chrom", "start", "end", "zero_core", "zero_4kb", "total_adult11"]].to_csv(f"{OUT}/local_rna_541_tiles.tsv", sep="\t", index=True, index_label="row")
