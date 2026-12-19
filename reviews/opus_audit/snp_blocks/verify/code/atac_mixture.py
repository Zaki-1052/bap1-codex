# research/reviews/opus_audit/snp_blocks/verify/code/atac_mixture.py
"""Is ATACmut1 a mixture of animals? Genome-wide autosomal k>=6 sites (ALT in >=6 of 11 classical strains), 1 Mb
windows, per-site depth capped at 20. r = alt fraction / (0.5 * mean(k/11)), i.e. 1 = heterozygous, 2 = homozygous.
For each of the 12 adult ATAC libraries: histogram of r over windows with >= 200 capped reads; share of windows with
0.1 <= r < 0.7 ('intermediate', not B6, not a clean het); and the r values of ATACmut1 on chr8.
A single animal gives r near 0, 1 or 2; a pool of m animals gives r near multiples of 1/m.
Usage: python atac_mixture.py <scratch_dir> <out_prefix>
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
W = Path(sys.argv[1]); out = sys.argv[2]
U = pd.read_parquet(W / "sites_v.parquet", columns=["chrom", "pos1", "ref", "alt", "n_classical", "b6sub_alt", "labN"])
U = U[(U.n_classical >= 6) & ~U.b6sub_alt & ~U.labN & (U.chrom != "chrX")]
bi = {"A": 0, "C": 1, "G": 2, "T": 3}
libs = [f"ATACctrl{i}" for i in range(1, 7)] + [f"ATACmut{i}" for i in range(1, 7)]
allw, summ = [], []
bins = [0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.2, 1.5, 1.8, 2.5]
for lib in libs:
    d = pd.read_csv(W / "pile_genome_full" / f"{lib}.tsv.gz", sep="\t").merge(U, on=["chrom", "pos1"])
    M = d[["A", "C", "G", "T"]].to_numpy()
    nref = M[np.arange(len(d)), d.ref.map(bi)]; nalt = M[np.arange(len(d)), d.alt.map(bi)]
    n = nref + nalt
    d = d[n > 0].copy(); nalt = nalt[n > 0]; n = n[n > 0]
    c = np.minimum(1.0, 20.0 / n)
    d["a"] = nalt * c; d["nn"] = n * c; d["nq"] = d.nn * d.n_classical / 11
    d["mb"] = (d.pos1 - 1) // 1_000_000
    g = d.groupby(["chrom", "mb"])[["a", "nn", "nq"]].sum().reset_index()
    g["r"] = (g.a / g.nn) / (0.5 * g.nq / g.nn)
    g["lib"] = lib
    allw.append(g)
    x = g[g.nn >= 200]
    h = np.histogram(x.r.clip(upper=2.49), bins)[0]
    summ.append(dict(lib=lib, windows=len(x), b6=int((x.r < 0.1).sum()), intermediate_0p1_0p7=int(((x.r >= 0.1) & (x.r < 0.7)).sum()),
                     het_0p7_1p4=int(((x.r >= 0.7) & (x.r < 1.4)).sum()), hom_ge1p4=int((x.r >= 1.4).sum()),
                     **{f"r_{bins[i]:.1f}": int(h[i]) for i in range(len(h))}))
S = pd.DataFrame(summ)
S["intermediate_share_of_nonB6"] = S.intermediate_0p1_0p7 / (S.windows - S.b6)
pd.concat(allw).to_csv(out + "_windows.tsv.gz", sep="\t", index=False, float_format="%.4g")
S.to_csv(out + "_summary.tsv", sep="\t", index=False, float_format="%.4g")
pd.set_option("display.width", 250)
print(S.to_string())
A = pd.concat(allw)
m1 = A[(A.lib == "ATACmut1") & (A.nn >= 200)]
print("ATACmut1 non-B6 windows r values sorted:", np.round(np.sort(m1.r[m1.r >= 0.1].to_numpy()), 2).tolist())
