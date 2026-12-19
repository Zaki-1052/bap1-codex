# research/reviews/opus_audit/snp_blocks/verify/code/me1_background.py
"""Verifier check of the H3K27me1 'foreign mouse DNA' claim on the 24 subsampled libraries.
Genome-wide autosomal shared11 sites (ALT in all 11 classical strains). Per library:
  total alt fraction; 2 Mb windows with >= 15 reads; 'B6-like' windows = alt fraction < 0.15 (fixed rule);
  pooled alt fraction in B6-like windows; median window alt fraction; concentration of alt reads (share of alt reads
  from the top 1% of alt-carrying sites; number of distinct sites with alt); non-REF/non-ALT rate.
Usage: python me1_background.py <scratch_dir> <out_tsv>
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
W = Path(sys.argv[1])
L = pd.read_csv("/data2/codex/research/reviews/opus_audit/snp_blocks/results/libraries.tsv", sep="\t")
U = pd.read_parquet(W / "sites_v.parquet", columns=["chrom", "pos1", "ref", "alt", "n_classical", "b6sub_alt", "labN"])
U = U[(U.n_classical == 11) & ~U.b6sub_alt & ~U.labN & (U.chrom != "chrX")]
bi = {"A": 0, "C": 1, "G": 2, "T": 3}
rows = []
for lib in L[L.depth == "subsampled"].lib:
    d = pd.read_csv(W / "pile_genome" / f"{lib}.tsv.gz", sep="\t").merge(U, on=["chrom", "pos1"])
    M = d[["A", "C", "G", "T"]].to_numpy()
    nref = M[np.arange(len(d)), d.ref.map(bi)]; nalt = M[np.arange(len(d)), d.alt.map(bi)]
    d["nref"], d["nalt"], d["noth"] = nref, nalt, M.sum(1) - nref - nalt
    d["n"] = d.nref + d.nalt
    d["w"] = (d.pos1 - 1) // 2_000_000
    g = d.groupby(["chrom", "w"])[["nalt", "n"]].sum()
    g = g[g.n >= 15]
    g["f"] = g.nalt / g.n
    b6 = g[g.f < 0.15]
    keyb6 = set(b6.index)
    db = d[[k in keyb6 for k in zip(d.chrom, d.w)]]
    alt_sites = db[db.nalt > 0].nalt.sort_values(ascending=False)
    top1 = alt_sites.head(max(1, int(np.ceil(0.01 * len(alt_sites))))).sum() / max(alt_sites.sum(), 1)
    rows.append(dict(lib=lib, genotype=L.set_index("lib").genotype[lib], reads=int(d.n.sum()), alt_frac_all=d.nalt.sum() / d.n.sum(),
                     windows=len(g), b6_windows=len(b6), b6win_reads=int(db.n.sum()), b6win_alt=int(db.nalt.sum()),
                     b6win_alt_frac=db.nalt.sum() / db.n.sum(), median_window_alt=float(g.f.median()),
                     distinct_alt_sites_b6win=int((db.nalt > 0).sum()), max_alt_at_one_site=int(db.nalt.max()),
                     top1pct_site_share_of_alt=top1, other_base_rate=d.noth.sum() / (d.n.sum() + d.noth.sum())))
R = pd.DataFrame(rows)
R.to_csv(sys.argv[2], sep="\t", index=False, float_format="%.5g")
pd.set_option("display.width", 250)
print(R.to_string())
