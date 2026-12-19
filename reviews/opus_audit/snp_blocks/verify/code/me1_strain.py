# research/reviews/opus_audit/snp_blocks/verify/code/me1_strain.py
"""Which mouse matches the low-level foreign reads in the H3K27me1 libraries?
For each subsampled library, take its 1 Mb windows called B6 at k>=6 sites (r < 0.15 with >= 20 capped reads; own
pileups) and, within them, compute the alt fraction at sites private to each one classical strain (private1.bed) and
at shared11 sites (ALT in all 11 classical strains; pile_genome). A contaminant from one classical inbred strain S at
fraction c gives ~c at S-private sites and ~0 at the others; a wild-derived or non-classical source gives ~c at shared
sites but little at classical-strain-private sites.
Usage: python me1_strain.py <scratch_dir> <out_tsv>
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
W = Path(sys.argv[1])
CL = ["129S1_SvImJ", "129P2_OlaHsd", "129S5SvEvBrd", "FVB_NJ", "BALB_cJ", "DBA_2J", "CBA_J", "C3H_HeJ", "A_J", "AKR_J", "NOD_ShiLtJ"]
U = pd.read_parquet(W / "sites_v.parquet", columns=["chrom", "pos1", "ref", "alt", "mask", "n_classical", "b6sub_alt", "labN"])
U = U[~U.labN & ~U.b6sub_alt & (U.chrom != "chrX")]
bi = {"A": 0, "C": 1, "G": 2, "T": 3}
Gc = pd.read_csv("/data2/codex/research/reviews/opus_audit/snp_blocks/verify/results/genome_window_calls.tsv.gz", sep="\t")
L = pd.read_csv("/data2/codex/research/reviews/opus_audit/snp_blocks/results/libraries.tsv", sep="\t")
rows = []
for lib in L[L.depth == "subsampled"].lib:
    b6 = set(map(tuple, Gc[(Gc.lib == lib) & (Gc.call == "B6")][["chrom", "mb"]].to_numpy()))
    for src, f in [("private", W / "pile_private" / f"{lib}.tsv.gz"), ("shared11", W / "pile_genome" / f"{lib}.tsv.gz")]:
        d = pd.read_csv(f, sep="\t").merge(U, on=["chrom", "pos1"])
        d = d[[(c, m) in b6 for c, m in zip(d.chrom, (d.pos1 - 1) // 1_000_000)]]
        M = d[["A", "C", "G", "T"]].to_numpy()
        d["nref"] = M[np.arange(len(d)), d.ref.map(bi)]; d["nalt"] = M[np.arange(len(d)), d.alt.map(bi)]
        if src == "shared11":
            d = d[d.n_classical == 11]
            rows.append(dict(lib=lib, sites="shared11", alt=int(d.nalt.sum()), reads=int((d.nalt + d.nref).sum())))
        else:
            d = d[d.n_classical == 1]
            for k, s in enumerate(CL):
                x = d[d["mask"] == (1 << k)]
                rows.append(dict(lib=lib, sites=s, alt=int(x.nalt.sum()), reads=int((x.nalt + x.nref).sum())))
R = pd.DataFrame(rows); R["alt_frac"] = R.alt / R.reads
R.to_csv(sys.argv[2], sep="\t", index=False, float_format="%.5g")
P = R.pivot_table(index="lib", columns="sites", values="alt_frac")
pd.set_option("display.width", 300)
print((P * 100).round(2).to_string())
grp = {"me1_2024-08-12": ["H3K27me1LateCtrl1", "H3K27me1LateCtrl2", "H3K27me1LateMut1", "H3K27me1LateMut2"],
       "me1_2024-10-25": ["H3K27me1LateCtrl3", "H3K27me1LateCtrl4", "H3K27me1LateMut3", "H3K27me1LateMut4"],
       "ub_ac_me3": [l for l in R.lib.unique() if not l.startswith("H3K27me1")]}
for g, ls in grp.items():
    x = R[R.lib.isin(ls)].groupby("sites")[["alt", "reads"]].sum()
    x["pct"] = 100 * x.alt / x.reads
    print(g, "pooled % alt:", x.pct.round(3).to_dict(), "reads:", x.reads.to_dict())
