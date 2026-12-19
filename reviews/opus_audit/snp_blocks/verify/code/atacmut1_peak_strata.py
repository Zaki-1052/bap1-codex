# research/reviews/opus_audit/snp_blocks/verify/code/atacmut1_peak_strata.py
"""Alternative for ATACmut1: enriched (in-peak) fragments from one Cre-carrying mutant plus background DNA from other
animals. Prediction: at high-accessibility sites the Cre-linked haplotype level in ATACmut1 approaches heterozygous;
at background sites it is low. A uniform nuclear/DNA mixture predicts similar levels in both strata.
Sites: k>=6 sites in chr8:48-69 Mb (core, excluding 49.66-49.835) from the regional pileups. Stratifier: pooled read
depth at the site in the OTHER 11 adult ATAC libraries (independent of ATACmut1's own counts): top 5% ('peak-like'),
5-25%, 25-75%, bottom 25% ('background'). Level = alt fraction / mean het expectation (0.5*k/11), uncapped reads.
Same for each of ATACmut2-6 (stratifier then excludes that library). Reported uncapped and with per-site depth capped at 20
(cap added after the uncapped run showed ATACmut2 at 0.48 in the top stratum, to limit domination by a few deep sites).
Usage: python atacmut1_peak_strata.py <scratch_dir>
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
W = Path(sys.argv[1])
U = pd.read_parquet(W / "sites_v.parquet", columns=["chrom", "pos1", "ref", "alt", "n_classical", "b6sub_alt", "labN"])
U = U[(U.chrom == "chr8") & (U.pos1 > 48e6) & (U.pos1 <= 69e6) & ~((U.pos1 > 49.66e6) & (U.pos1 <= 49.835e6))
      & (U.n_classical >= 6) & ~U.b6sub_alt & ~U.labN]
bi = {"A": 0, "C": 1, "G": 2, "T": 3}
libs = [f"ATACctrl{i}" for i in range(1, 7)] + [f"ATACmut{i}" for i in range(1, 7)]
D = {}
for lib in libs:
    d = pd.read_csv(W / "pile_regional" / f"{lib}.tsv.gz", sep="\t").merge(U, on=["chrom", "pos1"])
    M = d[["A", "C", "G", "T"]].to_numpy()
    d["nalt"] = M[np.arange(len(d)), d.alt.map(bi)]; d["n"] = d.nalt + M[np.arange(len(d)), d.ref.map(bi)]
    D[lib] = d.set_index("pos1")[["nalt", "n", "n_classical"]]
allpos = U.pos1.to_numpy()
rows = []
for lib in [f"ATACmut{i}" for i in range(1, 7)]:
    others = [l for l in libs if l != lib]
    depth = sum(D[o].n.reindex(allpos, fill_value=0).to_numpy() for o in others)
    q = np.quantile(depth[depth > 0], [0.25, 0.75, 0.95])
    x = D[lib].reindex(allpos)
    x["depth_others"] = depth
    x = x[x.n > 0]
    x["stratum"] = pd.cut(x.depth_others, [-1, q[0], q[1], q[2], np.inf], labels=["bottom25", "25-75", "75-95", "top5"])
    for s, g in x.groupby("stratum", observed=True):
        het = 0.5 * (g.n * g.n_classical / 11).sum() / g.n.sum()
        c = np.minimum(1.0, 20.0 / g.n)
        hetc = 0.5 * (g.n * c * g.n_classical / 11).sum() / (g.n * c).sum()
        rows.append(dict(lib=lib, stratum=s, sites=len(g), reads=int(g.n.sum()), alt_frac=g.nalt.sum() / g.n.sum(), level_vs_het=(g.nalt.sum() / g.n.sum()) / het,
                         level_vs_het_capped20=((g.nalt * c).sum() / (g.n * c).sum()) / hetc))
R = pd.DataFrame(rows)
R.to_csv("results/atacmut1_peak_strata.tsv", sep="\t", index=False, float_format="%.4g")
print("uncapped level vs het\n" + R.pivot_table(index="lib", columns="stratum", values="level_vs_het", observed=True).round(3).to_string())
print("capped (20 reads/site) level vs het\n" + R.pivot_table(index="lib", columns="stratum", values="level_vs_het_capped20", observed=True).round(3).to_string())
print(R.pivot_table(index="lib", columns="stratum", values="reads", observed=True).to_string())
