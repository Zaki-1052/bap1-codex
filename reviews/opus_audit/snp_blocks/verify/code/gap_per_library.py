# research/reviews/opus_audit/snp_blocks/verify/code/gap_per_library.py
"""chr8:44-49.66 Mb (the auditor's 'unmeasured' gap): per-library and per-animal alt fraction at union sites ALT in
1-5 of the 11 classical strains (sites shared by >=6 strains are almost absent there). Donor-agnostic.
Pre-set call: carrier if alt fraction >= 0.05 with >= 100 reads, B6 if < 0.02 with >= 100 reads, else ambiguous.
(Controls pooled in this region show 0.008; pooled mutants 0.145 at 3-5-strain sites.)
Usage: python gap_per_library.py <scratch_dir> <out_tsv>
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import fisher_exact
AUD = Path("/data2/codex/research/reviews/opus_audit/snp_blocks/results")
W = Path(sys.argv[1])
L = pd.read_csv(AUD / "libraries.tsv", sep="\t")
An = pd.read_csv(AUD / "animals.tsv", sep="\t")
lib2an = {l: r.animal for r in An.itertuples() for l in r.libraries.split(",")}
U = pd.read_parquet(W / "sites_v.parquet")
U = U[(U.chrom == "chr8") & (U.pos1 > 43e6) & (U.pos1 <= 49.66e6) & ~U.labN & ~U.b6sub_alt & U.n_classical.between(1, 5)]
rows = []
for lib, g in zip(L.lib, L.genotype):
    d = pd.read_csv(W / "pile_regional" / f"{lib}.tsv.gz", sep="\t")
    d = d[d.chrom == "chr8"].merge(U, on=["chrom", "pos1"])
    M = d[["A", "C", "G", "T"]].to_numpy(); bi = {"A": 0, "C": 1, "G": 2, "T": 3}
    nref = M[np.arange(len(d)), d.ref.map(bi)]; nalt = M[np.arange(len(d)), d.alt.map(bi)]
    n = nref + nalt
    capf = np.minimum(1.0, 20.0 / np.maximum(n, 1))
    for seg, lo, hi in [("43-44", 43e6, 44e6), ("44-46", 44e6, 46e6), ("46-48", 46e6, 48e6), ("48-49.66", 48e6, 49.66e6), ("44-49.66", 44e6, 49.66e6)]:
        s = (d.pos1 > lo) & (d.pos1 <= hi)
        a = float((nalt * capf)[s].sum()); nn = float((n * capf)[s].sum())
        rows.append(dict(lib=lib, genotype=g, animal=lib2an[lib], segment=seg, alt=int(nalt[s].sum()), reads=int(n[s].sum()),
                         alt_frac_capped=a / nn if nn else np.nan, reads_capped=nn))
R = pd.DataFrame(rows)
R["call"] = np.where(R.reads_capped < 100, "unmeasured", np.where(R.alt_frac_capped >= 0.05, "carrier", np.where(R.alt_frac_capped < 0.02, "B6", "ambiguous")))
R.to_csv(sys.argv[2], sep="\t", index=False, float_format="%.4g")
pd.set_option("display.width", 200)
for seg in ["43-44", "44-46", "46-48", "48-49.66", "44-49.66"]:
    x = R[(R.segment == seg) & R.genotype.isin(["ctrl", "mut"]) & (R.call != "unmeasured")].sort_values("reads_capped", ascending=False).drop_duplicates("animal")
    t = x.groupby(["genotype", "call"]).size().unstack(fill_value=0)
    car = [[int(((x.genotype == "mut") & (x.call == "carrier")).sum()), int(((x.genotype == "mut") & (x.call != "carrier")).sum())],
           [int(((x.genotype == "ctrl") & (x.call == "carrier")).sum()), int(((x.genotype == "ctrl") & (x.call != "carrier")).sum())]]
    print(seg, "per-animal calls\n", t.to_string(), "\n Fisher carrier vs genotype p =", f"{fisher_exact(car)[1]:.3g}",
          "\n mutant non-carriers:", x[(x.genotype == "mut") & (x.call != "carrier")][["lib", "alt_frac_capped", "reads_capped", "call"]].to_string(index=False),
          "\n control carriers/ambiguous:", x[(x.genotype == "ctrl") & (x.call != "B6")][["lib", "alt_frac_capped", "reads_capped", "call"]].to_string(index=False), "\n")
