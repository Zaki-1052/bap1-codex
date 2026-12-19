# research/reviews/opus_redteam/code/haplotype_scan.py
"""Per-library scan for non-C57BL/6 haplotype segments from mismatch rates (mismatch_bins.py output).
O/E per 1 Mb bin = mismatches / (bases x library genome-wide rate). A homozygous divergent haplotype gives
O/E of tens; heterozygous about half. Writes the per-library O/E matrix and a block list (runs of >=2
consecutive Mb with O/E >= 3 in a library)."""
from pathlib import Path
import numpy as np, pandas as pd
S = Path("/data2/codex/work/scratch/opus/redteam"); OUT = Path("/data2/codex/research/reviews/opus_redteam/results")
rows = []
for f in sorted(S.glob("mism/*.tsv")):
    d = pd.read_csv(f, sep="\t"); d["lib"] = f.stem; rows.append(d)
X = pd.concat(rows)
X = X[X.chrom != "chrX"]
rate = X.groupby("lib").mism.sum() / X.groupby("lib").bases.sum()
X["oe"] = (X.mism + 0.5) / (X.bases * X.lib.map(rate) + 0.5)
X.loc[X.bases < 20_000, "oe"] = np.nan
W = X.pivot_table(index=["chrom", "mb"], columns="lib", values="oe")
W.round(2).to_csv(OUT / "haplotype_oe_by_library.tsv.gz", sep="\t")
blocks = []
for lib in W.columns:
    s = W[lib]
    for c in s.index.get_level_values(0).unique():
        v = s.loc[c]
        hi = (v >= 3).to_numpy()
        mbs = v.index.to_numpy()
        i = 0
        while i < len(hi):
            if hi[i]:
                j = i
                while j + 1 < len(hi) and hi[j + 1]:
                    j += 1
                if j - i + 1 >= 2:
                    blocks.append({"lib": lib, "chrom": c, "start_mb": int(mbs[i]), "end_mb": int(mbs[j]) + 1,
                                   "n_mb": j - i + 1, "median_oe": float(np.nanmedian(v.iloc[i:j + 1]))})
                i = j + 1
            else:
                i += 1
B = pd.DataFrame(blocks)
B.to_csv(OUT / "haplotype_blocks_by_library.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
summ = B.groupby(["chrom"]).apply(lambda g: pd.Series({"libs": g.lib.nunique(), "min_start": g.start_mb.min(), "max_end": g.end_mb.max(),
                                                        "total_mb_max": g.groupby('lib').n_mb.sum().max()}), include_groups=False)
print(summ.to_string())
for c, a, b in [("chr8", 30, 43), ("chr8", 64, 72), ("chr14", 85, 100)]:
    v = W.loc[c].loc[a:b - 1].median()
    print(c, a, b, "median O/E per library:", ", ".join(f"{k.replace('LateC','C').replace('LateM','M')}:{x:.1f}" for k, x in v.items()))
