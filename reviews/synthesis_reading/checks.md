<!-- reviews/synthesis_reading/checks.md -->
# Checks on the reviewed draft

I checked the [sample manifest](../../investigations/acquisition/results/libraries.tsv) and [measurement definitions](../synthesis_gene_check/methods.md) before recomputing the contrasts below. The adult batches each contain one female and one male pool per genotype. All P12 pools are batch 3. The P12 suffix is an identifier within sex, so I exchanged those pairings as a sensitivity check. With four contrasts per age and independent age groups, the Welch interval was [1.4824, 1.9439] points on the original pairing. Across all four pairings the smallest lower endpoint was 1.4753 and the largest upper endpoint 1.9510. The point estimate remained +1.7132. This check cannot separate genotype-by-age from genotype-by-processing effects.

I also recovered the adult 5hmCG means from [the per-gene table](../synthesis_gene_check/results/direct_regions.parquet), including the change upon restricting to ATAC peaks. For 2,237 genes with shares defined in all adult pools on both sides, 1,297 have negative point estimates for the share on both sides. Among 783 with higher 5hmCG inside gains and lower elsewhere, 505 have both share estimates negative. These are signs of means over all four contrasts. The separate 502-gene count requires the 5hmCG directions to recur in both batches.

Reproduce from the workspace root with the existing Astra environment. This listing includes explicit gene alignment and RNA count checks.

```bash
source research/code/activate.sh
"$PY" - <<'PY'
from itertools import product
from pathlib import Path
import numpy as np
import pandas as pd
import pyarrow as pa
from scipy.stats import ttest_ind

pa.set_cpu_count(1)
pa.set_io_thread_count(1)
r = Path("research/reviews")
cols = ["gene", "test", "arm"] + [f"{k}{i}" for k in ("PH", "H", "M") for i in range(8)]
d = pd.read_parquet(r / "synthesis_gene_check/results/direct_regions.parquet",
                    columns=cols, filters=[("test", "in", ["all", "ATAC", "outside_ATAC"])])

def rates(test, mark, genes=None):
    q = d[d.test == test]
    parts = [q[q.arm == a].set_index("gene").sort_index() for a in ("inside", "rest")]
    assert parts[0].index.is_unique and parts[0].index.equals(parts[1].index)
    ids = parts[0].index if genes is None else genes
    return np.stack([x.loc[ids, [f"{mark}{p}" for p in range(8)]] for x in parts])

def change(arr):
    return arr[:, :, 4:] - arr[:, :, :4]

h = rates("all", "H")
adult = change(h).mean(axis=1)
early = rates("all", "PH").mean(axis=1)
for f, m in product((0, 1), repeat=2):
    young = early[:, [4+f, 5-f, 6+m, 7-m]] - early[:, :4]
    x, y = adult[0] - adult[1], young[0] - young[1]
    print(f, m, x.mean() - y.mean(), ttest_ind(x, y, equal_var=False).confidence_interval())

for test in ("all", "ATAC", "outside_ATAC"):
    print(test, change(rates(test, "H")).mean(axis=(1, 2)))
ids = d.loc[(d.test == "ATAC") & (d.arm == "inside"), "gene"]
print("Same genes before restriction", change(rates("all", "H", ids)).mean(axis=(1, 2)))

s = h + rates("all", "M")
ok = (s > 0).all(axis=(0, 2))
share = change(h[:, ok] / s[:, ok]).mean(axis=2)
opposed = (change(h)[0, ok].mean(1) > 1e-10) & (change(h)[1, ok].mean(1) < -1e-10)
loss = (share < 0).all(axis=0)
print(ok.sum(), loss.sum(), opposed.sum(), (loss & opposed).sum())

rna = pd.read_csv(r / "final/rna/equal_n.tsv", sep="\t")
for key, g in rna[(rna.model == "adjusted") & (rna.per_group == 5)].groupby(["scope", "criterion"]):
    e = g.loc[g.id == "early", "n"].item()
    a = g.loc[g.id.str.startswith("adult_"), "n"]
    assert len(a) == 21
    print(key, e, a.min(), a.median(), a.max(), (a > e).sum())
PY
```

For the core comparison, filter [effects](../../investigations/discordance/results/effects.tsv.gz) to `windows / raw_U / frozen / core` and inspect `adult_T`, `adult_H`, `adult_M` and `adult_share`. The source column `KR_vs_Ac` has the opposite orientation to the developmental comparison. Reverse both the signs and the order of confidence limits. The [gene-count comparison](../final/rna/README.md) uses the magnitude rule from line 313 of `repos/astra-sources/research/bap1-paper.md`. Figure 5C has no separate threshold in its caption.
