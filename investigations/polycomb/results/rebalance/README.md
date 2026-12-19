<!-- investigations/polycomb/results/rebalance/README.md -->
# Frozen four-group inputs and flanks

These files support primary Astra's independent analysis of DNA at the exact positions and weights of [the four-arm study](../../joint_methyl.md). They are measured histone, RNA and covariate inputs. This study did not rerun the primary DNA tests. Use the **landmark** key throughout. All genomic coordinates are zero-based, half-open mm10. The chromosomes are chr1–chr19.

## Original matching input

[Full site matrix](d.parquet) contains all 4,752 sites and 507 input fields of the main assay. The original site ID and calling-interval start and end in that table are distinct from the centered ±2,000 bp intervals used for signal. Use [keys.tsv](keys.tsv) for those exact centered windows and their order. The canonical four-arm weights with verbatim field precision are in [methyl_keys_main.tsv](../methyl_keys_main.tsv) and [methyl_keys_genes.tsv](../methyl_keys_genes.tsv). The latter is a separate fit on 760 expressed genes. The keys file inside this directory uses a numerical round trip for the weights. The two versions have the same positions.

The arrays in [arrays.npz](arrays.npz) use axes site, genotype, sample. The second axis is control then mutant. Sample indices are zero-based on disk. The corresponding one-based indices, assay and sample information are in [libraries.tsv](libraries.tsv). The keys landmark, chrom and center also appear in this NPZ. Reproduction of the inputs can start in the activated Polycomb environment with the following Python fragment.

```python
import os
from pathlib import Path
import numpy as np
import pandas as pd
from methyl_disjoint import nominate

path = Path(os.environ["PC"]) / "results" / "rebalance"
d = pd.read_parquet(path / "d.parquet")
follow = pd.read_parquet(path / "follow.parquet")
with np.load(path / "arrays.npz", allow_pickle=False) as z:
    assert np.array_equal(z["landmark"], d.landmark)
    m, k = z["m"], z["k"]
for x, groups, partition in nominate(d, m, k, follow, "main"):
    # Use this partition before advancing the generator.
    assert x.shape[0] == groups.size == 4752
```

* m is H3K27me1 log₂(CPM + 0.25) and k is H3K36me2 log₂(1 + normalized plotting signal), including sample pair 4. k36me3 uses the latter transform with six samples per genotype. The [H3K36me3 assay caution](../../specificity.md) applies.
* The two H3K27me3 ages use early and adult. The H3K27me1 and H3K27ac arrays use me1 and ac. Each has suffixes _counts, _cpm and _log. All use proper paired autosomal midpoints with both mate MAPQs ≥30, CPM at this threshold and log₂(CPM + 0.25), respectively. These are the outcome measurement arrays. The original H2AK119ub and H3K27ac matching features in d came from the supplied BigWigs.
* The field baseline_k in d starts at zero. The different held-out controls in each partition determine the actual value. [meta.json](meta.json) lists the common and within-group constraints. [rotations.tsv](rotations.tsv) gives the sample assignments for all 288 original fits, with the one-based indices in comma-separated lists.
* [follow.parquet](follow.parquet) contains six columns for checking the responses. The original fitting process does not condition on these outcomes. The d matrix contains additional exploratory and older outcome columns outside the control list, including prior DNA estimates, single-file proxies and H3K27me3 responses. Use explicit covariate names. The original mixed object column historic_gain is encoded as a nullable Boolean.
* For the plotting-track summaries, suffixes _c, _m and _d are the means of log₂(1 + signal) in controls, in mutants and the difference (mutant minus control). Suffixes _lc, _lm and _ld are the corresponding native linear quantities. In d, a prefix n_ marks the near 1,001 bp centered window and f_ the 11–50 kb band. For H3K27ac, H2AK119ub and H3K27me3, e_ marks P12. For PC1, e_pc is the **P13** compartment assay. The study has no early ATAC profile in this matrix. PC1 is averaged on its original linear scale.

The [input reconstruction](../../code/methyl_export.py) and [log](../../logs/methyl_export.log) validate the round trip of all d and follow fields, all arrays and the order of sites. They also check the original group counts and cuts in all 288 rotations and repeat one full entropy fit for each of eight H3K27me1 assignments. [Hashes](inventory.tsv)

## Matched left and right bands

The tile containing the summit is tile zero. The 3–10 kb flanks cover the 1 kb tiles at offsets −10 through −3 and +3 through +10. For the 11–50 kb flanks the offsets are −50 through −11 and +11 through +50. Distances are defined between tile centers and can differ from summit distances by up to 999 bp.

* [flank_3_10.parquet](flank_3_10.parquet) is the combined 3–10 kb comparison, with one row per site in the same order as d.
* [flanks.parquet](flanks.parquet) uses region near (3–10) or outer (11–50) crossed with side left, right or both. Start and end denote the actual contiguous region on a side. They are null on a combined row because the two flanks are disjoint. The indicator in_4437 gives the exact subset with complete support through 50 kb on both sides used for the original spatial comparisons.
* [flank_tiles_3_10.parquet](flank_tiles_3_10.parquet) is the 1 kb table used for the 3–10 kb comparison. It includes native per-track measurements even for excluded tiles. Use valid, the conjunction of no Cre, other artifact or gap overlap, for the historical mask. One genomic tile may appear in several positions if it belongs to the neighborhoods of multiple summits. hidden_bp is the number of additional hard-masked bases in the laboratory index. This is separate from the indicator valid.
* Regional values average native track intensities over valid tiles first. Each retained tile has equal weight. A combined row pools the valid tiles from both sides before any log transformation. The columns named like individual tracks and their _lc and _lm averages are untransformed normalized signal. These are relative assay intensities and do not quantify molecules per cell. The native K36me2 values for all six samples are included. The k36me2 group summary uses five pairs, excluding pair 4. k36me2_six uses the six pairs. [All track labels and provenance](flank_tracks.tsv)
* The indicator complete requires every tile valid. The weaker adequate indicator requires ≥70% of the tiles on **each** contributing side. A partial regional mean remains available where at least one tile qualifies. The columns cre, artifact and gap in the regional tables count tiles touched. The regional hidden_fraction uses all expected bases in the band.
* PC1 starts and ends refer to native 25 kb bins. Each valid 1 kb tile contributes the PC1 value from its containing clean 25 kb bin if all three control and three mutant values are available. A native bin may therefore receive several tiles. This is a length-weighted average of overlapping sequence. Multiple tiles from the same bin add no new independent PC1 measurements, and a bin can overlap the focal position as well as a flank. The pc_complete and e_pc_complete fields require complete chromatin and PC1 coverage. Partial PC1 means use pc_tiles and e_pc_tiles valid positions. PC1 suffixes _c, _m and _d are control, mutant and mutant-minus-control averages of the original component scores. Individual PC1 columns have suffixes ctrl_M1 to ctrl_M3 and mut_M1 to mut_M3.
* Of 4,752 positions, 4,738 have complete 3–10 kb flanks by the original genomic mask and 4,682 also have complete PC1 at both ages. The 11–50 kb numbers are 4,441 and 4,301. A further four of the 4,441 miss closer tiles. [QC table](flank_qc.tsv) · [Data preparation](../../code/methyl_flanks.py) · [Verification](../../logs/methyl_flank_export.log) · [Hashes](flank_sources.tsv)

## Direct fragment measurements at the 4,437 eligible positions

[flank_counts_initial.parquet](flank_counts_initial.parquet) contains 17,748 rows, each identified by landmark, region and side. The 48 columns named after individual samples are raw counts. [flank_libraries_initial.tsv](flank_libraries_initial.tsv) gives the assay, condition, unit and normalization denominator. The histone libraries are H3K27me3 at both ages, adult H3K27me1 and adult H3K27ac. Their denominators are the passing mapped fragment depths. The 14 nuclear RNA columns use overlapping paired RNA fragments and the original 25 kb TMM effective depths. Counts multiplied by 10⁶ and divided by denominator give CPM. The [spatial check](../../joint_methyl.md#which-parts-of-this-pattern-depend-on-the-measurement) averages the two flank CPM values, multiplies by 4,001 divided by the length on one side, then uses a 0.25 offset for the mean-log version. These measurements are distinct from the plotting intensities above.

[Source and checks](../../code/methyl_flank_counts.py) · [Run log](../../logs/methyl_flank_counts.log) · [Hashes](flank_counts_initial_inventory.tsv)

