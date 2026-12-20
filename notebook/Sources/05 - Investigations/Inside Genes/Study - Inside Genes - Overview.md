
<!-- investigations/inside_genes/README.md -->
# What varies inside one long gene?

**At 25 kb resolution, a larger H3K36me2 response within a gene does not reliably identify a larger gain in modified CG.** Adult mutants gain 0.14 and 0.18 percentage points of total modified CG on the relatively high and low sides. The small difference changes sign with adjustments. In both regions there is a much larger gain in 5mCG and loss in 5hmCG. The 5hmCG share falls slightly less on the higher-H3K36me2 side.

[Predictions](predictions.md) · [All estimates and sensitivity](results/effects.tsv) · [Per gene](results/primary_per_gene.tsv.gz) · [Every DNA pool](results/primary_pools.tsv) · [Underlying block data](results/dna.parquet)

## A within-gene test

There are two reasons to expect differences in CG modification from H3K36me2. In [Weinberg et al.](https://doi.org/10.1038/s41586-019-1534-3), H3K36me2 helped recruit DNMT3A to intergenic DNA. In this Bap1 system, the [Polycomb analysis](../polycomb/README.md) finds that the relative H3K36me2 change distinguishes regions with divergent H3K27me3 changes. It is possible that the differences between genes, and the differences between regulatory or coding segments of the same gene, apply at different scales. These results test one specific scale *inside* long expressed genes. They cannot invalidate a mechanism operating between genes.

The [block definition](../polycomb/code/me1_blocks.py) starts at the gene's 5′ end and excludes segments shared with another coding gene. Only full 25 kb windows with at least 20 kb retained enter the comparison. The first and last full blocks are omitted. The [initial assignment](../polycomb/code/within_orientation.py) orders the eligible interior segments using the adult mutant-minus-control difference in log₂(1 + H3K36me2 signal). Two of six pairs define the extremes, two different pairs supply the control level for balancing, and the other two allow a check of the nominated effect. Each role uses one male and one female pair. There are 36 overlapping assignments, not 36 biological replicates.

The weights balance position within the gene, sequence and reference visibility, retained length and an unused control measurement. They allow different genes to contribute different weights. Each gene contributes the same total weight to its high and low sides. A block can play either role in different assignments. [Every nominated pair](../polycomb/results/within_orientation_initial_pairs.tsv.gz) and [average block weights](../polycomb/results/within_orientation_initial_weights.tsv.gz). I reconstructed the two H3K36me2 differences and weights from the measured inputs and assignment IDs. Filtering can change the original covariate balance.

For every block, I used each common CpG whose plus-strand C lies in the retained pieces and recomputed average modification per DNA pool from integer counts. Of the 1,451 eligible expressed genes, 1,445 have ≥20 common dyads at every nominated block, and 1,352 also clear the gap and artifact criteria throughout their nominations. When a block failed, I excluded the entire gene to retain equal contributions on both sides. This retained 93.6% of the original sequence-balanced weight. There were 1,245,044 distinct measured dyads inside these selected blocks. [Source boundaries](../polycomb/results/me1_blocks_parts.tsv.gz) · [Reference checks](results/polycomb_reference.tsv) · [Coverage accounting](results/support.tsv) · [Coverage failures at a subset of genes](../evoc_support/README.md).

## What the estimates say

Effects below are adult mutant minus control, in percentage points. The last column counts genes by the direction of the within-gene difference, after combining overlapping assignments for each gene.

| Measurement | Higher H3K36me2 change | Lower change | Difference [95% chromosome interval] | Higher / lower estimate |
|---|---:|---:|---:|---:|
| All modified CG | +0.141 | +0.183 | −0.042 [−0.154,+0.069] | 658 / 694 |
| 5mCG | +1.678 | +1.803 | −0.125 [−0.267,+0.017] | 604 / 748 |
| 5hmCG | −1.535 | −1.617 | +0.082 [+0.007,+0.157] | 746 / 606 |
| H as a percent of M + H | −1.987 | −2.167 | +0.180 [+0.089,+0.271] | 794 / 558 |

The total contrast exceeds +1 point in 269 genes, falls below −1 point in 269 and is between those cutoffs for 814. This is an observed distribution with sampling error. It does not identify the genes with a true effect inside or outside a margin. For the average, a four-pool-pair t interval is [−0.080,−0.005]. The genomic interval spans zero. In adult control measurements the two sides average 84.09% and 83.84% modified CG. A more localized response at less modified sites could therefore escape detection in the mean.

* Weighting by reads within each sample gives −0.036 point for total, as does restriction to dyads with at least five calls per library. Restriction to reference-visible dyads gives −0.063. Including genes with at least 20 dyads without the extra artifact filter yields −0.034. Using equal gene weights within every original choice instead gives +0.090. Also balancing H3K27me3 controls and H3K27ac and H3K27me1 controls and responses gives +0.101 [−0.021,+0.222]. The signs are not stable. A large mean separation seems unlikely at this resolution.
* The shares are ratios within a block and pool, calculated from separately averaged H and M fractions. All 36 individual assignment contrasts in the share are positive, ranging from +0.10 to +0.28 point. The contrast in the adult share difference minus that in P12 is +0.143 [+0.059,+0.227]. The relatively high-H3K36me2 side already has 1.06 points higher share in adult controls. A difference in composition can arise independently of total gain. [All assignments](results/all_assignments.tsv).
* The [12 H3K36 donors](../cohorts/results/k36_to_pools.tsv) also contributed to adult DNA batch 2. Batch 1 supplies a separate sample check. Total effects in batches 1 and 2 are −0.057 and −0.027. For the share they are +0.185 and +0.175. S8 in H3K36me2 has a [label discrepancy](../cohorts/README.md). Assigning pair 4 only to the control-level role avoids using that mutant for either selection or testing. The estimates are −0.081 and +0.195 for the total and share. [Library sensitivity](results/index_21.tsv).

## Interpretation and next tests

A large H3K36me2 contrast is useful for predicting **which chromatin segment** changes more in H3K27me3 in this experiment. The corresponding association with mean modified CG is small. This is an important qualification to a model where an adult shift in relative H3K36me2 directly predicts local DNA deposition throughout a gene. The study lacks developmental H3K36me2 measurements, and the two assays need not register the same population of nuclei. Ask whether the association is concentrated at less-modified regulatory positions within these blocks. Use independent control DNA for this selection. Check whether alternative normalization or more restricted chromatin populations change the comparison.

## Reproduction and uncertainty

Start with the [whole-genome counts and public reference data](../sequence/reproduce.md), including the Gu whole-cortex extension through `tissue_matrix.py`. Use the Polycomb investigator's [initial block data](../polycomb/results/me1_blocks_positions.tsv.gz) and [initial weights](../polycomb/results/within_orientation_initial_weights.tsv.gz). The source files are identified by [checksums](results/polycomb_reference.tsv). The [extraction](blocks.py) verifies support directly by searching coordinates of all disjoint pieces, and for selected blocks also checks the values by individual interval predicates. The [comparisons](effects.py) verify the pair-to-aggregate identity. Per-chromosome matrices remain under `work/retained/inside_genes`.

~~~bash
source research/code/activate.sh
d="$RESEARCH/investigations/inside_genes"
mkdir -p "$d/results" "$WORK/retained/inside_genes"
"$PY" -u "$d/blocks.py"
"$PY" -u "$d/effects.py"
~~~

[Extraction log](../../logs/within_blocks_part1.log) · [Effects log](../../logs/within_dna_effects.log). For a fixed nomination I subtract high and low signals before averaging across genes. I compute a 19-chromosome omission interval with a t multiplier and renormalization after omission. Pool t intervals for a genotype comparison pair sex with adult batch or P12 suffix. For contrasts across ages I combine the two age variances with Welch degrees of freedom. Both interval types condition on selection and observed H3K36me2 differences. The adult batch 2 interval can be affected by donor sharing. They do not include uncertainty from other genomic definitions or project-wide search. `P39` and `tissues` in the effects table are **the Bap1 results on restricted CpG support**, not effects of the external alleles. No individual count of replicates has been inflated by treating assignments as samples.
