<!-- investigations/counts/README.md -->
# How often does DNA modification follow H2AK119ub?

**At sites that gained H2AK119ub, 74% had more total modified CG in adult mutants, and 65% had more 5mCG.** Those fractions include every positive estimate. Requiring a genotype effect at q < .05 with a method that allows variation between DNA pools lowers the fractions to 33% and 30%. Where H2AK119ub fell, both DNA measures usually fell, but the enrichment for statistically supported decreases is weaker.

The regional counts strengthen the case for looking at the total amount of modified CG separately from its composition. A change in 5mCG can accompany net modification, loss of 5hmCG, or both. Even at genes with convincing opposite changes, the amount that remains constant depends on the precision we require.

**Final coordinate check.** The numbers in this report reproduce the regions from the laboratory release. [Restoring the DiffBind and GENCODE endpoints](../../reviews/final/coordinates/README.md) changes one adult peak's increased 5mCG and total calls. The revised counts are **4,967/16,471 vs 2,243/19,085** and **5,466/16,471 vs 2,219/19,085**. Both odds ratios are unchanged at the precision shown. The number of gene intervals with higher 5mCG and lower 5hmCG changes from 5,560 to 5,559. There are still 179 within ±1 point under the equivalence test. Use the [updated peak figure](../../reviews/final/coordinates/peak_changes.pdf) and [gene figure](../../reviews/final/coordinates/equivalence.pdf) for new work. Keep the historical comparison below for tracing earlier results.

[Methods and commands](methods.md) · [Investigation plan](plan.md) · [Checks of the original analysis](../assay_model/README.md) · [Coverage audit](versions.md) · [Spatial comparison](../dyads/README.md)

![DNA changes at all 40,497 autosomal peak intervals](figures/peak_changes.png)

[PDF](figures/peak_changes.pdf) · [Underlying counts and treatment effects](results/plot_peaks.tsv) · [Distributions and intervals](results/peak_effects.tsv) · [Code](figures.py)

## Jai's question, using all the peaks

These are full adult H2AK119ub intervals, not 401 bp summits. The comparison set contains peaks tested for H2AK119ub change but below the significance cutoff. It may include smaller changes in either direction. Each of the eight evoC libraries measured a pool of three animals. Each genotype has a male and a female pool in each of two batches. Positive means mutant greater than control.

| DNA result at H2AK119ub gains | At gains | Below the H2AK119ub cutoff | Difference in frequency, points | Odds ratio |
|---|---:|---:|---:|---:|
| Any 5mCG increase | 10,781/16,471 | 8,592/19,085 | +20.4 | 2.31 [2.14, 2.50] |
| Any increase in all modified CG | 12,134/16,471 | 9,126/19,085 | +25.9 | 3.05 [2.84, 3.27] |
| 5mCG increase, q < .05 | 4,968/16,471 | 2,243/19,085 | +18.4 | 3.24 [3.01, 3.52] |
| Increase in all modified CG, q < .05 | 5,467/16,471 | 2,219/19,085 | +21.6 | 3.78 [3.44, 4.21] |
| 5hmCG increase, q < .05 | 2,374/16,471 | 1,683/19,085 | +5.6 | 1.74 [1.53, 2.00] |
| 5mCG decrease at **H2AK119ub losses**, q < .05 | 784/4,941 | 2,420/19,085 | +3.2 | 1.30 [1.12, 1.47] |
| Total decrease at **H2AK119ub losses**, q < .05 | 848/4,941 | 2,252/19,085 | +5.4 | 1.55 [1.36, 1.72] |

The [complete results](results/enrichment.tsv) give all directions and intervals, including smaller differences. Here and below q-values refer to edgeR with sex and batch unless specified. Odds ratio intervals resample chromosomes and condition on the pools and calls. In particular, the other 11,503 H2AK119ub gains without a 5mCG increase call include **1,291 supported decreases**. The remaining 10,212 lack decisive evidence of either direction in this test. The point estimates of 5mCG span −3.90 to +9.99 percentage points from the 10th to the 90th percentile, with a median of +1.75 and mean +2.52.

The mean difference in the genotype effect between gained and comparison peaks is +2.67 points for 5mCG, +0.52 for 5hmCG and +3.20 for all modified CG. The [four within-sex and batch comparisons](results/peak_pools.tsv) give a t interval of +3.05 to +3.36 for the last difference. An interval over chromosomes gives +3.02 to +3.41. Loci vary substantially even where the average is well estimated. The small fraction of modified calls that lacked a type contributes +0.008 points to the +3.20 difference.

### Is the frequency difference actually greater for all modified CG than for 5mCG?

Yes for moderate thresholds in the present data. Comparing the two measures on the **same peaks** and resampling the same chromosomes, the extra frequency contrast is +5.42 points [3.89, 6.86] for any positive estimate, +5.47 [4.17, 6.69] for changes exceeding one point, and +3.16 [2.44, 3.92] for the q < .05 increases. With changes exceeding five points, the estimate is −0.45 [−1.23, +0.40]. The additional reach depends on how large a change matters. The q-value comparison also depends on measurement variance. The two outcomes share most of their input calls.

Among peaks gaining H2AK119ub, 3,934 have a supported increase in both 5mCG and total modification. A further 1,533 have the total increase call without the 5mCG increase call, and 1,034 have the reverse combination. [Overlap and paired contrasts](results/paired_risks.tsv). On the other side of the distribution, the genotype effect on *mean* 5hmCG at H2AK119ub losses is −0.13 points, with a median of +0.10. Only 354 losses show a supported 5hmCG decrease and 337 an increase. Both the centering and the tails matter.

This updates a [previous estimate](../spatial/legacy/legacy_odds.tsv). The original odds ratio of 3.115 used the archived binomial test and a broader testing family including other chromosomes. On the 40,497 autosomes-only records the original method gives 3.103. The sex-only edgeR comparison gives 4,940 vs 2,209 increases, OR 3.27 [3.03, 3.55]. The similar enrichment despite fewer calls makes this an unusually clear case where the relative and absolute estimates answer different questions. The peak categories, genomic neighborhoods and baseline chemistry already differ, so these are descriptive associations.

## Can a gene gain 5mCG and lose 5hmCG without a substantial change in their total?

**Yes for population averages. The evidence is mixed for individual genes.** Of 20,109 autosomal gene intervals, 6,726 have a supported change in each form. Among these, 5,560 have an increase in 5mCG and a decrease in 5hmCG. Within the 5,560, **1,253** also show a supported increase in all modified CG and **309** a decrease at q < .05. The other 3,998 do not pass either test of the total. Failure to detect a change does not establish that it is small. [Joint results](results/joint.tsv) · [Individual intervals](results/genes_sex_batch_equivalence.tsv.gz).

![Estimates and uncertainty for genes with opposing changes](figures/equivalence.png)

[PDF](figures/equivalence.pdf) · [Distribution](results/plot_gene_counts.tsv) · [Margin results](results/equivalence.tsv) · [Unmoderated comparison](results/unmoderated.tsv)

I asked how often the all-modified difference can be placed inside a specified margin using one observation per pool. I used a moderated linear model on percentage points for this separate question. Each test family spans the 20,109 intervals, before selecting the 5,560.

| Margin | Point estimate inside | Supported inside | Supported above | Supported below | Unresolved |
|---|---:|---:|---:|---:|---:|
| ±0.5 point | 2,321 | 0 | 758 | 42 | 4,760 |
| ±1 point | 3,627 | 179 | 534 | 9 | 4,838 |
| ±2 points | 4,656 | 3,150 | 290 | 1 | 2,119 |

The intervals in the table are genes, and the margins are analysis choices. None is a known biochemical tolerance. Without variance moderation, the numbers placed inside ±1 and ±2 points fall to 0 and 2,559. The conservative **joint** test of a lower hydroxymethylated share *and* a difference inside the total margin gives 38 at one point and 2,717 at two points within this set. These tests show why a claim of precise one-for-one exchange would be premature. At the much shorter H2AK119ub peaks, almost none of the tests has the precision needed for equivalence. The 1,471 peaks with significant higher 5mCG and lower 5hmCG include 610 significant increases of total modification and four decreases.

### The distinction is clearer in groups chosen without adult DNA differences

I revisited the [1,221 early responders](../progression/README.md) ordered by normal P20 H3K27ac from another study. The group with the highest P20 activity has a mean adult increase of 1.26 points in 5mCG, a decrease of 1.19 in 5hmCG and a total change of **+0.07 [−0.25, +0.40]**. In the lowest group the estimates are −1.49, +1.19 and **−0.30 [−0.62, +0.02]**. The high-minus-low contrast in total change is +0.37 [−0.02,+0.77], against +2.75 [2.07,3.44] for 5mCG and −2.38 [−2.74,−2.02] for 5hmCG. Each 95% interval comes from four sex-by-batch comparisons. The total intervals fit inside ±1 point.

Using the new count-based model to assess adult effects, 100/244 genes at the high end and 0/245 at the low end reverse both of the original significant P12 directions. Selecting with edgeR **also at P12**, then forming new fifths within that smaller population, gives 15/49 vs 0/50. In this more selective sensitivity the mean difference in total effect is −0.25 points [−0.65,+0.14], that in 5hmCG is −2.64 [−2.97,−2.31]. This is evidence of distinct composition at similar average total response. It does not say that all genes have the same total, that acetylation directs this response, or that a cytosine in a particular cell changed state. The P20 marker was selected in a wider exploration.

[Gene definitions and membership](results/early_screen_membership.tsv.gz) · [Laboratory pools](results/early_screen_pools.tsv) · [All three early screens and contrasts](results/early_screen_effects.tsv) · [Comparison with alternative adult tests](results/quintiles.tsv).

## Additional checks

* The [export audit](versions.md) explains the two adult source versions and the effect on the results. The [cell-mixture analysis with all modified calls](../composition/exact.md) shows close agreement with the earlier classified sum.
* [Comparing the two forms at identical CGs](../dyads/README.md) shows that shared counting noise can even change the sign of the association. The new counts predict most of that bias quantitatively. [Per-pool and coverage checks](results/site_results.tsv).
* The [early model reassessment](../assay_model/README.md) is critical before interpreting changes in the number of reported hits with age.
