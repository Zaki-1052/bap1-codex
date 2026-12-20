# Study - Dyads - Overview

<!-- investigations/dyads/README.md -->
# Why can 5hmCG rise in the middle of a region where it falls?

**The center and flanks start with different amounts of modified CG. That accounts statistically for much of the contrast at sites with lower accessibility in Bap1 mutants.** Where control CGs are partly modified, both 5mCG and 5hmCG can increase. Where CGs are already highly modified, 5mCG often rises while the hydroxymethylated share falls. The same two patterns occur at the same genomic distances from an ATAC summit. In the flanks we also find a smaller effect in the other direction of prediction. Among nearby CpGs with similar amounts of total modification, the ones with more 5hmCG in control DNA tend to gain more total modification after Bap1 loss.

[Main analysis](../spatial/README.md) · [Independent criticism](../../reviews/dyads/assessment.md) · [What we predicted](predictions.md) · [Methods and reproduction](methods.md) · [Adult integer counts](../counts/README.md)

![Starting levels and common-distribution comparisons](figures/starting_levels.png)

[PDF](figures/starting_levels.pdf) · [A, all distances](results/distance_summary.tsv.gz) · [B and C, all control bins](results/baseline_summary.tsv) · [D, all four splits and additional comparisons](results/matched_splits.tsv.gz) · [Plot code](plots.py)

## The crucial comparison is between CpGs with similar starting levels

At 3,782 elements with lower adult ATAC in mutants, the average 5hmCG change is **+5.15 percentage points** within 200 bp of the summit and **−2.34** in the flanks, 501–2,000 bp away. We made each peak count equally. There is a large difference in the normal chemistry of those windows. About half the weight of the centers lies at CpGs with less than 10% classified modification in separate adult control pools. More than half of the flank weight lies at CpGs with at least 90%. These are two very different starting distributions.

We used two control pools to estimate where a CpG started. The response was measured with the other two controls and their sex- and batch-matched mutant pools. This prevents a control measurement entering the prediction and then being subtracted from the outcome. The analysis uses four choices of the control pools. They are overlapping checks on eight adult libraries, not four independent replications. “Starting” denotes a control state in the adult population. We did not follow the same animals over time.

| Classified modification measured in controls | Center change in 5hmCG | Flank change in 5hmCG |
|---|---:|---:|
| Below 10% | +3.36 | +3.50 |
| 10 to <25% | +8.36 | +9.51 |
| 25 to <50% | +10.40 | +7.47 |
| 50 to <75% | +4.28 | +0.01 |
| 75 to <90% | −3.65 | −4.49 |
| 90% or more | −7.73 | −4.62 |

The values are percentage points. The crossing at high modification is specific to these groups and definitions. It is not a biochemical threshold. The categories use the sum of the two classified fractions in the original tracks. [Coverage and a separate count export](../counts/versions.md) let us check the small additional number of modified cytosines of uncertain type. Read depth, genomic context and position affect which dyads fall near a bin boundary.

### Changing only which positions receive more weight can reverse the mean

I assigned centers and flanks the same distribution of control modification in one-point bins. When both sets resemble the **centers**, both 5hmCG averages are positive. When both resemble the **flanks**, both are negative.

| Distribution for evaluation | Center Δ5hmCG | Flank Δ5hmCG | Center minus flank | Range of the four contrasts |
|---|---:|---:|---:|---:|
| Observed | +5.15 | −2.34 | +7.49 | +7.21 to +7.77 |
| Emphasize bins well represented in both | +3.67 | +3.10 | +0.57 | +0.38 to +0.73 |
| As in centers | +5.16 | +5.39 | −0.23 | −0.29 to −0.17 |
| As in flanks | −3.63 | −2.27 | −1.37 | −1.64 to −0.85 |

The common distribution calculation keeps essentially all center support and 97% of the original flank weight before reweighting. Bins of 2.5 or 5 points give +0.58 and +0.64 for the central excess with overlap weights. Simultaneous matching on the two modified forms gives +0.60 in 2.5-point bins for each. That last comparison retains only about 20% of the flank weight, which limits the inference. The held-out controls are still imperfectly matched. In the first overlap comparison centers have about 2.91 points less total classified modification and 1.39 points more 5hmCG. [Weight and support diagnostics](results/matched_support.tsv.gz) · [All estimated effects](results/matched_average.tsv).

There is a potential issue with comparing across different regulatory elements. A standardized comparison might simply upweight the peaks whose centers already had the desired direction. I repeated the analysis **within each element**, requiring a match between its own center and flank in the same five-point control bin. Between 2,050 and 2,089 elements qualified, depending on the control split. On all sites of those very same elements the mean difference was +6.53 points. On their matched CpGs the center and flanks rose by +3.65 and +3.76, a difference of **−0.11** (−0.47 to +0.14 across splits). Requiring one-point bins reduces support to 1,336–1,379 elements and gives −0.74. Within each element the held-out control sum remains lower at the center, by 4.23 points in the five-point comparison. The weights address measured differences imperfectly. [Within-element test](results/within_average.tsv) · [Every split](results/within_splits.tsv.gz) · [Denominators](results/within_counts.tsv).

A normal late-active set from [Frank et al.](../development/README.md) gives an independent regional definition. Using the same Bap1 DNA, the difference of +4.36 points falls to +0.39 with the one-point overlap calculation. The result does not generalize completely. At sites with higher ATAC the corresponding contrast goes from −2.00 to −1.22. At RING1B gains it is −1.86 and −2.01. Position and baseline chemistry remain informative in different combinations.

**Interpretation.** The observed crossover alone gives little reason to invoke two different changes of TET activity at the two distances. Available substrate, saturation, mixtures of states, and normal site history can all contribute. A change in activity could itself produce the measured baseline, so conditioning on the latter can remove part of a real biological relationship. The matched comparison answers a conditional question. The raw profile still describes what happens to DNA at the actual positions.

## Can we trust the agreement between 5mCG and 5hmCG at identical sites?

Yes for a population-level association after accounting for shared read counts. A single CpG position is a shared genomic coordinate across pools. A single DNA molecule cannot carry both assigned states on the same cytosine. A change in the fractions of both states at that location can reflect different cells or molecules.

![Split pools, counting correction, scale and neighboring positions](figures/same_cpg.png)

[PDF](figures/same_cpg.pdf) · [A, within-locus ranking](results/rank_summary.tsv) · [B, effects and coverage](../counts/results/site_results.tsv) · [C, variation by scale](results/scale_plot.tsv) · [D, nearest comparisons](results/nearby_splits.tsv.gz)

**The naïve answer can have the wrong sign.** In each element, rank the CpGs by their 5mCG change and compare the highest and lowest quarters. At 2,538 ATAC-loss centers with at least four common CpGs, the 5hmCG change is 1.57 or 1.51 points *smaller* in the top group if estimated in the same batch used for ranking. But when ranking in one adult batch and measuring 5hmCG in the other, 5hmCG change is **2.50 or 2.75 points larger** at those same top positions. Each orientation has two pools per genotype for selection and two for measurement.

| Positions ranked within each locus | Loci | Difference in 5hmCG change in batch 2 after ranking in batch 1 | Difference in batch 1 after ranking in batch 2 |
|---|---:|---:|---:|
| Lower ATAC, center | 2,538 | +2.50 [2.04,2.97] | +2.75 [2.22,3.28] |
| Lower ATAC, flanks | 3,780 | +0.10 [−0.12,0.32] | +0.25 [−0.06,0.57] |
| H2AK119ub gain, center | 9,545 | +0.54 [0.31,0.76] | +0.77 [0.53,1.00] |
| Frank late-active, center | 3,859 | +0.94 [0.40,1.47] | +1.29 [0.84,1.73] |
| Coding gene body | 17,635 | −0.39 [−0.43,−0.35] | −0.36 [−0.42,−0.31] |

These intervals represent genomic variation by chromosome with the observed pools fixed. The result at lower ATAC centers does not occur at every element. Of 2,538 first selections, 1,381 give a positive difference and 1,007 a negative one, with the rest tied. Swapping the batches gives 1,445 positive and 939 negative. At H2AK119ub gain centers the corresponding numbers are 4,361 vs 3,954 and 4,461 vs 3,842 out of 9,545. The aggregate signal is much more reliable than a point estimate for any particular locus. [Ranking logic and checks](heldout.py) · [Chromosome data](results/rank_by_chr.tsv.gz).

### How much can counting noise explain?

The two forms share a total number of calls. If a read is assigned to one category, it cannot be assigned to the other. This forces a negative contribution to the product of the estimated genotype effects. The [exact counts](../counts/README.md) allow us to estimate it directly.

The table averages the product Δ5mCG × Δ5hmCG over positions, then over regions. Units are squared percentage points. The first estimate uses the same pools for both effects. The second adds the [multinomial correction](../counts/methods.md). The third measures each effect in a separate adult batch, then swaps the batches. All eight adult libraries must have at least two calls at a site here.

| Position | Loci | CpG occurrences | Same pools | Corrected | Separate batches |
|---|---:|---:|---:|---:|---:|
| H2AK119ub gain center | 15,563 | 95,394 | −12.15 | +8.31 | +8.30 |
| Lower ATAC center | 3,778 | 20,985 | +66.02 | +77.10 | +77.08 |
| Lower ATAC flanks | 3,778 | 118,890 | −60.78 | −19.14 | −19.04 |
| Coding gene body | 17,612 | 7,866,141 | −24.63 | −4.16 | −4.00 |

At H2AK119ub gain centers, the corrected minus separate estimate is +0.018 [−0.51,+0.54]. Restricting to ≥10 observations per library gives +7.43 under both calculations. Rounding, a small difference between adult releases and the inclusion of more or fewer low-depth sites do not account for this sign reversal. The correction is diagnostic. Its independence assumptions need not hold perfectly within DNA molecules or cell mixtures.

[Direct BigWig recomputation](../../reviews/dyads/README.md) · [All 19 chromosomes and coverage variants](../counts/results/site_by_chr.tsv.gz) · [Full matrix, including alternative split definitions](results/fractions_products.tsv.gz)

### Most of the agreement concerns shared neighborhoods

At all 3,782 lower ATAC centers the original disjoint-pool product is +77.41. The product of the two changes **after averaging each locus first** is already +68.04. Only +9.36 is contributed by variation around the mean inside the same element. With the same calculation across 17,635 coding bodies, −2.37 of the −3.94 product is already present at the gene level, leaving −1.57 inside genes. The different signs in the flanks and gene bodies include a large contribution from broad regional behavior. They need not imply that a gain of one form replaces the other at most individual sites.

On 17,586,817 common CpGs in 87,779 nonoverlapping 25 kb intervals, about **62% of the net negative covariance** between the two adult genotype effects lies between 25 kb intervals. In contrast, this broad component carries only 17% of the reproducible variation in their sum. As finer bins are used, positions in the same region can diverge from one another. About 46% of the variation in the sum lies within 1 kb bins, compared with 19% of the net negative covariance. This partition weights CpGs equally, has no unique resolution cutpoint and can hide cancellation between positive and negative products. [Partition and identity](methods.md) · [Scale data](results/scale_plot.tsv).

## Does starting 5hmCG matter within the same flank?

Among neighboring positions with similar control levels of total modification, the position with the greater control hydroxymethylated share often has the larger mean increase in the total. This is strongest around sites losing activity. I used the new counts and compared pairs of sites **within 200 bp of one another** in the same flank. Their measured control totals in the selection batch were between 10 and 90%, differed by no more than five points, and their hydroxymethylated shares differed by at least 20 points. The other adult batch supplied the measured response.

| Flanks | Test batch 1, loci | Extra total gain [95% chromosome interval] | Test batch 2, loci | Extra total gain [95% chromosome interval] |
|---|---:|---:|---:|---:|
| Lower ATAC | 1,662 | +2.50 [1.60,3.39] | 1,752 | +1.13 [0.43,1.82] |
| Lower H3K27ac | 3,132 | +2.09 [1.51,2.67] | 3,335 | +1.48 [0.93,2.02] |
| H2AK119ub gain | 5,905 | +1.17 [0.81,1.52] | 6,249 | +0.86 [0.48,1.23] |
| Frank late activity | 2,639 | +1.67 [1.02,2.31] | 2,821 | +1.25 [0.63,1.86] |
| Frank early activity | 2,483 | +0.16 [−0.22,0.54] | 2,558 | +0.18 [−0.34,0.70] |
| Higher ATAC | 4,068 | +0.02 [−0.48,0.52] | 4,271 | +0.32 [−0.15,0.79] |
| RING1B gain | 386 | −0.10 [−1.15,0.95] | 412 | −0.01 [−1.26,1.24] |

The two columns have different selected positions. In four additional arrangements that use one evaluation pair from each batch, ATAC losses give a mean difference of +1.37 (range +0.46 to +1.96). Held-out control totals differ by −0.22 point, and the control 5hmCG levels differ by +6.53 points. The difference is similar when restricting the more hydroxymethylated position to lie closer to the center (+1.51) or farther away (+1.44), or requiring similar P12 control chemistry (+1.73). It falls to +0.64 for pairs no more than 50 bp apart and rises to +3.53 beyond 500 bp. These other configurations differ in membership and the degree of separation in 5hmCG. Distance itself cannot be assigned the difference. A genomic interval spanning zero in some of the thinner comparisons limits the precision of any local claim.

This was an exploratory follow-up to the [composition calculations](relative.md). I checked the actual input rows in an [independent implementation](../../reviews/dyads/check_neighbors.py). Sequence, earlier activation, normal turnover, occupation by different cell types, and position relative to a regulatory element could all contribute. The result is a prediction about the response of nearby genomic positions. It does not establish that 5hmCG recruits a methyltransferase or that a single altered reaction accounts for both changes.

[All pair definitions and placements](results/nearby_summary.tsv.gz) · [Support per comparison](results/nearby_support.tsv.gz) · [Full split estimates](results/nearby_splits.tsv.gz) · [Site-level input check](../../reviews/dyads/neighbors.tsv)
