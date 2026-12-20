<!-- investigations/regulatory_dna/replication.md -->
# How often do the chromatin calls and DNA responses recur?

**Holding out chromatin libraries preserves the difference in average DNA responses. Individual regions are less predictable.** The comparison does not require either mark or methylation to pass a statistical significance threshold. [Main study](README.md) · [Position, H2AK119ub and imaging](geography.md) · [Test plan](predictions.md).

## Independent nominations

I separated the adult chromatin experiments into collections before making **new** nominations. The earlier studies used both collections for H3K4me3 and H3K27ac. I knew the direction of those pooled comparisons. The separate RING1B pair had been used in sensitivity work.

| Assay | Smaller series, libraries per genotype | Larger series, libraries per genotype |
|---|---:|---:|
| H3K4me3 | July 2024, one | May 2025, two |
| RING1B | Earlier pair, one | Primary, three |
| H3K27ac | January 2024, one | August 2024 and April 2025, four |
| ATAC | March 2025, three | July 2025, three |

[Actual libraries and normalization totals](results/collection_samples.tsv). I split the assays separately. Each selection and the check on the opposite collection use different libraries. Ages and sex composition differ, and the sets are not matched animals across assays. A failure to repeat a call on one pair of libraries is not evidence of no change.

For each mark the change is log₂ of the ratio of mean mutant and mean control fragments per million, adding 0.25 in each group. I used high-quality fragments after removing redundant endpoint pairs, measured by their midpoints within the central kilobase. Use the same 0.5 change cutoff as before, requiring at least **three pooled fragments per included pair on average**. Repeat at ten fragments per mark, and without a depth cutoff. These are exploratory definitions. Labels defined by DNA, collection or marker overlap are maintained separately.

The first DNA selection includes 83,834 normal-gain windows. Exclude the overlap of the H3K4me3/RING1B increase (KR) and H3K27ac decrease (Ac) criteria in the library set used to nominate. In the opposite collection, count each test even if the other is also satisfied. These are frequencies of observed effects.

| Nominated set | Regions | Both increases in other collection | Acetylation decrease in other collection | T down >5 points | T up >5 points |
|---|---:|---:|---:|---:|---:|
| Smaller KR | 2,282 | 663/2,282 | 86/2,282 | 1,246/2,282 | 226/2,282 |
| Smaller Ac | 15,814 | 559/15,814 | 4,262/15,814 | 3,269/15,814 | 4,790/15,814 |
| Larger KR | 4,254 | 711/4,254 | 546/4,254 | 2,487/4,254 | 353/4,254 |
| Larger Ac | 7,127 | 210/7,127 | 4,325/7,127 | 597/7,127 | 3,757/7,127 |

T is total modified CG. These raw frequencies use the mean adult genotype difference across the two unused sex pools. The remaining windows have differences within five points of zero. Their underlying biological effect may be larger. The sets overlap across nominations. [All counts](results/replication_counts.tsv.gz) · [Numbers eligible, excluded and unclassified](results/replication_membership.tsv).

## Comparison after accounting for normal chemistry

Within the above selections I weighted the two groups to the same discrete distribution of P12 and adult control levels of T and H. This uses **measured screening values**, in bins of 10 and 5 points respectively. The pre-existing main comparison used more precise calibration and additional balancing. The designs answer slightly different questions. The following average uses four control assignments with common chromosome omissions. The first two columns give control T, the latter columns give adult effects and the direct contrast, in points.

| Nominating set | Adult control KR | Adult control Ac | KR effect | Ac effect | KR minus Ac |
|---|---:|---:|---:|---:|---:|
| Smaller | 60.48 | 60.81 | −8.25 | +2.32 | **−10.56** [−11.31,−9.82] |
| Larger | 65.64 | 65.68 | −8.12 | +4.96 | **−13.08** [−13.66,−12.49] |
| Original pooled criteria | 63.56 | 63.62 | −9.59 | +5.43 | **−15.02** [−15.71,−14.33] |

When the smaller set nominates, mean log₂ differences in the larger set are +0.82 for H3K4me3, +0.35 for RING1B and +0.28 for H3K27ac in KR, versus +0.05, +0.04 and −0.31 in Ac. Going in reverse gives +0.43, +0.19 and +0.33 in KR versus −0.23, −0.02 and −0.67 in Ac. These held-out means align with the group definitions despite limited repetition of **both** individual threshold calls. The groups differ in chromatin activation as well as the two marks used to identify them.

* Without the minimum count rule, the two DNA contrasts are −6.49 and −12.45. At ten fragments they are −18.35 and −14.06. The smaller nomination then selects just 261 KR regions in the first screen. Marker reliability and the comparison population both change.
* Among windows overlapping an adult H2AK119ub gain peak and no loss peak, the same three-fragment rule gives −14.55 [−15.95,−13.15] and −17.28 [−18.51,−16.05]. [A closer comparison](geography.md) also balances local quantitative H2AK119ub on the main marker selection.
* Separately, with common control bin weights for all four K4/RING indicator combinations and leaving acetylation unrestricted, I tested whether the deficit for both increases exceeds the sum of their separate associations. The direct contrast (both − K4 alone − RING alone + neither) is −0.75 [−1.54,0.04] with the smaller selection, −1.45 [−2.14,−0.76] with the larger selection and −1.53 [−2.11,−0.96] for the original rule. There is modest additional information in the combination, not evidence for molecular cooperation.
* Among **all 1,478,795 eligible windows**, the same two arms give −6.20 and −6.62. They give −2.87 and −3.56 in the stable group, −14.57 and −18.90 in normal losses. The pooled rule gives −8.77 [−9.06,−8.48], −5.01 [−5.23,−4.80] and −19.07 [−20.21,−17.93] respectively. This assessment does not require being in any age tail. Different ranges and control states contribute to these differences. It is not a direct test of a direction-specific mechanism.

[All estimates and genomic intervals](results/replication.tsv.gz) · [Every screen](results/replication_assignments.tsv.gz) · [Other markers and adjustment](results/gain_quadratic_others_effects.tsv.gz). For example, H3K27ac decrease even without a K4 or RING increase gives +7.07 points [6.54,7.59] versus the corresponding sites without the decrease under the calibrated model. The contrast falls to +1.79 [1.32,2.27] under broader adjustment on the common subset.

## Verification and reproduction

[split_markers.py](split_markers.py) reads the verified per-library 250 bp counts. For all 19 autosomes it reconstructs the primary signal, control signal and counts from the original analysis and checks collection-level contrasts before creating the [held-out matrices](results/collection_sources.tsv). [replication.py](replication.py) verifies the pooled criteria and original unadjusted effects against earlier output. Within each common stratum the mass is the minimum group count. A row's weight divides that mass equally over its group. All arms get the same weighted stratum distribution. The one-Mb templates use common geography instead of control DNA. The pooled case itself has no held-out experiment, so its self-agreement columns are tautological. The pooled definition excludes the extra RING pair.

~~~bash
source research/code/activate.sh
d="$RESEARCH/investigations/regulatory_dna"
"$PY" -u "$d/split_markers.py"
"$PY" -u "$d/replication.py"
"$PY" -u "$d/figure.py"
~~~

Use the [original matched study inputs](methods.md) and the [independent window pair assignments](../../reviews/match_audit/methods.md) for the last command. The figure rechecks all 32 joint-direction and order counts directly from the earlier window table. [Marker counts](../../logs/chrom_collections_part1.log) · [Comparisons](../../logs/chrom_groups_part1.log) · [Figure checks](../../logs/regulatory_plot_space.log).
