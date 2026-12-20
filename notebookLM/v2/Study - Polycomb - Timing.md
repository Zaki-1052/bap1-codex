# Study - Polycomb - Timing

<!-- investigations/polycomb/timing.md -->
# H3K36me2 marks where the H3K27me3 response diverges with age

**The side of an active H2AK119ub summit with the larger adult H3K36me2 change has a smaller H3K27me3 increase. This association is strongest when both measurements cover the same stretch of DNA.** It is present at P12 in the wider intervals and stronger in adults, including when the entire interval falls inside a single protein-coding gene. The contrast helps explain why sites with comparable H2AK119ub and acetylation changes have very different H3K27me3 responses.

A [direct assessment of the two sides at each locus](#separating-local-shares-from-changes-in-the-amount-contributed-by-each-locus) supports this positional association. The larger adult **pooled** contrast below also reflects changing contributions from different loci. Evidence that the typical position preference itself becomes stronger with age is less consistent.

This is a positional association in bulk cerebellar nuclei. The adult H3K36me2 measurement cannot tell us when that mark changed. In particular, these data do not establish that H3K36me2 fell first and released PRC2 inhibition.

![H3K36me2 and H3K27me3 changes by age and side of a summit](figures/timing_plot.png)

[PDF](figures/timing_plot.pdf) · [Figure code](code/plot_timing.py) · [Site means per library](results/timing_plot_libraries.tsv.gz) · [Left and right comparisons](results/side_plot_samples.tsv.gz) · [Underlying effects](results/side_plot_inference.tsv.gz) · [Selection history](questions.md)

## What the two ages add

The study began with an [adult comparison](README.md) at 4,752 H2AK119ub gain summits in H3K27ac peaks without control H3K27me3 peak coverage. The initial screen identified H3K36me2 and the P12 genotype effect on H3K27me3 as important variables. A subsequent [sample audit](../cohorts/README.md) supported the inclusion of the adult H3K36me2 S8 library as mutant. For the analyses here, I used all six H3K36me2 pairs in three disjoint groups of two nominal pairs each. Every group contains one male and one female pair. One group identifies higher and lower changes, one provides baseline measurements for adjustment, and the third tests whether the H3K36me2 contrast recurs. This also respects the mouse overlap between H3K36me2 and H3K36me3.

For each of the 36 possible partitions, I ranked sites by the H3K36me2 genotype difference in log₂(1 + signal) and compared the upper and lower quarters (1,188 per quarter). Overlap weights balance the local control levels and genotype differences of H2AK119ub and H3K27ac, initial accessibility, genomic covariates, chromosome and the disjoint H3K36 controls. I left P12 H3K27me3 out of this match. The average effective sample sizes per partition are 658 and 631 sites. In the reserved H3K36me2 samples, the weighted contrast is +0.455 log₂(1 + signal), smaller than in the selection samples. The same animals enter multiple partitions, so the 36 estimates are dependent. I averaged the weights before measuring H3K27me3.

For every H3K27me3 library I calculated the log₂ ratio of the weighted mean signal in the upper group to that in the lower group. Within each age, I subtracted the control average from the mutant average of these log ratios. The genotype effect in this comparison is **−0.381 [−0.567, −0.194] at P12 and −1.039 [−1.339, −0.739] in adults**. The direct adult-minus-P12 difference is **−0.658 [−0.943, −0.374]**. A second calculation treating the four groups of libraries as unpaired gives an interval of [−0.968, −0.348]. All four adult mutant-minus-control differences were more negative than all four P12 differences.

| Comparison among active sites | Sites available | P12 contrast | Adult contrast | Adult minus P12 [95% interval] |
|---|---:|---:|---:|---:|
| Main | 4,752 | −0.381 | −1.039 | −0.658 [−0.943, −0.374] |
| Include sites with control H3K27me3 peaks or missing ancillary covariates | 5,037 | −0.364 | −1.071 | −0.708 [−1.007, −0.408] |
| Remove all 54 newly covered sites | 4,698 | −0.312 | −0.886 | −0.574 [−0.832, −0.316] |
| Remove the top 5% of adult H3K27me3 increases | 4,514 | −0.267 | −0.545 | −0.278 [−0.446, −0.110] |
| At most one site per 25 kb bin | 3,943 | −0.354 | −0.922 | −0.568 [−0.827, −0.309] |
| Farther than 2 kb from a gene start and outside CpG islands | 3,152 | −0.323 | −1.004 | −0.680 [−1.000, −0.360] |
| Previously reserved chromosomes only | 845 | −0.317 | −0.949 | −0.631 [−0.814, −0.449] |

These restrictions change the population. The two rows removing the largest effects use the outcome itself. They show the influence of those extremes. The sites on five reserved chromosomes were previously used to test the joint classifier and other results. The present comparison is exploratory across all 19 chromosomes.

**Can we separate sites with similar P12 effects?** In the first P12 collection, I balanced starting H3K27me3 and its genotype contrast, on top of adult and early chromatin and baseline RNA covariates. The H3K27me3 contrast in the other P12 collection was −0.003 [−0.158, +0.153]. The adult contrast remained −0.766 [−1.070, −0.461]. With the two P12 collections reversed, estimates were −0.029 [−0.141, +0.083] and −0.772 [−1.077, −0.468]. This result separates early response magnitude from the later divergence. It does not rule out more subtle P12 differences.

[Comparison estimates](results/timing_plot_effects.tsv.gz) · [Covariate support](results/timing_support.tsv) · [All split assignments](results/timing_split.tsv.gz) · [Per-site weights](results/timing_weights.tsv.gz) · [Influence of dropping each chromosome](results/timing_plot_omissions.tsv)

### Could a change in sequencing scale explain the age comparison?

A common multiplicative factor in one H3K27me3 library cancels in the ratio. An additive background need not cancel. As an alternative, I subtracted the two weighted means within each library and divided by a reference difference within that library. The high reference is the median at 11,369 historical late H3K27me3 peak midpoints. The low reference is the median at 9,159 historical late H3K27ac peak midpoints. These ±2 kb control windows are on the original training chromosomes and avoid the 5,037 active sites under comparison. The low reference also excludes overlap with either of two late H3K27me3 sets. A common affine transformation of signal cancels from this statistic. The adult-minus-P12 contrast is −0.053 [−0.091, −0.016] of the reference difference. The biological meaning of the denominator can still change with age.

For a check insensitive to any strictly increasing signal transformation within one library, I calculated the probability that a weighted draw from the upper group has higher H3K27me3 than a weighted draw from the lower group, with ties counted half. The genotype difference is −4.63 percentage points at P12 and −8.84 in adults. The age difference is −4.21 [−5.05, −3.37] points. This limits explanations that rely on only a handful of very high H3K27me3 signals.

[Scales and estimates](results/timing_plot_scales.tsv) · [Reference sets with every value](results/timing_reference_plot.tsv.gz) · [Individual scaled estimates](results/timing_plot_scaled_libraries.tsv.gz) · [Calculation and rank check](code/age_scales.py)

## The two sides of one summit

An alternative explanation is that H3K36me2 and H3K27me3 simply distinguish different genes or chromatin environments. To test that, I divided the DNA around a single summit into left and right intervals. I retained 4,437 of the 4,752 sites with complete unmasked 1 kb tiles out to 50 kb in both directions. The tile containing the summit is tile zero. The three pairs of intervals contain tiles 1–2, 3–10 and 11–50 on either side. Base-pair distances from the exact summit differ by up to 999 bp.

For each distance and H3K36me2 partition, I took the 1,110 summits with the largest absolute right-minus-left difference in H3K36me2 genotype change. The side with the higher value can be a larger gain or a smaller loss. I weighted sites where the right side was higher against sites where the left side was higher. The resulting comparison has the same weighted average H2AK119ub and H3K27ac control levels and changes on the two sides, along with balanced initial accessibility, GC and CpG content and H3K36me2 in the separate baseline controls. The higher H3K36me2 side still has a larger change in the verification libraries. Its advantage averages +0.137, +0.174 and +0.201 log₂(1 + signal), respectively.

I then used the mean weights across splits to compare H3K27me3 on those two sides. As before, the statistic is a difference between mutant and control log₂ ratios of weighted means.

| Distance from summit tile | P12 H3K27me3 difference | Adult difference | Adult minus P12 [library interval] | Same age difference [chromosome interval] |
|---|---:|---:|---:|---:|
| 1–2 kb | −0.056 | −0.293 | −0.237 [−0.329, −0.144] | −0.237 [−0.336, −0.142] |
| 3–10 kb | −0.101 | −0.332 | −0.231 [−0.330, −0.132] | −0.231 [−0.307, −0.156] |
| 11–50 kb | −0.213 | −0.544 | −0.330 [−0.449, −0.212] | −0.330 [−0.410, −0.244] |

**The relative effect localizes to the selected interval.** With the side selected at 1–2 kb, the adult effect was −0.293 at 1–2 kb and −0.005 at 3–10 kb. The direct difference is −0.287 [−0.376, −0.199]. Selecting the side at 11–50 kb gave −0.544 there and −0.064 at 3–10 kb, a difference of −0.480 [−0.607, −0.354]. This spatial comparison leaves less room for explanations that invoke a single change affecting the whole surrounding region.

Using only 2,436 summits with nonoverlapping 101 kb neighborhoods retained the effect at all three distances. For the single-gene analysis I required the entire interval, including the summit tile, to fit within one coding gene and to overlap no other coding gene. I also balanced transcriptional direction. The eligible populations were 1,924, 1,629 and 941. The adult log₂-ratio differences were −0.225, −0.386 and −0.452. Matching on an adult H3K27me3 control subset and testing the other subset gave the same direction, with wider age intervals based on only two adult pairs.

[Assignment and validation](results/side_support.tsv.gz) · [All paired contrasts and direct differences](results/side_plot_inference.tsv.gz) · [Signal by library](results/side_plot_samples.tsv.gz) · [Re-estimated groups](results/side_refit_groups.tsv) · [Control covariates](results/side_adjusted_variables.tsv) · [Region and orientation code](code/side_response.py) · [Sensitivity code](code/side_refit.py)

### How frequently is the pattern detectable?

I chose one partition before inspecting individual agreement rates. H3K36me2 pairs 2 and 5 set the orientation, 3 and 6 provided the baseline and 1 and 4 verified the H3K36me2 direction. Thus the first two steps avoid the S8 ambiguity and the two male mice shared with the pilot DNA assays. The table counts sites with the indicated ordering using the difference in mean log₂(1 + track signal) between genotypes. The final three columns are mutually exclusive classifications based on the first two versus the last two adult H3K27me3 pairs.

| Distance | Same H3K36me2 direction in reserved pair set | Smaller adult H3K27me3 change on predicted side | Larger | Smaller in both halves | Larger in both halves | Other |
|---|---:|---:|---:|---:|---:|---:|
| 1–2 kb | 742/1,110 | 606/1,110 | 504/1,110 | 395 | 301 | 414 |
| 3–10 kb | 874/1,110 | 751/1,110 | 359/1,110 | 614 | 227 | 269 |
| 11–50 kb | 1,034/1,110 | 813/1,110 | 297/1,110 | 740 | 222 | 148 |

Across all partitions, the number with a smaller adult H3K27me3 change ranged from 598 to 626, 703 to 751 and 754 to 832 of 1,110, respectively. The examples are selected for unusually strong H3K36me2 asymmetry. After weighting, the fraction with a smaller adult change in the illustrated split was 55.9%, 62.6% and 64.6%. The short intervals in particular have many outcomes in the opposite direction or variable across halves. Comparing the proportion of weighted loci with more H3K27me3 signal on one side in mutant versus control libraries gives smaller changes than the contrast of mean signal and does not consistently grow with age. The clearest age difference concerns response magnitude.

[Example sites](results/side_plot_example.tsv.gz) · [Every partition and denominator](results/side_plot_occurrence.tsv.gz) · [Repeated assignments](results/side_plot_repeatability.tsv.gz) · [Counting code](code/side_sites.py)

## Limits and interpretation

The contrasts use four adult male libraries per genotype (P50, P61 twice and P68 in the public metadata) and four P12 libraries per genotype (three female, one male). Replicate indices denote matched collection, age and sex strata. They establish no individual or litter matching. P12 and adult animals differ, as do the distributions of sex, fragment sizes, library processing and developmental cell states. Intervals across paired genotype differences use Student t, with independent age groups and a Welch calculation for the age contrast. Chromosome intervals resample whole autosomes while keeping the fitted site weights and libraries fixed. Neither interval accounts for the prior search across features, assay choices and specifications. A site or chromosome is not an animal.

[Finogenova et al.](https://elifesciences.org/articles/61964) explain how H3K36 methylation can restrict PRC2 methylation of K27 on the same H3 molecule. [Streubel et al.](https://doi.org/10.1016/j.molcel.2018.02.027) observed H3K27me3 expansion in embryonic stem cells after loss of the H3K36me2 methyltransferase NSD1. The present positional result fits that direction. It is also consistent with H3K27me3 accumulation leading to lower H3K36me2, altered transcription changing both marks, cell-state differences, or changes in histone turnover or assay recovery. The normal granule-cell [study of H3K36 methylation](specificity.md) does not support treating the two marks as mutually exclusive across a genomic interval. The biological claim here concerns the relative distribution of H3K27me3 in these cerebellar measurement sets.

[Methods behind the broader comparison](code/age_scores.py) · [Age intervals](code/age_interaction.py) · [Sample provenance](results/public_me3.tsv) · [P12 metadata](results/raw_early_samples.tsv) · [H3K36 sample roster](../cohorts/results/k36_to_pools.tsv) · [Main synthesis](README.md)

## Does the relationship depend on the genotype assignments?

I repeated this comparison under the 240 possible H3K36me2 labelings that preserve the numbers of mutants at each sex and date of birth. Here all 12 H3K36me2 samples determine the exposure. Their pooled mean, invariant to changes of label, replaces the separate baseline measurements and H3K36me3 does not enter. This is an alternative to the sample split. At the central windows I used all 5,037 control-acetylated H2AK119ub gain summits, including those with control H3K27me3. The two-sided comparison retains the original 4,437 complete sites. Groups, thresholds and local weights were refitted each time.

The actual H3K36me2 assignment gave a central adult read-count effect of −1.126 log₂. Just two of the 240 labelings, including the true assignment, gave effects that negative. Across the 92 labelings assigning three of the true mutants to each arm the range was −0.321 to +0.321. On the two sides at 1–2, 3–10, and 11–50 kb, 2, 4, and 2 labelings respectively gave effects at least as negative as the measured adult contrast. For the adult-minus-P12 comparison the corresponding counts are 2, 5 and 15. Holding K36 grouping fixed and relabeling H3K27me3 within sex and collection strata, the actual assignments give the most negative effect of the 24 possible labelings at each age for each of the four positional contrasts. These ranks support genuine differences associated with genotype. They are conditional descriptive checks. Exchangeability under all relabelings was not established, and earlier tests influenced the choice of regions and statistic.

[Sample order and strata](results/label_libraries.tsv) · [Mapped-read ranks](results/label_map30_summary.tsv) · [All 240 changes](results/label_map30_K36.tsv) · [Original plot signals](results/label_plot_summary.tsv) · [Implementation](code/label_controls.py) · [Direct comparison at sites without a called H2AK119ub gain](cross.md)

## Separating local shares from changes in the amount contributed by each locus

[Figure with both contributions and all libraries](figures/redistribution.pdf) · [Same comparison in three types of H3K27 measurement](position_profiles.md)

A ratio of high- and low-side **means** does not isolate a within-site effect. If a group of loci contributes more signal to the low side at baseline, a subsequent gain at both sides of those loci can reduce the pooled ratio even without any change in the individual side preferences. I applied the [symmetric decomposition](within.md#how-a-change-across-genes-affects-a-position-comparison) from the separate assignment of intragenic 25 kb positions to the pairs of intervals flanking the 4,437 summits. The comparisons here use the [raw H3K27me3 fragment counts](adult.md), with the original K36me2 weights fixed.

The positional term is the change in share on the high side at each locus multiplied by that locus's average share of total signal. The amount term is the change in the locus's share of total signal multiplied by its average within-site preference. After conversion to log₂ odds, the two add to each observed paired-sample difference. I averaged the decomposition over all control-mutant combinations. For this decomposition only, if a pair of regions had no counts in a sample I took its high-side share from the other sample. I also repeated the analysis assigning one half in that case.

| Distance from summit tile | Adult pooled contrast | Within-locus part | Amount part | Adult minus P12 pooled | Within-locus part of age difference [chromosome interval] | Amount part of age difference |
|---|---:|---:|---:|---:|---:|---:|
| 1–2 kb | −0.292 | −0.132 | −0.161 | −0.238 | −0.095 [−0.173, −0.018] | −0.143 |
| 3–10 kb | −0.340 | −0.195 | −0.144 | −0.242 | −0.124 [−0.182, −0.065] | −0.118 |
| 11–50 kb | −0.549 | −0.202 | −0.346 | −0.340 | −0.085 [−0.125, −0.046] | −0.255 |

These values are log₂ contrasts. Both the relative contributions of loci and their positioning are informative. The larger age difference in the outermost range is mostly a difference between contributions of loci under this accounting. The chromosome intervals for these terms use a deletion jackknife. The comparison that follows isolates positioning without allowing the effective genomic weights to change.

### Holding genomic weights fixed

For each library I measured the fraction of each pair's total signal on the side with the larger K36me2 change. I then used the same genomic weight, averaged over all 36 H3K36me2 assignments, for that locus in every sample. For a given locus, assignments which disagree about its direction contribute oppositely. The effective sample sizes are smaller than the numbers of loci with any nonzero weighting shown in the table. A zero denominator uses a share of one half. I adjusted the genotype comparison for collection and sex where estimable. These values are **percentage points**, and a negative value means the two sides shift in favor of the lower K36me2 response.

| Distance | Loci contributing | P12 [library interval] | Adult [library interval] | Adult minus P12 [library interval] | Age difference [chromosome interval] |
|---|---:|---:|---:|---:|---:|
| 1–2 kb | 3,330 | −0.63 [−2.00, +0.75] | −1.91 [−2.96, −0.86] | −1.28 [−2.74, +0.17] | −1.28 [−2.16, −0.49] |
| 3–10 kb | 3,068 | −1.41 [−2.21, −0.61] | −2.34 [−3.78, −0.91] | −0.93 [−2.37, +0.50] | −0.93 [−1.57, −0.41] |
| 11–50 kb | 2,418 | −2.26 [−3.53, −0.98] | −2.80 [−4.15, −1.45] | −0.54 [−2.09, +1.00] | −0.54 [−1.37, +0.17] |

The adult within-site changes are clear in the full comparison. Their age differences are less precise over libraries. The 1–2 kb comparison is most sensitive to zeros. Restricting to sites with at least one observed fragment in a pair in all 16 libraries leaves 2,216 sites and gives an age difference of −1.54 [−2.89, −0.18]. At 3–10 kb it leaves 2,923 and gives −0.99 [−2.45, +0.46]. No site has to be removed at 11–50 kb.

The within-site shift is strongest where K36me2 itself was measured. With orientation selected at 3–10 kb, the adult share effect is −2.34 points in that interval, −0.87 at 1–2 kb and −0.97 at 11–50 kb. The direct differences are −1.47 [−2.86, −0.08] and −1.37 [−2.68, −0.06] over the libraries. The contrast selected at 1–2 kb is less clearly distinguishable from its 3–10 kb neighbor, −0.82 [−2.05, +0.41]. Thus a local association survives stronger control for genomic position. Neither the magnitude nor the age dependence of that component should be equated with the full pooled shift.

[Decomposition](results/side_contribution_effects.tsv) · [Fixed shares and low-depth alternatives](results/side_contribution_fixed.tsv) · [Same versus neighboring bands](results/side_redistribution_effects.tsv) · [Library values](results/side_redistribution_samples.tsv.gz) · [Decomposition code](code/side_contribution.py) · [Spatial contrasts](code/side_redistribution.py)


## Effect of measurement scale

The [scale and mapping checks](scale_check.md) retain a more negative adult age contrast in pooled signal even with percentile-based assignment of H3K36me2 sides. The size of the 11–50 kb contrast falls by about half under that change. Age differences are more uncertain for the average within-location fraction. In particular, the direction of the age contrast can change when scoring only which side has more H3K27me3. [What the average share measures](position_profiles.md)

