<!-- investigations/polycomb/position_profiles.md -->
# How much of the H3K27me3 contrast is a change in local preference?

**The higher-H3K36me2 side of a gene loses about one percentage point of its share of H3K27me3 after Bap1 deletion. This remains true when both sides have equal average shares of H3K27ac and H3K27me1 in each library.** The shift is modest compared with the change in a pooled H3K27me3 ratio. The larger pooled change depends strongly on **which genes contribute the signal**.

The share on one side is the measured chromatin density on that side divided by the sum at both positions in the same library. If the higher side has a falling share, either its amount falls relative to the other side or the other side rises more. No uniform scaling normalization is needed for this comparison. A fixed position or gene weighting then prevents the contribution of a region to the reported average from changing across libraries.

![The two sources of the pooled effect and the change in local shares](figures/redistribution.png)

[Figure PDF](figures/redistribution.pdf) · [Pooled terms](results/redistribution_plot_parts.tsv) · [Individual libraries](results/redistribution_plot_samples.tsv) · [Estimates with fixed weights](results/redistribution_plot_fixed.tsv) · [Code](code/plot_redistribution.py)

## Three ways to average a positional difference

I used two distinct sets of positions. One compares the left and right intervals flanking [4,437 active H2AK119ub gains](timing.md#the-two-sides-of-one-summit). The other compares [internal 25 kb blocks of 1,451 expressed genes](within.md) without requiring gain of H2AK119ub. Higher always denotes the side of the pair with the more positive **adult mutant-minus-control H3K36me2 difference**. Each of 36 assignments uses a different split of these measurements before selection, adjustment and checking. The four adult H3K27me3 controls and four mutants provide the outcome separately from four P12 controls and four P12 mutants.

1. **Pool the signal.** Take the log₂ ratio of the mean H3K27me3 densities on the high and low sides. Both the relative amount from each gene and the local share matter. Panels A and B of the figure separate them using the [symmetric decomposition](within.md#how-a-change-across-genes-affects-a-position-comparison). This distinction is an accounting identity and its two terms do not necessarily correspond to different biological processes.
2. **Fix the gene weights.** Average the 36 assignments in each gene, take its high-side share in each library and use the same gene weights across all libraries. Panels C and D use this definition. Where both sides of a summated interval have zero counts the share is 50%. The earlier [two-position report](within.md#how-a-change-across-genes-affects-a-position-comparison) also uses an alternative assignment for the zero-count cases. Summits have just two flanks at a given scale. Averaging orientations then taking a share gives the same answer as first taking the shares at that summit and then averaging them.
3. **Fix the weights of the actual pairs.** A long gene can have more than two eligible blocks. Different H3K36me2 assignments can select different pairs on that gene. I took the high-side fraction separately for each selected pair and sample **before** averaging assignments and genes. The difference between this and step 2 reflects the influence of the different pairs' signal totals on their contributions within one gene.

Each method addresses a different summary. The pooled log₂ ratio and the difference in percentage points have different units. All effect estimates below are mutant minus control. The library intervals use collection and sex when independently estimable. The chromosome intervals resample whole autosomes with location choices and libraries fixed. Every assignment of a given locus remains on the same chromosome. The repeated assignments do not create additional animals. These estimates follow an extensive exploratory search and are not selection-adjusted.

## What else shifts at the same positions?

In the table below, every chromatin mark is measured at the same positions and with the same fixed genomic weights, using method 2. Each entry is the percentage-point change in the weighted mean share on the higher side, with a 95% library interval. H3K27me1 has four controls and four mutants, H3K27ac five and five. The peak-centered groups overlap one another and the gene comparison. Their denominators count regions with any assignment weight.

| Position | P12 H3K27me3 | Adult H3K27me3 | Adult H3K27me1 | Adult H3K27ac |
|---|---:|---:|---:|---:|
| Flanks at 1–2 kb, 3,330 summits | −0.63 [−2.00, +0.75] | −1.91 [−2.96, −0.86] | −0.06 [−0.50, +0.38] | +0.12 [−0.07, +0.31] |
| 3–10 kb, 3,068 summits | −1.41 [−2.21, −0.61] | −2.34 [−3.78, −0.91] | −0.63 [−0.83, −0.43] | +0.33 [+0.09, +0.58] |
| 11–50 kb, 2,418 summits | −2.26 [−3.53, −0.98] | −2.80 [−4.15, −1.45] | −1.07 [−1.35, −0.79] | +0.46 [+0.23, +0.68] |
| Gene interiors, 1,451 genes | −0.59 [−0.83, −0.35] | −1.23 [−1.74, −0.73] | −0.59 [−0.82, −0.35] | +1.63 [+1.31, +1.95] |

The 95% chromosome intervals for the three acetylation flank differences include zero. Within gene interiors this interval is [+1.33, +1.96]. Different mappability, antibody recovery and normalization hinder comparisons across marks. These are relative spatial effects within an assay. They cannot be added to yield a common H3K27 residue balance. The contrast in the share of [host-strand intronic RNA](within_rna.md) was much smaller in the eligible intronic subset.

[Observed high- and low-side fractions, contrasts and robustness](results/position_marks_initial_effects.tsv) · [Libraries](results/position_marks_initial_samples.tsv.gz) · [Age contrasts](results/position_marks_initial_age.tsv) · [Implementation](code/position_marks.py)

## Does acetylation account for the H3K27me3 shift?

I applied method 3 to all 52,236 assignments of position pairs, 36 for each of 1,451 genes. This preserves the same biological observations. Compared with controls, the H3K27me3 fraction on the higher side falls by 1.05 points in adults and 0.56 points at P12. With this definition the corresponding H3K27me1 and H3K27ac changes in adult tissue are −0.53 [−0.75, −0.31] and +1.43 [+1.10, +1.76] points.

The manuscript discusses residual acetylation as a possible barrier to trimethylation. I tested whether the mean position preferences in the other two H3K27 assays suffice to explain the high-versus-low contrast. Within each original H3K36me2 assignment, I added constraints to the [position and sequence balance](within.md#region-assignment-and-checks). The two sides must have equal average raw densities, log densities and **shares of the paired density** of the indicated assay in **each actual library**. In particular, every matched library has a weighted mean share of exactly 50%, within 10⁻⁷ points. All 288 adjustments retained support. The ordering of H3K36me2 still recurs in the separate H3K36me2 verification samples, at reduced magnitude.

| Additional constraints | Verification H3K36me2 difference | Effective genes after averaging | Adult H3K27me3 share change [library interval] | Change versus original [library interval] |
|---|---:|---:|---:|---:|
| None | +0.108 | 1,368 | −1.05 [−1.53, −0.57] | Reference |
| H3K27ac | +0.091 | 1,240 | −1.00 [−1.60, −0.39] | +0.05 [−0.31, +0.41] |
| H3K27me1 | +0.099 | 1,317 | −1.19 [−1.70, −0.68] | −0.14 [−0.19, −0.09] |
| Both | +0.081 | 1,191 | −1.09 [−1.69, −0.48] | −0.04 [−0.32, +0.24] |

The last column tests the change of the estimate within the same libraries. The verification marker uses log₂(1 + normalized signal), and the two H3K27me3 columns give percentage points. After the joint adjustment, the adult H3K27me3 chromosome interval is [−1.47, −0.67]. The adult-minus-P12 difference is −0.63 [−1.23, −0.04] by library. Keeping only 51,412 pairs with measurable H3K27me3 in every library at both ages leaves 1,439 genes and gives an adult estimate of −1.04 [−1.61, −0.48]. Filtering after matching can disturb the balance. The complete measurement table retains all pairs.

I also split the H3K27me3 libraries and matched the control profiles from one half at each age on top of the two other H3K27 marks, then measured the other halves. This gives adult estimates of −0.83 [−2.08, +0.41] and −1.31 [−3.80, +1.18]. Here each comparison has only two controls and two mutants. Thus average spatial differences in H3K27ac alone seem inadequate to explain the relative H3K27me3 effect. The result cannot exclude effects within an individual region or nucleus. It could also reflect differences in transcription, nucleosome recovery or histone turnover that affect the three marks differently. Adjusting for other mutant responses does not establish which mark acts first.

[Pair-specific weights](results/pair_shares_initial_positions.tsv.gz) · [Assignment diagnostics](results/pair_shares_initial_support.tsv.gz) · [Every forced share](results/pair_shares_initial_constraints.tsv.gz) · [Results and alternatives](results/pair_shares_initial_effects.tsv) · [Library values](results/pair_shares_initial_library.tsv.gz) · [Code](code/pair_shares.py)

## How much variation remains across genes?

Under the original position and sequence balance, I averaged the actual pairs within each gene before estimating directions at that gene. Of 1,451 genes, 806 show a lower H3K27me3 share on the high side in mutants, 644 show a higher share and one has the same value. In **322** the lower share occurs in each of the three adult collections, in **194** the higher share does. The remaining 935 have mixed directions or a tie across collections. Two of the three adult H3K27me3 collections have only one control and mutant. The estimates contain substantial sampling variation.

H3K27me1 has a lower share in 801/1,451 and a higher share in 650/1,451. H3K27ac has a higher share in 889/1,451 and a lower share in 562/1,451. **Only 225/1,451 (15.5%) have all three average directions** in their own signals. The weighted frequency is 15.8% [13.9%, 17.7%] by chromosome. The largest single group is the 327/1,451 with smaller H3K27me3 share and larger shares of both H3K27ac and H3K27me1. The 322 genes with the same H3K27me3 direction in all collections and the 225 with all three mark directions are distinct criteria. This heterogeneity limits prediction of an individual gene.

[Per-gene estimates and collection splits](results/pair_shares_initial_genes.tsv.gz) · [All directions, counts and intervals](results/pair_shares_initial_frequencies.tsv) · [Execution](logs/pair_fraction_initial.log)

## Numerical validation

A [separate R implementation](code/pair_verify.R) read the H3K36 tables and original raw count tables. It reconstructed all 52,236 choices of higher and lower positions from the recorded selection-library numbers, checked the disjoint verification groups for both H3K36 marks and repeated the H3K27 share calculations using counts divided by the retained base pairs. The independent mean H3K36me2 and H3K36me3 differences were +0.10815 and −0.02179. It applied the fixed weights from the original analysis, checked the imposed 50% constraints, and obtained agreement within 2.3 × 10⁻¹³ for all 20 reported unfiltered share estimates and their library intervals. This test checked selection, calculation and estimation. It neither re-estimated the weights nor supplied new biological samples.

[Verification results](results/pair_verify_initial_out.tsv) · [All 36 assignments](results/pair_verify_initial_held.tsv) · [Execution](logs/pair_verify_initial.log)


## Does the direction hold when positions are chosen by rank?

**The size and apparent age dependence of the contrast are sensitive to how we choose the position.** In each H3K36me2 library, I compared the usual log₂(1 + normalized signal), the logarithm without an offset and the percentile of the signal. Percentiles compare all eligible internal blocks in that library before computing the genotype difference. The ordinary logarithm is insensitive to a uniform positive multiplier for that library in this within-gene comparison. The percentile is insensitive to any increasing transformation of the measured block averages. Neither change affects the H3K27me3 outcome or its library preparation.

All three methods were applied to a common set of 1,449 genes. One gene had a nonpositive H3K36me2 block in at least one library and could not be scored on the log scale without an offset. Four of the 36 assignments tied on both eligible positions of another gene after ranking. I excluded that gene after establishing its rank in the positive population. I repeated the original position and sequence fit, including the corresponding held control H3K36me2 level, within each method and assignment. Both the original and alternative comparisons use a fraction at each actual pair before averaging.

| H3K36me2 measure for choosing positions | Same pair as usual, average of 1,449 | P12 H3K27me3 share difference (pp) | Adult difference [95% library interval] | Adult minus P12 [library interval] |
|---|---:|---:|---:|---:|
| Log₂(1 + signal) | 1,449 | −0.57 | −1.05 [−1.51, −0.60] | −0.48 [−0.93, −0.03] |
| Log₂(signal) | 1,114 | −0.57 | −0.92 [−1.23, −0.61] | −0.35 [−0.67, −0.04] |
| Percentile | 964 | −0.45 | −0.31 [−0.59, −0.03] | +0.14 [−0.15, +0.42] |

The verification libraries confirmed the higher side's ordering in 72.7%, 70.6% and 72.5% of the total weighted comparisons, respectively, on each definition's own scale. Under the percentile assignment the adult share difference has a chromosome interval of [−0.68, +0.04]. The direct change of the adult estimate when using percentiles is +0.74 points [+0.55, +0.92] across libraries and [+0.44, +1.03] across chromosomes. The adult-minus-P12 contrast shifts by +0.61 points [+0.38, +0.84] across libraries. With the ordinary logarithm the adult estimate shifts only +0.13 points [−0.18, +0.44].

I also scored the higher side as one when its H3K27me3 density exceeded the lower side's, one half when tied and zero when lower. This reduces the influence of extreme imbalances at individual positions. In adults the mutant-minus-control probability differences were −1.18, −0.83 and +0.27 points, respectively. The latter has a library interval of [−0.26, +0.80]. There is little evidence for a systematic change of this ordering with age under any of the three methods. The strong adult shift in the pooled ratio and the smaller mean fraction change at these selected positions cannot be assumed to reflect a widespread switching of the more enriched position in each gene.

[Exact positions](results/position_scales_pairs.tsv.gz) · [Selected and verification differences](results/position_scales_support.tsv) · [Tied assignment diagnostics](results/position_scales_ties.tsv) · [Age, scale and measurement effects](results/position_scales_estimates.tsv) · [Individual samples](results/position_scales_samples.tsv.gz) · [Implementation](code/position_scales.py) · [Run](logs/position_scales_final.log)

