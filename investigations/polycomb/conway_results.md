<!-- investigations/polycomb/conway_results.md -->
# Does the active-site association recur in Bap1 knockout embryonic stem cells?

**The primary prediction was not supported.** At active 50 kb windows with larger H2AK119ub responses, average relative H3K27me3 increases were nearly identical in the higher and lower H3K36me2 change groups. The H3K36me2 contrast itself was weak in the checking measurements, so this result has limited power to exclude the biological association observed in cerebellum. In an exploratory intergenic comparison the inverse association is visible, but considerably smaller after accounting for H2AK119ub and the initial chromatin context.

## Comparison and measurement

[Conway et al., Molecular Cell 2021](https://doi.org/10.1016/j.molcel.2021.06.020) show intergenic redistribution of Polycomb signals and an H3K36me2 versus H3K27me3 fold-change comparison. I asked whether the **amount of H3K36me2 change** distinguishes the H3K27me3 response among independently defined WT-active windows with similar H2AK119ub responses. This extends the [cerebellar comparison](timing.md) to a different cell state and experimental system.

I used the first 14 samples of the [mouse ChIP-seq roster](results/conway_libraries.tsv), from [GSE162739](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE162739). For each of WT + empty vector and Bap1 knockout + empty vector in the E14 background, there are two H3K36me2, two H3K27me3 and two H2AK119ub measurements, plus one input. The other WT non-vector H3K27ac, H3K27me3 and H2AK119ub data enter as deposited peak indicators. The [scope was reduced](conway_plan.md#reduced-e14-comparison-before-the-first-knockout-h3k27me3-mapping) before measuring the knockout H3K27me3 profile. This leaves no quantitative assay of the H3K27ac change and no matched tests of the other clones, catalytic rescue, PRC2 cofactors or other backgrounds. All corresponding earlier intentions remain in the [original plan](conway_plan.md).

For each run I sampled sixteen stratified blocks of 125,000 paired spots, assessed the integrity of the normalized SRA archive, trimmed both mates, aligned to the unmasked mm10 reference and Release 6 fly reference, and removed ambiguous species assignments. A unique mouse fragment contributes once at its midpoint. I counted raw values on a disjoint 5 kb grid and aggregated to 50 kb on complete genomic windows outside gaps and the mm10 ENCODE v2 blacklist. Most comparisons use mouse autosomal depth. The ChIP-Rx sensitivity scales by the IP fly count and the single corresponding cell-line input. See [sampling, spike normalization and verification](conway_record.md). These are sampled reads from one study. Library labels do not establish independent deletion events or strains.

[Archive and mate checks](results/conway_ev_integrity.tsv) · [Selected blocks](results/conway_ev_ranges.tsv) · [Yield and peak agreement](results/conway_ev_qc.tsv) · [Scales](results/conway_ev_scales.tsv) · [Processing code](code/conway_align.py)

## Estimating the difference

Require a non-vector WT H3K27ac peak anywhere in the window, and no non-vector WT H3K27me3 peak. Select the larger relative H2AK119ub changes, at or above the median in these active windows on the original fourteen training autosomes. Apply that threshold to all 19 autosomes. This selection is based on measured changes and does not require a supported increase. The intergenic comparison requires no annotated gene and no non-vector WT H3K27me3 peak, with a separately calculated median.

Use log₂ ratios of KO to WT fragment rates with a half-fragment offset before normalization. Separate the upper and lower quarters of H3K36me2 change with one WT and one KO library, check for a similar difference in the other two, then reverse their roles. For each selection fit logistic overlap weights to equalize the two groups for chromosome, GC and CpG content, island, gene and promoter annotation, all three WT peak indicators and the observed H2AK119ub signals on the linear and log scales in each EV library. An assigned and a checking library can exchange roles. The comparison uses each library once with the average weights, allowing one window to receive weight in both groups.

The primary estimate compares KO and WT in log₂(high/low weighted mean H3K27me3 count). This ratio removes uniform library scales. I also compare means of log₂(CPM with a half-fragment count offset). The upper-minus-lower difference is negative if the group with the larger H3K36me2 change has a smaller relative H3K27me3 response. I use 95% delete-one-chromosome jackknife intervals conditional on the fitted weights and the observed libraries. These intervals describe how much the result changes across genomic locations. They cannot quantify uncertainty between independent knockout experiments.

[Implementation](code/conway_ev.py) · [Per-split diagnostics](results/conway_ev_50_all_assignments.tsv) · [All weights](results/conway_ev_50_all_all_weights.tsv.gz) · [Per-sample summaries](results/conway_ev_50_all_samples.tsv.gz) · [Contrasts](results/conway_ev_50_all_effects.tsv.gz) · [Unsupported fits](results/conway_ev_50_all_unsupported.tsv)

## What changed?

Of 42,941 eligible 50 kb windows, 8,648 met the WT-active criteria. The upper H2AK119ub selection left 4,285. Of 9,096 intergenic windows without WT H3K27me3 peaks, the corresponding selection left 4,525. Among the 3,195 active and 3,373 intergenic windows with weight in either H3K36me2 group, **294 contribute to both comparisons**. This is possible because the intergenic definition does not exclude acetylation peaks. The two populations have separate H2AK119ub and H3K36me2 thresholds. Genomic comparisons hold those assignments fixed.

| Comparison | WT active, higher H2AK119ub response | Intergenic, higher H2AK119ub response |
|---|---:|---:|
| H3K36me2 separation in assignment, two choices | +1.031, +1.027 | +1.273, +1.262 |
| H3K36me2 separation in checking pair | +0.083, +0.118 | +0.135, +0.133 |
| Correlation between H3K36me2 changes, Spearman ρ | 0.129 | 0.212 |
| H3K27me3, unadjusted difference of log₂ ratios | −0.013 [−0.115, +0.088] | −0.592 [−0.667, −0.517] |
| H3K27me3, matched difference of log₂ ratios | −0.005 [−0.072, +0.062] | −0.179 [−0.255, −0.103] |
| H3K27me3, matched mean-log difference | −0.022 [−0.085, +0.040] | −0.204 [−0.270, −0.138] |
| Individual H3K27me3 log-ratio differences | −0.019, +0.009 | −0.209, −0.149 |

The direct answer to whether these matched log-ratio contrasts differ is **+0.174 [0.111, 0.236]** for active minus intergenic in common chromosome omissions. The mean-log difference of contrasts is +0.182 [0.123, 0.240]. The two groups have different sequence and chromatin distributions and different reliability of the selecting measurement. The interaction is descriptive. It cannot be attributed to gene annotation, WT activity or a particular regulatory mechanism alone.

The model also matches the measured H2AK119ub change on the mean-log scale to numerical precision. Adding the two input profiles changes the primary estimate to −0.007 and the intergenic result to −0.180. Further matching the remaining WT H3K36me2 measurement gives +0.004 and −0.125. That last calculation reuses a control from the nominal verification pair, so it cannot provide an independent check of H3K36me2 selection. Without any H2AK119ub criteria or covariates, across all 8,648 WT-active windows the result is +0.002 [−0.087, +0.090]. Requiring both calibrated H2AK119ub changes to be positive selects 8,586 WT-active windows and gives −0.020 [−0.102, +0.061].

[Direct contrast, components and changes in scale](results/conway_ev_joint_checks.tsv) · [Omissions](results/conway_ev_joint_omissions.tsv) · [Membership](results/conway_ev_joint_membership.tsv) · [Independent R code](code/conway_ev_compare.R) · [Run](logs/ev_joint_verified.log)

## Why an additive result differs

With ChIP-Rx calibration the mean within-group log₂ H3K27me3 responses in the matched active windows are **+1.673** in the higher H3K36me2 group and **+1.678** in the lower group. Using only autosomal depth they are +1.154 and +1.159. Either way the relative difference is −0.005. The absolute scale of a group increase depends on calibration. Across the genome the two H3K27me3 IP mouse-to-fly log₂ ratios increase by +0.148 and +0.271. Subtracting the corresponding shared input change of −0.308 gives +0.456 and +0.579. For H3K36me2 the corresponding calibrated changes are +0.088 and −0.075. The two H2AK119ub changes are +1.431 and +1.714. Each input here is shared between the IP replicates of one cell line.

The higher H3K36me2 active group starts at **6.37** calibrated H3K27me3 units, versus **7.13** for the lower group. The knockout values are 20.02 versus 22.40. Subtracting the additive changes gives −1.61 [−2.80, −0.42]. A common growth factor on two different starting levels could itself produce such a difference. For each nominal replicate, group change is WT signal multiplied by its proportional increase. The difference of changes splits exactly into the WT signal difference times mean proportional increase, and the proportional-increase difference times mean WT signal. Averaging the two decompositions gives −1.64 [−2.49, −0.80] from starting levels and +0.03 [−0.92, +0.99] from differential growth. This accounts for the apparent disagreement between additive and relative results in the same data.

At the matched intergenic windows, calibrated responses are +0.396 versus +0.575 while autosomal depth gives −0.123 versus +0.056. Here the difference in additive changes is −1.13 [−1.85, −0.41], with components +0.22 from starting levels and −1.35 from different proportional growth. Report relative response differences separately from any conclusion about global redistribution. The absolute sign of a weak within-group effect is not secure to calibration.

[Genome calibration](results/conway_ev_spike.tsv) · [Full count summaries](results/conway_ev_levels.tsv) · [Genotype changes in each group](results/conway_ev_group_effects.tsv) · [Individual library signals](results/conway_ev_group_libraries.tsv.gz) · [Calibrated decomposition](results/conway_ev_joint_checks.tsv)

## How common is a positive response?

A positive value below is a positive mean log₂ fold estimate across the two ChIP-Rx pairs, with a half-fragment count offset. This table describes directions without formal differential peak calls. I leave a window unresolved when either pair has zero total signal in the two conditions. Counts include every window with nonzero weight. Frequencies use the actual fitted weights. Because the two assignments are averaged, 431 active and 375 intergenic windows receive weight in both groups.

| Selection | Higher H3K36me2, positive / total | Lower H3K36me2, positive / total | Weighted positive difference in percentage points [95% chromosome interval] | Weighted frequency ratio |
|---|---:|---:|---:|---:|
| Active | 1,750/1,800 (weighted 97.3%) | 1,807/1,826 (98.8%) | −1.53 [−2.45, −0.49] | 0.985 [0.975, 0.995] |
| Intergenic | 1,028/1,846 (62.9%) | 1,519/1,902 (71.6%) | −8.68 [−12.11, −5.34] | 0.879 [0.831, 0.925] |

In the active groups there are 46 and 15 negative estimates and four unresolved comparisons in each. The individual positive fractions show a small difference even with broadly similar average relative increases. In the intergenic groups there are 813 and 376 negative estimates and five and seven unresolved. With autosomal depth alone the positive frequencies differ considerably, especially at the intergenic sites (554/1,846 and 1,091/1,902, weighted 36.1% and 46.8%). These intervals resample whole chromosomes 3,000 times with the library values and assigned weights held fixed. [All counts, denominators and intervals](results/conway_ev_group_events.tsv) · [Procedure](code/conway_arm_response.py)

## Measurement sensitivities and verification

| Same conditional question | Matched active estimate | Matched intergenic estimate |
|---|---:|---:|
| 25 kb | +0.022 [−0.036, +0.080] | −0.177 [−0.244, −0.109] |
| 50 kb, distinct endpoints only | −0.015 [−0.084, +0.054] | −0.186 [−0.265, −0.108] |
| 100 kb | −0.039 [−0.127, +0.049] | −0.229 [−0.327, −0.131] |

Changing width also changes window membership, sequence covariates and the number of reads. The active result stays near zero after exchanging the two knockout H3K36me2 replicates between pairs (−0.012 [−0.093, +0.069]). Selecting by H3K36me2 differences **within** the WT pair gives −0.061 [−0.136, +0.013] and within the KO pair +0.010 [−0.054, +0.074]. These two controls detect some possible technical explanations and have limited precision.

The read trimmer identified a telomeric repeat as a second-read adapter in all four H2AK119ub libraries. The fraction of reads with any adapter trimming ranged from 0.99% to 1.98% in those samples. Excluding terminal regions and windows within 1 kb of paired canonical telomeric repeats retains 4,169/4,285 active and 4,445/4,525 intergenic windows. The original weights renormalized in the retained windows give −0.007 and −0.185. This diagnostic does not recover truncated individual reads or rule out all sequence effects. [Trim summaries](results/conway_ev_trim.tsv) · [Support](results/conway_ev_mask_support.tsv) · [Sensitivity](results/conway_ev_mask_effects.tsv) · [Adapter methods](conway_plan.md#trimming-check-at-0259-utc-before-response-estimates)

All 28 million selected pairs over 14 libraries passed the archive and selection checks. Of those, 27,256,091 survived trimming, and 20,161,788 contributed one autosomal mouse midpoint. The smallest retained fly count was 3,123. Every independently recounted 50 kb window matched the 5 kb sums (42,941 × 14). A separate R calculation recovered the four assignment checks and 60 main estimates and intervals to within 8 × 10⁻¹³. No reduced fit was excluded for inadequate support. The larger alternative sequencing plan was not undertaken. There is no inference here about the other knockout clones or rescue and cofactor genotypes.

[Read verification](logs/ev_source_check_14.log) · [Final profile](logs/esc_full_step_123.log) · [Collection stop](logs/esc_full_step_124.log) · [Direct recount](results/conway_ev_50kb_counts.tsv.gz) · [Library checks](results/conway_ev_50kb_validation.tsv) · [Assignment checks](results/conway_ev_assignment_verification.tsv) · [Effect checks](results/conway_ev_effect_verification.tsv) · [R execution](logs/ev_independent_14.log) · [25 kb](results/conway_ev_25_all_effects.tsv.gz) · [Distinct](results/conway_ev_50_distinct_effects.tsv.gz) · [100 kb](results/conway_ev_100_all_effects.tsv.gz)

