<!-- investigations/polycomb/readouts.md -->
# Different RNA and DNA relationships on opposite sides of one summit

**The H3K27me3 contrast follows the position of the H3K36me2 contrast closely. The nuclear RNA and DNA comparisons depend more on the width and starting state of the surrounding region.** At 11–50 kb, the side with the larger adult H3K36me2 change loses more RNA and 5hmCG even as its H3K27me3 increases less. Balancing the starting 5mCG and 5hmCG levels in one set of DNA pools largely removes the DNA differences in the other set. The H3K27me3 contrast persists.

[Histone figure](figures/timing_plot.pdf) · [Assay definitions and sample splits](timing.md) · [One site per gene](genes.md) · [Test history](questions.md)

**CG source.** Initial comparisons use the [common grid of reported BigWig fractions](../../code/core/README.md). The [new count export](#direct-remeasurement-from-the-adult-count-export) reproduces the findings on the shared positions.

## What changes on the side with more H3K36me2 gain?

At each distance, I used the [same fixed orientation and matching weights](results/side_weights.tsv.gz) as in the H3K27me3 analysis. A positive contrast means that the corresponding genotype change was larger on the side with the higher adult H3K36me2 change. A smaller loss can also produce a positive contrast. Every split chooses 1,110 of the 4,437 summits with complete measurements of the flanking chromatin. Both sides of a summit remain together throughout. Each row in the table uses the orientation chosen at the corresponding distance. I have not treated differences in magnitude between marks with different measurement units as direct statistical contrasts.

| Side interval | H3K27me3 log₂ ratio | H2A.Z log₂ ratio | Nuclear RNA log₂(CPM + 0.25) | 5mCG (pp) | 5hmCG (pp) | Classified sum (pp) |
|---|---:|---:|---:|---:|---:|---:|
| 1–2 kb | −0.293 | +0.100 | −0.002 | −0.317 | +0.067 | −0.251 |
| 3–10 kb | −0.332 | +0.160 | −0.052 | +0.267 | −0.348 | −0.082 |
| 11–50 kb | −0.544 | +0.115 | −0.147 | +0.823 | −0.725 | +0.097 |

The 11–50 kb H2A.Z difference is +0.115 [+0.070, +0.161] by Welch interval across five adult libraries per genotype. The estimate is positive in all three [sequencing runs](../variant/README.md), although one contains only one sample per genotype. The corresponding H3K27me3 estimate is −0.544 [−0.669, −0.418] across four nominal pairs. The measurements refer to the same genomic intervals in different experiments. The H3K27me3 and H2A.Z estimates compare the log ratio of weighted mean signals in each library. The RNA estimates compare weighted means after log transformation. The classified CG sum is 5mCG plus 5hmCG at common measured CpGs, not every call in the broad modified-C category.

[H3K27me3 readouts](results/side_plot_inference.tsv.gz) · [H2A.Z by run](results/side_variant_effects.tsv) · [RNA](results/window_rna_within.tsv) · [Direct DNA measurements](results/side_dna_effects.tsv.gz) · [DNA uncertainty](results/side_dna_resampled_main.tsv.gz)

## Nuclear RNA

The earlier comparison measured RNA in surrounding 25 kb bins. To check the registration of the assays, I counted adult nuclear RNA in both the 4,001 bp selection windows and the flanking intervals. This uses 14 publicly identified libraries. The [sample list](results/window_rna_metadata.tsv) matches the [adult RNA analysis](../rna/REPORT.md). Only the genomic read location is used. A transcript can have aligned bases in several windows, and fragments overlapping a window need not originate from a regulatory element there.

The higher H3K36me2 group at the 4,001 bp sites has a **larger RNA loss**. The direct upper-minus-lower difference in mean log₂(CPM + 0.25) change is −0.205 [−0.233, −0.177] across the seven age- and sex-matched library pairs and −0.205 [−0.276, −0.138] across chromosomes. When baseline RNA from three control libraries enters the match, testing only the other four pairs gives −0.208 [−0.237, −0.178]. The difference survives comparison on the scale of mean within-library ranks (−3.1 percentile points in the basic analysis of all seven pairs). The [gene analysis](genes.md) uses a different RNA measurement and asks whether this pattern occurs at individual assigned genes.

| Distance | Adult change on higher H3K36me2 side | Change on other side | Difference [library interval] | Chromosome interval |
|---|---:|---:|---:|---:|
| 1–2 kb | −0.250 | −0.248 | −0.002 [−0.016, +0.011] | [−0.016, +0.008] |
| 3–10 kb | −0.338 | −0.286 | −0.052 [−0.068, −0.036] | [−0.068, −0.035] |
| 11–50 kb | −0.477 | −0.330 | −0.147 [−0.174, −0.120] | [−0.185, −0.107] |

The small inner estimate warrants caution. Among 8,874 inner intervals, 838 have no RNA fragment in any of the 14 libraries and 5,335 have some signal in every library. For the outer intervals these counts are 218 and 6,790. The median number of fragments across libraries is 149 per inner interval and 2,350 per outer interval. The 11–50 kb contrast remains −0.118 [−0.141, −0.094] using sites with no overlapping 101 kb neighborhoods. Restricting to the 941 complete single-gene regions gives −0.066 [−0.090, −0.043] by library but [−0.160, +0.026] by chromosome. This weakens a claim that the RNA differences necessarily occur between different parts of one gene.

When I also balanced on adult H2A.Z control level and change, the 11–50 kb RNA difference shrank from −0.147 to −0.060 [−0.083, −0.036] across libraries. The change in estimates was +0.088 [+0.055, +0.117] by chromosome resampling. The H3K27me3 contrast changed little in this comparison, from −0.544 to −0.524, a difference of +0.020 [−0.098, +0.144]. Balancing on RNA itself left a substantial H3K27me3 contrast. These adjustments condition on additional responses to Bap1 loss and change the comparison population.

I used featureCounts 2.1.1 on the adult STAR BAMs with paired fragment counting, both mates aligned, MAPQ threshold 30 and the default exclusion of multimappers. The [overlap option](https://subread.sourceforge.net/featureCounts.html) allows one fragment to contribute to every distinct region in which it has an aligned base. Repeated regions produce correlated observations. I used the effective library sizes from the [25 kb count matrix](../contacts/results/rna_bin_libraries.tsv), which assigned each counted fragment once. Direct counting from the aligned blocks with pysam agreed for all 2,114 selected library–window combinations, including high-count sites.

[Per-window counts](results/window_rna_counts.tsv.gz) · [Assignment QC](results/window_rna_qc.tsv) · [Direct checks](results/window_rna_verified.tsv.gz) · [Between-site effects](results/window_rna_between.tsv) · [Within-site effects](results/window_rna_within.tsv) · [Other matches](results/window_rna_adjusted.tsv) · [Counting code](code/window_rna.py)

## The apparent 5mCG and 5hmCG divergence depends on baseline levels

I required at least 10 common measured CGs on both sides and kept the original weights among eligible sites. The number with positive weight in any partition is larger than 1,110 because each partition chooses a different subset. After the filter, 2,676 of 3,330 sites ever selected at 1–2 kb remained, retaining 81% of the original mass. For 3–10 kb the corresponding numbers were 3,066 of 3,068, and for 11–50 kb they were 2,417 of 2,418. Both wider comparisons retained over 99% of the original mass. The same regions meet the coverage criteria across both ages and all 16 libraries.

At 11–50 kb, 5mCG rises by +4.442 versus +3.619 percentage points. The difference is +0.823 [0.511, 1.119] by chromosome resampling. In the same intervals 5hmCG changes by −2.358 versus −1.633 points, difference −0.725 [−0.980, −0.477]. The difference in their sum is +0.097 [−0.076, +0.308]. The narrower 1–2 kb estimates have chromosome intervals including zero for both types of modification and their sum. A difference in 5mCG alone could give a misleading impression of a large change in total classified CG.

The adult DNA libraries are three-animal pools. The [cohort assignment](../cohorts/README.md) places all 12 H3K36 mice in batch 2 and none in batch 1. Both DNA batches show the 11–50 kb separation. I then used only one batch's **control** 5mCG and 5hmCG values and their squares for additional matching. I estimated the DNA contrast in the other batch. This avoids using the same controls to set the weights and measure the DNA change.

| DNA measurements | Initial 5mCG contrast | After matching on other batch | Initial 5hmCG contrast | After matching on other batch |
|---|---:|---:|---:|---:|
| Batch 1 | +0.812 | +0.113 [−0.240, +0.451] | −0.717 | −0.092 [−0.360, +0.177] |
| Batch 2 | +0.833 | +0.175 [−0.185, +0.506] | −0.734 | −0.150 [−0.409, +0.098] |

The table uses chromosome intervals in percentage points. The direct reductions in the 5mCG contrasts were −0.699 [−0.834, −0.549] and −0.658 [−0.785, −0.512]. The changes in the 5hmCG contrasts were +0.624 [0.539, 0.701] and +0.584 [0.505, 0.659]. Each batch has only two libraries per genotype, so animal-level precision is limited. The H3K36me2 verification difference is still +0.188 or +0.189 with the extra matching. The H3K27me3 contrast remains −0.704 or −0.700, respectively.

At the same distance, the H3K27me3 contrast is −0.540 [−0.668, −0.411] across histone libraries even when balancing on control CG levels, normal developmental chromatin, H2A.Z, accessibility and nuclear RNA levels and changes in addition to the initial variables. Matching on many variables reduces the effective comparison populations to about 180 sites on each side of the orientation split. This analysis separates features of the genotype contrast. It does not identify DNA methyltransferases, demethylation kinetics or whether DNA changes drive the histone response.

[Direct comparisons with each baseline adjustment](results/conditional_additional.tsv.gz) · [Histone comparison](results/conditional_plot.tsv.gz) · [Site-level DNA and H2A.Z](results/side_dna_values.tsv.gz) · [Pool IDs](results/side_dna_samples.tsv) · [Balance](results/side_adjusted_variables.tsv) · [Effective sizes](results/side_adjusted_groups.tsv) · [Code](code/conditional_shift.py)

## Direct remeasurement from the adult count export

**The two opposing DNA effects survive the new export and the distinction between all modified and typed modified calls.** The [primary audit](../counts/plan.md) identified a small release difference in batch 1. I kept the old 4,752 summit locations, the two sides at all three widths around 4,437 eligible summits, and all existing H3K36me2 assignments and balancing weights fixed. Among 18,698,755 CpGs previously observed in every pool, 27 lacked coverage in at least one of the eight adult count files. I removed all 27 before quantification. One was in the 2,676,643 distinct CpGs covered by the test windows, contributing to two overlapping windows. At 10,711 of those 2,676,643, at least one adult pool differed from an earlier reported fraction by more than 0.000501, just over half a rounding unit. Recomputing directly on the older fractions reproduced all 540 estimates and intervals in the selected prior side analysis, including sensitivity thresholds. This is a processing check on corresponding data from the same cohorts.

For each CpG and pool I used `num_modC + num_C` as denominator. The numerator is `num_mC`, `num_hmC`, their sum, or `num_modC` as indicated. The excess of the last over the sum comprises calls assigned as modified with unresolved type. The four columns are contrasts of mutant minus control differences, comparing the higher versus lower H3K36me2 response side at 11–50 kb, in percentage points.

| CpG summary | 5mCG | 5hmCG | Classified sum | All modified |
|---|---:|---:|---:|---:|
| Previous fractions, restricted to shared new support | +0.823 | −0.725 | +0.097 | unavailable |
| Exact counts, equal weight per CpG | +0.823 | −0.725 | +0.097 | +0.097 |
| Exact, adult mean depth ≥10 | +0.812 | −0.726 | +0.086 | +0.086 |
| Exact, depth 5 to 80 in every adult pool | +0.811 | −0.725 | +0.086 | +0.086 |
| Counts summed over each interval before division | +0.806 | −0.734 | +0.072 | +0.071 |

With equal weight per CpG, the all-modified contrast is +0.0965 pp [−0.075, +0.307] across chromosomes and [+0.070, +0.123] across the four sex and batch strata of genotype contrasts. This distinguishes good consistency across these samples from substantial genomic variation. The unresolved contribution is −0.00088 pp [−0.0050, +0.0037] across chromosomes. The comparison uses 2,417 summits, representing 99.84% of the original weight, with at least ten observed CpGs on both sides. All modified CG increases by +2.084 pp on the higher-H3K36me2 side and +1.988 pp on its paired side.

The other-batch comparison also persists. On conditioning on batch 1 control DNA, estimates in batch 2 are +0.175 pp 5mCG, −0.150 pp 5hmCG and +0.023 pp for all modified CG. With the batches reversed the estimates are +0.113, −0.093 and +0.022 pp. The control matching still uses the originally measured profiles. These estimates test the robustness of the prior comparisons under the updated outcome definition. At the 4,001 bp central intervals, the matched joint predictor extremes from the initial five-pair analysis differ in all-modified CG by −0.426 pp [−2.546, +2.048] across chromosomes. The later six-pair H3K36me2-only matched comparison gives +0.190 pp [−0.922, +1.071]. Different contrasts and windows need not agree.

The relative shifts are small enough that allelic variation, SNP-related mapping or calling bias, differential coverage, pool composition and covariance between classifications still matter. The CpG grid is defined against the reference sequence. Requiring coverage in every sample does not establish that every animal carries the reference CpG. Depth filtering and the repeat using coverage weighting address specific sampling choices. They do not control every source of bias or identify a conversion from one chemical state to the other. Every pool is one sample.

[All estimates](results/quant_regions_summary.tsv) · [Library and chromosome intervals](results/quant_regions_effects.tsv.gz) · [Pool measurements](results/quant_regions_samples.tsv.gz) · [Coverage audit](results/quant_regions_check.tsv) · [Input hashes](results/quant_regions_inputs.tsv) · [Retained region data](results/quant_regions_retained.tsv) · [Count reconstruction](code/dna_recount.py) · [Tests](code/dna_sensitivity.py) · [62,720 tabix-position checks and 2,128 regional checks](logs/quant_recount.log) · [Old and new validation](logs/quant_sensitivity.log)

## A limited non-CG check

[Hamagami et al.](https://doi.org/10.1016/j.molcel.2023.04.001) found that H3K36me2 helps pattern neuronal non-CG methylation in mouse cortex. Their DNMT3A and H3K36me2 measurements included the early postnatal period. We have adult H3K36me2 in cerebellum. At 11–50 kb, before matching, the higher-H3K36me2 side has a greater increase in modified CA in the combined EM tracks (+0.393 pp [0.202, 0.607]). After the primary match the estimate is +0.003 [−0.200, +0.214], with changes of +0.912 and +0.910 points on the two sides. Starting chromatin and sequence matching gives +0.149. Adding H2AK119ub change gives −0.017. Adding H3K27ac change in its place gives +0.154. These are chromosome intervals for group-average tracks, without sample-level inference.

At the 4,001 bp windows the between-site high-versus-low contrast was +0.462 pp [−0.040, +0.926] for CA and +1.072 [0.174, 1.942] for CAC. The side result at 11–50 kb clearly cannot stand in for this other comparison. The pilot EM assay gives +0.027 for CA over all observed positions in the two outer intervals and −0.028 over positions common to all four animals. WGBS covers far fewer common sites. Only 698/2,418 sites with positive weight meet the common-position requirement of at least ten covered CAs per side in WGBS. The two pilots use the same two mice per genotype and include H3K36 mice 3200 and 3201. Omitting pair 1 from the H3K36me2 assignment and matching leaves the combined EM contrast at +0.005. These checks do not resolve whether DNMT3A contributes to the local phenotype.

[Non-CG source and technical limits](../noncg/README.md) · [Combined central regions](results/side_noncg_combined_centers.tsv) · [Combined flanks](results/side_noncg_combined_effects.tsv) · [Sensitivity comparisons](results/side_noncg_combined_extra_effects.tsv) · [Pilot estimates](results/side_noncg_pilot_effects.tsv) · [Assay-specific coverage](results/side_noncg_pilot_qc.tsv) · [Return to main findings](README.md)
