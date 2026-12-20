# Study - Polycomb - Adult

<!-- investigations/polycomb/adult.md -->
# What do the adult H3K27me3 reads support?

**Thousands of relative increases can coexist with little H3K27me3 compared with an established peak.** Of 4,752 active H2AK119ub gain summits outside adult control H3K27me3 peaks, 1,897 show an adult H3K27me3 gain under the principal count model. Among these, 1,685 still have a mutant signal below a reference benchmark at a separate adjusted threshold, even after allowing for counting uncertainty. Just 54 of the 4,752 have the center inside a newly called control-to-mutant H3K27me3 peak. The distinction between change and abundance is quantitative.

This is a read-level reanalysis of the same Bap1 experiments. The results use the supplied laboratory alignment reference. Its [additional sequence masking](reference_check.md) influences which positions can be measured. A matched subset under an alternative full index is evaluated separately.

## What was counted

I obtained the [eight adult original public read pairs of files](results/public_me3.tsv), required the recorded bytes and MD5 values for both mates and checked the read counts, tissue, condition and collection. The four controls and four mutants are males recorded as P68, P50, P61 and P61 in both arms. The first two samples in each genotype correspond to plotting libraries 2 and 1 respectively. The remaining two have matching indices. The [read-count versus plot checks](results/fragment_identity_adult.tsv) support this ordering. P12 has a different sex and collection distribution and different animals.

I used paired adapter removal, poly-G trimming and a 20 nt length threshold in fastp 1.0.1. Bowtie 2.5.4 mapped both mates, allowing dovetails. One proper autosomal fragment contributes its midpoint, rounding to the earlier central position for even spans. The main analysis requires MAPQ at least 30 in both mates. Keeping one fragment per pair of distinct outer endpoints is a sensitivity. Median total counts in the 4,001 bp windows of the 4,752 primary summits are 20 over the four controls and 40 over the four mutants. Among the 54 with new peaks they are 109 and 605.

All 9,132 clean H2AK119ub summits in H3K27ac-positive regions form the count-model test family, including 5,037 H2AK119ub gains, 3,560 without a significant H2AK119ub change and 535 losses. The 4,752 are a subset of the 5,037. I used negative binomial quasi-likelihood models with the number of passing autosomal fragments as the library size and a separate intercept per collection date. The primary model requires at least 15 observed fragments across eight libraries, with all 9,132 windows in the Benjamini–Hochberg denominator. The additional test for effects larger than twofold uses edgeR glmTreat with the worst-case null. These are each adjusted at 0.05. In 781 of the primary windows there is overlap with another active test window. Neighboring tests are dependent. The effects are relative to the sequencing scale and cannot establish a total amount of histone per cell.

[Raw processing](code/public_me3.py) · [Restartable alignment](code/checkpoint_me3.py) · [Driver](logs/chunk_orchestration.txt) · [All eight results and hashes](results/raw_me3_summary.tsv) · [Completion](logs/chunk_67.log) · [Sample order](results/raw_adult_samples.tsv) · [Count windows](code/fragment_quant.py) · [Principal fits and sensitivity models](code/precision_models.R) · [Summaries](code/precision_summary.py)

## The two questions give different answers

The genotype difference in counts per million has a positive sign at 4,345/4,752 sites. The depth-normalized change is positive in both pairs of library strata at 3,659 and negative in both at 176. In 1,583 all four mutant estimates exceed all four controls. In 14 all four are below all controls. These are unthresholded comparisons of fragment rates. Among 4,670 windows that enter the primary model, 4,292 have positive and 378 negative adjusted log₂ fold estimates. The 10th percentile, median and 90th percentile of those effects are +0.076, +1.009 and +2.377. The rank correlation with the plotted log₂(1 + signal) difference is 0.846.

I measured the H3K27me3 level in a separate model referenced to 11,393 midpoint windows from a historical late H3K27me3 peak set on the 14 training autosomes. In each library, the median count in that reference serves as a unit. A lower-decile benchmark from the mean normalized control counts is **0.516 of the reference median**. This is the same general approach as for the [early profiles](early.md), with the reference and its cutoff recomputed at the adult age. I used a separate empirical Bayes quasi-likelihood fit to test whether the mutant-level count differed from the count expected at that reference position in the distribution. This fit treats the calibration factors as fixed. A direct negative binomial calculation checks the numerical likelihood ratio. This is a library-relative abundance comparison. It does not place an absolute threshold on PRC2 catalytic activity.

| Quantity | All 4,752 | Joint high score, 694 | Other 4,058 | New peaks, 54 |
|---|---:|---:|---:|---:|
| Significant genotype increase | 1,897 | 478 | 1,419 | 53 |
| Significant genotype decrease | 13 | 0 | 13 | 0 |
| Supported increase above twofold | 602 | 228 | 374 | 42 |
| Mean moves from below to at least the reference cutoff | 126 | 80 | 46 | 49 |
| Mutant above the cutoff in the separate test | 81 | 53 | 28 | 49 |
| Mutant below the cutoff in the separate test | 4,444 | 574 | 3,870 | 0 |
| Mutant abundance uncertain relative to cutoff | 145 | 67 | 78 | 5 |
| Did not enter either principal fit | 82 | 0 | 82 | 0 |
| Significant increase and still below the cutoff | 1,685 | 359 | 1,326 | 0 |

The first two site groups partition the total. The last column intersects both. Moving past the reference in the observed means is a different criterion from being above the reference with statistical support. The latter requires no low control starting level. Of the 602 gains above twofold, 445 remain below the benchmark. This makes it hard to explain the many low-signal sites solely by inadequate precision. Some uncertainty remains, including the 82 low-count sites and the 145 with inconclusive level tests.

The [original joint score](README.md) uses only P12 H3K27me3 response and the initial five-pair H3K36me2 comparison. Relative frequencies for the raw adult response are 1.97 [1.82, 2.11] for significant increases, 3.56 [3.01, 4.26] for supported increases above twofold and 11.07 [7.77, 16.08] for a mutant endpoint supported above the benchmark. Intervals resample chromosomes with the selected groups and assay data fixed. They describe spatial variation. They do not include uncertainty from the prior search.

Across two fragment definitions and four library scales, 1,709 of 4,752 sites have a significant gain in every date-adjusted model and 4 have a significant loss in all eight. Requiring support above twofold in every model leaves 524. In the subset of 54 new peaks the corresponding numbers are 51 gains, no losses and 38 gains above twofold. The stable direction in most newly covered summits supports a genuine assay difference there. It does not estimate an unbiased population fraction because the peaks derive from the same libraries.

[Per-site summaries](results/raw_adult_site_map30.tsv.gz) · [Reference values](results/raw_adult_thresholds.tsv) · [Every model](results/raw_adult_change_summary.tsv) · [Endpoint and count comparisons](results/raw_adult_level_summary.tsv) · [Chromosome intervals](results/raw_adult_rates.tsv) · [Robust and unstable calls](results/raw_adult_robust_summary.tsv) · [Normalization factors](results/raw_adult_normalization.tsv) · [Execution](logs/adult_complete_results_adult.log)

## The age and position effects recur with mapped reads

![The same K36-defined regions measured in read counts at the two ages](figures/timing_raw.png)

[PDF](figures/timing_raw.pdf) · [Central measurements](results/timing_raw_libraries.tsv.gz) · [Central tests](results/timing_raw_effects.tsv.gz) · [Side tests](results/side_raw_inference.tsv.gz) · [Individual side measurements](results/side_raw_samples.tsv.gz) · [Alternative scales](results/timing_raw_scales.tsv) · [Figure code](code/plot_timing.py)

In the central contrast between upper and lower quarters of H3K36me2 change, the mapped H3K27me3 genotype effect is −0.372 log₂ at P12 and −1.023 in adults. The adult-minus-early difference is **−0.652 [−0.970, −0.333]** for the same weighted score assignments used in the [track analysis](timing.md). Estimates after restricting to one fragment per endpoint pair, or only the 120–220 bp fragments, are −0.652 and −0.571. The change in the probability that a draw weighted toward the high group exceeds one from the low group is −4.15 percentage points [−5.17, −3.12]. This alternative uses only within-library ordering.

The result also holds when accounting for the P12 H3K27me3 response. I matched on the P12 response and baseline from one collection, then measured the P12 difference in the other collection. The P12 difference is −0.003 in the first direction and −0.024 when the collections are reversed. The adult differences are −0.754 and −0.762. All comparisons use K36 grouping by disjoint samples, including the [sixth nominal pair](../cohorts/README.md). K36 itself was measured in adult mice, potentially older than the H3K27me3 collection. This comparison of different age cohorts cannot establish that an H3K36me2 change occurs before an H3K27me3 change.

| Region on each side of the same summit | P12 difference | Adult difference | Age contrast [library interval] | Age contrast [chromosome interval] |
|---|---:|---:|---:|---:|
| 1–2 kb | −0.054 | −0.292 | −0.238 [−0.348, −0.128] | −0.238 [−0.336, −0.139] |
| 3–10 kb | −0.098 | −0.340 | −0.242 [−0.353, −0.131] | −0.242 [−0.319, −0.166] |
| 11–50 kb | −0.209 | −0.549 | −0.340 [−0.460, −0.221] | −0.340 [−0.419, −0.256] |

These are log₂ ratios of weighted means. I used the same disjoint H3K36me2 assignment, baseline and verification groups as in the main [timing analysis](timing.md). The higher and lower groups are the same paired genomic locations in opposite orientations. For the 11–50 kb contrast restricted to single gene bodies, the P12 and adult estimates are −0.070 and −0.457. The age contrast is −0.387 [−0.537, −0.237] across libraries and [−0.485, −0.205] across chromosomes. At each distance the strongest separation occurs when both marks are measured in the same interval.

### Direct age comparison at individual windows

I fitted a second count model using the eight P12 libraries and eight adult libraries. It has a separate intercept per collection, a sex term within P12, mutant genotype and an additional mutant effect in adults. Adult samples are all male. Sex-by-genotype differences and sex-by-age differences cannot be disentangled from the age interaction. The interaction test requires at least 15 fragments at each age. It retains a 9,132-window multiplicity denominator.

At 3,598 of 4,670 primary windows tested, the relative H3K27me3 fold change is larger in adults than P12. At 1,072 it is smaller. In 567 the increase in genotype effect meets an adjusted threshold of 0.05, and in 20 the effect decreases. Sixty support an increase in the fold change by more than a factor of two. The median adult-minus-P12 difference is +0.550 log₂, with 10th and 90th percentiles −0.398 and +1.765. For the 54 adult peak acquisitions the direction is larger in 49 and smaller in five. The corresponding adjusted calls are 29 larger and one smaller. These sites were selected on adult H3K27me3 and cannot measure how often early responses become larger without a selection bias.

The number of supported age increases among all 4,752 varies from 567 to 738 over the six scale and endpoint choices, with 9 to 20 supported decreases. Those marginal numbers are more sensitive to global shifts than the within-library ratios in the figure. The larger genotype differences in adulthood are consistent across several measurements in the K36-selected comparison. Independent female adults or balanced cohorts processed together would strengthen the developmental interpretation.

[Age model summary](results/raw_interaction_summary.tsv) · [All age fits](results/raw_interaction.tsv.gz) · [Reference and age model code](code/precision_models.R) · [Processing log](logs/adult_complete_fit_interaction.log)

## Are low H3K27me3 endpoints an artifact of the masked genome?

**The low levels remain visible when the same paired reads are aligned against the full mm10 reference.** The historical peak set, the 4,752 active sites, and their earlier classifications stay fixed in this check. The samples overlap the original experiment. I cannot transfer the significance of a deep library to a shallower measurement.

I counted the original paired subsets of two million spots per adult library at 11,393 historical reference windows and 4,752 assay sites. The count calculation takes the earlier central base of an even-span fragment and filters on proper pairing, autosomal location and MAPQ ≥30. It agrees with all 76,032 earlier active-site counts across the two indexes and eight libraries. I estimated the lower decile of control measurements in the historical windows again for each alignment. It was 0.516 relative to the median for the original libraries, 0.501 in the matched laboratory-index subset and 0.456 in the matched full-reference subset. In the table a value of 1 is the lower-decile benchmark itself. Each position has one value averaged over the four mutants.

| Original selection | Below, all original reads | Below, 2M pairs on lab index | Below, same 2M pairs on full index | Mean on full index [95% library interval] |
|---|---:|---:|---:|---:|
| All active sites | 4,620/4,752 | 4,601/4,752 | 4,625/4,752 | 0.243 [0.196, 0.289] |
| Supported increase and low endpoint | 1,685/1,685 | 1,679/1,685 | 1,678/1,685 | 0.308 [0.249, 0.368] |
| Three-mark genes | 44/44 | 44/44 | 44/44 | 0.183 [0.121, 0.245] |
| Other gene sites | 708/716 | 704/716 | 706/716 | 0.155 [0.112, 0.197] |
| New peak | 1/54 | 2/54 | 4/54 | 1.935 [1.486, 2.385] |

“Below” here is the measured mean, without an FDR threshold. In the original experiment the separate endpoint model supported 4,444 of these low-abundance classifications. The library intervals here use a t distribution with three degrees of freedom and a fixed historical threshold. The direct shift in measured mean signal at [the 44 three-mark genes](residue.md) between the same paired reads aligned to the full and laboratory references is +0.024 [0.003, 0.044] in units of the lower decile. At the new peaks it is −0.376 [−0.528, −0.225]. Thus the reference can affect the relative scale as well as sensitivity. At 43/44 of the three-marker sites, even the individual mutant libraries all have lower signal than the benchmark on the full reference. Removing the 90 reference windows that touch any of the 9,132 active sites gives the same 44/44 by mean and 43/44 in all four libraries. No new peaks were called from the subsets.

I also refit the original two count comparisons with edgeR 4.4.0, in a separate script, with the columns reordered, a new parameterization of the date intercepts and explicit reconstruction of the historical exposure per mutant library. The two fits confirm the 9,132-window denominator, 8,971 windows above the count threshold, 4,670 in the selected subset and every categorical result. The largest discrepancy in a full-precision adjusted P value was below 4.6 × 10⁻¹⁰. This is a numerical check within the same model family.

[Per-library calibration](results/endpoint_mask_calibration.tsv) · [Individual library estimates](results/endpoint_mask_samples.tsv) · [Group estimates](results/endpoint_mask_groups.tsv) · [Per-site signals](results/endpoint_mask_sites.tsv.gz) · [Counts](results/endpoint_mask_counts.tsv.gz) · [Fits](results/endpoint_review_models.tsv) · [Calls](results/endpoint_review_groups.tsv) · [Counting code](code/endpoint_mask.py) · [R check](code/endpoint_review.R) · [Count verification](logs/paired_endpoint_audit.log) · [Model verification](logs/paired_endpoint_model.log)



---

# Study - Polycomb - Readouts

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
