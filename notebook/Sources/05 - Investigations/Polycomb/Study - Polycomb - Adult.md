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

