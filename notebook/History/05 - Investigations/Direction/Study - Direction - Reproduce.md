<!-- investigations/direction/reproduce.md -->
# Directional measurement and how to repeat it

[Biological results](README.md) · [Mature-cell comparisons](mixture.md) · [Chronology](predictions.md) · [Review](../../reviews/direction/assessment.md).

Use the [private environment](../../code/activate.sh) and a fresh working root for a clean run. All new measurements are derived from already existing mouse datasets. Do not run two writers in one stage. Resume uses checksum-validated products under `work/retained/direction`. The current EC2 generation has product receipts connected to source and implementation hashes. If changing code or rebuilding other phases, inspect source identity and start a new stage in a clean destination. An old hash is not evidence that a regenerated object failed scientifically.

## Inputs

1. [Common DNA and activity windows](../acquisition/reproduce.md) with all primary and external matrices. Include [annotation](../acquisition/annotation.py), panels, [He primary sources](../acquisition/results/TAB_files.tsv), mm9 lift and [all lab counts](../counts/methods.md). [The pilot](../../results/core/wgbs_samples.tsv) uses all four WGBS coverage files prepared by Bismark. Mouse order in the arrays is 3139, 3200, 3201, 3391. Biological pairs for comparisons are 3139 with 3391 and 3200 with 3201. Both of the same pair participated in the corresponding adult evoC batch. [Evidence](../cohorts/README.md).
2. [Substrate score calculation](../sequence/reproduce.md) through the 4,096 contexts and exact mm9/MM10 matches. The common 16-pool grid has 18,698,728 positions. The main directional comparison uses its 1,019,291 CpGs inside the 131,550 windows that passed either age-direction criterion in any assignment and the extra artifact exclusions. Of these 1,018,876 have identical 8-mers under reciprocal transfer. [Counts and file hashes](results/common.tsv). All assigned CGs use the coordinate of the reference plus-strand C. This assigns a CpG only once if it straddles a region boundary. Intervals are zero-based and end-exclusive on mm10.
3. [Nanopore study](../nanopore/README.md) through the 4 individual library count matrices, reciprocal alignment checks and age-subset manifest. [Exact source details](../nanopore/inputs.md). Two technical preparations from CBM2 and two from CBM3. Use all four depth thresholds separately, requiring ≥5 valid calls per strand in each. Also require ≥2 otherwise eligible CpGs per 500 bp window here. The study identified 785,495 qualifying CpGs in the two age tails. For the age-specific nanopore check run the original match calculation first.
4. [Single-nucleus atlas](../composition/methods.md) through individual per-cell Parquet files and the 12 classes aggregated by half, including the HDF5 and reference files. The [cell assignments](../composition/results/reference_manifest.tsv) are held fixed.
5. For the separate cortical genetic check, [Li et al.](https://doi.org/10.7554/eLife.66909) using [the verified allC inputs](../ring_dna/results/li_counts.tsv), relevant program and its original dyad grids in the [experimental references study](../valleys/methods.md). These are additional reference samples, not inputs to the Bap1 pilot contrast.

## Direct strand recovery

[Strands.py](strands.py) checks the original Bismark integer and percentage columns. Forward and complementary observations are at one-based coordinates j+1 and j+2, where j is the zero-based plus C. Flip the two assignments where a reciprocally mapped segment changes orientation. Recombining each pair of strands must reproduce the earlier dyad sums **exactly**, at every retained position and for every source file. Unobserved positions remain missing. Separate per-sample archives with integer counts are under `work/retained/direction`. [He WGBS](results/counts_WGBS.tsv) · [He TAB](results/counts_TAB.tsv) · [Pilot](results/counts_pilot.tsv). The CpG grid and 8-mer reference are inherited from the earlier studies.

~~~bash
source research/code/activate.sh
d="$RESEARCH/investigations/direction"
mkdir -p "$WORK/retained/direction" "$d/results" "$d/figures"
for study in WGBS TAB pilot
do
    "$PY" -u "$d/strands.py" "$study"
done
"$PY" -u "$d/panel.py"
"$PY" -u "$d/atlas.py"
"$PY" -u "$d/atlas_orientation.py"
~~~

[WGBS job](../../logs/ori_control_status.tsv) · [TAB](../../logs/ori_tab_status.tsv) · [Pilot](../../logs/ori_pilot_status.tsv) · [Panel](../../logs/ori_sites_status.tsv) · [Cell extraction](../../logs/ori_atlas_status.tsv) · [Cell comparison](../../logs/ori_atlas_measure.log). The [panel](panel.py) joins the exact target coordinates to the independent strand information. [Atlas.py](atlas.py) recovers plus and minus observations by subtracting one base from complementary-strand records and verifies every collapsed total against the historical HDF5 arrays. [Same-cell comparison](atlas_orientation.py) averages the observed strand differences across eligible position-by-nucleus pairs. The aggregate comparison instead pools calls across nuclei in the class and retains positions with both directions, whether or not the measurements come from one nucleus. Nuclei from a common source and positions from the same nucleus are dependent. Inference by chromosome holds these samples and their site coverage fixed.

## Whole-tissue estimates

Normalize one oriented score over the uniform set of 4,096 possible 8-mers. For an interstrand preference subtract the reverse-complement score from the forward score. Do not rescale that difference. The two measures in the main orientation tests are the log DNMT3A activity from [Gao et al.](https://doi.org/10.1038/s41467-020-17109-4) and a log relative TET1 and TET2 M-substrate oxidation score from [Adam et al.](https://doi.org/10.1038/s42003-022-03033-4). See [numerical checks and specificity limits](../sequence/methods.md). In the primary tabulation, the score gap is ≥1 SD in DNMT3A and ≥0.5 in the oxidation score in absolute value. Orient toward higher DNMT3A. `both` favors the same strand and `opposed` different strands. `TMstrong` alone uses higher oxidation preference as the reference. `shift` computes the same joint condition as `both` but using the flanks 21 bp away. It is an imperfect negative control because sequence is spatially correlated.

[Paired.py](paired.py) compares modification on the favored side minus the other. The default test in He requires both strands in the evaluated mouse, at least three pooled observations for each of WGBS and TAB in its age mate, and exact reference agreement. Match groups on the oriented 8-mer and the age mate's pooled T and H levels in ten-point bins. The two measurements from different assays can yield H > T. Never clip. Within each occupied bin assign both groups the smaller of their counts spread evenly over their observations. `raw` uses the eligible data before that weighting. The nanopore analysis matches the mean of the other animal's two strand fractions. Each reported animal estimate averages overlapping screens. For each chromosome omission the match is recomputed. Intervals use a t multiplier with 18 degrees of freedom times the jackknife standard error. They do not control the project-wide search, assess biological replication or estimate unknown technical bias.

~~~bash
"$PY" "$d/check_pair.py" table
for series in nano WGBS TAB pilot
do
    "$PY" -u "$d/paired.py" "$series"
done
"$PY" "$d/check_pair.py" nano
"$PY" "$d/same_sites.py" check
"$PY" "$d/same_sites.py" WGBS
"$PY" "$d/same_sites.py" TAB
"$PY" "$d/channels.py"
"$PY" "$d/discordant.py" test
for series in granule WGBS nano TAB
do
    "$PY" -u "$d/discordant.py" "$series"
done
~~~

[Independent matching check](../../logs/direction_match_check.log) · [Nanopore](../../logs/ori_nano_pair_status.tsv) · [WGBS](../../logs/ori_wgbs_pair_status.tsv) · [TAB](../../logs/ori_tab_pair_status.tsv) · [Pilot](../../logs/ori_pilot_comparison.log) · [Nanopore recalculation](../../logs/direction_nano_check.log) · [Age estimator](../../logs/orient_product_validation.log) · [Same CpGs WGBS](../../logs/ori_wgbs_common.log) · [Same CpGs TAB](../../logs/ori_tab_common.log) · [All three technologies](../../logs/ori_channels.log).

[Same_sites.py](same_sites.py) uses at least one measurement on each side in all four mice. Form p from the fraction modified on the favored strand times the fraction unmodified on the other, q with the roles reversed. The ratio p/q represents an orientation odds ratio where positive. Use both products without per-site division. Average each within the two mice per age. The time comparison is log₂ of the sum of p(late) × q(early) divided by the sum of q(late) × p(early). A common orientation odds ratio across ages at each site, possibly different between sites, would give zero at the true probabilities. Read and animal variability and weighting by discordance opportunities can affect this statistic. [Channels.py](channels.py) requires support across WGBS and TAB channels together and records H greater than T. The WGBS minus TAB estimate is signed and unconstrained. For nanopore the corresponding quantity is exactly the classified 5mCG fraction. [Six age label exchanges](results/channel_age_exchanges.tsv) show the limited number of possible orderings.

[Discordant.py](discordant.py) compares regions after requiring the same 8-mer. For each site, p and q are as above. These are the probabilities of drawing one modified and one unmodified call by sampling one observed read on each strand. In the single-nucleus check with exactly one read on each strand they are indicators. They are not generally frequencies for the two strands of a single DNA duplex. For each motif k, form P and Q, the sums of p and q over the eligible observations for each group. Sum P(gain) Q(loss) divided by N(gain)+N(loss) over motifs and divide by the analogous sum with the roles reversed. Report its log₂. N counts observations. The alternative `MH` uses the sum of discordance weights as denominator, verified against Statsmodels' pooled odds ratio. The cross-sample method takes gains in one mouse or source half and losses in the other, then averages the two log₂ ratios after swapping roles. This is a restriction on shared ratios, independent of a simple difference in absolute mean levels. It cannot remove all assay bias or locus heterogeneity.

[Analytical check](../../logs/disco_test_part1.log) · [Granule](../../logs/disco_cells_part1.log) · [WGBS](../../logs/disco_total_part1.log) · [Nanopore](../../logs/disco_nano_part1.log) · [TAB](../../logs/disco_tab_part1.log). The initial [output column mismatch](../../logs/disco_granule_part1.log) was corrected before retaining the cellular results. The raw WGBS reader supplies a fraction while another interface supplies a percent. [An integer reconstruction check](../../logs/disco_wgbs_part1.log) caught this discrepancy before producing the WGBS orientation estimates. I corrected those two lines for the bisulfite loader. The unchanged granule branch had already completed. See [earlier versions](earlier/).

## Four pilot animals

~~~bash
"$PY" -u "$d/pilot_all.py"
"$PY" -u "$d/pilot_report.py"
"$PY" -u "$d/pilot_support.py"
"$PY" -u "$d/pilot_allocation.py"
~~~

[Full 11.84M CpG panel](../../logs/pilot_orientation_status.tsv) · [Summary](../../logs/ori_pilot_results.log) · [Matched support](../../logs/pilot_support.log) · [Discordance allocation](../../logs/pilot_allocation.log). The [first verification](../../logs/ori_pilot_report.log) tried to compare two threshold variants not evaluated by both studies. The corrected verification requires and reproduces all 40 common comparisons. The [coefficient calculations](pilot_all.py) also test a direct Statsmodels fit. [Summary code](pilot_report.py) averages the two possible P12 assignments with the **other** adult batch, then averages the two donor contrasts. The chromosome calculation omits a chromosome from both samples together. Group averages are not inverse-depth weighted.

The measured outcome is the forward-minus-reverse difference D in percentage points at one CpG, regressed on the biochemical score differences in [the pilot](README.md#the-bap1-pilot). `both_strands` uses any coverage on both sides per sample. `paired_normal` further requires coverage on both sides in all four He WGBS samples. `has_common_pair` requires both sides in both animals of a given pilot pair. `one_each` needs exactly one observation per side in a mouse. For `single_adjusted` and `exactly_one`, a location with only one measured strand contributes 2s(Y−m), with s=1 for forward and −1 for reverse, Y measured T and m the estimated genotype-specific dyad average in the other adult batch. At paired sites the mean of these two terms is D. The same set of external WGBS locations must be covered in these last two models. This estimator is sensitive to the coupling of missingness with the error in m. Reported external columns are absent for designs without the required common coverage.

[Pilot_support.py](pilot_support.py) takes mutant minus control at each **shared strand** before estimating a slope. With just one jointly represented side, center on the independently estimated difference between genotype means. `same_observed` means at least one such side, `same_one` exactly one such side (one animal may have both), `same_one_each` no more than one call on either side in either animal and at least one strand in common. This last design allows both strands in both animals. It differs from the independent review's completely disjoint one-strand sample. `naive` uses zero as the expected dyad change. The `transfer_age*` checks instead apply the two pilot masks separately to the same reference signal, using the other external age mean, 50% or the average lab level to center a single observation. These are probes of coverage selection. [Per-design support](results/pilot_shared_support.tsv).

For equilibrium odds sensitivity, obtain f and g, the measured fractions for forward and reverse, smoothed with a half call per category in the external reference. Let k = (f−g)/(f+g−2fg). At fixed orientation odds and overall level t the predicted strand difference is

    4 k t(1−t) / [1 + sqrt(1 − 4 k² t(1−t))].

I tested it on 10,000 known pairs and across the endpoints. Use the same k for both lab genotypes and let t vary by the observed genotype-specific dyad means in the other batch of lab DNA. This sensitivity requires the chosen external reference to approximate the true offsets, and uses noisy dyad levels. `common` in this analysis requires both strand measures everywhere in the four He WGBS and the primary nanopore subset.

[Pilot_allocation.py](pilot_allocation.py) estimates a logistic model for the direction of an observed discordance. Each observation contributes p and q as probabilities. The predictor columns are a constant and the A, B, TM and D1 directional differences. I cross-checked the fitted coefficients against a binomial GLM. The raw-scale decomposition uses the fraction discordant F=p+q and orientation imbalance O=(p−q)/(p+q), each formed after averaging the two weights within an observed group. The observed difference equals F × O. The change in that product is the mean of F times the change in O plus the mean of O times the change in F. No causal interpretation of either component is possible here. When sparse or empty groups prevent a comparison the [reasons are retained](results/pilot_allocation_issues.tsv). [Independent review](../../reviews/strand_audit/README.md).

## Mature-cell test and figures

~~~bash
"$PY" "$d/atlas_linear.py"
"$PY" "$d/atlas_bounds.py"
"$PY" "$d/mature.py"
"$PY" "$d/check_gain.py"
"$PY" "$d/figure_normal.py"
"$PY" "$d/figure_age.py"
"$PY" "$d/figure_pilot.py"
~~~

[Atlas slopes](../../logs/ori_atlas_slopes.log) · [Mixture bounds](../../logs/ori_mixture_bounds.log) · [Region-level contrast](../../logs/reference_gain_span.log) · [HDF5 and pilot check](../../logs/mature_control_verify.log) · [Normal figure](../../logs/direction_normal_final.log) · [Age figure](../../logs/direction_age_figure.log) · [Pilot figure](../../logs/direction_pilot_final.log). All three rendered PDFs inspected. The [mature-cell analysis](mixture.md) documents the model. Use [the acquisition exposures](../acquisition/activation.md) and [their configuration](../acquisition/readouts.py). In `window12_he7` and similar variants subtract the external level from each directly observed site, then add back the mean supported external level in the window. In `shared12` and `shared7` use only sites measured in every requested reference, with no such correction. The measurement unit of `tails_union` is a location selected for either developmental tail in any of the four assignments. These locations are not an unselected genome-wide background.

## Further data

The optional [small Expanse extraction](external_check/README.md) is separate from all operations above. Generate the target panel with `select_targets.py` and check the portable script with `test_export.py` in the same private environment. [Target generation](../../logs/direction_targets.log) · [First field-index error on the synthetic table](../../logs/direction_export_test.log) · [Successful end-to-end check](../../logs/direction_export_verify.log). No genomic measurement from these eight external EM libraries has been obtained at the time of writing. The cortical comparison uses `li_strand.py P39`, which accesses the exact same public original ALLC checksums and requires the byte hash of the historical decoded strand records as well as equality after strand collapse. [Status](../../logs/ori_li39_status.tsv).
