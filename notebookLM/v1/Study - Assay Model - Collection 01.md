# Study - Assay Model - Overview

<!-- investigations/assay_model/README.md -->
# The early gene count is sensitive to the model for variation between pools

**Coordinate note.** This study holds the laboratory intervals fixed. A [separate recount on corrected input spans](../../reviews/final/coordinates/README.md) gives 1,179 instead of 1,178 early 5mCG gene calls by edgeR. The added call is a decrease. The variance conclusion is unchanged.

**I would retain the direction of the early CG result and revisit the number of affected genes.** The P12 data have four DNA pools per genotype. The laboratory's software estimates genotype effects by summing observations over sites within each library. Its default significance test fixes variance at the binomial value. Differences between pools exceed this prediction, especially across large gene bodies. A model that borrows information across loci about the variability of the pools calls 1,178 of 20,098 autosomal gene intervals for 5mCG, compared with 4,974 using the same regions and the original model. Of those 1,178, 1,073 have lower 5mCG in mutants. These results support an early directional effect. They do not set an upper bound of 1,178 on the true number of affected loci.

![Dispersion, sensitivity and the adult signal](figures/dispersion.png)

[Vector figure](figures/dispersion.pdf) · [Plotting code](power_figure.py) · [Methods and commands](methods.md) · [Original question](plan.md) · [Matched sample identities](../cohorts/README.md)

## Reconstructing the calculation

I used the earlier [release reconstruction](../spatial/legacy.py), [P12 count matrices](../../code/core/pack_counts.py) and the Python source in the official modality 1.0.0 wheel. The archived run records name 1.0.0 for the analysis toolkit. That is different from the upstream pipeline version. The recorded commands include sex at P12 and at adult H2AK119ub peaks. The adult gene analysis includes sex and batch. My pool-level adult models in this first comparison include sex and batch in both annotations. The [count study](../counts/plan.md) compares the two specifications. None passes the overdispersion option. The [published method](https://software-docs.biomodal.com/projects/modality/en/latest/cli_tools.html) describes grouping counts, logistic regression, a Wald test and Benjamini–Hochberg adjustment. I checked the source for this release and the actual numeric results.

On the 19 autosomes the count reconstruction matched the reported number of sites, mean coverage and both unrounded effect sizes for **20,098/20,098 P12 genes and 31,561/31,561 P12 peak records**. After recalculating the multiple-testing adjustment on the same autosomal tests, an independent logistic implementation exactly reproduced the four sets of calls at q < .05. The [gene log](../../logs/model_default_P12genes.log) and [peak log](../../logs/model_default_P12peaks.log) show small numerical differences in test statistics. The gene body with the most extreme residual difference in the 5mCG test differs by 0.061 in absolute z-score magnitude. [Verification by chromosome](results/P12_agreement.tsv) · [Counts by gene](results/P12_genes_counts.tsv.gz) · [Counts by peak](results/P12_peaks_counts.tsv.gz).

## A diagnostic result within genotype

At genes with fewer than 50 qualifying CpGs, the median Pearson dispersion across P12 pools is 1.12 for 5mCG. It is 3.25 across the 1,873 genes with at least 1,000 CpGs. The corresponding estimates for 5hmCG are 0.83 and 2.61. The fixed binomial analysis assumes 1. Estimated dispersion also varies considerably within each of these groups. Real heterogeneity between mice, technical differences, incomplete modeling of sex or maturation, local correlations, and several CpG calls from one DNA molecule could contribute. Pooling three animals supplies one measurement. The number of cytosine calls improves its precision but cannot measure the biological variation independently.

In an additional diagnostic I split the two P12 pools of each sex and true genotype across two artificial groups. All eight possible splits, up to reversing the labels, contain one male control, one female control, one male mutant and one female mutant on each side. I adjusted for true genotype and sex. **The fixed model calls 197–1,636 genes for 5mCG and 19–187 for 5hmCG across these splits.** The arcsine-transformed library model calls none for either form. The raw fraction model calls at most one. The two diagnostic splits chosen by label order for the paired count method yield zero calls each. An artificial grouping can capture a real source of technical or biological variation. Its call count is not a direct estimate of the false discovery rate of the genotype comparison. See the [P12 dispersion and diagnostic comparisons](results/P12_genes_published_dispersion.tsv) and [pool models](results/P12_genes_exact_summary.tsv).

## What survives?

All entries use autosomal interval records and a separate q < .05 cutoff for each modification. All methods use the same laboratory samples. Adult pool analyses here use the archived regional fractions rounded to 0.001. The adult baseline column uses the saved p-values, with q-values recalculated over autosomes.

| Region and modification | Binomial | Scaled Wald | edgeR quasi-likelihood | Transformed pool fractions | Raw pool fractions |
|---|---:|---:|---:|---:|---:|
| P12 genes, 5mCG | 4,974 | 2,134 | 1,178 | 1,053 | 884 |
| P12 genes, 5hmCG | 2,726 | 1,434 | 1,106 | 878 | 344 |
| P12 H2AK119ub windows, 5mCG | 690 | 238 | 64 | 8 | 0 |
| P12 H2AK119ub windows, 5hmCG | 0 | 0 | 1 | 0 | 0 |
| Adult genes, 5mCG | 10,568 | pending counts | pending counts | 8,353 | 8,061 |
| Adult genes, 5hmCG | 11,166 | pending counts | pending counts | 10,351 | 9,531 |
| Adult H2AK119ub peaks, 5mCG | 15,876 | pending counts | pending counts | 11,458 | 10,615 |
| Adult H2AK119ub peaks, 5hmCG | 9,145 | pending counts | pending counts | 6,530 | 5,139 |

The 5mCG and 5hmCG changes at P12 still favor opposite directions. Among intervals called for both, 1,384/1,566 have less 5mCG and more 5hmCG with the original approach. The corresponding counts are 277/312 using edgeR and 251/278 using transformed pool fractions. In adults the opposite pattern holds in 6,505/8,237 and 5,521/6,665 intervals for the original analysis and transformed pool fractions. Those summaries condition on different sets of genes. [Tracking the same genes](../progression/predictions.md) gives additional information.

[P12 call counts and effect sizes](results/P12_exact_tested.tsv) · [P12 joint signs](results/P12_exact_both.tsv) · [Adult sensitivity](results/adult_rounded_tested.tsv) · [Adult joint signs](results/adult_rounded_both.tsv) · [Rounding check at P12](results/P12_rounded_tested.tsv).

## The adult H2AK119ub association is less sensitive than the absolute probability of a call

The following rows describe increased 5mCG among 16,471 autosomal H2AK119ub gain intervals versus 19,085 intervals below the H2AK119ub statistical cutoff. Intervals with H2AK119ub loss form a separate group. The historical [3.115 odds ratio](../spatial/legacy/legacy_odds.tsv) uses all of the originally eligible regions. Here, the first three rows restrict the multiple-testing family to the autosomes. The last row counts every positive estimate of the original mean difference, including small or imprecise estimates.

| Comparison | At H2AK119ub gains | Below the H2AK119ub cutoff | Difference in percentage points | Odds ratio |
|---|---:|---:|---:|---:|
| Binomial q < .05 | 5,922/16,471 (36.0%) | 2,924/19,085 (15.3%) | 20.6 [19.2, 22.3] | 3.10 [2.88, 3.37] |
| Transformed pool fractions q < .05 | 4,645/16,471 (28.2%) | 2,252/19,085 (11.8%) | 16.4 [15.2, 17.9] | 2.94 [2.71, 3.22] |
| Raw pool fractions q < .05 | 4,402/16,471 (26.7%) | 2,020/19,085 (10.6%) | 16.1 [15.0, 17.5] | 3.08 [2.85, 3.36] |
| Any positive estimate | 10,781/16,471 (65.5%) | 8,592/19,085 (45.0%) | 20.4 [18.6, 22.2] | 2.31 [2.14, 2.50] |

[All gain and loss comparisons](results/adult_rounded_enrichment.tsv) include the count denominators and chromosome bootstrap intervals. These 95% intervals reflect resampling genomic locations. They condition on the libraries and the fitted calls. The comparison is reassuring for the direction of the adult enrichment. It cautions against assigning a fixed fraction of the biology to this relationship. The early comparison is weaker. In [P12 peak windows](results/P12_exact_enrichment.tsv), 1,103/2,214 gains and 12,947/29,120 comparison windows have any positive 5mCG estimate. Only 50/2,214 and 245/29,120 pass the original autosomal significance threshold for an increase, falling to 13/2,214 and 23/29,120 with edgeR. The early and adult windows differ.

My recommendation is to report the unthresholded changes and between-library variation, retain the historical test as a reproducibility reference, and add an explicitly overdispersed analysis for counts of affected loci. I would not infer that genes appearing in just one method are unchanged. The [matched-gene and timing analysis](../progression/) is a way to ask what does generalize.

## Update with the actual adult counts

The [follow-up](../counts/README.md) separates the effect of batch adjustment from that of the model. On the new counts the original sex-only adult peak model reproduces all classifications for both forms. Adult gene differences from the earlier release are small. [Identity check](../counts/versions.md). The count models change the number of peaks called without erasing the adult enrichment. See [the full comparison](../counts/results/enrichment.tsv) and the [definition of each outcome](../counts/methods.md).


---

# Study - Assay Model - Methods

<!-- investigations/assay_model/methods.md -->
# Methods for the pool variation study

[Results](README.md) · [Plan](plan.md) · [Sample design](../cohorts/README.md) · [Gene and peak releases](../spatial/legacy/) · [Age comparisons](../progression/predictions.md)

## Which implementation?

I used the copies in the release records for [P12 genes](../spatial/legacy/P12_genes_commands.json), [P12 H2AK119ub regions](../spatial/legacy/P12_peaks_commands.json), [adult genes](../spatial/legacy/adult_genes_commands.json) and [adult H2AK119ub regions](../spatial/legacy/adult_peaks_commands.json). These record the commands. The corresponding modality_metadata JSON files report toolkit version 1.0.0. The P12 experiments used the duet 1.6.0 upstream pipeline and the adult experiments 1.5.0. The DMR commands used control then mutant, minimum depth 10, strand merging, sex for both P12 comparisons and the adult peak analysis, and sex plus batch for adult genes. The adult pool-level sensitivity in this report includes sex and batch for both annotation sets, so its peak comparison with the release varies adjustment as well as variance treatment. The [count study](../counts/plan.md) separates the two choices. They omit the statistical test and overdispersion options.

I inspected the source in `modality-1.0.0-py3-none-any.whl`, SHA-256 `40ff6a1c7e3dcdab192502053585fbb9c6f9a9e46a2e1ebb718fdb7fb25ef96c`. The [installation page](https://software-docs.biomodal.com/projects/modality/en/latest/installation.html) identifies the index. The wheel remains under work/downloads/modality on EC2. No installation of the package or redistribution is necessary to run the independent calculations.

* `modality/interface/cli/dmr_cli.py` lines 75–113 call the control workflow and pass the test options. `modality/interface/cli/click_inputs.py` lines 264–291 specify the flag for overdispersion and default Wald test.
* `modality/core/contig_dataset.py` lines 1029–1032, 1591–1673 and `modality/application/dmr_workflow.py` lines 110–121, 302–306 describe genomic endpoints and the default requirement of mean read coverage ≥10 **across libraries** at each retained cytosine position. The criterion differs from requiring 10 reads in every library.
* `modality/core/dmr_services/dmr_model_input.py` and `dmr_model_runner.py` separate the count of the modification of interest from the remaining cytosine calls. The reported effect size subtracts the mean of the control library fractions from the corresponding mutant mean. The software tests a separate quantity, the genotype coefficient in a grouped binomial logistic regression including supplied covariates.
* `modality/core/dmr_services/block_apply.py` lines 89–109, 130–178 and 204–259 document the optimizer, extra dispersion and Wald test. For the test only, the code adds one success and one failure to each pool. The optional overdispersion calculation uses the Pearson sum of squares divided by the residual degrees of freedom and bounded below at 1. The default uses 1. `dmr_models.py` lines 67–93 use Benjamini–Hochberg adjustment.

## Input recovery and verification

The [schema comparison](results/P12_chr19_schema.tsv) checked alternatives on 672 chromosome 19 gene records. The unique exact match used the first cytosine of the CpG in zero-based coordinates, the archived intervals exactly as written, an exclusive right endpoint and mean cytosine coverage ≥10. The denominator is num_modC + num_C. This includes undifferentiated modified cytosine. It excludes other aligned calls included in num_total. [Full reconstruction](aggregate.py) used the same convention at genes and H2AK119ub windows and checked 380 intervals without prefix sums. At both types of intervals the largest absolute error in either historical effect is <6 × 10⁻¹³ on a fractional scale. The comparison used 20,098 and 31,561 autosomal interval records, removing exact duplicate source rows according to the [earlier code](../spatial/legacy.py). It does not collapse different intervals carrying one symbol. Nor does it perform additional Cre filtering in the initial reproduction. See the clean subset columns for the sensitivity to the [artifact exclusions](../../code/core/README.md).

The implementation of standard grouped logistic regression in [binomial.py](binomial.py) uses vectorized iterative reweighted least squares. It has a convergence check and a finite linear predictor bound. The two-pseudocount model had interior solutions for every P12 autosomal test. A separate [statsmodels GLM fit](results/P12_genes_published_statsmodels.tsv) on 256 rows per modification, repeated for [peaks](results/P12_peaks_published_statsmodels.tsv), checked the coefficient, standard error and Pearson dispersion. I inverted the archived one-degree-of-freedom p-values and compared the magnitudes of z-scores. The software release uses L-BFGS-B with a different convergence criterion. The differences have no effect on the q < .05 classifications in this matched P12 comparison.

The [first gene](../../logs/model_wald_P12genes.log) and [first peak](../../logs/model_wald_P12peaks.log) tests initially omitted the pseudocounts. The discrepancies were larger in the peak results. I traced them to the two added counts and reran all four tests, retaining the earlier analyses at revision c54d049. Files with `_published_` in their name refer to my independent reconstruction of the software's count convention. Files that omit that marker in the corresponding Wald and dispersion outputs use unsmoothed counts. The inference method in both versions uses an intercept for every region, with genotype and sex as covariates at P12. My comparison does not assert that every software result can be exactly regenerated from a different implementation.

## Statistical alternatives

1. In the scaled Wald calculation, each interval has an estimated Pearson dispersion, bounded below by 1. I kept a normal reference distribution for the scaled statistic. I also evaluated a more conservative t reference with 5 residual degrees of freedom. The latter gives no P12 genes at q < .05. With four libraries per genotype this method can have very low power. The principal point of the other approaches is to borrow strength across regions.
2. [Pool models](pool_models.R) use limma 3.62.1. They test one observation per library, on either the untransformed percentage point scale or the arcsine square root of its fraction. The latter reduces the effect of the dependence of fraction variance on baseline. The robust empirical Bayes variance trend uses log₁₀(number of retained CpGs). No region receives additional observations from adding sites. Within a family I retain one comparison per genomic record and assign p = 1 to records without estimable residual variance. These transformations have different estimands. The original mean differences remain the descriptive changes. Deeper coverage, baseline heterogeneity and differences in within-region sampling can still matter.
3. For exact counts I used edgeR 4.4.0 `modelMatrixMeth` with interleaved counts of the modification and all remaining C calls. The design contains a separate effect for each library and the covariate terms acting on the measured state within each library. Equal offsets within a pair cancel. This follows the paired-count principle in [Chen et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC5747346/). My extension uses regional data, a robust quasi-likelihood fit and the version 4 dispersion and degrees-of-freedom procedure. A large gene can combine sites of many different baseline states, which is a limitation of any simple regional count model. Rows with all successes or all failures remain in the testing family at p = 1. Coefficients describe log₂ odds, not percentage points. The supporting [method paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC5747346/) illustrates CpG-level inference. The choice of model here is a sensitivity analysis.
4. All methods use one autosomal testing family per stage, modification and annotation type. The fixed release comparison recalculates BH on the same rows. Original BH values including other chromosomes are also retained. `_tested.tsv` gives direction by fitted coefficient where available. For the historical analysis it uses reported mean differences. `_both.tsv` gives the two raw mean signs within joint calls. Pseudo-assignments are diagnostic and do not supply biological replication. The P12 labels are balanced within every actual genotype-by-sex stratum. The adult diagnostic labels are orthogonal to each main effect but lack within-stratum replication. For the adult sensitivity, I also repeated the pool analysis at P12 using the rounded values and compared it with the unrounded version. P12 transformed 5mCG on these two inputs yielded 1,063 versus 1,053 calls, and 833 versus 878 for 5hmCG.
5. [Peak enrichment](compare.py) uses 8,000 chromosome resamples with seed 88203. It keeps every eligible interval on a sampled chromosome with all associated effects. The interval is conditional on these sites, labels, fitted models and libraries. The q < .05 rule on a DMR and the q < .05 H2AK119ub rule are applied to two different assays. The comparison with H2AK119ub below cutoff is not a chemically unchanged null population.

## Reproduction

Begin with the [common data preparation](../../code/core/README.md) and the [historical interval release](../spatial/legacy.py). Run the following from the workspace. The first command after activation retrieves the exact release for source inspection. [Wheel retrieval log](../../logs/modality_wheel.log).

```bash
source research/code/activate.sh
d="$RESEARCH/investigations/assay_model"
mkdir -p "$d/results" "$d/figures" "$WORK/downloads/modality"
"$PY" -m pip download --index-url https://europe-python.pkg.dev/prj-biomodal-modality/modality-pypi/simple --no-deps --python-version 3.11 --only-binary :all: --dest "$WORK/downloads/modality" modality==1.0.0
"$PY" "$d/pilot.py"
"$PY" "$d/aggregate.py" P12
for unit in genes peaks
do
  "$PY" "$d/binomial.py" P12 "$unit" --raw-counts
  "$PY" "$d/binomial.py" P12 "$unit"
  "$MARINER/bin/Rscript" --vanilla "$d/pool_models.R" P12 "$unit" exact
  "$MARINER/bin/Rscript" --vanilla "$d/pool_models.R" P12 "$unit" rounded
  "$MARINER/bin/Rscript" --vanilla "$d/pool_models.R" adult "$unit" rounded
done
"$PY" "$d/compare.py" P12 exact
"$PY" "$d/compare.py" P12 rounded
"$PY" "$d/compare.py" adult rounded
"$PY" "$d/power_figure.py"
```

[Schema](../../logs/model_dmr_schema.log) · [Reconstruction](../../logs/model_dmr_recount.log) · [Fixed model, genes](../../logs/model_default_P12genes.log) and [peaks](../../logs/model_default_P12peaks.log) · [Pool models, genes](../../logs/model_pool_P12genes.log) and [peaks](../../logs/model_pool_P12peaks.log) · [Adult genes](../../logs/model_summary_adult_genes.log) and [peaks](../../logs/model_summary_adult_peaks.log) · [P12 rounded genes](../../logs/model_summary_P12_genes.log) and [peaks](../../logs/model_summary_P12_peaks.log) · [Direct P12 comparison](../../logs/compare_early_model.log) · [Adult comparison](../../logs/compare_rounded_adult.log) · [Final plot](../../logs/pool_plot_spacing.log). I inspected the rendered PDF, moved a legend away from the title and inspected the revised PDF. The short-term scratch copies of the P12 rows were removed [after validating](../../logs/cpg_pack_scratch.log) their compressed replacements against the original positions, values and source fractions.
