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
