# Study - Progression - Age

<!-- investigations/progression/age.md -->
# How far does the normal age trajectory explain the adult genotype difference?

**The proportion of modified CG present as 5hmCG follows an attenuated version of a normal developmental pattern. The sum follows it much less closely.** This is particularly clear in fixed 25 kb regions. An effect in the younger cohort also contributes to prediction, especially among long genes. These estimates describe variation across genomic positions. They cannot translate the mutant phenotype into days of developmental delay.

![Normal trajectory and held-out prediction](figures/normal_and_early.png)

[Vector figure](figures/normal_and_early.pdf) · [Points in A and B](results/split_bands.tsv) · [Models in C and D](results/holdout_accuracy.tsv) · [Experimental design](methods.md) · [Same-gene study](README.md)

## Direction at individual locations and across the genome

At the 17,635 adequately covered coding bodies, the mean mutant-minus-control 5mCG effect goes from −0.496 points early to +0.686 in adults. The 5hmCG means are +0.128 and −0.896. **Even with this change of sign, the early and late genotype effects are positively ordered** across genes (Spearman .194 and .289 respectively). Greater 5hmCG increases at P12 tend to predict *higher* adult genotype differences in 5hmCG. That may mean an increase or a smaller loss. The same rank relation for 5hmCG is .376 across 87,779 fixed 25 kb regions and .612 at 1,511 long genes. In the latter set, 717 genes go from positive to negative, 435 are negative at both ages, 346 are positive at both and only 13 go from negative to positive. Signs include small and uncertain estimates. [Thresholds, regions and all directions](results/directions.tsv.gz) · [Distribution summaries](results/summary.tsv.gz).

One reason an early relative increase can be followed by a late relative decrease is that the change in controls differs from the change in mutants. Both can have gained absolute 5hmCG as they matured. Two timepoints establish neither when each effect arose nor whether the trajectory is monotone. An age-wide shift in measurement accuracy is also possible. Neither ranking nor an opposition to maturation identifies the molecular mechanism.

## The shared-control problem

The lab asked how mutant adult − control adult compares with control adult − control P12. One control observation enters with opposite signs. I divided the adult libraries by batch, each containing one male pool and one female pool per genotype. I calculated the control age contrast from one adult batch and the response from the other. The two colors in the top panels swap these roles. P12 controls define the younger endpoint. The y-axis shows mean changes among successive 5% groups of regions. This removes the simplest source of negative covariance from reusing the same adult control.

A parallel [projection analysis](geometry.py) uses opposite halves at both stages, averaging across all 16 ways to divide P12 into sex-balanced sets within genotype. For quantities X and Y, the cross-product is the mean of X₁Y₂ and X₂Y₁, summed across regions. Slope equals this cross-product divided by the cross-product of X with itself (X₁X₂). The table centers each regional vector across loci before taking the products. It asks how variation in the genotype difference follows variation in the control age contrast, allowing a common offset. The aligned fraction is the squared cross-product divided by the product of both cross-powers. This is a correction for independent error across the halves under a shared-effect model. Where little signal is reproducible, such ratios can be unstable or outside conventional correlation limits. Use held-out prediction to judge what they imply for real measurements.

| Genomic unit | Outcome | Adult effect per +1 point of control age change | Fraction of reproducible centered variation aligned |
|---|---|---:|---:|
| 17,635 coding bodies | 5mCG | −.223 [−.230, −.216] | .519 |
| 17,635 coding bodies | 5hmCG | −.177 [−.184, −.170] | .447 |
| 17,635 coding bodies | Sum | −.178 [−.193, −.162] | .221 |
| 16,658 coding bodies | 5hmCG share | −.200 [−.207, −.193] | .567 |
| 87,779 fixed 25 kb regions | 5mCG | −.202 [−.212, −.191] | .408 |
| 87,779 fixed 25 kb regions | 5hmCG | −.159 [−.167, −.151] | .357 |
| 87,779 fixed 25 kb regions | Sum | −.042 [−.057, −.026] | .011 |
| 87,611 fixed 25 kb regions | 5hmCG share | −.180 [−.188, −.173] | .465 |

[All estimates](results/projection.tsv.gz) · [Chromosome omissions](results/omissions.tsv.gz) · [Individual library scores](results/pooled_scores.tsv.gz). The 95% intervals remove one chromosome at a time with the animals fixed. They can be narrow despite few biological replicates. The comparison populations differ. A gene can be several orders of magnitude longer than another and its local marks may differ. An unweighted analysis of coding genes samples the genome differently from nonoverlapping 25 kb regions. Across the same 1,511 long-gene set the aligned fraction for the sum is .056. The corresponding share comparison uses 1,510 genes and gives .434.

## What does a model trained in one adult batch predict in the other?

Each model of adult mutant minus control was learned using one adult batch on 18 chromosomes. The test outcomes come entirely from the other adult batch on the withheld chromosome. All autosomes take this role once. I compare the mean squared error with the variance across the full held-out locations in each batch. Q² = 1 − squared error / total squared deviation from the observed mean. An estimate below zero means the model did worse than that constant benchmark. For each batch I average the Q² values over the P12 splits, rather than scoring the mean of the predictions. These splits are not independent observations. The 16 splits per batch are alternative divisions of the same eight P12 measurements.

The simplest model predicts an intercept plus a fixed multiple of the control age contrast. A second uses only the P12 mutant-control difference. A third uses both, keeping separate P12 controls for the two terms. Its target is still the opposite adult batch. I also tested adult control levels alone and both control ages separately. These models include two quantities to allow dependence on the underlying composition. For 5hmCG, I also give 5mCG. For the sum I give 5hmCG. For the share I give the sum. The last model also uses both P12 genotype differences, computed with the P12 controls excluded from the control-level predictors. [Implementation](holdout.py) · [Coefficients](results/holdout_coefficients.tsv) · [Gains by comparison](results/holdout_increments.tsv).

| Predicted quantity | Control age contrast | P12 genotype | Both contrasts | Adult control levels | Both control ages | Both ages + early effects |
|---|---:|---:|---:|---:|---:|---:|
| 25 kb, share | .395 | .071 | .459 | .292 | .462 | .502 |
| 25 kb, sum | .003 | .065 | .081 | .069 | .084 | .162 |
| Coding genes, share | .428 | .009 | .453 | .309 | .482 | .498 |
| Coding genes, sum | .164 | .027 | .194 | .060 | .206 | .241 |
| Other long genes, share | .393 | .248 | .533 | .354 | .444 | .553 |
| Other long genes, sum | .034 | .141 | .213 | .081 | .099 | .314 |

The values average the two test batches. For the 25 kb share, age alone predicted .415 in batch 1 and .375 in batch 2. For the sum the corresponding scores were .008 and −.002. The plots suggested curvature for both outcomes. A [post hoc spline](curvature.py) increased the mean age-only Q² to .440 for share and .052 for sum. Combined modification has a detectable nonlinear trend toward more gain at sites that normally lose it. That trend does not capture most of the adult differences. [Curve comparison](results/curve_summary.tsv) · [All splits](results/nonlinear.tsv).

These analyses use primary observations unchanged, so a predictor in training can share a control with its training outcome. Such coupling affects the fitted slopes. The held-out outcome does not share its control with the predicted value. The cross-product table separately tests the direction without that shared sample. The P12 information is observed with different precision across genomic units, particularly at short genes. Differences in Q² need not reflect a different biology at every scale.

## Could a batch difference or uniform measurement error create the pattern?

There are real shifts between the adult batches. The observed adult 5hmCG difference averaged −1.03 points in one batch and −0.77 in the other across genes. The corresponding numbers at 25 kb are −0.44 and −0.26. Replacing the training outcome with the difference between the two adult controls’ batch means gives poor prediction. For example, the affine baseline model fitted to that between-batch contrast gives mean Q² −.399 for the adult gene-body share, compared with +.309 when fitted to genotype. Neither this result nor agreement between batches rules out a calibration problem tied to genotype. [All control fits, including the opposite sign](results/holdout_controls.tsv).

[An error-transfer calculation](calibration.py) asks what size shift to expect if the reported methylated lambda, unmethylated pUC19 and short hydroxymethylated oligo error rates transferred unchanged to the tissue. I removed the known junction contribution to the adult negative control using the [read-level work](../assay_qc/README.md). Both a fixed age-specific mixture and a simple response-matrix inversion were examined. The latter retains out-of-range estimates as diagnostics. It does not supply calibrated tissue measurements. At P12 the control metrics suggest a +0.046 point apparent 5hmCG difference across genes versus +0.128 observed. This is a meaningful limitation for the small early mean. In adults they predict +0.027 versus −0.896 points observed. The predicted across-gene standard deviations of .013 and .007 are small relative to the observed .421 and 1.361, respectively. Across P12 gene effects the rank correlation before and after this sensitivity is .999. [Rates](results/calibration_rates.tsv) · [All summaries](results/calibration.tsv.gz) · [Library diagnostics](results/calibration_sample.tsv.gz).

The inferences remain conditional. Errors need not transfer from these three DNA controls to all genomic contexts. Variation in cells, neuronal maturation, library chemistry and site coverage can all create shared spatial profiles. The response to Bap1 loss cannot be attributed to a global TET or DNMT rate on this evidence. A common slowing of all developmental change would have to explain the strong differences between measures at the same loci as well as the early genotype-associated variation off the control trajectory. The direct [element trajectories](../nuclear/timing.md), [3D reference study](../architecture/README.md) and [regional contact and RNA tests](../contacts/cg_response.md) provide independent constraints on that explanation.


---

# Study - Progression - Methods

<!-- investigations/progression/methods.md -->
# Comparing early and adult CG responses

[Biological result](README.md) · [Age model](age.md) · [Recorded history](predictions.md) · [Evidence ledger](../../memory/hypotheses.md)

## Inputs and units

The [core measurements](../../code/core/README.md) use the plus-strand cytosine position of each mm10 CpG dyad. The autosomal analysis covers dyads with fractions of both forms in all 16 evoC libraries. A measured zero stays zero. Summaries in percentages use the same genomic positions in each library. The principal interval values are averages of dyad fractions giving equal weight to each position. We use a separate average of the same intervals per library to compare groups of genes. A library represents a DNA pool of three animals. The mice from different age cohorts are different animals. See [the pooling dates and cross-assay overlap](../cohorts/README.md). The estimates are descriptive contrasts at two timepoints.

For each gene the sum S is mean 5mCG plus mean 5hmCG. Some modified reads have unresolved type. S excludes them. The share is mean 5hmCG divided by S, calculated for each gene within a library and multiplied by 100. I use the share only where every library's S is at least 20%, unless an earlier comparison explicitly retains its original population. A locus can differ in the two forms at different dyads. No lifetimes, DNA oxidation rates or order of recruitment can be inferred from the ratios.

* [data.py](data.py) specifies masks and sample order. Genes are autosomal GENCODE vM25 coding bodies. The principal 17,635 have ≥20 common CpGs and avoid Cre and general artifact regions. Sensitivities include all bodies outside Cre with ≥1 site, genes by length, and bodies without any overlap with another coding gene. Removing gene overlaps does not eliminate other regional dependence.
* The grid uses 25 kb intervals from the shared [contact analysis](../contacts/code/multi25.py), filtered to the same artifact policy and ≥20 common CpGs. They are 87,779 fixed nonoverlapping windows eligible in that study. They do not cover every base. The 1,511 long genes have ≥100 kb, transcript evidence, map and reference support and exclude the three selected perturbation panels. The latter use vM10 spans trimmed to interior tiles as defined in the [long-gene study](../long_genes/reproduce.md). The 1,510 with all S ≥20% enter share comparisons.
* Peak sensitivities use original summit ±500 bp, at least four common CpGs, and the clean full-peak indicator. These are selected experimental peaks, with smaller and more heterogeneous spans than gene bodies. Some of the comparisons are conditional on genotype results in other assays. Specific peak analyses elsewhere apply their own window-based masks and thresholds.

## Same-interval transitions

I paired [the two DNA releases](../spatial/legacy/) using both genomic endpoints, chromosome and symbol, without merging solely by name. Per-release minimum q-value selection by symbol and the coordinate-level analysis are separate. Source measurements use an interval-specific set of sites and counts at each stage, and a q-value for the group effect adjusted for sex at P12 and sex and batch in adults. I retained the original q-values for reconstructing selection. The historical rule is q < .05 in each modification, with the signs determined by observed mutant minus control means.

In [reversals.py](reversals.py) the laboratory interval end must equal the vM25 exclusive end minus one to match the recovered reference. I did not shift or recalculate the original outputs. The new CpG analysis uses the full GTF span. The original start is the same as the zero-based GTF start. Effects agree imperfectly for reasons including coverage and weighting. On the shared 17,561 gene records, Spearman correlations between the original and common-grid differences are .692 for P12 5mCG, .764 for P12 5hmCG, .927 and .938 respectively in adults. [Source log](../../logs/progression_reversal_zero.log). The separate [P12 count reconstruction](../assay_model/README.md) recovers the original reported fraction differences when depths and weighting are matched exactly.

The one-pool analysis of each sign uses OLS on percentage points with genotype, sex and the adult batch indicator where relevant. For four required inequalities, I use the largest of four one-sided t-test p-values for the intersection-union null that at least one inequality fails. Each predeclared direction and minimum effect size is a separate family, BH across all 17,635 genes. The first [zero-error check](../../logs/progression_reversal.log) stopped at a few genes with zero residual variance. All also had zero effect for the affected measurement. Those rows remain in the corresponding family at p = 1 for that inequality. A failure to pass this demanding test is weak evidence for the absence of a switch. I report it to qualify gene-by-gene assertions.

## External acetylation

The Bap1 data and external studies use different groups of mice and the same reference genome at the genomic level. No animal-level correlation is tested. I used [Zhao's control ChIP data](../nuclear/results/external_marks.tsv), at days 4, 8 and 14 after labeling, and [a second reference](../polycomb/results/laas_original_files.tsv), P7 precursors and P21 granule cells from Laas et al. These samples differ in both developmental state and preparation. Zhao's d14 control is the principal independent activity reference. P20 is the nominal chronological age. Controls in their perturbation study were manipulated as part of the design.

The [signal extractor](public_grid.py) uses exact integration of the original values on the 50 bp grid after checking contiguous coverage. The [second measurement](independent.py) integrates the actual interval runs, including partial ends. It requires nonnegative and nonoverlapping records covering each full region. It independently matches 12 original queries per chromosome and track with pyBigWig. The latter procedure recovers all 287,016 shared P20 measurements from the first implementation to within 0.000002 on the original scale. Coverage is checked from the intervals because header totals in some BigWigs are implausible. All reported genes have full signal coverage. The reference values in [this table](results/independent_measurements.tsv.gz) include explicitly assigned center, promoter, whole-body and middle-body intervals. [Source metadata](results/independent_qc.tsv).

For the second ranking I use log₂(IP + .01) − log₂(input + .01) on mean gene-body values. I also use the IP or input by itself. For the primary ranking any strictly increasing transformation has the same order. The regression uses log₂(mean + .01). The middle 60% check removes one fifth of the genomic length at either end. The promoter is ±1 kb of the gene-level TSS. The surrounding control averages the two 25 kb intervals 10–35 kb outside the two ends. Overlap with other regulatory elements or genes does not establish which gene, if any, those regions regulate.

## Inference across samples and genes

* [switching.py](switching.py) assigns quintiles within each population, independently for each reference. For a tie-free set of 1,221 observations the lowest group contains 245 genes and the others 244 each. The primary historical group is chosen by P12 q-values and signs alone after the specified eligibility checks. I did not remove adult genes because the effect was small, in another direction or imprecise. The common dyad and coordinate requirements do use adult coverage. The analysis of genes without P12 joint calls uses that explicit complement. An early hit group reconstructed with the [transformed-fraction model](../assay_model/pool_models.R) is a separate definition.
* [check_switch.py](check_switch.py) calculates one mean per DNA pool per group. Adult genotype and high-minus-low contrasts use sex and batch adjusted models on the 8 library observations, 4 residual degrees of freedom. The latter first forms a difference between gene groups within each library. The [four raw differences](results/adult_quintile_pairs.tsv) are sex-by-batch matched pool contrasts. No family relation is inferred between mice. Selected P12 estimates reuse the screening data. Their intervals should not be read as calibrated post-selection inference. I also use all 16 two-pool-per-group P12 discovery splits balanced for sex, testing the remaining P12 pools separately, with three directional magnitude thresholds. These highly overlapping splits do not add independent observations.
* Chromosome intervals use a delete-one-chromosome jackknife and a t multiplier with 18 degrees of freedom on the fixed groups. They describe genomic variation with these mice held fixed. They do not measure uncertainty in which genes pass a q-value cutoff or establish that a group with no observed events has zero population risk.
* The prediction exercise holds out one chromosome at a time. Linear ridge uses features scaled on the training chromosomes, with penalty .02 times the number of training genes. The labels used for binary AUC are adult call patterns. The fitted linear scores rank the outcomes and need not lie in [0,1]. The [full manifest](results/switch_forecast.tsv) lists predictors. The [conditional models](conditional.py) also withhold each entire adult batch and add adult control levels from the other batch. The shared early measurements and gene sets constrain generalization. A genomic holdout is not an external replication of the mutation.
* RNA comparisons require a unique stable Ensembl match, chromosome and strand agreement, at least half the length of each body shared, estimated base mean ≥10 and a nonmissing effect in [the reprocessed Bap1 transcriptome](../rna/REPORT.md). Additional molecular comparisons use per-library percentile ranks of control and mutant signal among all 17,635 eligible genes. Coverage and precision vary by gene.
* The [direct verification](../../reviews/stage/README.md) separately reads the underlying inputs and checks the reported values. The opportunity for chance selection over several questions remains. In particular the 1,221-gene test was motivated by [earlier observations](predictions.md).

## Reproduction

From the workspace run the following after the [basic setup](../../code/core/README.md), [legacy comparison](../spatial/legacy.py), [RNA gene tables](../rna/REPORT.md), [region tables](../contacts/reproduce.sh), [external normal profiles](../nuclear/reproduction.md), [P12 model sensitivity](../assay_model/methods.md) and [1,511-gene analysis](../long_genes/reproduce.md). The normal Sepp results are in the [perturbation RNA study](../perturbation_rna/). The four second-study BigWigs are identified by the exact retrieval URLs and hashes in [this manifest](../polycomb/results/laas_original_files.tsv). Their retrieval code is [here](../polycomb/code/keep_laas_ac.py). Jobs do not require direct external access to the Bap1 data. See [the age analysis](age.md) for model definitions.

```bash
source research/code/activate.sh
p="$RESEARCH/investigations/progression"
mkdir -p "$p/results" "$p/figures" "$WORK/retained/progression"
"$PY" "$p/geometry.py"
"$PY" "$p/calibration.py"
"$PY" "$p/holdout.py"
"$PY" "$p/curvature.py"
"$PY" "$p/geometry_figure.py"
"$PY" "$p/reversals.py"
"$PY" "$p/public_grid.py"
"$PY" "$p/switching.py"
"$PY" "$p/independent.py"
"$PY" "$p/check_switch.py"
"$PY" "$p/conditional.py"
"$PY" "$p/activation_figure.py"
"$PY" research/reviews/stage/verify.py
```

[Projection](../../logs/progression_geometry.log) · [Calibration](../../logs/progression_calibration.log) · [Held-out estimates](../../logs/progression_holdout.log) · [Age figure revision](../../logs/progression_plot_limit.log) · [Gene signs](../../logs/progression_reversal_zero.log) · [Independent activity measurements](../../logs/progression_public_grid.log) · [Screening](../../logs/progression_switch_path.log) · [Alternative tracks](../../logs/chronology_second_study.log) · [Second study and split controls](../../logs/progression_check_switch_mask.log) · [Conditional models](../../logs/chronology_control_levels.log) · [Final acetylation figure](../../logs/progression_activation_labels.log).

A [variable name error](../../logs/progression_switch.log) stopped the first screening script. A subsequent [share warning](../../logs/progression_check_switch.log) came from computing ratios before masking zero-sum observations. I made the denominator check explicit and compared checksums after decompressing the results. [All seven tables were unchanged](../../logs/switch_outputs_identical.log). I inspected both rendered figures. I added labels to the small count categories and fixed clipping of the highest 5hmCG-share bins before inspecting the revised PDFs.
