<!-- investigations/ring_dna/continuous.md -->
# How much information do the writer and its product add?

**At sites where RING1B was measured, a larger RING1B increase predicts a lower DNA response at a given H2AK119ub shift.** H2AK119ub has a positive association when comparing sites with similar RING1B changes. The directions recur in a separate, shallower RING1B pair with weaker estimates. The two changes add little to the total prediction after other measurements of altered chromatin and transcription have been supplied.

Those observations can coexist. A marker can identify an exceptional subset while adding very little on average over all locations. Other measured responses can carry much of the same information. Conditioning on them would be questionable if the objective were a causal effect of either protein.

## A test without the differential threshold

I included **all 16,433 tested RING1B summits** passing the sequence and common-CpG checks, including sites without a significant response in any of these assays. I used a 401 bp central window for modified CG and a 1,001 bp window for each chromatin change. I withheld complete chromosomes when estimating how genomic features predict the DNA and two chromatin responses. After removing these predictions I estimated the two residual slopes together. The modified-CG genotype effect in one batch was always evaluated with control DNA levels from the other. I then swapped the two sets.

| Marker | Outcome in batch 1, slope [95% chromosome interval] | Outcome in batch 2, slope [95% chromosome interval] |
|---|---:|---:|
| H2AK119ub with primary RING1B | +2.01 [1.40,2.63] | +2.08 [1.44,2.71] |
| Primary RING1B | −1.78 [−2.16,−1.40] | −1.80 [−2.09,−1.50] |
| H2AK119ub with earlier RING1B pair | +0.92 [0.39,1.45] | +0.96 [0.32,1.59] |
| Earlier RING1B pair | −0.30 [−0.41,−0.20] | −0.28 [−0.39,−0.18] |

Each slope gives percentage points in total modified CG per unit of the corresponding log₂ signal shift. The different signal definitions limit comparisons of magnitude. RING1B is log₂(mean raw fragment CPM + 0.25) in each genotype, using midpoint counts at MAPQ ≥30. H2AK119ub is mean log₂(1 + relative track signal) within genotype. The columns use separate adult DNA contrasts but the same chromatin data. The t intervals omit one chromosome at a time from the final slope fit, conditional on the cross-fitted predictions.

The first model uses sequence, accessibility of the DNA to the historical alignment reference, TSS and island distances, three P12 control histone marks, both ages' control 5hmCG and total modification in cores and flanks, normal granule-cell H3K27ac at five ages across two studies, and adult control H3K27ac, ATAC, H3K27me3, H3K36me2 and H2A.Z. The extra control terms in the linear split analyses use the other collection to assess starting H2AK119ub and RING1B signal. The primary fit omits those two controls, avoiding a direct algebraic link to their own changes. [All residual slopes](results/continuous_tree_slopes.tsv.gz) · [Linear and source sensitivities](results/continuous_linear_slopes.tsv.gz).

## Predicting unmeasured positions on other chromosomes

For a separate prediction test, I fit each model both with and without the two measured responses. The table gives the squared-error skill score Q², defined as one minus the held-out sum of squared errors divided by the outcome's centered sum of squares. Each observation is held out once. The baseline and extended rows use slightly different sites because of missing PC1 and RNA measurements. The two increments within each row compare the four-variable-group model to refitting without the indicated measurement. The increments cannot be added as a decomposition of variance.

| Population and covariates | State alone | Add both | Increment from RING1B given Ub | Increment from Ub given RING1B |
|---|---:|---:|---:|---:|
| RING1B summits, controls | .3264 | .3634 | .0249 | .0189 |
| RING1B summits, extended | .4315 | .4318 | .0003 | .0000 |
| All H2AK119ub summits, controls | .2659 | .2864 | .0100 | .0148 |
| All H2AK119ub summits, extended | .3750 | .3760 | −.0001 | .0005 |
| H2AK119ub gains at tested RING1B peaks, controls | .3618 | .3968 | .0216 | .0184 |
| Same group, extended | .4756 | .4809 | .0028 | .0009 |

“Extended” adds genotype effects on H3K27ac, ATAC, H3K27me3, H3K36me2, H2A.Z and H2A.Zac, the baseline and shift in Hi-C PC1, and the local and neighboring nuclear RNA profiles at 25, 100 and 500 kb. [RNA construction and overlap](../contacts/cg_response.md) · [Scores and denominators by fold assignment](results/continuous_tree_scores.tsv.gz). The broader low-penalty ridge version includes additive linear and squared features. For all RING1B sites its extended model still improves by .0084 on adding RING1B and .0013 on adding H2AK119ub. This dependence on model form cautions against interpreting the last decimal of a score. Scores are measures of genomic prediction, not estimates of the fraction of biological events caused by these changes. [All ridge tests](results/continuous_linear_scores.tsv.gz).

## Does the broad model anticipate the exceptional sites?

The extended model trained at H2AK119ub summits estimates a +10.66-point narrowing of the control Ac gap among the 469 joint gains with complete data, compared with the observed +12.01. It estimates an extra narrowing of +6.60 compared with the observed +7.53. The residual difference is +0.93 [−1.99,+3.85] over chromosomes. This forecast never used the H2AK119ub or RING1B change as predictors, nor either differential label. The same model underestimates the tendency of the joint gains to show *lower total modification overall* than points at tested RING1B peaks below cutoff. The observed difference is −4.58, predicted −3.03, residual −1.55 [−2.39,−0.72]. This comparison conditions on the same choice of peak populations and is exploratory. [Observed, predicted and residual contrasts](results/calibration.tsv) · [By DNA batch](results/calibration_splits.tsv).

## Audit

[Code and hyperparameters](continuous.py) · [Group calibration](calibration.py) · [Full reproduction](methods.md). The primary nonlinear models are histogram gradient boosting with 110 rounds, learning rate .08, maximum depth 3 and eight leaves, at least 50 training sites per leaf, L2 penalty 1, no early stopping, seed 17425. I used five folds by autosome number modulo five. I computed residuals from out-of-fold predictions for each variable separately and used joint ordinary regression with a constant for the residual slopes. These associations can reflect nonlinearities, assay errors or common omitted variables. They cannot identify the direct effect of changing one protein. The three primary RING1B pairs and the earlier single pair have different precision and potential batch effects.

For the larger linear sensitivity set I fitted scikit-learn Ridge with penalty 5 and included squared standardized terms after capping at ±5. Standardization used the fitting fold. The additional nearest-gene comparisons use uniquely keyed Ensembl mouse identifiers shared between GENCODE M25 and the [M10 Salmon release](../rna/README.md), the same chromosome and strand, an available fitted response, and a TSS within 20 kb. They do not infer an enhancer target. The extended runs require nonmissing PC1 and transcription features. [Successful ridge run](../../logs/ring_continuous_ridge.log) · [Tree log](../../logs/ring_continuous_tree_part2.log) · [Calibration](../../logs/ring_calibration.log). [The initial linear fit](../../logs/ring_continuous_linear.log) stopped when scikit-learn returned a vector for a single outcome. The corrected code reshapes it explicitly. The [first tree job](../../logs/ring_continuous_tree_status.tsv) was interrupted with status 143 and completed on its next attempt.
