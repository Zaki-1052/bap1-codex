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
