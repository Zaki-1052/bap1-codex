<!-- investigations/discordance/precision.md -->
# Does H2AK119ub add information because activity is measured imprecisely?

**H2AK119ub changes carry information about the DNA well outside the accessible center, even when measured changes in acetylation and accessibility enter the comparison.** How much is specific to H2AK119ub depends on which other positions are measured. An early version of the interpretation gave too much weight to the 1–2 kb band where H2AK119ub rises most. On unseen chromosomes, the distinction between ubiquitin and the two local activity measurements is clearer farther out. An independent effect of ubiquitin on DNA remains unproven.

[Predictions and follow-up decisions](precision_plan.md) · [Original four groups](README.md) · [Regional models](regional.md) · [Code and reproduction](reproduce.md#joint-precision-and-spatial-tests)

## The same peaks without the large-change cutoffs

I retained all 13,221 eligible full control H3K27ac peaks with an ATAC center, regardless of their mutant responses. At each I used the changes in relative H2AK119ub, H3K27ac and ATAC across the full peak as predictors. I adjusted for the midpoint between genotypes for each mark, peak size, promoter and island status, nearby peaks, sequence and coverage. The question is how strongly one mark tracks the DNA after accounting for the others. Small changes in one predictor do not imply that the biological process it indicates is absent.

An imperfect activity measurement can leave a spurious role for ubiquitin as a proxy for activity. I estimated the repeatable part of each predictor from its covariance between distinct collections. Two ATAC dates, three H3K27ac dates and four H2AK119ub dates are available. I also excluded products of measurements made on the same date across marks. This is an explicit sensitivity analysis for independent collection errors. It cannot correct systematic bias or measure an unobserved age.

| Adult DNA outcome | H2AK119ub | H3K27ac | ATAC |
|---|---:|---:|---:|
| Center, ±250 bp | −0.26 [−0.84, 0.31] | −2.69 [−3.36, −2.01] | −5.17 [−6.32, −4.01] |
| 1–2 kb | +2.02 [1.62, 2.41] | −3.57 [−4.04, −3.10] | +0.06 [−0.54, 0.65] |
| 3–12.5 kb | +0.99 [0.67, 1.31] | −1.51 [−1.77, −1.24] | −0.04 [−0.52, 0.45] |
| Center minus 3–12.5 kb | −1.25 [−1.81, −0.70] | −1.18 [−1.91, −0.44] | −5.13 [−6.23, −4.03] |

These are **partial slopes**, in percentage points of total modified CG change per one log₂ unit greater relative change in a full-peak signal, with the other measurements held fixed in the model. Thus *less* acetylation predicts *more* modified CG. They differ from effects of an intervention. Each assay has its own scale and depth. Intervals reflect omission of whole chromosomes. [Source](results/activity_summary.tsv), `peak / repeat` · [All inputs and fits](results/activity_error.tsv.gz).

* Omitting one eligible collection date at a time gives center slopes from −0.38 to −0.20 for ubiquitin, and +1.86 to +2.16 at 1–2 kb. With separate control DNA at both ages for adjustment, the two adult batches give +0.12 and +0.25 at the core and +2.80 and +2.85 at 1–2 kb. This supports a small or poorly resolved contribution at the core on this scale.
* **The additional activity measurement matters.** Measuring acetylation and accessibility in each of the three bands *as well* changes the whole-peak ubiquitin slope for the center-minus-outer difference from −1.25 to +0.32 [−0.24, +0.89]. That model includes overlapping intervals and strongly correlated predictors. When using the three disjoint bands in place of the full peak for all marks, the partial correlations of each band's own ubiquitin response with its local total CG response are +.077, +.079 and +.254. On the uncorrected observations they are +.043, +.062 and +.164. **A near-zero coefficient for a full peak does not show that the center is insensitive to a local change.** [All band comparisons](results/activity_bands_summary.tsv), `local` and `separate`.

## Does the position of the chromatin measurement matter on other chromosomes?

At each of these sites, I predicted total CG change from chromatin across three disjoint bands. The DNA outcome in each adult batch used baseline control DNA in the other batch. A model trained on one set of autosomes predicted the other autosomes. I compared predictors within the band containing the DNA measurement to the **same assays in both other bands together**. This more demanding comparison asks how much knowing the location helps. A peak that is wide enough can cover more than one band, so the location test excludes the full-peak predictors. Each comparison retains mean mark levels. The table uses the model with early and adult companion marks.

| Change in fraction of variance predicted on held chromosomes | Core | 1–2 kb | 3–12.5 kb |
|---|---:|---:|---:|
| H3K27ac and ATAC, same band over other two, batch 1 | .0274 | .0201 | .0195 |
| H3K27ac and ATAC, same band over other two, batch 2 | .0273 | .0204 | .0177 |
| H2AK119ub, same band over other two, batch 1 | −.0010 | −.0001 | .0084 |
| H2AK119ub, same band over other two, batch 2 | −.0006 | −.0001 | .0087 |
| H2AK119ub in all three bands vs none, batch 1 | .0025 | .0055 | .0148 |
| H2AK119ub in all three bands vs none, batch 2 | .0024 | .0042 | .0142 |

[Prediction scores and intervals](results/transfer_scores.tsv), `ridge / other_marks` · [All chromosome losses](results/transfer_errors.tsv.gz) · [Per-site predictions](results/transfer_predictions.parquet) · [Code](code/activity_transfer.py). These differences use the same denominator within each outcome. The comparisons overlap and must not be summed.

* The two activity measurements at the DNA band do better than the same measurements in both other bands in at least 17 of 19 chromosomes for every row of this comparison, with either ridge regression or boosted trees. The effect survives after allowing local measurements of H3K4me3, RING1B, H3K27me3, H2A.Z, H3K36me2 and the two early histone responses.
* For H2AK119ub, the same-band advantage in the outer band is +.0084 [.0064, .0104] and +.0087 [.0071, .0102] in the two batches. In the nonlinear analysis it is +.0092 and +.0062. A model with *just* the whole-peak histone and accessibility measurements, DNA baselines and sequence/annotation already benefits from ubiquitin at 1–2 kb. Measuring the other positions directly changes how much can be specifically assigned to the nearest location. I would avoid labeling the site of maximum H2AK119ub change as the site of maximal evidence for direct targeting.
* Including concurrent protected CAC reduces the extra information of all three ubiquitin changes for outer DNA from .0148 and .0142 to .0026 in both batches. The corresponding extras from H3K27ac and ATAC remain at .0171 and .0164. The same DNA donors enter. This is a comparison of overlapping readouts. The [opposite-sex analysis](regional.md#why-cac-changes-the-interpretation-of-a-ubiquitin-gain) separates donor sets at 25 kb.
* The whole outer interval has 19 kb of DNA, versus 2 kb in the two 1–2 kb arms and 500 bp at the center. Broader measurements are generally more precise. CpGs, starting levels and changes in recovery also differ. These comparisons distinguish information at the sampled widths and distances. They cannot yield a physical radius of enzyme action.

## A limit on the regional error model

At 25 kb, the estimated repeatable fractions of the variance left after sequence and annotation adjustment are .93 for the adult ubiquitin response, .56 for acetylation, .28 for accessibility and .68 for local nuclear RNA. **Those estimates together with their cross-correlations cannot all be true variances and covariances of a single set of latent signals.** The smallest eigenvalue of the standardized predictor matrix is −.094. A particular weighted sum would have negative variance. This happens before adding a DNA outcome. Omitting either the adult acetylation or the ATAC change gives a positive minimum of .020. The sensitivity that estimates ATAC noise within each date leaves the same problem. The two dates contain different ages and no equivalent assay identifies the error-free response. Negative estimated variance could reflect sampling error, date-dependent biology, shared technical effects or correlation between error and signal. I did not force a fit. [Variance terms](results/activity_variances.tsv) · [Failure diagnostics](results/activity_failure.tsv) · [Within-date estimates](results/activity_atac.tsv) · [Interpolation](results/activity_path.tsv).

A more extensive adjustment, including PC1, other marks and early RNA, **is** compatible with the error model. It changes the question. Adult H2AK119ub partial correlation with total CG falls from .200 to .114 [.057, .170], with protected CAC from .340 to .252 [.202, .301] and with 5hmCG share from .067 to −.004 [−.062, .054]. The corresponding corrected partial correlations of adult acetylation are −.291, −.260 and +.116. Adding the CAC change leaves .017 [−.030, .065] for adult ubiquitin versus total. The highly transcribed subset has a nearly singular fit whose large coefficients are unreliable. Seven of twelve regional specifications do not permit the full correction at all. All six primary element specifications do. [All 18 specifications](results/activity_summary.tsv) · [Computations](logs/joint_error.log).

This narrows my conclusion. At the measured resolution, separate positions matter for activity-associated changes and a more regional ubiquitin association persists. I would not infer that every plausible activity-only model fails. The measurements do not include the full history of transcription, occupancy or accessibility during methylation acquisition.
