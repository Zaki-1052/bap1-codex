<!-- investigations/composition/README.md -->
# A change in the mixture of mature cell types is a poor fit to the spatial pattern

**Reference granule cells have the least CG modification at both sets of regulatory centers.** Diluting granule DNA with any one of the other 11 mature reference classes would tend to raise modification in both sets. In mutant cerebellum it rises 12.09 percentage points where ATAC is lower and falls 2.59 where ATAC is higher. Even if we allow exchange among *all* 12 measured classes, no composition pair reproduces the four changes at the centers and flanks within the lab's sampling intervals.

This is a finding about the limits of an explicit model. Immature granule states and several rare types are missing. A change in these populations, a genotype response within the measured populations and a technical difference could all contribute. Inferring actual cell numbers from these methylation markers is unsafe.

![Reference methylomes, mixture constraints and marker sensitivity](figures/adult_sum.png)

[Vector figure](figures/adult_sum.pdf) · [Plot program](code/display.py) · [Fitted weights](results/granule_fit_sum.tsv) · [Laboratory contrasts](results/lab_targets_sum.tsv) · [Reference values](results/atac_reference_summary.tsv) · [Methods and reproduction](methods.md)

## The comparison

I used [391 nuclei](results/reference_manifest.tsv) from the [Liu et al. mouse brain atlas](https://doi.org/10.1038/s41586-023-06805-y). These male P56–63 reference preparations come from five cerebellar dissections. Their bisulfite measurements combine 5mCG and 5hmCG. The laboratory estimate here is the sum of classified calls in adult evoC. A small additional set of modified calls has uncertain type. No direct estimate of reference-cell 5hmCG can be made from this atlas.

The two genomic populations are 3,782 sites with lower and 8,266 sites with higher ATAC signal in adult mutants. The [primary spatial analysis](../spatial/README.md) fixes the centers and both flanks for each eligible site and averages loci equally. This comparison tests whether changing a single set of cell-type proportions could account for all the observed changes in those regions. It does not assume equal cell proportions in controls and mutants.

| At each position | ATAC lower, mutant − control | ATAC higher, mutant − control | Difference of the genotype effects | Maximum difference between two reference types for this contrast |
|---|---:|---:|---:|---:|
| Center, ±200 bp | +12.09 | −2.59 | +14.68 [14.40, 14.96] | 27.53 |
| Flanks, 501–2,000 bp | +4.62 | −0.15 | +4.77 [4.51, 5.03] | 3.84 |

All values are percentage points. The last column uses the ranges of class averages for the lower-minus-higher ATAC comparison. The center estimate alone would require moving at least 14.68 / 27.53 = **53.3%** of the DNA from one reference class to another. The flank estimate exceeds the measured range. These constraints apply equally if there is an additive, position-independent genotype shift, since subtraction cancels it.

The 95% intervals in this table assume approximate normality of the [four sex-by-batch library differences](results/atac_sex_batch_differences.tsv) and use 3 degrees of freedom. All four center estimates lie between 14.42 and 14.82 points. The [16 sign reassignments](results/atac_genotype_flips.tsv) yield a two-sided fraction of 2/16 in both windows. This is the most extreme attainable value with these four pairs. The apparently precise mean does not establish the population distribution. The intervals are conditional on the fixed sites and exclude uncertainty in the reference.

### Does sparse reference coverage explain it?

The full comparison uses all laboratory-supported positions. Within each reference type, I initially corrected for differences in observed positions using the average laboratory signal as a template. Raw reference means and comparisons requiring the **same dyads** in every tested class provide checks independent of this correction.

| Reference definition | ATAC loss / gain loci with both windows | Center difference | Flank difference | Range among reference classes, flanks |
|---|---:|---:|---:|---:|
| All 12, calibrated | 3,782 / 8,266 | +14.68 | +4.77 | 3.84 |
| All 12, raw | 3,782 / 8,266 | +14.68 | +4.77 | 3.78 |
| Shared positions in six well-sampled classes | 3,456 / 7,732 | +14.77 | +5.04 | 4.08 |
| Shared positions in nine classes | 2,619 / 6,137 | +14.11 | +5.09 | 4.68 |
| Shared positions in all 12 classes | 123 / 366 | +15.34 | +6.33 | 4.99 |

The last population is very small. It includes only 199 common CG observations at the 123 loss centers. One stringent **half** of the six-class reference gives a flank difference within its reference range. The claim that the flank point estimate exceeds the range is less robust than the joint mismatch. [Dyad support and laboratory levels](results/shared_dyad_lab_sum.tsv) · [Reference means at shared dyads](results/shared_dyad_references.tsv) · [All contrasts](results/contrast_ranges_sum.tsv)

The joint test uses four absolute genotype differences, allowing a common offset, two completely unrestricted mixtures of the given reference types, and the lower and upper endpoints of the library intervals. With the full reference and an unrestricted common offset, at least one of the four estimates still requires **1.11 points** of error beyond its interval. On the six-class common CpGs the lower bound is 1.46 points, and for the two disjoint reference halves of that analysis it is 1.09 and 0.46. Splitting granule cells into five anatomical sources or three groups of atlas clusters also leaves a mismatch. The independent Frank early/late panel alone *can* be matched with sufficiently large substitutions. The negative result is specific to the joint pattern. [Linear program](code/mixtures.py) · [Sensitivity](results/common_joint_sum.tsv) · [Example fitted solutions](results/mixture_solutions_sum.tsv)

## A marker panel can give an apparent change in granule abundance

I used one half of the external source samples to select regions that distinguish particular cell classes. I scored the other half on those regions, then reversed the procedure. I compared selecting from all eligible 2.5 kb tiles with selecting outside ±2 kb of ATAC, H2AK119ub and public DNase summits. The ATAC and H2AK119ub masks use all tested summits regardless of genotype effect. The same mixture-fitting algorithm gave the following results.

| Marker source | Control granule weight | Mutant granule weight | Difference, percentage points | Predicted change where ATAC falls, center | Predicted change where ATAC rises, center |
|---|---:|---:|---:|---:|---:|
| All eligible tiles | 87.7% | 77.8% | −9.9 [−13.8, −6.0] | +4.18 | +2.39 |
| Away from peaks | 86.8% | 86.6% | −0.2 [−2.5, +2.2] | +0.18 | +0.06 |

The large apparent drop depends on which DNA defines a cell type. The difference between these two estimates is −9.70 [−13.71, −5.68] points in a direct paired comparison. Restricting the masked panel to low-modification markers gives −5.36 points and high-modification markers alone +8.63. Even the direction varies. The 12-class fit is not a validated abundance estimate. Markers away from peaks may have less discriminatory power, and models with different chemical offsets can fit similar mixtures. Including regulatory peaks also lets a genuine chromatin response alter the markers themselves. The table is a diagnostic of that ambiguity.

[All panels and library values](results/granule_fit_sum.tsv) · [Profiles](results/reference_markers_sum.tsv) · [Cross-panel errors](results/marker_transfer_sum.tsv) · [Predicted changes and observed values](results/mixture_predictions_sum.tsv). [RNA evidence](../rna/COMPOSITION.md) also distinguishes changes in selected markers from changes shared across a broad granule-cell panel.

### A direct test using a second external atlas

I then compared 2.5 kb windows where granule cells had less modified CG than five other well-sampled classes. Within this population I used the independent [Sarropoulos P63 accessibility reference](../lineage/) to separate windows containing an active element from those without a strong signal nearby. I balanced the groups on six reference methylation profiles, CG count and GC fraction, using one reference half and assessing the other. The active windows show a markedly greater increase in adult mutant 5mCG.

| Training half | Active / comparison tiles | Δ5mCG + Δ5hmCG, active | Same change, comparison | Difference | 5mCG contribution | 5hmCG contribution |
|---|---:|---:|---:|---:|---:|---:|
| 0 | 8,567 / 24,042 | +5.16 | −0.44 | +5.60 [5.09, 6.11] | +5.51 | +0.09 |
| 1 | 8,480 / 26,133 | +4.98 | −0.47 | +5.46 [4.93, 5.99] | +5.39 | +0.06 |

The first comparison balances the estimated difference from other cell classes at 22.90 points. Its effective samples are 6,166 and 10,654 tiles. The held-out class profiles still differ by −4.07 to +4.51 points across the 12 classes. Reference granule cells have 2.68 points less modification in the active windows. Adult lab controls also differ substantially in the 5hmCG content of the two sets, 23.46% vs 10.77%. The analyses therefore support a **context-dependent response among granule markers**. They do not isolate activation from baseline chemistry, transcription, neighboring chromatin or measurement precision. A marker selected for cell specificity is not guaranteed to remain constant after this perturbation.

The two training directions share the mutant data and have overlapping windows. A separate Frank P60 DHS comparison gives smaller contrasts of +2.70 and +2.60 points. All windows, including ones without the 15-point reference criterion, give a similar direction. [Full effect grid](results/transfer_effects_sum.tsv) · [Sample observations](results/transfer_libraries_sum.tsv.gz) · [Balance](results/transfer_support_sum.tsv) · [Independent class profiles](results/transfer_profiles_sum.tsv) · [Locus weights](results/transfer_tiles_sum.parquet)

## What would be needed to change the conclusion?

* Simply adding the lab's P12 control profile, or both P12 bulk profiles, as extra sources leaves the ATAC mismatch. These average early profiles cannot represent every immature state. [P12 extension](results/early_tolerance.tsv).
* The mismatch could disappear with surprisingly little **unrestricted** extra DNA. At a common offset bounded by one point, fitting only the four ATAC differences is possible with as little as 1.23% omitted material in each sample group if it can have an arbitrary profile at each panel. One such optimum has no represented granule material. Requiring both groups to contain at least 70% reference granule DNA, all marker contrasts to be within an extra point of their library intervals and absolute levels to agree within three points raises the requirement to 4.45%. With a one-point tolerance on absolute levels it is 10.96%. These are illustrative assumptions. I am not positing a real cell type that meets those extreme specifications. Some windows overlap, so the adversarial model can allow mutually inconsistent methylation in different panels. [Unrestricted sensitivity](results/missing_fraction_sum.tsv) · [Additional constraints](results/unmeasured_limits_sum.tsv) · [Profiles required at the optimum](results/unmeasured_profiles_sum.tsv.gz).
* An appropriate conclusion is that previous observations have a spatial specificity a simple change among **the represented mature populations** cannot match. A direct composition measurement on the same nuclei, or class-resolved 5mCG and 5hmCG in mutants and controls from the relevant maturation stages, would distinguish a change of cell state from a change of representation. The existing chemistry and sample overlap do not settle those possibilities.

[Scientific critique](../../reviews/alternatives/response.md) · [Investigator assessment](../../reviews/alternatives/assessment.md) · [Methods](methods.md) · [Primary references and applicability](../../literature/README.md)

The [analysis with full modified counts](exact.md) repeats the test with the adult integer export. The genotype effects and rejection of the simple mature-class model are similar. Baseline composition of the DNA in a window and the proportion of different nuclei in a sample are separate questions. See also the [matched same-site analysis](../dyads/README.md).
