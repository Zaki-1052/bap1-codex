# Study - Composition - Overview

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


---

# Study - Composition - Exact

<!-- investigations/composition/exact.md -->
# Counting all modified CG gives the same mixture result

The [new exact export](../counts/versions.md) includes modified cytosines for which a type could not be assigned. Their inclusion changes the effect at the center of ATAC losses from +12.09 to **+12.13 points**, and the change in the flanks from +4.62 to **+4.63**. At ATAC gains, the center and flank numbers become −2.59 and −0.14. This [new calculation](results/lab_targets_mod.tsv) uses exactly the same 3,782 loss and 8,266 gain peaks as the [earlier study](README.md).

![All modified CG, measured and mixture estimates](figures/adult_mod.png)

[Vector figure](figures/adult_mod.pdf) · [Source data](results/contrast_ranges_mod.tsv) · [Feasible mixtures](results/common_joint_mod.tsv) · [Effects in each DNA library](results/lab_targets_mod.tsv) · [Fitted marker weights](results/granule_fit_mod.tsv)

The difference between the ATAC-loss and ATAC-gain groups is +14.72 points across the centers [14.45, 14.99] and +4.77 across flanks [4.50, 5.05]. These intervals use four sex-by-batch pool differences. The reference set of 391 nuclei has a span of 27.53 points at centers and 3.84 at flanks when comparing classes on the same two groups. Fitting both sets of windows at once, with a common offset and unrestricted exchange of the represented populations, still requires at least **1.12 points** of departure from the laboratory intervals. Using only positions measured in all six well-sampled classes gives 1.48 points, with 1.10 and 0.48 in complementary halves. Reference uncertainty, changes in cell state and unmeasured populations remain important. No fitted mixture is a measurement of the Bap1 cell composition.

The implied change in granule-cell DNA weight is −9.80 points [−13.70,−5.89] when markers include regulatory regions and +0.02 [−2.46,+2.50] when excluding the specified peak neighborhoods. Among tiles with much less modification in reference granule neurons than in five other classes, those overlapping high P63 accessibility show a larger adult genotype effect than quieter comparison tiles by 5.61 and 5.46 points in the two complementary selections. [Transfer results](results/transfer_effects_mod.tsv) · [Sample measurements](results/transfer_libraries_mod.tsv.gz) · [Limits with unrepresented cell types](results/unmeasured_limits_mod.tsv).

## Reproduction and scope

See [the original methods](methods.md), [the exact export](../counts/methods.md) and [support check](../counts/results/composition_support.tsv). Of the 27 dyads absent in at least one new adult library, one occurred in the ATAC-loss flank analysis. None occurred in the 96 marker sets or the five strict common-coverage comparisons. I built all affected windows again using equal locus weights and observed sites in every library. The remaining positions were left missing. For the 2.5 kb transfer test I excluded the 16 entire tiles affected by missingness, and confirmed that all retained positions were measured. The marker comparisons check weights in the original reference halves. Another check, [the independent site script](../counts/exact_sites.py), uses the same input counts with a different implementation and gives the same four adult ATAC differences within 0.00001 point.

On an installation with the prior matrices and markers already prepared, run the following commands. The second command uses the existing reference atlas processing. Supply a different log prefix on a repeat.

~~~bash
source research/code/activate.sh
"$PY" research/investigations/counts/available.py
bash research/investigations/composition/code/exact.sh mixture_mod
~~~

[Support](../../logs/adult_composition_support.log) · [Driver](code/exact.sh) · [All stages](../../logs/mixture_exact_driver.log) · [Lab](../../logs/mixture_mod_lab.log) · [Markers](../../logs/mixture_mod_markers.log) · [Reference](../../logs/mixture_mod_reference.log) · [Mixture fit](../../logs/mixture_mod_mixtures.log) · [Strict support](../../logs/mixture_mod_common_sites.log) · [Sensitivity](../../logs/mixture_mod_stress.log) · [Unmeasured sources](../../logs/mixture_mod_missing.log) · [Transfer](../../logs/mixture_mod_transfer.log) · [Plot](../../logs/mixture_mod_display.log)


---

# Study - Composition - Methods

<!-- investigations/composition/methods.md -->
# Adult cerebellar reference analysis

[Interpretation and figures](README.md) · [Test history](../../memory/hypotheses.md) · [Reference literature](../../literature/README.md)

## Public data and alignment to lab measurements

I used [GSE213262](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE213262) and the supplementary cell table supplied in the laboratory's copy of [Liu et al.](https://doi.org/10.1038/s41586-023-06805-y). The supplementary CSV is `repos/mariner_hi-c/biomodal/non_cg_analysis/comparison/41586_2023_6805_MOESM5_ESM.csv`. [Source search](code/atlas_metadata.py) · [Series inventory](results/atlas_series.tsv) · [GEO alignment](code/align_atlas.py) · [Cerebellar subset](results/CB_cells.tsv.gz). These are adult male C57BL/6J nuclei dissected at P56–63. The authors pooled material across animals and targeted an 11-to-1 ratio of NeuN-positive to negative cells during sorting. Reference nuclei are not any of the lab's mice. Their sampling frequencies do not estimate the composition of this lab's preparation.

Selection preceded the site-level comparison. The 391 reference nuclei include 96 Granule, 40 Purkinje, 40 Golgi, 40 MLI (molecular layer interneurons), 40 Bergmann glia, 40 oligodendrocytes, 24 PLI (Purkinje layer interneurons), 24 MLI Cdh22, 20 vascular leptomeningeal cells, 10 oligodendrocyte progenitors, 10 astrocytes and 7 endothelial cells. The [sample sheet](results/reference_manifest.tsv) retains published subclass, cell group, dissection, library, accession and URL. The 12-class choice emphasizes the cerebellar cortical populations. It lacks specific unipolar brush cells, deep nuclear neurons, microglia and developing granule cells. The annotation included only one cerebellar microglial reference. The [RNA results](../rna/COMPOSITION.md) make the unipolar brush-cell issue particularly interesting.

Within each of the five dissections, [get_cells.py](code/get_cells.py) alternates sorted source sample labels between two halves. Within each class, it samples cells across preparations and halves with seed 614103. These are disjoint preparation splits. Overlap among contributing animals is unresolved. Changing the training half does not create two independent experimental replicates.

The [parser](code/parse_allc.cpp) reads one-based cytosine positions from compressed ALLC tables. It stores zero-based coordinates, autosome number, strand-specific context, modified and total counts. It retains CG and CAC only. The latter remains available in work/ but is not used to infer CG composition. [Source hashes and recovered totals](results/reference_provenance.tsv) cover 11,287,247,585 original rows, including 457,413,819 autosomal CG rows. The first file for each type was retained in scratch for a [second Arrow-based parser](code/audit_parser.py). The two implementations agreed row by row on 41,045,621 filtered records. The [additional coordinate audit](results/parser_audit.tsv) verifies a sample on every autosome and strand. See [log](../../logs/atlas_parser.log).

For each reference, [aggregate.py](code/aggregate.py) moves the reverse-strand cytosine to the plus-strand start of the same CG dyad and sums all counts across both strands. It requires **all** resulting autosomal coordinates to agree with the mm10 reference. Of 457,413,819 autosomal CG observations, 442,881,134 have common sites across all 16 lab libraries. They contribute 488,361,758 read calls. The [count table](results/reference_counts.tsv) includes extra rows for Granule split by anatomical source or major label prefix. Use only the 12 original category names for the totals. These alternate splits are sensitivity checks, without an assumed functional identity for each label.

[panel.py](code/panel.py) builds a sparse matrix carrying a weight of 1/(eligible loci × observed dyads in that locus) per CpG occurrence. Two disjoint flanks are pooled within each element. Reused positions in overlapping windows can carry extra weight. The [population summary](results/target_sets.tsv) distinguishes distinct and repeated positions. A second calculation of the genotype effect using these matrices agrees with the earlier independent spatial, 25 kb and Frank estimates [within 0.000001 points](results/lab_check.tsv). The P12 data define common coverage with the adults. The adult mean uses eight adult libraries. The primary outcome is 100 times classified 5mCG + 5hmCG, expressed in percentage points. The separate full-modification mode uses the vendor's classified plus unclassified modified calls divided by modified plus unmodified.

## Sparse coverage and uncertainty

Within a class, reference dyads receive a modified fraction from their pooled counts across nuclei. The primary analysis uses the weighted average at covered sites. It adds the difference between the grand laboratory mean on all sites and that mean on the covered subset, with the same weight convention. This correction assumes unobserved sites are similar *in their departure from the lab template* to the observed sites. It can fail. We preserve both versions in the [reference results](results/reference_targets_sum.tsv). Support is the fraction of original dyad weight measured by that reference.

[common_sites.py](code/common_sites.py) also restricts to sites covered in the lab and all members of a set of reference classes. The six classes are Granule, Purkinje, Golgi, MLI, Bergmann and oligodendrocyte. Nine adds PLI, MLI Cdh22 and vascular leptomeningeal. A participating class need only have one read somewhere within the class at a given CG. Each eligible locus must have at least one such dyad in *both* core and flank. Recompute all lab and reference means at the same sites. This is stringent and selects a smaller population, particularly in the 12-class analysis.

Each control–mutant pair is a common stratum defined by sex and adult sequencing batch. The reported adult 95% intervals use a t critical value with 3 degrees of freedom and the standard error of the four stratum differences. These intervals differ slightly from the main spatial analysis, which uses additive sex and batch terms and 4 residual degrees of freedom. In a balanced design the estimates agree. The permutation diagnostic uses all 16 sign assignments. The small number of pairs limits exact resolution. Sign exchangeability and the t model are assumptions. The intervals describe only variation between lab libraries in these sets.

## The mixture question

For fixed positions, let A be the matrix of reference percentages with rows corresponding to genomic sets and columns to cell types. Let p and q be proportions of DNA by type in control and mutant. With constant per-type profiles and no position-dependent recovery differences, the expected change is

```
D = A (q − p) + b
p and q each nonnegative with sum one
```

Here b allows a uniform offset between the lab genotypes. The primary linear programs use a one-point cap on its magnitude. We also fit zero, five and effectively unrestricted (100) bounds as sensitivities. An arbitrary genotype-independent difference in baseline across platforms cancels in D. The cell-specific *differences* in A must still transfer.

For one scalar contrast with no offset, the largest change per unit mass transferred is the range of that contrast over cell classes. For several contrasts, the vector of all changes lies within the convex hull of vectors of pairwise class differences. A bound on total variation distance shrinks this hull linearly about zero. The shaded feasible sets in the [figure](figures/adult_sum.pdf) use two contrasts that subtract the higher-ATAC set from the lower one within a given position. These subtractions cancel b. The diagram conditions on the estimated reference matrix.

[mixtures.py](code/mixtures.py) uses scipy.optimize.linprog with HiGHS. It finds minimal total variation by minimizing the sum of nonnegative variables each exceeding or equaling a component of q − p. At optimum this equals ½ times the sum of absolute differences. Feasibility requires each predicted component to fall inside the associated lab interval. An alternative objective finds the smallest common extra margin that allows a joint fit. These are compatibility diagnostics, not simultaneous statistical tests. Reference means also have sampling error. Programs check recovered constraints and use a two-class example with known solution. The [joint table](results/mixture_joint_sum.tsv), [optimizer outputs](results/mixture_solutions_sum.tsv) and [marker tolerance sweep](results/mixture_extremes_sum.tsv) include infeasible cases.

[stress.py](code/stress.py) adds the measured early stage profiles as possible sources and separately tests an unknown component. The unknown fraction in each mixture equals one minus the sum of reference weights. For each location independently, the missing DNA can contribute 0 to 100 times that fraction. It can have different profiles in each condition. This is a deliberately permissive bound. [missing.py](code/missing.py) imposes additional scenarios requiring approximate agreement with absolute lab levels across all panels, allowing up to five points of chemistry offset and one more point in mutants. It independently reproduces the simple bound when those absolute constraints are removed. Floors on the granule component are illustrative. The optimal weights in these stress tests are not estimates of composition.

## Marker sensitivity and an external comparison

[markers.py](code/markers.py) considers nonoverlapping 2.5 kb tiles with ≥10 laboratory-supported CpGs, excluding the two lab masks. 735,004 tiles qualify. 502,186 are also away from all tested ATAC and H2AK119ub centers and the external DHS centers (±2,000 bp). In one reference half, shrink each class's measured rate toward the same-tile pooled rate with eight pseudo-observations. Rank its difference from the other 11 classes' equally weighted mean. Require ≥8 reads in the target and ≥50 in all others. Use 500 extreme tiles per arm, keeping only one per 100 kb bin within a marker list. Lists for different arms, types and fold assignments can overlap. [Marker positions](results/markers.tsv.gz) · [Denominators](results/marker_sets.tsv).

Measure those groups in the other reference half and in the lab, then reverse. For a given marker universe, fit the 48 group means together (2 folds × 12 types × 2 arms), separately per adult lab library, minimizing squared error with a simplex constraint and a ±5-point library offset. The group means are correlated. We do not use the number of marker sets as a sample size. Variants include individual arms, individual source splits and raw or subdivided reference profiles. [Library weights](results/mixture_weights_sum.tsv) · [Input marker profiles](results/reference_markers_sum.tsv) · [Lab values](results/lab_markers_sum.tsv). The rank of the selected training marker and performance in the other source half are different quantities.

[transfer.py](code/transfer.py) tests a different selection among the same 2.5 kb tiles. For the six best-sampled classes, require ≥8 reads each in one half. Shrink toward the pooled six-class tile rate with five pseudo-observations. The primary comparison keeps tiles with granule CG modification ≥15 points below the mean of the five others. The active set requires a Sarropoulos CRE midpoint inside the tile with at least four counts per million in each of the male and female P63 granule-cell samples. Comparison tiles must have no CRE midpoint with ≥1 count per million in either within the tile or the adjacent 1 kb. Thus “quiet” means lower detection in a finite reference. Sensitivities vary the discrimination threshold, restrict to ≥10 counts per million, or use Frank DHS calls. The P63 signal uses published peak-matrix entries scaled by their sum within each library and cell population. It is not a count of all molecular fragments.

A logistic model estimates probability of active-group membership from the six shrunk profiles and their squares, GC fraction and log dyad count and their squares, discrimination squared and four interactions. The overlap weight is 1 minus fitted probability for an active tile, fitted probability for its comparator. In-sample standardized differences must be below 0.005. The other half of the public samples provides a diagnostic on observed rates for all 12 classes. Coverage, baseline chemistry and class profiles need not be identical. The chromosome sensitivity draws 19 autosomes with replacement 5,000 times with seed 557103, holding weights fixed. The laboratory intervals use paired library differences. [Weights and effects](README.md) reflect exploratory choices.

## Re-run

The [core site panel](../../code/core/README.md), [Frank anchors](../development/methods.md), [ATAC and other paired panels](../spatial/methods.md), [25 kb table](../contacts/README.md) and [Sarropoulos processing](../lineage/) are upstream dependencies. Under the workspace root use the dedicated Python environment and write outside shared data.

```bash
source research/code/activate.sh
c="$RESEARCH/investigations/composition/code"
mkdir -p "$WORK/retained/atlas" "$WORK/scratch/atlas"
"$PY" "$c/atlas_metadata.py"
"$PY" "$c/align_atlas.py"
g++ -O3 -Wall -Wextra -std=c++14 "$c/parse_allc.cpp" -o "$WORK/retained/atlas/parse_allc" -lz
"$PY" "$c/get_cells.py" --workers 3
"$PY" "$c/audit_parser.py"
"$PY" "$c/aggregate.py" --mode grid
"$PY" "$c/aggregate.py" --mode collect --workers 3
"$PY" "$c/aggregate.py" --mode check
"$PY" "$c/panel.py" --stage panels
"$PY" "$c/panel.py" --stage lab --mode sum
"$PY" "$c/markers.py" --stage learn
"$PY" "$c/markers.py" --stage project --mode sum
"$PY" "$c/panel.py" --stage reference --mode sum
"$PY" "$c/mixtures.py" --mode sum
"$PY" "$c/common_sites.py" --create --mode sum
"$PY" "$c/stress.py" --mode sum
"$PY" "$c/missing.py" --mode sum
"$PY" "$c/transfer.py" --prepare --mode sum
"$PY" "$c/display.py" --mode sum
```

The live run collected cells and pseudobulks in disjoint blocks, with the same selection and final verification. The full equivalent commands above can replace the staged retrieval. Individual logs record the exact commands. [Source files](../../logs/atlas_link.log) · [Parser build](../../logs/build_atlas_parser.log) · [Interrupted and resumed stages](../../logs/atlas_transfer_note.md) · [All cells](../../logs/atlas_cell_complete.log) · [Aggregates](../../logs/atlas_verified.log) · [Reference](../../logs/atlas_target.log) · [Marker training](../../logs/atlas_markers.log) · [Marker projection](../../logs/atlas_project_again.log) · [Model](../../logs/atlas_mixture.log) · [Shared sites](../../logs/atlas_strict.log) · [Stress](../../logs/atlas_stress.log) · [Omitted profiles](../../logs/atlas_unrepresented.log) · [Regulatory comparison](../../logs/marker_context.log) · [Final plot](../../logs/mixture_plot_final.log). The [first plot](../../logs/mixture_plot.log) stopped because variants splitting Granule into subtypes lack a single corresponding column. I summed their separate weights, then rerendered and inspected the plot after a layout adjustment.
