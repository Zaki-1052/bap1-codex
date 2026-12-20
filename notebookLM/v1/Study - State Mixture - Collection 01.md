# Study - State Mixture - Ages

<!-- investigations/state_mixture/ages.md -->
# Which part of the younger granule pattern recurs?

**Adult mutant ATAC favors sites that distinguish differentiating granule cells at P4–7 from differentiating granule cells at P14.** This distinction depends partly on where the reference nuclei lie along their inferred trajectory. Among the more mature reference cells the corresponding age comparison is smaller and has the opposite point estimate. A shift to P14 across all granule programs gives the wrong interpretation.

![Alternative marker definitions, specificity in a held-out normal sample, adult libraries and pseudotime weighting](figures/ages.png)

[PDF](figures/ages.pdf) · [A](results/figure_age_definitions.tsv) · [B](results/figure_age_normal.tsv) · [C](results/figure_age_libraries.tsv) · [D](results/figure_age_cells.tsv) · [Reassignment controls for D](results/reassigned_summary.tsv) · [Return to the main report](README.md)

F → M means the female normal atlas series defines markers and the male series checks the normal accessibility pattern. M → F reverses the roles. Both use the same 6 control and 6 mutant male laboratory ATAC libraries. Estimates are mutant minus control changes in within-library log₂ ratios. Intervals use the [collection model](methods.md) and are conditional on marker choice. In C, vertical lines mark genotype means. “Diff.” means differentiating.

## Why the marker lists disagree

The [previous study](../lineage/README.md) contrasted published cell-state labels. It found no lowering of P63 relative to P14 mature markers in adult mutants. I compared the same type of labels with a direct ranking of the normal P14 versus P63 accessibility ratio at the 50,091 clean, fully readable elements more than 5 kb from every candidate window or early-only summit.

| Comparison | F → M | M → F |
|---|---:|---:|
| Mature P14 / P63, top vs bottom 500 | +0.471 [0.269, 0.673] | +0.428 [0.249, 0.607] |
| Mature P14 / P63, published distal sets of 119 / 161 | −0.058 [−0.163, 0.047] | Same sets |
| Differentiating P14 / P63, top vs bottom 500 | +0.582 [0.326, 0.838] | +0.510 [0.255, 0.765] |
| Differentiating P14 / P63, published distal sets of 260 / 161 | +0.244 [0.049, 0.439] | Same sets |

The quantitative ranking uses (earlier + 0.5)/(P63 + 0.5), with each profile scaled by its own distant-element mean. Only 34 or 42 of the top 500 mature P14 sites overlap the 119 published markers. In the held-out normal series the high/low ratio changes more between P63 and *differentiating* P14 than between P63 and mature P14. The former shifts are +5.08 and +4.46 log₂, the latter +3.96 and +3.68. Preferential access at a different age can reflect programs shared with several states. The direct mature P14 change for the ranked ratio minus the published ratio is +0.529 [0.405, 0.654] in the first direction and +0.487 [0.383, 0.590] in the second. In the five bands of P63 accessibility the adult mature-P14 ranking effect also varies. From 0.1–0.3 times the distant P63 mean it is +0.472 and +0.402. Above three times that mean the estimates are −0.035 and −0.038. [Definitions and all bands](code/age.py) · [Effects and reference specificity](results/age_markers.tsv.gz) · [Direct differences](results/age_differences.tsv.gz).

I then looked for elements that distinguish one state *conditional on* the remaining profiles. I ranked residuals from regressing log accessibility for that state on log accessibility in the other normal classes, all with a 0.25 offset. For P4–7 I used the mean of the two ages for each focal program. I compared the top and bottom fifths after [balancing](code/weighting.py) the other classes in linear units, P63 intensity and sequence and genomic annotations. Each group starts with 10,018 elements. At these sites the opposite atlas series still identifies a distinct P14 differentiating signal, +0.853 or +0.931 log₂ relative to P63, yet the adult mutant effect on the ratio is **negative**, −0.047 [−0.077, −0.017] or −0.084 [−0.095, −0.072]. In the corresponding P4–7 differentiating test the estimates are +0.079 [0.055, 0.103] and +0.106 [0.084, 0.128]. The conditional P14 mature estimates are +0.009 and +0.020, with both 95% intervals spanning zero.

These residual tests can amplify differences between correlated programs. In 6,938 and 7,056 elements the two differentiating tests use the same position with opposite signs. Signed weights correlate −0.217 and −0.230. I assigned the two tests to disjoint chromosome halves, refitting the weights after the split, then reversed the roles. The four differences between P4–7 and P14 effects were +0.126, +0.138, +0.208 and +0.173. [Overlap](results/age_overlap.tsv) · [Disjoint tests](results/age_disjoint.tsv).

## A direct comparison within differentiating granule cells

The single ranking in B and C uses (mean P4–7 differentiating + 0.25)/(P14 differentiating + 0.25). I compare the two extreme fifths. I balanced linear signals for the 16 remaining states, total differentiating signal in the two age groups and its log, log P63 signal and sequence and genomic features. The [fitting code](code/age_direct.py) also compares matching mean and log adult control ATAC before testing the other collection.

| Marker selection | F → M | M → F |
|---|---:|---:|
| Differentiating, all distant sites | +0.149 [0.107, 0.191] | +0.149 [0.110, 0.188] |
| Differentiating, distal | +0.181 [0.137, 0.226] | +0.187 [0.150, 0.224] |
| Exclude all published cell-state markers and nearby primary Frank sites | +0.088 [0.056, 0.121] | +0.172 [0.129, 0.214] |
| Mature reference groups, all distant sites | −0.048 [−0.088, −0.007] | −0.029 [−0.081, 0.024] |
| Differentiating minus mature, same libraries | +0.197 [0.130, 0.264] | +0.178 [0.115, 0.240] |

The held-out normal P4–7 versus P14 separation in differentiating cells is 1.17 and 1.24 log₂. Among the remaining granule states the range is only 0.087 and 0.073. Both marker directions give a higher ratio in every mutant than every control for the primary differentiating comparison. Relative to strictly P63 signal a 5% exchange toward P4–7 differentiating accessibility predicts +0.039 or +0.043. The same-sized exchange toward P14 differentiating access predicts **−0.037 or −0.042**. Neither exchange calibrates a fraction of neurons.

[Full contrasts](results/age_direct.tsv.gz) · [Individual library ratios](results/age_direct_libraries.tsv.gz) · [Normal profiles](results/age_direct_profiles.tsv.gz) · [Direct comparison between programs](results/age_direct_comparisons.tsv) · [Chromosome refits](results/refit.tsv). Using one collection's controls for further balance gives +0.120 to +0.146 in the other collection. The effect ranges from +0.053 to +0.304 across upper/lower third and tenth definitions. This sensitivity to marker definition limits claims about an average developmental stage. The published and quantitative mature comparisons also differ. The published P14-to-P4–7 ratio falls by 0.343 [0.194, 0.492] in this distant set, so its reciprocal rises by 0.343. The direct balanced mature comparison instead gives the small negative estimates above. The two methods ask different questions about age specificity. The P4 versus P7 negative-control rank gives −0.001 and +0.004 in adult ATAC, but only 0.083 and 0.064 separation in the other reference sample. It is a weak test for a real P4–P7 difference.

## Equalizing the measured state distribution

The [published pseudotime](references.md) has means near 0.25 in all four P4 and P7 differentiating libraries and 0.405 and 0.392 at P14. The [weighting calculation](code/cell_design.py) assigns the same distribution over 0.025-wide bins to all six libraries, using the minimum observed frequency across libraries in each bin and renormalizing. In this match the weighted means are all near 0.27. It leaves effective sizes of about 188 and 294 at P14, from 621 and 866 nuclei. The profiles give each nucleus its assigned weight after division by its own distant-element counts. I also matched by fragment-count thirds alone and jointly with pseudotime. [Counts and balance](results/cell_balance.tsv) · [Reference cell weights](results/cell_contributions.tsv.gz).

For the original direct marker sets, switching from equal cell weighting to pseudotime matching reduces normal age separation from 1.17 to 0.80 and from 1.23 to 0.85 log₂, approximately. When I also reselect markers, the held-out normal separation changes from 1.11 and 1.19 to 0.61 and 0.62. [Fixed markers](results/cell_transfer.tsv) · [Reselected markers](results/cell_reselection.tsv).

| Reference weighting before reselection | F → M adult effect | M → F adult effect |
|---|---:|---:|
| Equal per nucleus | +0.136 [0.094, 0.177] | +0.118 [0.081, 0.155] |
| Match fragment count | +0.144 [0.111, 0.177] | +0.129 [0.094, 0.163] |
| Match pseudotime | +0.038 [0.018, 0.058] | +0.064 [0.047, 0.080] |
| Match pseudotime and fragment count | +0.031 [0.007, 0.054] | +0.083 [0.063, 0.103] |

**Part of this attenuation follows from thinner reference support.** I reassigned each set of weights 99 times within normal library, fragment-count decile and TSS-enrichment third, keeping the weight distribution in each stratum. Marker selection and balancing were repeated. The two pseudotime-weight reassignments give average effects +0.091 and +0.097. In 0/99 and 6/99 cases the effects were as small as after actual pseudotime matching. In the joint pseudotime and depth match the counts were 0/99 and 26/99. The shaded intervals in D show the middle 95% of the reassigned estimates. [Procedure](code/precision.py) · [Every reassignment](results/reassigned_tests.tsv.gz) · [Support and estimates](results/reassigned_summary.tsv).

This sensitivity suggests that the ages partly distinguish different positions along the same inferred trajectory. Pseudotime uses accessibility itself. Conditioning on it can directly diminish the age signal, and the normal sample size and technical quality vary. Our data cannot distinguish altered numbers of differentiating cells in adult mutants from a partial reappearance of selected early accessibility programs in older cells.


---

# Study - State Mixture - References

<!-- investigations/state_mixture/references.md -->
# Evidence behind the model

## Normal granule differentiation

[Sarropoulos et al., Science, 2021](https://doi.org/10.1126/science.abg4696) ([PMID 34446581](https://pubmed.ncbi.nlm.nih.gov/34446581/)) profiled 91,922 mouse cerebellar nuclei across development. Figure 1 and the text describe age- and state-specific accessibility. Their granule differentiation analyses separate postnatal progenitors, differentiating and more mature cells, including distinct mature P14 and P63 groups. The age and state annotations belong to normal reference samples. They do not identify a particular state in the laboratory mutants.

The [data release](https://apps.kaessmannlab.org/mouse_cereb_atac/) supplies actual peak-by-cell counts. See the [original input hashes](../lineage/results/reference_sources.tsv) and [processing record](../lineage/methods.md). I checked these author scripts at revision `042178ff03765b753a13aea2ae2f02880ec477ac`.

* [Peak calling, lines 91–147](https://github.com/ioansarr/mouse-cerebellum-atac/blob/042178ff03765b753a13aea2ae2f02880ec477ac/001_processing_and_annotation/006_ArchR_PeakCalling.Rmd#L91-L147) defines the merged reference, 250 bp summit extensions and an ArchR count ceiling of five per peak per cell. The released matrix is not binarized. Neither the global peak set nor the annotation was rediscovered separately in the female and male halves. A held-out normal sample checks the accessibility pattern on the same reference.
* [Granule trajectories, lines 30–43 and 85–228](https://github.com/ioansarr/mouse-cerebellum-atac/blob/042178ff03765b753a13aea2ae2f02880ec477ac/006_differentiation/GC/001_merge_and_pseudotime.Rmd#L30-L228) use autosomal peaks, remove the first component related to depth, integrate across samples with Harmony and apply diffusion pseudotime in Scanpy. The root was chosen during exploration. The released `Pseudotime_GC` therefore uses the same ATAC observations whose distribution I reweight. It can capture differentiation, age, technical structure and their combinations. I use it to challenge an age label, without assuming a linear biological clock.

[ArchR's peak matrix description](https://www.archrproject.com/bookdown/adding-a-peak-matrix.html) and [matrix construction](https://rdrr.io/github/GreenleafLab/ArchR/src/R/MatrixFeatures.R) describe counting both insertions of a fragment. The [Cell Ranger ATAC fragment specification](https://www.10xgenomics.com/support/software/cell-ranger-atac/latest/tutorials/outputs/fragments-file) shifts left and right alignment positions by +4 and −5 bp. I used point coordinates with those offsets, checked unshifted outer bases and separately counted midpoints. I do not claim to have reimplemented every step of the original 10x and ArchR versions. In particular, deduplication by bulk endpoints, per-nucleus barcodes and per-cell capping do different things.

## What an ATAC mixture can measure

[Gabriel et al., eLife, 2024](https://doi.org/10.7554/eLife.94833) used ATAC markers to estimate the composition of human immune and tumor samples. The [paper, pp. 8–10 and 18–22](https://cdn.elifesciences.org/articles/94833/elife-94833-v1.pdf) describes reference construction, depth and interval-length normalization, equal weighting of the cell-content correction in ATAC, and checks on simulated and measured samples. Their evidence for those tissues is useful precedent for marker tests. We have no equivalent known mixtures of mutant cerebellar states. A shift in per-nucleus yield, locus-specific activity, nuclei recovered or progression within a lineage can all change the apparent mixture in our assay.

## Statistical choices

* [Hainmueller, Political Analysis, 2012](https://doi.org/10.1093/pan/mpr025) derives entropy balancing for selected moments of a comparison group. I use exponential tilting with a small quadratic penalty and sometimes tilt both groups, or four groups, towards shared means. I examine the attained balance and effective sample sizes. This descriptive use makes no causal identification assumption.
* [Charnes and Cooper, Naval Research Logistics Quarterly, 1962](https://doi.org/10.1002/nav.3800090303) is the classical reference for conversion of linear-fractional problems to linear programs. Here the inequalities are homogeneous, so it is sufficient to fix the denominator to one. The [model derivation](models.md) and [checks](code/feasible.py) give the applicable algebra and numerical tests.
* [Walther et al., NeuroImage, 2016](https://doi.org/10.1016/j.neuroimage.2015.12.012) ([PMID 26707889](https://pubmed.ncbi.nlm.nih.gov/26707889/)) discuss cross-validated measurement of distances between high-dimensional patterns with independent noise. The assay in that study was brain imaging. I use an unwhitened cross-product of two independent collection contrasts, with a fixed projection in one term. The [model notes](models.md) give the expectation and limitations of that calculation here.


---

# Study - State Mixture - Methods

<!-- investigations/state_mixture/methods.md -->
# Measurements, selection and comparisons

[Findings](README.md) · [Mixture assumptions](models.md) · [Age comparisons](ages.md) · [Reproduction](reproduce.md) · [Literature and primary methods](references.md)

## Experimental unit

The [twelve male adult cerebellum ATAC libraries](results/bulk.tsv) are individual preparations with three controls and three mutants in each of two collections. The March controls are P144, P141 and P141. Its three mutants are P140. July has P128, P98 and P92 in each genotype. Collection also captures differences in depth and preparation. I use one observation per library. I have no cross-assay pairing key or grounds for interpreting a library index as a genotype pair.

The source study uses control and Bap1 Math1-Cre groups and enriches small granule nuclei. It can retain other cell types. The [laboratory records](../fragments/README.md) distinguish the ATAC cohort from the P50–68 adult H3K4me3 and P60–68 H3K27ac collections. The DNA measurements are separate pooled preparations, with [some known reuse in other assays](../cohorts/README.md). No within-mouse correlation of chromatin with DNA is estimated here. Some laboratory cohorts or inputs can overlap. The normal Swiss mouse reference is a separate study. Its P63 adults are younger than every lab ATAC sample.

## Common coordinates and selection

The [normal reference](../lineage/methods.md) supplies 261,642 candidate regulatory elements, each 501 bp wide. These are ArchR ranges in mm10. I subtracted one from the released start and kept the end to obtain BED coordinates. Of 258,052 autosomal elements, 256,120 pass the existing artifact and Cre filters around the center. I retained the fixed order of these 258,052 autosomal elements in [elements.parquet](results/elements.parquet). On each chromosome their 501 bp intervals do not overlap. The full atlas index (`order`) and the local zero-based row index (`id` in count tables) are different identifiers.

The [historical Bowtie index](../masking/README.md) replaces an additional 42.53% of autosomal bases with Ns. The primary comparison requires all 501 bases to be readable, leaving 129,861 clean elements. The mask cannot guarantee that reads map uniquely or that mates outside the interval are equally recoverable. I also require the extra 75 bp on both sides to be readable (`buffer`) or relax eligibility to 451/501 readable bases (`partial`). These checks retain the original laboratory alignments. They do not test realignment to another index.

### Two independent definitions of developmental loci

* The [acquisition windows](../acquisition/methods.md) are disjoint, zero-aligned 500 bp tiles passing the 4 kb context screen with at least five common CpGs. The normal direction is adult minus P12 total modified CG, including calls of uncertain modified type. The `11` screen uses two control pools per age, one of each sex, from P12 suffix 1 and adult batch 1. A gain is ≥20 points and a loss ≤−20. The alternative `22` swaps the control halves. Held-out DNA values are descriptive when shown. I never use a mutant DNA effect or an ATAC change to select a target. The [source panel](../acquisition/results/windows.parquet) contains 131,550 distinct windows reaching either threshold in any of four assignments. I use the union for exclusions.
* The [early-only RING1B groups](../valleys/README.md) are adult RING1B gain or tested-below-cutoff summits lying in a 30%-threshold low-modification segment at P12 and outside such a segment in adults, based on control profiles only. This regional rule differs from a 20-point tile criterion. The [source annotation](../acquisition/results/ring_early_only.parquet) contains overlapping assignments. I compare gain with below cutoff within `11` and again within `22`. These groups can overlap the first investigation at some coordinates. They are not independent replicates of the tile comparison.

For the tiles, the [histone screen](../acquisition/activation.md) compares adult genotype means in the central 1 kb. A mark must exceed +0.5 log₂ after adding 0.25 to each mean fragment CPM, with at least 10 pooled input fragments. The `both` group passes this criterion for H3K4me3 and RING1B, `neither` passes for neither mark. The latter includes low signal and opposite changes. The H3K27ac decrease group passes the corresponding negative screen (<−0.5) and depth rule. `rest` is its complement. A site may pass both an increase and a decrease on different marks. The [crossed comparison](opposite.md) separates overlapping labels explicitly.

In both source panels, distal status requires the *original center* to lie more than 2 kb from any gene or transcript start, RefSeq start or FANTOM5 CAGE interval used in the [annotation analysis](../acquisition/annotation.py), and from both UCSC CpG island annotations. This is different from the earlier `primary` filter used for the atlas's own distal markers, which uses distance to a protein-coding start, an island exclusion and the atlas's intronic or intergenic label.

### One reference element per observation

I independently recovered the nearest clean reference center and the original lower-coordinate tie rule for every source row. The primary criterion is center distance ≤250 bp. This puts the tile center or summit inside the atlas element. The `wide` variant allows ≤500 bp as in the earlier analysis. I then apply visibility at that element. When multiple eligible tiles have the same closest element I retain the nearest source center, breaking ties by its lower coordinate. This takes place before testing subgroup membership. The same rule is applied within the separate summit panel. Exact nearest mappings, eligibility and duplicate handling are in [source_mapping.parquet](results/source_mapping.parquet). [Every denominator](results/support.tsv) includes the original counts, close matches, visible matches, duplicate exclusions, distinct 25 kb bins and retained elements.

The analysis compares bulk counts and normal reference profiles in exactly the same 501 bp. For transport to the original populations I also recounted all source tiles at their own 500 and 1,000 bp intervals, and RING1B summits at ±200 and ±500 bp, without requiring an atlas match. [Subset effects](results/source_effects.tsv.gz) and [direct contrasts](results/source_ratios.tsv.gz) distinguish changed membership from moving the center. A missing reference match provides no state profile.

## Signal definition

I verified the input SHA-256 values for the [original fragment tables](../fragments/README.md). Each interval runs from the outer left alignment base to the exclusive right boundary. Each is a primary proper pair on one autosome. I required both mates at MAPQ ≥30 and retained one fragment per unique pair of endpoints. This can merge independent molecules with identical endpoints in bulk. The primary measurement counts two shifted points for each retained pair, `left + 4` and `left + span − 5`, whenever they lie in the half-open interval. The smallest retained span is 25 bp. The two ends are observations of accessibility within a sample. They never supply separate degrees of freedom.

I compared retaining duplicate endpoints (`end_dup`), unshifted outer bases (`end_raw`), the left middle base of a fragment (`mid`), the original events of fragments <100 bp (`end_short`) and ≥100 bp (`end_long`). These checks use the same animals. The [independent checks](logs/count_1.log) include direct counting at 2,280 windows and agreement with all 131,550 previously measured 1 kb midpoint totals. The [second endpoint implementation](code/audit_response.py) uses a different deduplication and point-to-interval lookup. See [recount](results/endpoint_recount.tsv).

The released single-nucleus matrix counts insertions up to a ceiling of five per cell and peak. I used the [verified source-library aggregates](../lineage/reference_matrix.R), split by postnatal age, sex and annotated state. The 19-state model includes 28,579 nuclei, with 11 P63 classes and eight P4–14 granule profiles. [Exact samples, nuclei, fragments and counts](results/states.tsv). A class must have both reference sexes and ≥10 pooled nuclei at P63. This leaves [seven nuclei across five other labels](results/p63_omitted.tsv) out of the main P63 panel. No new classes were inferred in Bap1 tissue.

The main reference profile sums counts in each library and class. When pooling samples I sum before scaling. A complementary analysis gives each nucleus equal weight after scaling by its own distant-element count. Reference nuclei are not independent experimental replicates for genotype. The two normal library series are labeled F and M for the female and male atlas libraries at each age. Marker design and profile evaluation use opposite series. This separates the count observations in the ranking and evaluation stages. Peak calling, embedding, cell labels and the state definitions used information from the combined study.

## Inference on the bulk measurements

My default denominator contains every eligible element with center more than 5 kb from every candidate tile and summit center across all four assignments, leaving 50,091 elements. The `distant` sensitivity uses >10 kb. “Relative ATAC” means the mean count per element divided by the same library's mean count in the denominator. A denominator can itself change. Taking the ratio of two groups cancels this common scalar exactly, even for independently scaled libraries. I add no offset to a group-level ATAC ratio. The group effects are log ratios of average counts, so highly accessible loci can contribute disproportionately.

Unless noted, I use the mean of within-library log₂ ratios, then compare mutants minus controls with a collection intercept. The design has 9 residual degrees of freedom and common variance. The plotted 95% t intervals describe sampling of libraries for fixed loci and weights. Reassigning labels within collections gives 400 possibilities under exchangeability, including the true labels. These diagnostics do not adjust for the exploration of many panels and models. A held-out collection alone has 3+3 libraries, 4 residual degrees of freedom and 20 possible reassignments. The smallest attainable two-sided fraction for its simple effect is 2/20. Separate within-study predictions use the log of arithmetic group means to respect mixture linearity. See [model definitions](models.md) for the distinction.

[Single-site recurrence](results/element_signs.tsv) compares the two genotype means of relative ATAC separately in each collection. Small differences can reverse under another denominator or depth. Recurrence is a count of signs without a significance threshold. The sitewise sensitivity requires ten pooled shifted events in each collection. [Recurrence ratios](results/recurrence.tsv) use a chromosome jackknife on the log of the ratio, and also compare frequency differences after label reassignment. A reversed genotype label swaps the meaning of “both up” and “both down,” so the reassignment fraction for an individual direction need not be symmetric.

I separate the sensitivity to genomic composition from sampling of libraries. The chromosome jackknife uses the square root of 18/19 times the sum of squared deviations of the 19 leave-one-chromosome estimates around their mean, and a t critical value with 18 degrees of freedom. These are approximate genomic intervals, conditional on the libraries. Chromosomes differ in size and information. [Additional tests](results/regional_counts.tsv) give equal weight to 25 or 100 kb blocks within each group, remove the vicinity of early-only RING1B peaks, or remove tiles overlapping tested RING1B peaks. Deletions generally retain the original weights outside the deleted chromosome. The [refit analysis](results/refit.tsv) rebalances each remaining genomic set and reselects the direct age markers, holding the denominator definition and reference scaling fixed.

## Matching normal accessibility

For each peak, I express each state's aggregate count relative to the same state's distant-element mean. I balance these linear means so that under a simple normal mixture equal group means would imply equal expected ATAC for every possible combination of the reference states. If the two reference profiles still differ, the log₂ ratio of their expected activities under any single mixture lies between the smallest and largest log₂ ratios across the classes. The maximal possible contrast between genotypes is therefore the width of that range. This property follows by weighting class ratios by each class's contribution to the denominator group.

[Weighting code](code/weighting.py) centers, standardizes and whitens the feature matrix, discarding only negligible numerical eigenvalues. In the paired analysis I tilt the two distributions in opposite directions with normalized exponential weights. I minimize the sum of the two log normalizers plus a quadratic penalty of 10⁻⁵ times half the squared coefficient norm. The gradient is the mismatch in means plus the penalty derivative. For a fixed foreground I tilt only the comparison population. The [four-group version](code/crossed.py) uses four tilts summing to zero. This is a regularized application of [entropy balancing](references.md), with no causal estimand.

I show maximum weights, imbalance, weighted effective size 1/Σw² for unit-sum weights and, in the two-group case, concentration after grouping into 25 kb bins. The diagnostic `adequate` requires effective sizes ≥15, maximum weight ≤0.15 and discrepancy <0.03 in the whitened means. This screen cannot guarantee overlap. I preserve the low-support variants.

The context sensitivity adds GC and its square, log-transformed CpG count, log start distance, proximity to a coding start, CpG island overlap, log nearest-element spacing, external CTCF overlap, intergenic annotation, extra-flank visibility and log normal P14 and P63 signals. For the [control match](results/match_control.tsv.gz) it also includes mean relative adult control ATAC and log₂(control + 0.25) from the *other collection*. The `scaled` variant multiplies each state's local reference signal by (training control + 0.25)/(0.9 P63 granule + 0.1 average other P63 + 0.25) before matching. The offset is in units of the distant-element mean. The [age analyses](ages.md) adjust their own sets of covariates.

I first select or weight sites from one normal library series. The other series estimates the remaining differences between the weighted profiles for [held-out bounds](results/matched_range.tsv). The pooled fit assesses agreement conditional on the exact profiles already balanced and thus cannot independently validate transfer. A fit on one normal reference and a control ATAC collection is evaluated with the other normal series and the other ATAC collection. All role swaps reuse data. See [all pair definitions](results/panels.parquet), [observations](results/libraries.tsv.gz) and [study chronology](predictions.md).
