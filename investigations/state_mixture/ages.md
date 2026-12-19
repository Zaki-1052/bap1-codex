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
