<!-- reviews/mixture_critique/README.md -->
# Could a different mixture explain the CG contrast?

**No change in DNA weights among the seven well-covered mature classes reproduces the contrast at their shared sites. A broader mixture explanation has to account for much larger changes inside these same panels.** In an exploratory comparison chosen in one adult DNA batch and measured in the other, explaining the strongest tenth requires shifting at least **26% of the DNA** between fixed profiles even if the relevant cell states are entirely absent from the atlas and there is a uniform genotype offset. This is a constraint on a model of the data. It does not identify a change within granule cells.

[Scope and timing](plan.md) · [Derivations](technical.md) · [New public DNA reference](sources.md) · [Reproduction and logs](reproduce.md)

## Rechecking the original claim

I used the two disjoint groups from [the original analysis](../../investigations/direction/mixture.md). Both normally gain at least 20 points of total modified CG. In A, adult mutant H3K4me3 and RING1B are higher. In B, adult mutant H3K27ac is lower. The DNA changes below are mutant minus control percentages. The positive contrast is the change in B minus that in A.

I recovered the reported effects and reference profiles from retained library and individual nucleus data. Across 248 comparisons the [largest absolute discrepancy](logs/core.log) was below 0.000001 point. On 2,926–3,055 A and 6,682–6,808 B windows with at least one identical CpG in seven mature reference classes, the contrast is **17.25 points**. Even replacing every measured DNA source by another gives at most **7.03**. [Each adult sex-by-batch comparison](results/fold_bounds.tsv) exceeds its own limit by at least 9.47 points. The seven-class discrepancy persists on omitting any source preparation or dissection and on subdividing granule nuclei by region or cluster.

The twelve-class result is less secure. Using identical dyads leaves as few as 357 A and 702 B windows. Allowing the underlying mixtures to differ in every split raises its average limit from 8.13 to 8.30 points against 17.04. Finer granule subdivisions or dropping an entire dissection can remove the discrepancy on smaller subsets. Among the 391 individual nuclei, none had an A minus B value as negative as that in mutant DNA measured on exactly that nucleus's sites. Each has at least 244 windows on both sides. Nuclei were purposefully sampled and have different sites. [Coverage and omissions](results/coverage_limits.tsv) · [Cell scores](results/nucleus_summary.tsv)

## What the developing granule profiles add

**The normal granule references differ strongly in absolute modification but very little in the contrast.** The [public DNA search](sources.md) identified [Laas et al.](https://doi.org/10.64898/2026.05.05.722847) BS-only sequencing of enriched P7 precursors and sorted P21 granule nuclei. I used Methbase's processing of the original reads. I used the [deposited tracks](sources.md#why-the-deposited-marks-cannot-recover-the-total) separately to check coverage and subtraction. Each age has one preparation record. Age, purification, chemistry and laboratory can all contribute to differences from mature reference nuclei.

![DNA percentages in A minus B for laboratory and reference sources](results/profiles.png)

[Vector figure](results/profiles.pdf) · [Plotted values](results/plotted.tsv) · [Code](figure.py). The shaded range is the seven mature classes. MLI denotes molecular layer interneurons. A filled dot for P12 or adult laboratory DNA averages the four overlapping selections. The upper tenth on the right was ranked in the opposite adult DNA batch. Each column requires identical positions across sources within an assignment, including ≥5 calls per dyad at both public ages. The tissue-specific levels need not transfer across experiments.

| Source on this support | A | B | A minus B |
|---|---:|---:|---:|
| P7 precursors | 23.40 | 34.64 | −11.25 |
| P12 control cerebellar DNA | 26.64 | 38.18 | −11.54 |
| P21 granule nuclei | 30.76 | 41.25 | −10.49 |
| Mature granule reference | 53.20 | 64.38 | −11.18 |
| Adult lab controls | 60.44 | 69.75 | −9.31 |
| Adult lab mutants | 50.10 | 76.65 | −26.56 |

Exchanging all of the mature granule profile for the measured precursor profile would lower A and B by 29.81 and 29.74 points, respectively. It would change A minus B by just −0.07 [−0.93,+0.80] points. Substituting P21 would change it by +0.69 [+0.09,+1.29]. The actual mutant minus control change in A minus B is −17.25. All intervals in this review resample chromosomes, holding measured DNA and assignments fixed.

For example, matching the decrease of 10.35 points in A would require shifting 34.7% of all DNA from the mature granule profile to P7, assuming no other changes. This predicts **−10.32 points in B, where we observe +6.91**. Using P21 in the same calculation predicts −10.66. This is a [prediction calibrated on A](results/substitution.tsv), with no independent estimate of cell abundance. Even the adult lab control contrast falls 1.18 points above the nearest of these ten normal profiles. An absolute fit of reference levels requires calibration. The range comparison relies on the differences between reference profiles carrying over.

Including the two earlier granule preparations and P12 control DNA with the seven mature classes gives a maximum shift of **7.80** points, a shortfall of **9.45** [7.53,11.28]. The shortfall is 9.51 requiring one public call and 9.96 requiring ten. Including He et al.’s two normal WGBS age groups and the independent adult nanopore reference on still narrower common support gives 7.77 [5.79,9.65]. The strongest tenth has a shortfall of 21.17 [17.50,25.11] on the seven-class plus early support. Its twelve-class version has as few as 41 and 58 windows and is inconclusive [−5.16,+24.86]. [Every level](results/laas_levels.tsv) · [All comparisons and sensitivity](results/laas_summary.tsv)

An arbitrary recovery change for one cell class relative to another between panels could weaken this constraint. Including the three earlier profiles lowers the minimum relative recovery ratio from 4.88 in the initial adult-only calculation to 2.34 in the new comparison. This is one reason to distinguish a failure of uniform DNA substitution from a general exclusion of all cell-state explanations.

## A larger constraint that needs no reference atlas

In the adult DNA batch used to select the normal rise, I ranked windows by the observed genotype difference. I took the largest decreases in A and largest increases in B, retaining the strongest tenth within each group. I then measured both sets in the other adult batch. The rank uses adult mutant DNA, so this tests how reproducible the large differences are across batches. The same analysis was repeated for both P12 screens and both adult batches. Four distinct pairs of measured DNA pools carry the adult evidence.

| Fraction retained | A windows | B windows | ΔA | ΔB | Minimum DNA shift with uniform offset | Minimum control DNA replaced without an offset |
|---|---:|---:|---:|---:|---:|---:|
| All | 3,032–3,173 | 6,988–7,126 | −10.34 | +6.77 | 8.55% | 22.66% |
| Strongest 10% | 304–318 | 699–713 | −27.62 | +24.46 | 26.04% | 50.60% |

These estimates use all eligible positions shared by the 16 lab libraries. In the first assignment the test-batch changes reach at least five points in the predicted direction at **310/314** A and **696/704** B windows. They reach at least 20 points at 241/314 and 454/704. One A and zero B estimates reach five points in the opposite direction. The remaining three assignments show similar rates. [All assignments and thresholds](results/rank_check.tsv) · [Bootstrap bounds](results/bounds.tsv) · [Individual pool estimates](results/split_results.tsv)

* The strongest tenth gives a 52.08-point contrast [50.75,53.40]. The largest possible change in a two-panel difference is 200 points per unit of shifted DNA. This gives a 26.04% [25.38,26.70] lower bound on average total variation in DNA weights. Without a genotype offset, the larger single-arm change gives 27.62% [26.09,29.08]. Intervals here resample chromosomes conditional on the selected groups and measured pools. They do not include uncertainty across mice, reference preparations or analytical choices.
* Under the stronger assumption of replacing a common fraction of representative adult control DNA with an arbitrary source, the minimum 50.60% replacement [49.38,51.78] would require that source to be 4.19% modified in A and 100% in B. A component with that profile could constitute at most 20.17% of the P12 control DNA. Even replacing all adult DNA gives an upper bound of 26.50% for the corresponding component at P12. Selective loss of a particular control subpopulation is a different model. [How these bounds work](technical.md#a-state-that-was-also-present-at-p12) · [All fractions](results/occupancy.tsv)
* The same ranking gives pilot WGBS changes of −30.31 and +24.98 points for the first male pair, −26.19 and +28.72 for the second. Their contrasts are 55.29 [45.55,64.28] and 54.91 [36.67,71.82]. Each pair uses windows ranked using the other batch. The first covers 152 A and 348–359 B windows. The second covers only 46–47 A and 100–104 B. These donors also contributed to the measured evoC pools. The pilot checks a second chemistry with shared biological material.

## How little could break the original argument?

Three different assumptions matter.

1. **Unrepresented cell profiles.** In the seven-class calculation the original panel averages alone can be matched with just 5.30% missing DNA per condition, if all other DNA changes class and the missing profiles are opposite extremes. Adding the strongest tenth and the other nine tenths as separate groups increases this minimum to 12.59–12.81% across assignments. Allowing missing material only in mutants raises it to 29.40–30.09%. These fits allow an unrestricted uniform genotype offset and match differences, without requiring absolute percentages to transfer. [Optimization and adverse examples](technical.md#unknown-components-added-to-the-measured-classes)
2. **Unobserved dyads.** Extrapolating to every laboratory site is risky. For the full seven-class comparison, allowing any missed reference CpG to take any value can increase the possible shift to about 25 points. Matching the lab contrast then requires at least one class and panel's missed sites to differ from its measured sites by 29–34 points in the weighted mean. With twelve classes, sparsity makes about four points sufficient for this contrast alone. Filling in absent values cannot repair the discrepancy at the jointly measured sites. [Missing-site calculations](results/missing_dyads.tsv)
3. **Differential recovery.** The adult mutant/control depth ratio in A divided by that in B averages 0.954, falling to 0.893 in the strongest tenth. Restricting to windows with normalized depth ratios within 10% of one leaves 16.36 and 51.70 points, respectively. Cell-specific recovery that varies by panel and preferential recovery of modified versus unmodified calls have different consequences. The former would need at least a 4.88-fold change in relative recovery between some measured classes across the two panels, or 2.58-fold with P12 bulk added. More flexible molecule-level bias remains possible. [Assumptions and thresholds](technical.md#two-kinds-of-differential-recovery)

I would retain the conclusion about the specific reference mixtures, and qualify any inference about cell counts, a general maturation delay or a cell-autonomous response. Neither these profiles nor normal accessibility data measure state abundance in these particular DNA libraries.
