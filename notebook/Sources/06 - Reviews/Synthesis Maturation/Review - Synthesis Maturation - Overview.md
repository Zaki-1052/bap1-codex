<!-- reviews/synthesis_maturation/README.md -->
# Normal development preserves a similarity that adult Bap1 loss breaks

**Two groups of sites matched in the lab’s controls also have remarkably similar mean amounts of modified CG in three other studies.** At their centers, differences range from −0.64 to +0.16 percentage points across seven external profiles, from young granule precursors to 79-week cerebellum. The difference is **+15.54 points** in adult mutants and +0.52 in adult controls. A change in representation among these measured ages would miss the divergence, even if combined with a common change in background modification.

[Decision and prior knowledge](decision.md) · [Measurements, assumptions and limits](methods.md) · [Rerun and checks](reproduce.md) · [Phase 2 study](../../investigations/discordance/plan.md)

![Modified CG levels at the two sets of cores and the differences in their surroundings](figures/normal_gap.png)

[Figure PDF](figures/normal_gap.pdf) · [Editable SVG](figures/normal_gap.svg) · [Estimates and genomic intervals](results/figure_values.tsv) · [Individual samples](results/figure_samples.tsv) · [Per-window measurements](results/figure_windows.parquet) · [Weights](results/figure_weights.parquet)

## The evidence that changes my view

The [original comparison](../../investigations/masking/ubiquitin.md) selected two disjoint groups of 500 bp windows where control DNA normally gains at least 20 points of total modified CG. In one group (KR), adult mutant H3K4me3 and RING1B measurements are higher. In the other (Ac), adult H3K27ac is lower. Both groups were selected for a relative increase in H2AK119ub. They were matched on the size of that signal change, control DNA at both ages and other features. I used the same fitted weights with the new chromosome 8 and artifact exclusions. I restricted to CpGs measured in every profile in the figure and kept the same windows across all bands. The two groups have different sites.

| Mean modified CG at the center (%) | KR | Ac | Ac − KR, points |
|---|---:|---:|---:|
| P5–7 enriched granule precursors, Laas | 27.13 | 26.49 | −0.64 |
| P21 sorted granule nuclei, Laas | 33.07 | 32.65 | −0.42 |
| Mature granule nuclei, Liu | 57.08 | 56.84 | −0.23 |
| Seven-week cerebellum, He | 54.18 | 54.24 | +0.06 |
| 79-week cerebellum, He | 62.09 | 62.03 | −0.06 |
| Lab P12 controls | 29.81 | 29.43 | −0.39 |
| Lab P12 mutants | 29.94 | 32.37 | +2.43 |
| Lab adult controls | 63.77 | 64.28 | +0.52 |
| Lab adult mutants | 56.16 | 71.69 | **+15.54** |

The five external rows summarize **seven** profiles. The two He ages have two mice each. The other external rows give one profile per age. The Laas series is a [preprint](https://doi.org/10.64898/2026.05.05.722847) with one preparation per age. [Liu et al.](https://doi.org/10.1038/s41586-023-06805-y) supply a pooled profile from 96 sampled mature granule nuclei. [He et al.](https://doi.org/10.1126/sciadv.aba0521) measured whole cerebellum. Distinct preparations, ages and chemistry preclude treating these as one time series. The four individual He differences are +0.16, −0.03, −0.02 and −0.09. These are descriptive point estimates. The intervals allow differences of a few points. No equivalence test was specified.

The original lab controls influenced selection and weights. The external studies did **not** enter this read-based match. Their data check whether the similarity of normal DNA transfers. They supply no new Bap1 perturbation. Average measured H2AK119ub increases after restricting coverage remain +0.753 log₂ in KR and +0.754 in Ac. Mean accessibility changes differ (+0.34 versus −0.14 log₂ on the archived count definition). The [assignment table](results/extended_ub.tsv) shows that each arm retains over 95% of the starting weight. Across assignments 547–575 KR and 1,480–1,599 Ac windows enter. There are [760 and 2,726 distinct windows](logs/export.log) across assignments.

## The joint spatial comparison is more informative than the depressed center alone

Outer DNA, 3–12.5 kb from each center, already differs between these groups in normal tissue. Across the five external age means the Ac group has 5.08–6.90 points less modified CG there. The two groups' similar core levels thus occur in different surroundings.

For each profile I subtracted its Ac-minus-KR gap in outer DNA from the corresponding gap at the core. This measures how specifically the two groups differ at the center. It cancels any additive effect shared between the two groups at a given distance. It also cancels a uniform shift throughout each group’s neighborhood.

| Change in modified CG, points | P12 mutant − control | Adult mutant − control | Adult effect − P12 effect |
|---|---:|---:|---:|
| KR center | +0.13 | −7.61 | −7.74 |
| Ac center | +2.94 | +7.41 | +4.46 |
| Difference at the center (Ac − KR) | +2.82 | +15.02 | +12.20 |
| Difference in outer DNA | +0.80 | +1.66 | +0.85 |
| **Center difference minus outer difference** | **+2.01** | **+13.36** | **+11.35 [10.05, 12.79]** |

[All effects](results/extended_changes.tsv). The four adult sex-by-batch pool contrasts for the last row range from +12.62 to +13.72 points. Early contrasts span +1.34 to +2.44. Each observation is one mutant and one control DNA pool with three contributors per pool. The ages use different cohorts and preparation histories. **Intervals here describe genomic uncertainty** by resampling chromosomes with the observations and weights fixed. They are conditional on the actual mice and reference preparations.

The largest possible change in the last contrast from switching arbitrarily among the seven external profiles and the two lab control profiles is **2.35 points**. We observe 13.36. The shortfall is **11.01 [8.74, 11.87]** points. The calculation allows separate exchanges for each selection and control assignment. The cell weights have to apply to every site in a given sample. [Age range and controls](results/extended_bounds.tsv) · [Derivation](methods.md#why-a-range-is-an-upper-bound).

**A second check asks whether the result depends on outer DNA normally losing modification.** I required gains above two points in *every* band in the separate screening controls and in the two comparisons of the mature granule reference to P7 and P21. In 451–463 retained KR windows, normal development in the held-out lab controls still adds +34.97, +14.66 and +8.06 points at the core, 1–2 kb and 3–12.5 kb. The adult genotype effects there are **−7.68 [−9.02,−6.43], +0.23 [−0.36,+0.79] and +1.26 [+1.02,+1.51]**. In 939–1,036 Ac windows they are +6.86, +3.10 and +2.72. These sensitivities are exploratory. Opposite directions of group means need not occur at every window or within an individual nucleus. [All restrictions](results/conditional.tsv) · [Coverage, weights and individual assignments](results/conditional_assignments.tsv) · [Window-level observations](results/conditional_windows.parquet).

## What still fits?

**Partial maturation plus another change remains plausible for KR in isolation.** On the larger support shared with the three granule profiles, substituting enough P21 for mature granule DNA to reproduce the −7.54 point KR core effect requires a shift of 31.8%. It predicts −3.23 in outer DNA, where +1.26 is observed. Allowing an additional common offset of +7.85 points makes a shift of 64.9% fit both KR bands by construction. It predicts −0.30 at 1–2 kb, and the discrepancy from the observed +0.26 is unresolved, +0.56 [−0.14,+1.12]. But that same calculation predicts −7.94 at the Ac center where we observe +7.31. This is a sensitivity exercise. Neither number is an estimate of a cell fraction. [Profile estimates](results/cg_profiles.tsv) · [Earlier substitutions with and without offsets](results/younger_predictions.tsv).

**Broader cellular mixtures are less constrained.** Adding six other well-covered adult classes to the three granule and two control profiles raises the range to 7.51 points on their shared sites. We still observe 13.34, a shortfall of 5.83 [1.11,7.03]. It remains positive for the original KR and Ac comparison without requiring a ubiquitin gain, +3.83 [1.28,5.89]. For the separate early-only RING1B comparison the analogous seven-class range **does** cover the observed effect. Individual KR core-versus-outer shifts are also within the range. On sites shared across all 12 adult classes the estimates are too sparse to extend the exclusion. The protected CAC result is inconclusive for a mature-mixture explanation. [Profiles and coverage limitations](methods.md#what-happens-when-more-classes-enter).

The model can fail because of state changes within cells, an unrepresented developmental or abnormal cell type, unequal recovery of cellular DNA across regions or different assays. A mixture that changes the outcomes selectively in one genomic neighborhood can also elude the comparison. **I would reject an explanation solely by ordinary younger granule DNA or a uniform substitution among the well-covered profiles.** A substrate-dependent local response, feedback from DNA to chromatin and cell-type-specific developmental changes all remain viable. This result cannot establish direct protection by Polycomb, enzyme recruitment or cell autonomy.
