<!-- investigations/discordance/cores.md -->
# A local deficit inside a gaining neighborhood

**The center and the surrounding 25 kb can give opposite answers at the same locus.** In one set of normally maturing regions with a measured H2AK119ub increase, total modified CG is lower by 7.52 points at the center and higher by 1.24 points in the surrounding DNA. In a second set matched on normal DNA and the size of the H2AK119ub increase, both measurements are higher. The centers look remarkably similar in normal animals, including in other studies.

[Study design before extraction](plan.md) · [Test of reference profiles](../../reviews/synthesis_maturation/README.md) · [Independent recount](../../reviews/synthesis_recount/README.md#the-frozen-windows) · [How to reproduce it](reproduce.md)

## How these loci were chosen

The first Astra investigation screened 500 bp windows with at least five common CGs. It used separate control pools at P12 and in adulthood to select a rise of ≥20 percentage points in total modification. Among them it compared two types of **adult mutant response** in the central kilobase. One has higher H3K4me3 and RING1B (KR). The other has lower H3K27ac (Ac). Windows meeting both criteria were set aside. These are relative fragment contrasts with a minimum depth. An increase in H3K4me3 or RING1B here need not meet a differential peak cutoff.

The [original match](../regulatory_dna/methods.md) balanced normal chemistry and genomic features. The [more restrictive match](../masking/ubiquitin.md) also required H2AK119ub to increase by >0.5 log₂ on deduplicated fragments, with a minimum read count, and balanced the size of this rise and control level. Neither group is defined by a mutant DNA response. The adult marker criteria can still be markers or consequences of a shared change. The matching cannot separate these possibilities. Alternative assays on the same animals and repeated data splits do not add to the cohort.

I took the original weights, expanded the chr8 exclusion and retained common genomic support across bands for CG, CAC and companion non-CG measurements. This keeps about 97% of the matched weight in each arm of the raw H2AK119ub comparison and 761 distinct KR and 2,733 Ac windows across all assignments. The **average** contributing counts per assignment are 561 and 1,531. For each assignment, DNA differences are measured in pools left out of the original control selection and calibration. [Weights](results/weights.parquet) · [Window estimates](results/matched_assignments.tsv.gz) · [Individual pool contrasts](results/effects.tsv.gz) · [Sample design](../cohorts/README.md)

## A wider measurement changes the answer

| Adult mutant − control, percentage points | KR center | KR 1–2 kb | KR 3–12.5 kb | Ac center | Ac 1–2 kb | Ac 3–12.5 kb |
|---|---:|---:|---:|---:|---:|---:|
| **Total modified CG** | **−7.52** | +0.25 | **+1.24** | **+7.29** | +3.78 | **+2.88** |
| 5mCG | −5.26 | +0.09 | +1.62 | +8.75 | +5.15 | +4.11 |
| 5hmCG | −2.24 | +0.17 | −0.39 | −1.46 | −1.36 | −1.24 |
| Protected CAC | −0.95 | +3.07 | +1.57 | +4.27 | +5.16 | +3.42 |
| Protected CC | +0.04 | +0.19 | +0.15 | +0.25 | +0.26 | +0.17 |

[Source](results/matched_summary.tsv), `raw_U / windows`. The total includes rare calls whose type was uncertain. The full 25 kb average at KR is just **+0.27**. That value would give little reason to suspect a focal deficit. Modified CG at 1–2 kb is also close to unchanged (+0.25 [−0.29, +0.79] by chromosome), despite a substantial change in protected CAC.

The core-minus-outer difference in modified CG is −8.76 [−9.86, −7.67] at KR and +4.41 at Ac. Subtracting the first from the second gives **+13.18** [11.89, 14.47]. The four observed adult sex-by-batch differences are +13.32, +13.51, +12.34, +13.55. These estimates are conditional on the window selection. The brackets reflect deleting autosomes. The four measurements show the range across the observed pools.

**How often does the pattern occur?** I first counted 275 of 513 KR windows versus 26 in reverse among windows with positive weight in both sex assignments. The [reviewer](../../reviews/synthesis_recount/README.md) noted that each sex’s evaluation controls can help calibrate the other sex's weights. The following cleaner counts use the original screen **before calibration**, in the first of four overlapping control assignments. The two control pools in the other batch enter the outcome only. The first screen has 8,702 eligible normally gaining windows with the larger relative ubiquitin increase. Of these, 5,317 meet neither marker criterion and 71 meet both. The remaining 673 and 2,641 are compared below.

| Point pattern in a 500 bp window and its own surroundings | KR, of 673 | Ac, of 2,641 |
|---|---:|---:|
| Lower total CG at the center, higher 3–12.5 kb out | 353 | 242 |
| Opposite signs | 32 | 164 |
| First pattern in both held sex comparisons separately | 253 | 119 |
| Reverse pattern in both comparisons | 9 | 92 |
| First pattern with lower central and higher 1–2 kb CAC as well | 203 | 85 |
| Reverse pattern for both assays | 5 | 28 |

[All four screens and disjoint spans](../../reviews/synthesis_recount/results/counts.tsv) · [Original threshold counts](logs/context_data.log). At the first 463 KR windows remaining after restricting both arms to mutually disjoint 25 kb neighborhoods, the first pattern occurs in 227 and its reverse in 27. These are point estimates. The many windows with other patterns or small effects, limited counts per CG, and selective entry into the test preclude a genome-wide estimate of how often this occurs in cells.

### Sensitivity and counterexamples

* **A broader group loses the outer gain.** Without selecting H2AK119ub increase, the weighted means at KR are −8.79 at the core and −0.21 at 3–12.5 kb. The corresponding CAC changes are −2.55 and −0.39. A focal deficit is common across the two definitions. A gaining neighborhood depends on the subset. The [earlier extensive adjustment](../regulatory_dna/geography.md) also showed smaller differentiation of the groups after balancing other post-deletion chromatin. In one broader analysis both core means were negative.
* **Chromosome, coverage and peak choices.** In the raw-increase match, excluding the whole of chr8 gives −7.63 and +1.19. Limiting every CG to ≥5 calls in all libraries gives −7.73 and +1.32 among represented windows. Weighting by read depth gives −7.41 and +1.30. Restricting to centers apart from coding starts and CpG islands, to at most one control H3K27ac peak in the 25 kb span, or to a single window per fixed 25 kb bin retains the pattern. [Every variant](results/window_occurrence.tsv.gz) · [Summary](logs/prevalence.log).
* **Baseline DNA.** In separate controls the center and surroundings differ. I reweighted individual CGs in the same locus to comparable control totals at both ages. Keeping 85% of the KR and 90% of the Ac weight, the respective center-relative effects are −6.62 and +1.40. Their difference +8.02 [6.88, 9.16] compares with +12.23 on all positions in the retained sites. The held control center-minus-outer imbalances are +1.34 and +1.74 points. [Within-window comparisons](results/dynamic_range.tsv), `raw_U / core_outer / both`. The shape at KR is less sensitive to this adjustment than the positive central excess at Ac.
* **Earlier pilots.** Both available male EM comparisons support lower CAC at KR centers and a rise at 1–2 kb. The WGBS core estimates disagree in sign, −5.40 and +4.26, retaining 38% and 11% of the weight for those same-site comparisons. Both WGBS pairs show an increase at 1–2 kb. The [earlier technical problem in one pilot](../noncg/technical.md) is most concerning near accessible centers. Use only as sensitivity. [Pilot results](logs/pilots.log).
* **Another selection.** At adult RING1B gain summits lying in low-modification regions only in young controls, total CG shifts −13.63 at the 500 bp core and +0.45 farther out. In the corresponding RING1B group below the cutoff it is −2.96 and +0.46. The core CAC changes are −2.52 versus −0.70. The changes at 1–2 kb are nearly identical, +1.39 and +1.34. These separately selected sites use the same assays, and selection on RING1B at the summit guarantees a RING1B difference. [Transfer](results/matched_summary.tsv) · [Original 401 bp selection](../valleys/README.md).

## Is this just younger tissue?

![Normal and mutant centers and spatial contrast](../../reviews/synthesis_maturation/figures/normal_gap.png)

[Vector figure and explanation](../../reviews/synthesis_maturation/README.md) · [Source data](../../reviews/synthesis_maturation/results/figure_values.tsv) · [Original counts by pool](../../reviews/synthesis_maturation/results/figure_samples.tsv) · [Recalculation](../../logs/synthesis_maturation_primary.log)

Normal development moves both sets of centers substantially. The difference between them remains small. The groups were deliberately matched on lab control measurements. The seven external profiles from three independent normal studies did not enter this read-based match. Their mean Ac-minus-KR differences range from −0.64 to +0.16 points. The lab difference on the same CG positions is +0.52 in adult controls and +15.54 in adult mutants. Those individual means have uncertainty of a few points. The seven profiles include one young precursor and one P21 preparation, one pooled mature granule profile and two mice each at seven and 79 weeks. Assays, species of modified cytosine recovered, purification and age schedules differ.

**What a mixture can explain.** I would not infer a uniform delay from the KR profile on its own. A shift toward younger granule DNA plus an added offset can fit it. That same shift predicts a deficit at the Ac centers, where we instead see an excess. A more useful test first subtracts each group’s outer DNA change. On the support common to all reference profiles, this contrast differs between the two sets of sites by +2.01 in P12 mutants relative to controls and **+13.36 in adults**. The age interaction is +11.35 [10.05, 12.79 over chromosome resamples]. Replacing any mixture of these measured normal ages with any other can shift the contrast by at most 2.35 points. Any mixture’s mean lies between the most extreme reference means as long as the weights affect all loci together. [Derivation](../../reviews/synthesis_maturation/methods.md#why-a-range-is-an-upper-bound) · [Numerical bounds](../../reviews/synthesis_maturation/results/extended_bounds.tsv)

Adding further mature cell classes changes both the bound and the measurable sites. On the support shared with seven well-covered classes plus several younger and control profiles, the difference exceeds the available range by 5.83 points [1.11, 7.03]. The twelve-class restriction loses enough positions to leave the question unresolved. So do the RING1B comparison and the mature CAC mixture test. A normal reference cannot rule out a mutant-specific cell state. No result here gives a cell fraction.

I favor a regional change in the conditions for acquiring modified DNA together with local differences in which regulatory sites remain protected. The word “protected” describes a lower measured fraction than elsewhere. Continued occupancy by transcription factors, altered accessibility, a local increase of H3K4me3, recruitment driven by unmodified CpGs and TET-dependent turnover are still alternatives. [Which mechanisms fit the chromatin data?](context.md)
