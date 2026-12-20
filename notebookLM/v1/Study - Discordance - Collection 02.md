# Study - Discordance - Context

<!-- investigations/discordance/context.md -->
# Does Polycomb keep the DNA at these centers unmodified?

**I would treat Polycomb protection as a candidate mechanism.** A relative H2AK119ub increase of similar size occurs at two sets of regions with opposite changes in total modified CG. Both groups gain H3K27me3 signal on average. The more distinctive difference at the centers that fall short is a gain of H3K4me3 together with increased accessibility. The measured adult H3K36me2 profile weakens one specific explanation for the deficit. It provides no evidence for a simple loss of that mark concentrated at the center.

[Prior expectations](context_plan.md) · [Original weights and outcomes](cores.md) · [Primary biochemical evidence](../../reviews/synthesis_mechanism/README.md)

## Which features differ?

The table uses the [raw H2AK119ub match](../masking/ubiquitin.md) after the new artifact and common support masks. Both groups normally gain total CG and have similar control DNA levels. KR was selected for high H3K4me3 and RING1B changes. Ac was selected for a large decrease in H3K27ac. The two responses need not be siblings in one biochemical pathway.

| Central-kilobase measurement unless specified | KR | Ac |
|---|---:|---:|
| Reference CGs per 500 bp | 8.43 | 8.46 |
| CG observed / expected per 500 bp | 0.329 | 0.331 |
| Adult H2AK119ub change | +0.754 | +0.754 |
| P12 H3K27me3 change | +0.51 | +0.58 |
| Adult H3K27me3 change | +0.97 | +1.19 |
| P12 H3K27ac change | −0.19 | −0.45 |
| Adult H3K27ac change | +0.21 | −1.01 |
| Adult accessibility change | +0.36 | −0.16 |
| Adult H2A.Z change | +0.35 | −0.73 |
| Adult control H3K36me2 level | 2.03 | 2.47 |
| Adult H3K36me2 change | +0.06 | −0.27 |

[Means and support by assignment](results/context_frozen.tsv) · [Computation](code/context_data.py). Chromatin values are means of log₂ changes, or levels with an offset, in relative units. For H2A.Z and H3K36me2 I used the recorded plotting tracks. For the other rows I used high-quality fragments, excluding ATAC mutant 1 and its same-numbered control in the new profile. The original marker definitions remain fixed. The signs of small values can change with normalization. Comparisons between groups within a mark are more informative than the magnitude of any one row. Sequence and H2AK119ub similarity were design goals.

Three implications matter for [Fable's proposed mechanism](../../reviews/FABLE_REVIEW.md#the-fork-polycomb-captures-cpg-rich-elements-before-dnmt3a-gets-them).

* Early H3K27me3 and H3K27ac differences around the [separate RING1B summits](../valleys/chromatin.md) precede a large adult deficit in the cohort comparison. Their early center-to-flank contrasts are small. In the table above early H3K27me3 increases in both groups. An early regional difference does not demonstrate that PRC2 arrived at a core before DNA modification changed. There is no comparable early H3K4me3 mutant contrast, and the [archived PRC2 panel](../prc2_panel/README.md) failed quality checks.
* The response bearing the largest H3K4me3 gains actually starts from **lower** H3K27ac and H3K36me2 in controls. In the mutant the center is relatively open. H2A.Z also differs. An open H3K4me3-rich core could be less permissive to productive methylation. Reduced DNA modification could itself favor CpG-sensitive chromatin regulators. [The published experiments](../../reviews/synthesis_mechanism/evidence.md) allow both directions. [Little accumulated local RNA](../local_rna/README.md) at many affected distal sites limits one transcriptional account.
* A KR window is usually outside a CpG island. In the [initial 144 RING1B summits](../acquisition/activation.md#what-are-the-ring1b-sites) whose early low-modification region disappears in adults, no summit base falls inside an annotated UCSC CpG island. Of 100 distal sites, 91 overlap an annotated regulatory element. Average reference accessibility peaks around differentiation. This observation does not establish an individual developmental course for every site.

## Could a shortage of H3K36me2 explain the difference?

The order of mark deposition could matter. On a nucleosome that already carries both modifications, H2AK119ub can favor DNMT3A1 binding and H3K36me2 can stimulate productive methylation in a reconstituted system. [Wapenaar et al.](https://doi.org/10.1038/s44319-024-00306-3) In other systems, H2A ubiquitination interferes with depositing H3K36 methylation in the first place. [Yuan et al.](https://doi.org/10.1074/jbc.M113.475996) In RING1A-deficient mouse stem cells, loss of RING1B raises H3K36me2 and DNA methylation in valleys. Additional Nsd1 loss attenuates both changes. [Lu et al., Fig. 8](https://www.nature.com/articles/s41556-025-01805-8/figures/8) Those cells, region definitions and perturbations differ from the neuronal study.

I [predicted](plan.md#a-discriminating-prediction-for-h3k36me2) a relative depletion at the center if this process persists in adult mutants. In each H3K36me2 library I divided mean signal at the core by mean signal in the comparison band. An overall multiplicative scaling factor cancels. The five unambiguous controls and five mutants give the following mutant-minus-control changes in log₂ ratios, with nominal Welch intervals across libraries.

| Region | Core relative to 1–2 kb | Core relative to 3–12.5 kb |
|---|---:|---:|
| KR with a raw H2AK119ub increase | +0.007 [−0.045, +0.058] | +0.074 [+0.012, +0.137] |
| KR without requiring a local H2AK119ub increase | +0.043 [+0.020, +0.065] | +0.113 [+0.085, +0.142] |
| Adult RING1B gain in a low region only at P12 in controls | +0.092 [+0.006, +0.179] | +0.221 [+0.144, +0.299] |

[Library measurements](results/mark_by_library.parquet) · [Intervals, other marks and alternative summaries](results/mark_ratios.tsv.gz) · [Source](code/mark_ratios.py). For the first row, adding the [sixth pair](../cohorts/README.md#a-name-changed-between-preparation-and-sequencing) changes the point estimates to −0.006 and +0.071. Using a 1 kb central interval gives +0.015 and +0.082 in the primary set. Different starting concentrations, recovery or antibody specificity could affect a ratio even without a change in local H3K36me2 molecules. I cannot test a transient juvenile deficit. The K36 libraries share animals with the second adult DNA batch.

## Can normal tissue tell us which sites are susceptible?

I predicted mutant-minus-control total modified CG at 500 bp windows on other chromosomes and in the other sex. This is retrospective. Labeling a window as normally gaining uses two control pools from each age, leaving different controls for the DNA comparisons. I tested two screens, suffix 1 with batch 1 and suffix 2 with batch 2. For each I fit outcomes on one sex and scored the other in the remaining batch, then exchanged them. The model never had access to the held chromosomes’ outcomes. These splits still reuse the same cohorts.

Models trained among **all** qualifying normal gains were scored on the full set and in particular on the subset with positive raw H2AK119ub changes above 0.5 log₂. That group includes 8,702 or 8,719 windows, most outside the two selected classes. The score is one minus the ratio of squared prediction error to the sum of squared deviations from the observed mean in the evaluated population. A negative score is possible. The columns show scores averaged over the two test sexes in each batch.

| Measurements provided | Adult DNA batch 2 | Batch 1, no shared K36 donors |
|---|---:|---:|
| Reference CG count, observed / expected, GC and control H3K36me2 | .002 | .005 |
| Normal profiles, sequence and early control marks without lab DNA | .183 | .172 |
| All control terms except H3K36me2 | .285 | .272 |
| All control terms | .293 | .278 |
| Controls, early histone responses and adult ubiquitin response | .355 | .335 |
| Previous row plus changes in H3K4me3 and RING1B | .463 | .437 |
| Same starting model plus H3K27ac and accessibility changes instead | .410 | .388 |
| All selected chromatin measurements | .519 | .487 |

[Scores by fold](results/context_folds.tsv) · [Features](results/context_terms.tsv) · [Fitted comparison](code/context_model.py) · [Results on all windows and other subsets](results/context_performance.tsv). The control terms include sequence, normal accessibility and acetylation profiles in other studies, control DNA both ages, control histones, accessibility and nearby measurements. “Early” has only the lab's young control chromatin and external normal profiles extending to adulthood. Thus it is not a prospective test from P12 alone.

The strongest control model still has practical value. In the first screen it predicts two extreme fifths of 1,740 sites each. One held sex shows a mean −4.87-point change in the low fifth and +12.56 in the high fifth. The corresponding counts with estimates beyond −5 and +5 points are 807 and 1,298 respectively. The other sex gives −4.37 versus +12.31 and counts of 777 and 1,278. Sites are selected by the scores, so these are predictions at locations, not frequencies of true biological effects.

**What happens to the earlier matched groups?** Among the four comparable assignments the actual KR and Ac means are −7.45 and +7.29 points. The model with CpG features and H3K36me2 alone predicts −0.56 and +1.06. All control features give −1.80 and +3.61. Adding the early responses and adult H2AK119ub gives −0.34 and +5.44. Adding H3K4me3 and RING1B changes to that model gives −6.73 and +7.14. The latter terms helped select the groups. Repeating training without any site meeting either group's marker rule, the full model still predicts −5.46 and +3.96. The control model under this restriction gives −1.79 and +0.40. [Transfer for each assignment](results/context_transfer.tsv) · [Marker groups before matching](results/context_groups.tsv)

Several responses carry overlapping information. Removing H3K4me3 and RING1B from the full model leaves a score of .484 versus .503 averaged over all four held estimates among the higher ubiquitin sites. Even apparent dominance of one mark depends on which others enter. Reference K36 and sequence alone do not provide an adequate rule in these eligible windows. This does not rule out a substrate requirement at the level of individual nucleosomes.

## Are these the sites that become new H3K27me3 peaks?

The [earlier study](../polycomb/adult.md) asked whether 4,752 active H2AK119ub gain summits outside control H3K27me3 peaks become covered by a new peak. Fifty-four do. The new question concerns 500 bp windows selected for normal DNA acquisition and adult marker changes. The requirements differ substantially.

**Only six** of the 761 KR windows in the raw-increase comparison contain even one of the 4,752 eligible summit bases. None of those six is a new-peak event. Within 1 kb, 31 KR windows reach 26 eligible summits and none of the 54 events. Of the 2,733 Ac windows, 87 contain an eligible summit, four a new event. The tiny common population precludes a direct mechanistic comparison. In contrast, using any overlap with a full differential H3K27me3 **gain** interval, 118/761 KR and 124/2,733 Ac windows qualify, irrespective of an existing peak. [All overlap opportunities](results/peak_opportunities.tsv) · [Full-width BED](../../paper/fullpeaks/adult_H3K27me3.bed.gz) · [Calculation](code/overlap.py)

I would keep two hypotheses separate. Some sites acquire a low level of H3K27me3 during a broader response of active chromatin. At others, focal CpG accessibility, H3K4me3 and PRC1-associated signal accompany reduced DNA acquisition. Different molecular histories could produce these combinations in bulk. Bivalency, PRC2 recruitment and a substrate-level competition with DNA methylation are still open.


---

# Study - Discordance - Cores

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
