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
