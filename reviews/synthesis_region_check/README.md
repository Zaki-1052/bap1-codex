<!-- reviews/synthesis_region_check/README.md -->
# One regional response with fixed proportions misses the data

**Across the same stretches of genome, different measurements distinguish how much CG is modified and what fraction of it is hydroxymethylated.** The male pilot EM-seq change in protected CAC tracks total modified CG in separate female DNA samples. The juvenile Hi-C compartment change tracks the adult female 5hmCG share. In most regions with the largest CAC increases, total CG rises and its 5hmCG share falls. These results support two useful descriptions of the phenotype. A single biological perturbation could still produce both.

[Regional study](../../investigations/discordance/regional.md) · [Question and prior evidence](plan.md) · [Independent checks and methods](methods.md) · [Results](results/)

![Adult female mutant minus control DNA across the same 85,645 bins ordered by male pilot change in CAC or P13 compartment change](results/profiles.png)

[PDF](results/profiles.pdf) · [SVG](results/profiles.svg) · [Figure values](results/figure.tsv) · [Code](code/plot.py). The two ordering measurements come from animals outside the female DNA pools. They refer to the same 25 kb regions. CAC and CG occupy different cytosines. In the right column, a higher PC1 difference means movement toward A. A region can move toward A without switching compartment.

## A restricted explanation fails

Suppose a single scalar describes the response at each region. Its consequences for total modified CG and for 5hmCG share are each proportional to that number with a constant offset. Under this model, noisy measurements of CAC and PC1 should favor the same DNA response in the same proportions, provided the DNA errors are uncorrelated with either predictor. The prediction does not require independent errors between 5hmCG share and total. Both use the same evoC counts.

| Across 85,645 jointly supported 25 kb bins | Pearson r with female Δtotal CG | Pearson r with female Δ5hmCG share |
|---|---:|---:|
| Male pilot EM-seq ΔCAC | .392 | .009 |
| P13 ΔPC1 | .037 | .439 |

The [determinant](results/response_rank.tsv) of this two-by-two table measures departure from proportionality. The model predicts zero. The observed value is **.172**, with a chromosome jackknife interval of .160 to .184. The 19 individual autosomes give [.111 to .215](results/response_rank_chrom.tsv). Replacing the share with the fraction of all CG classified as 5hmCG gives .172 as well. Subtracting local megabase means gives .160 for the first comparison. Substituting the change in H2AK119ub fragments for the EM-seq response gives .216. These are overlapping sensitivity checks on the same Bap1 study.

**The extent of separation depends on the starting state.** In a band of control DNA with 80–90% total and 5–15% share, the combinations that were weak above show substantial correlations too. Screening on one female control batch and evaluating the other gives r = .19 for CAC with share and .21 for PC1 with total in each rotation. The two determinants remain positive, .087 in 27,298 bins and .084 in 28,086 bins. Each held female batch has one pool per genotype. Selection can change the correlations. The [model and its assumptions](methods.md#a-test-of-proportional-responses) leave open varying sensitivity to a single perturbation, nonlinear relationships, cell composition effects and correlated technical errors.

## What the almost zero correlation conceals

The lower left panel bends down at the upper end. Female Δ5hmCG share averages −0.84 points at the 5th–10th percentiles of the male CAC change and −0.42 at the 85th–90th. It falls to −1.89 in the top 1%. In that last group the mean share is already high in controls (20.86%). A rise in typed modified CG can lower the share at constant 5hmCG. Here the 5hmCG mean also falls.

| In the top 857 of 85,645 bins by male pilot EM ΔCAC | Mean change | Chromosome interval |
|---|---:|---:|
| Female total modified CG, points | +3.96 | +3.56 to +4.37 |
| Female 5mCG, points | +4.49 | +3.86 to +5.12 |
| Female 5hmCG, points | −0.53 | −0.82 to −0.24 |
| Female 5hmCG share, points | −1.89 | −2.38 to −1.40 |
| Adult relative H2AK119ub, log₂ | +1.04 | +0.98 to +1.10 |
| Adult local nuclear RNA, log₂ | −0.34 | −0.40 to −0.27 |
| P13 PC1 | +0.018 | −0.005 to +0.040 |

[All percentiles and contributions to Pearson r](results/quantile_means.tsv). The near-zero correlation reflects cancellation. The top 1% alone contributes −.029 to the final r of +.009. Its direction agrees between female batches. This is a selected tail of a noisy predictor. It does not define a natural cutoff for DNA biology. When sorting by chromosome organization instead, the lowest and highest 1% of P13 ΔPC1 give mean female share responses of −3.61 and +1.01 points, while mean total responses are −0.05 and +0.28. The [group definitions](results/figure.tsv) depend on which predictor orders the bins.

**Does this combination occur in the same bins?** In the [post hoc sign check](results/signs.tsv), 581/857 (67.8%) have higher total and lower share, compared with 17,489/84,788 (20.6%) elsewhere. The prevalence ratio is 3.29 [3.06, 3.53 over chromosomes]. Only 15/857 have the reverse signs. Applying the joint rule separately to each of the two female batches gives 494/857 (57.6%) meeting it in both, compared with 10,366/84,788 (12.2%) elsewhere, a ratio of 4.71 [4.34, 5.12].

Much of this difference concerns total modification. The total estimate is positive in 832/857 versus 31,090/84,788 bins (2.65 [2.58, 2.72]). The **5hmCG fraction itself** is lower in 482/857 (56.2%) versus 51,295/84,788 (60.5%) elsewhere, a ratio of .93 [.86, 1.01]. A lower average and a smaller share therefore do not establish a greater prevalence of 5hmCG loss. Signs refer to point estimates without a significance screen. Total and share are calculated on overlapping counts.

The [rank correlation](results/metric_sensitivity.tsv) of merged deep ΔCAC with female Δshare is .192 versus Pearson r = .002. Allowing curvature in the [held-chromosome predictions](results/shape_gains.tsv), deep CAC adds .0407 to Q² for female share and .3579 for total over a constant predictor. With regional histones, RNA, accessibility, PC1 and other covariates already in the model, these gains are .0038 and .0939. The corresponding conditional numbers using only the male pilot EM measurement for CAC are .0009 and .0205. The CAC changes carry more information about total CG than about the share even when the model can accommodate curvature.

## Distinguishing RNA levels from RNA changes

In all 86,553 eligible bins, I refitted the [regional linear model](../../investigations/discordance/regional.md#what-each-measurement-adds) using independent code, then varied which RNA measurements it received. This part uses both male and female evoC pools.

| Adult DNA outcome | Added PC1 changes with no RNA | With RNA levels and counts | With RNA levels and changes |
|---|---:|---:|---:|
| Total modified CG | .0104 | .0092 | .0134 |
| 5hmCG share | .0368 | .0383 | .0100 |
| Protected CAC | .0127 | .0114 | .0133 |

[All models](results/model_gains.tsv) · [Predictors](results/variables.tsv) · [Individual chromosomes](results/refit_chrom.tsv). Numbers are gains in Q² from adding both age-specific PC1 contrasts. The H2AK119ub increment for total is similar across these three specifications (.0316, .0323, .0299). Adding the ten RNA change terms to a model that already contains RNA levels and PC1 adds .0742 for share, .0144 for total and .0033 for CAC. This restricts the original comparison in which removal of the whole RNA group removed levels and changes together. The shared information with PC1 for share largely concerns the changes. Relative nuclear abundance, RNA processing, cell state and compartment organization can all covary. These results cannot order the events. The [earlier RNA work](../../investigations/contacts/cg_response.md) uses different features, units and masks.

## Could shared animals or the unusual WGBS control explain this?

The deep tracks and adult evoC reuse the same [24 donor mice](../../investigations/cohorts/README.md). The early and adult H2AK119ub terms together improve total CG prediction by .0299 without the deep CAC change and .0024 with it. In the 85,645 pilot-supported bins, the corresponding comparison between male pilot DNA and female adult DNA is .0266 without the two pilots and .0154 with them. Including their CC changes instead gives .0266. Lower precision of the pilot measurements, donor overlap in the deep data or biological differences among cohorts could contribute to the attenuation gap.

The two pilot chemistries use the same four males. Their joint increment for female total CG is .0246. Removing the [anomalous control 3139](../../investigations/noncg/technical.md) from WGBS gives .0230, and removing it from both pilots gives .0166. Removing both H3K36 measurements from the original model gives .0263. Adding control DNA levels from a separate female batch yields .0219 for total and .0004–.0006 for share in each of the two batch rotations. [Model details](results/model_gains.tsv). Different chemistry and disjoint donors address specific biases. They leave genomic confounding, selection of sites measured in all libraries and unknown shared cell states.

## Verification and proposed register entry

All 66 primary and disjoint gains I refitted matched the [original estimates](results/refit_checks.tsv) within 1.2 × 10⁻¹⁵. From retained components, I recovered all 4,214,256 regional CG means, 322 rank correlations, both PC1 changes, local RNA and raw histone contrasts, the Opus map summaries and the DNA result at the 427 strongest eligible H3K27me3 regions. [Targeted direct CAC reads](results/cac_recount.tsv) and [all external checks](results/external_checks.tsv) support direction and coordinate assignment. [Methods and scope](methods.md) distinguish refitting from summarizing stored losses. These are checks of the calculation, with no new biological cohort.

**Proposed S4 follow-up.** After seeing the primary regional associations, test whether noisy linear measurements of one response with fixed loadings could suffice. Male EM ΔCAC and P13 ΔPC1 show different associations with adult female total and share (determinant .172 [.160, .184]). Dependence on starting DNA state and the curved ΔCAC–share relationship qualify any claim of independence. In the top 1% of male ΔCAC, female total rises 3.96 points while share falls 1.89. Most additional PC1 information for share overlaps RNA changes. This constrains proportionality and does not identify the number of causal mechanisms. [Decision record](plan.md) · [All tests](results/) · [Scripts](code/)
