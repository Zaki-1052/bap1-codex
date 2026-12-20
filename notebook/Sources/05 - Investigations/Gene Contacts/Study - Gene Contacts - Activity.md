<!-- investigations/gene_contacts/activity.md -->
# The normal gene and the local element predict different parts of the response

**A gene average captures much more of the repeatable change in 5hmCG share than of the change in total modified CG.** Normal granule-cell expression helps predict the first even in other animals. Normal local acetylation helps predict where total CG changes within a gene. These findings give a reason to report a DNA change both at the gene and at its regulatory regions.

[Gene identity and contacts](README.md) · [Decisions](plan.md) · [Analysis and reproduction](methods.md) · [New chemistry in the same genes](../discordance/chemistry.md)

![Gene contributions and the acetylation comparison](../../synthesis/figures/gene_scale.png)

[Figure PDF](../../synthesis/figures/gene_scale.pdf) · [SVG](../../synthesis/figures/gene_scale.svg) · [Variance table](results/anatomy.tsv) · [Per-pool contrasts](results/local_effects.tsv). Within a panel all measures use the same intervals. The right panel needs a usable external RNA identifier for the comparison with the prediction models below. These labels identify acetylation in another study of normal development.

## What is shared within a gene?

Among the 71,200 distinct 5 kb intervals participating in the contact test, 63,547 belong to 3,020 protein-coding genes with at least six informative intervals. That set includes both focal genes and partner genes. It favors longer, well-covered, nonoverlapping transcription units. Results refer to measured parts of these genes.

I compared adult mutant minus control in the first DNA batch to the corresponding change in the second. Their covariance has two parts. One measures agreement between **gene means**. The other measures agreement in which positions **within each gene** depart from that mean. Every gene has equal weight. This partition reduces the mechanical contribution of independent measurement noise in a single batch. Shared assay bias, heterogeneous tissue and finite sampling remain relevant.

| DNA measurement | Between-gene covariance | Within-gene covariance | Percentage between genes [95% genomic interval] |
|---|---:|---:|---:|
| 5hmCG share | 5.216 | 1.751 | 74.9 [73.8, 76.0] |
| 5hmCG | 2.840 | 1.394 | 67.1 [65.6, 68.6] |
| 5mCG | 6.008 | 3.366 | 64.1 [62.7, 65.5] |
| Total modified CG | 2.322 | 3.335 | 41.0 [38.8, 43.3] |

Covariances are in squared percentage points. The share and total differ by **33.8 points [31.3, 36.3]** in the last column. The two batches correlate similarly for these outcomes, .732 and .764. Giving each bin equal weight gives 71.7% and 34.3%. Among the 969 genes with at least twenty bins the equal-gene values are 71.8% and 32.4%. Restricting to short contributions of two to five bins gives 83.9% and 60.0%. The size of the group matters because small groups retain more local variation in their means. [All sensitivities](results/anatomy.tsv) · [Calculation](code/anatomy.py).

This decomposition by itself does not establish a boundary at a gene. Neighboring positions resemble one another even across a boundary. That is why the [equal-distance comparison](README.md) matters.

## Why normal expression matters when the other gene has more contacts

In the contact test, I compared adult mutant effects at the same 5 kb positions to RNA expression from independently sampled normal cerebellar cell states in [Sepp et al.](https://doi.org/10.1038/s41586-023-06884-x). The reference is a donor average, with two donors at each of P7, P14 and nine weeks. The analysis uses the authors’ defined granule state. [Donors](../perturbation_rna/results/sepp_specificity_samples.tsv) · [Construction](../perturbation_rna/sepp_specificity.py).

For 16,295 comparisons at 424 focal genes where P13 Hi-C favors the other partner by >1.5-fold, the two genes differ by ≥2 units of log₂(mean adult granule CPM + 0.5). I compared the two partners, orienting each comparison by their normal expression in that external study.

* In the more expressed gene, **5hmCG share falls by 2.41 points**. In the less expressed one it falls by 0.62. The difference is −1.79 [−2.19, −1.39] points, with the four DNA pool estimates from −2.00 to −1.56. The difference in total modified CG is +0.21 [−0.03, +0.44] points.
* The share difference is negative both when the higher-expression partner is in the focal gene (−1.38) and when it lies in the other gene (−2.92). The two subsets include 321 and 112 focal genes. A focal gene can occur with different partners. Preference for the same gene by >1.5-fold gives a share difference of −2.19 in 1,332 focal genes.
* Comparing genes with similar expression within one unit reduces the strong-disagreement set to 195 focal genes. The share still has a same-gene advantage of +.153 [.062, .243]. Subtracting a model of continuous RNA levels from each position's outcome gives a smaller estimate on a different set of genes.

[Means and direction](results/expression_amplitude.tsv) · [Conditional groups](results/expression_groups.tsv). Bulk estimates cannot identify the contribution of each cell type. An expression pattern that distinguishes granule neurons from other cells could also mark a sensitivity to their changing representation.

### Can expression or a normal chromatin measurement explain the two advantages?

I subtracted the part of each observed DNA change that a regression trained on other chromosomes predicted. I then repeated the two-partner test. This keeps the DNA batches separate at the two ends. The subsets below all have the same 28,169 comparisons in 592 genes with >1.5-fold P13 preference for the other gene. They include only regions with usable expression and control measurements. The difference between share and total changes with that restriction.

| Before comparing the partners, remove the prediction from | Share advantage | Total advantage | Share minus total |
|---|---:|---:|---:|
| No predictors | +.206 | −.114 | +.320 |
| Gene geometry, sequence coverage and P12 control DNA | +.193 | −.053 | +.245 |
| Previous baseline plus normal RNA from other cell classes | +.131 | −.053 | +.184 |
| Same baseline plus normal granule-cell RNA | +.047 | −.059 | +.106 |
| Same baseline plus normal granule H3K27ac | +.153 | +.038 | +.115 |
| Same baseline plus both RNA sources and H3K27ac | +.066 | +.029 | +.037 |

[Estimates](results/reference_comparisons.tsv) · [Model terms and performance](results/reference_model.tsv). The last difference has a genomic interval of −.019 to +.092. With the same external RNA and H3K27ac predictors and geometry, leaving out the lab's P12 DNA, the difference is +.058 [.008, .108]. These two tests use the same loci.

The granule RNA profile is the stronger gene-level predictor for the share. The H3K27ac profiles are measured *at the positions* in labeled granule nuclei from [Zhao et al.](https://doi.org/10.1038/s41556-026-02043-2), near P10, P14 and P20. Subtracting them particularly affects the advantage for total. A gene-level predictor assigns a common prediction to parts of one gene. Its success across chromosomes is informative. Attenuation of the within-gene correlation is partly expected when a common predicted component is removed.

With 552 focal genes supplying more complete lab readouts, the raw gap between advantages is .351. It becomes .268 after geometry and P12 DNA, .121 after adding control RNA and .112 after adding RNA changes too. With control chromatin, PC1 and the recorded genotype changes it is .058 [−.019, .136]. Measurements of adult control chemistry from the opposite sex also narrow the difference. These smaller groups have one DNA pool per genotype, sex and batch. They cannot exclude a contribution of baseline chemistry or measurement imprecision. [Both sexes](results/residuals_all.tsv) · [Female responses](results/residuals_female.tsv) · [Male responses](results/residuals_male.tsv).

## Put the measurements on the same grid

To separate *assay* from *averaging*, I counted nuclear RNA in the same 5 kb bins as the histone and DNA measurements. All 14 BAM hashes and labels match the earlier RNA work. Summing the counts back to 25 kb gives correlations above .9999 for log(1 + count). Some fragments cross boundaries and are assigned differently. Of the original 71,200 bins, 6,512 have zero control counts. [Counts](results/rna_5kb.parquet) · [Source checks](results/rna_bams.tsv).

For 2,922 genes with at least six bins and external RNA identifiers I calculated a mean and a within-gene deviation for each measurement. I used the same 62,567 positions for every comparison. Predictors in the table are **control measurements**. For the changes in DNA, I fit coefficients to one batch on 18 chromosomes and predicted the other batch on the remaining chromosome. I rotated through the 19 autosomes and reversed the batches.

| Improvement in Q² over position, coverage and P12 DNA | Between genes, total CG | Within genes, total CG | Between genes, 5hmCG share | Within genes, 5hmCG share |
|---|---:|---:|---:|---:|
| Lab nuclear RNA | .027 / .020 | .0002 / .0001 | .209 / .208 | .007 / .007 |
| Lab H3K27ac | .108 / .102 | .076 / .077 | .264 / .262 | .023 / .021 |
| External H3K27ac, three ages | .203 / .206 | .152 / .164 | .251 / .271 | .023 / .030 |
| External granule RNA | .033 / .033 | — | .246 / .239 | — |
| External granule and other RNA plus H3K27ac | .236 / .242 | .152 / .164 | .318 / .326 | .023 / .030 |

[Scores, denominators and genomic intervals](results/scale_q2.tsv) · [Terms](results/scale_terms.tsv) · [Full design](methods.md#two-spatial-scales). Each cell shows batch 1 then batch 2 as the outcome. The scales and their residual variances differ. The dashes denote a gene measurement with no within-gene variation. The comparison concerns observed variability at the indicated scale. It cannot rank enzyme activities.

* Restricting the analysis to 1,946 genes with at least six positions having ≥50 control RNA fragments gives .178 / .189 within-gene gains for total using external H3K27ac. Local RNA contributes .0001 / .0002. Gene-level RNA remains informative for the share (.146 / .149).
* With external and control profiles already included, adding the adult H2AK119ub change after adult RNA, ATAC and H3K27ac changes adds .054 / .055 **between genes** for total versus .001 / .0003 for the share. Its extra value for within-gene total is .006 / .007. In contrast, adding all three activity changes last gives .120 / .132 between genes for the share. These quantities overlap with other predictors. Intronic nuclear RNA is an imperfect proxy for transcription, and resolution and coverage still differ across assays.

## What changes within an individual gene?

I used the late normal ChIP profile for illustration after seeing its higher predictive value. Compare the highest and lowest fifths of the available 5 kb positions within each gene. Mutant minus control in total modified CG is **+1.04 points in the higher-acetylation fifth and −0.68 in the lower**. The gap is +1.72 [1.58, 1.86]. It is positive by point estimate in 2,109/2,922 genes, above a point in 1,427 and below −1 in 335. The other 1,160 fall within those margins. All four pooled comparisons are positive. The analogous gap after ranking by P10 signal is +1.35. Changing from the P10 to the P20 selection increases the gap by +.37 [.31, .43]. These are different selections on the same animals.

In the same comparison 5hmCG falls by −.92 versus −1.27. Its share falls by −1.93 versus −1.31. **Here high normal acetylation predicts a larger share loss but a smaller loss measured among all CGs.** The higher-acetylation fifth has much less modified CG in adult controls (77.2% versus 87.2%). The difference in reference signal is 0.68 log₂ units on the offset scale.

Selecting a high–low pair at similar control total and 5hmCG at both ages leaves 1,079 or 1,083 genes, with held differences in total of +.34 and +.42. Tightening the match leaves just 468 or 490 genes. The differences are now +.02 [−.14, .18] and +.10 [−.07, .27]. Much of the attenuation occurs simply by limiting the genes. Before selecting the closest positions in those same genes, the gaps are +.46 and +.37. The P20 signal contrast drops to .23 and .23 in the final pairs. The adult ubiquitin change also differs by only −.04 and −.09 percentile points.

[Source contrasts](results/local_effects.tsv) · [Matched support and age comparison](results/local_checks.tsv) · [Which positions enter](results/selection_pairs.parquet). The normal ChIP signal predicts susceptibility. This comparison cannot show that acetylation has an additional causal role at fixed DNA chemistry or specify a P20 critical period. The two measures vary together in the population, and forcing one to be similar restricts the range of the other.

## A later check on this interpretation

The [same normal ranking applied to both scales](scale.md) exposes an exception. The adult 5hmCG gap narrows between genes but widens within the highest fifth. Matching on actual local H3K27ac largely removes the evidence for extra susceptibility of those genes. The [interactive viewer](../../synthesis/genes.html) includes all 2,922 genes.
