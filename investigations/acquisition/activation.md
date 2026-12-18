<!-- investigations/acquisition/activation.md -->
# Opposite local chromatin changes identify the largest DNA differences

**The two normal directions reveal different exceptions to a developmental delay.** At regions that normally gain DNA modification, lower H3K27ac can mark *more* acquisition in mutants. Elsewhere, higher H3K4me3 together with higher RING1B marks much less acquisition, even far from promoters. At regions that normally lose DNA modification, lower H3K27ac marks incomplete loss.

This page describes associations on a common set of 500 bp windows. The more stringent [laboratory RING1B peak comparison](../valleys/README.md) first prompted the analysis. See [how the regions were selected](README.md), [earlier observations and predictions](predictions.md) and [the underlying measurements](results/windows.parquet).

![Frequency and size of the genotype effects by chromatin change](figures/marks.png)

[Vector figure](figures/marks.pdf) · [Numerical labels and WGBS counts](results/mark_figure.tsv) · [Library metadata](results/counts_base.tsv) · [Alternative definitions](results/reach.tsv.gz)

## Two questions with the same denominator

How many genomic windows follow the prediction? How much of the average DNA shift comes from them? These can give quite different answers. A few large deficits can make up much of a small *net* change. Windows with changes in the opposite direction can substantially reduce that denominator.

The primary screen uses one central kilobase of occupied fragment midpoints around a 500 bp DNA window. An appreciable increase requires over +0.5 log₂ units in the ratio of mean mutant to control fragments per million, adding 0.25 to both means, with ≥10 fragments across the included libraries. H3K27ac decrease uses the symmetric negative criterion. We used high-quality proper pairs and counted a repeated pair of outer endpoints only once within a library. The screen measures size. It does not assign statistical significance to a peak. Low signal and small or negative changes all fall outside a given increase criterion.

### Where modified CG normally increases

The first split has 83,834 normally gaining windows clear of artifacts out to 2 kb. The two chromatin increases below refer to H3K4me3 and RING1B. The first three columns of counts use this split. The mean difference in age changes and the adult genotype effect average all four splits. Both DNA effects are in percentage points. An adult decrease greater than five points means mutant minus control <−5, without a per-site significance claim.

| Increase screen | Windows | Adult decrease >5 | Adult increase >5 | Normal age change | Difference in age changes | Adult genotype effect |
|---|---:|---:|---:|---:|---:|---:|
| Both | 3,259 | 2,070 | 235 | +33.66 | −9.34 | −10.01 |
| H3K4me3 alone | 6,807 | 3,333 | 784 | +31.58 | −5.18 | −5.89 |
| RING1B alone | 12,290 | 3,642 | 2,197 | +30.65 | −2.06 | −1.83 |
| Neither | 61,478 | 15,484 | 12,359 | +29.49 | −1.04 | −0.69 |

[All assignments and counts](results/reach_splits.tsv.gz) · [Absolute and relative frequencies](results/rates.tsv) · [Per-split numerators](results/rates_splits.tsv) · [Direct differences](results/reach_differences.tsv.gz)

Across assignments, a >5 point decrease occurs at 65.2% against 26.6% for both versus neither, a frequency ratio of 2.45 [2.32,2.59] and a difference of 38.6 percentage points [36.3,40.9]. H3K4me3 alone gives a ratio of 1.91 [1.83,1.99] versus neither. RING1B alone gives 1.17 [1.12,1.21]. The intervals are over chromosomes, holding these samples fixed. H3K4me3 has three comparable libraries per genotype, and the primary RING1B experiment also has three. The earlier RING1B pair gives a separate directional check. The same assay can have very different sensitivity across low and high baseline regions.

* **H3K4me3 increase**, with or without RING1B, covers 9,712–10,156 of 80,315–84,860 windows (12.1%). They contribute 43.1% [38.2,48.1%] of the signed net shortfall. They include 21.8% [20.4,23.1%] of all windows with decreases >5 points. Ignoring interactions of the opposite sign, their share of the sum of estimated negative interactions is 20.8% [19.5,22.1%]. The latter counts noise as well as biology.
* **Both increases** cover 3,158–3,295 windows (3.9%), contributing 20.0% [17.3,22.7%] of the signed net shortfall and 8.3% of the number of >5 point adult decreases. Changing the log₂ increase threshold to 0.25 or 1 gives 8.6% or 0.8% of windows and 33.0% or 6.4% of the net shortfall, respectively. The adult effect in the selected set increases in magnitude from −7.62 to −15.33. There is no unique cutoff.
* **RING1B differential peak calls** are more restrictive than our read screen. Only 726–770 windows overlap the lab's gain peaks in the population before requiring clean flanks, contributing 5.4% [4.0,6.9%] of the signed gap. The [earlier 57.7% result](../valleys/README.md) asks a different question. Its denominator is the net decrease at 756 RING1B gain summits. Its numerator is the contribution from summits classified as low only at P12. Neither number is a fraction causally explained. [Accounting](results/shortfall_contribution.tsv)

### Does the joint pattern depend on testing a RING1B peak?

No. Outside all tested RING1B and H2AK119ub peaks, 1,195–1,280 normally gaining windows meet the joint read criterion. Their mean adult deficit is 8.39 points and their interaction is −7.66. These regions can have measurable Polycomb signal. Being outside a list of tested peaks does not demonstrate biological independence from either protein.

At normally gaining windows, requiring the directions to recur within each H3K4me3 collection and in an earlier RING1B pair leaves 1,782–1,861 joint increases, with an interaction of −10.45. Requiring every primary mutant library to exceed every control in both assays leaves 921–952 and an interaction of −12.23. Requiring a change in both marks that is at least 0.25 log₂ greater at the center than in flanks gives −10.17. TMM gives −9.83, including the unpaired fourth H3K4me3 control gives −9.52 under simple library scaling, and requiring that all 500 bp and all measured CGs be visible in the historical reference gives −9.39. These comparisons change membership and reuse much of the same evidence. [Sensitivity estimates and counts](results/reach.tsv.gz) · [Normalization factors](results/scales_base.tsv) · [Reference mask](../masking/README.md)

### Where modified CG normally decreases

In the first split with 16,318 windows, 3,043 show lower H3K27ac. Of these, 2,690 have higher adult modified CG by >5 points and 20 have a decrease that large. Of 2,379 with higher H3K27ac, 762 have such an increase and 490 a decrease. The remaining 10,896 windows meet neither acetylation criterion.

Across the four assignments, the two frequencies of a >5 point increase are 87.1% and 30.8%, giving a ratio of 2.83 [2.51,3.19]. The normal changes are comparable in mean magnitude, −30.44 and −28.65. Mutants lose 13.48 and 26.65 points in those two sets. The 18.8% with lower acetylation contribute 39.0% [35.7,42.4%] of the signed shortfall in DNA loss. The control DNA alone predicts neither the chromatin state nor who will follow this pattern. More detailed conditional comparisons are needed.

H3K27ac decrease also identifies regions where **mutants go beyond a normal increase**. Among normally gaining windows, 3,785/7,158 with lower acetylation in the first assignment have a >5 point increase and 631 have a decrease. With higher acetylation, the counts are 1,028 and 4,986 of 10,509. Across assignments, the frequency ratio for an increase is 5.47 [4.94,6.05]. At the first set control DNA rises by 31.57 points and mutant DNA by 36.64. This is another reason that a uniform delay is a poor description. [All frequencies](results/rates.tsv) · [Amounts](results/reach.tsv.gz) · [Independent chemistry](outside.md)

## What are the RING1B sites?

The original comparison used RING1B summits with a low DNA modification region at P12 and no such region at the summit in adult controls. There are 143–145 such gain sites in the four assignments. In the first, only two summits are within 500 bp of a GENCODE gene start, seven within 500 bp of a transcript start, six within 500 bp of a RefSeq start, and nine within 500 bp of a robust FANTOM5 CAGE peak. Fifteen satisfy any of the four. No central base lies in a UCSC CpG island. Using the union of all start maps and both masked and unmasked island sets, **100 of 144 lie more than 2 kb away**. Many of these are inside genes. Calling them all intergenic would be misleading.

* In this first distal set, 83/100 have higher H3K4me3 and ATAC by point estimate, 70/100 show complete separation for H3K4me3, and 58/100 have the two positive estimates with over five points less modified CG. DNA modification increases by 23.99 points in controls and by about 11 points in mutants. The adult difference is −12.71 points. Repeating after excluding the vicinity of exons leaves 97 sites and gives −12.55. Across all splits there are 97–100 distal sites and the adult deficit is 12.37–13.15 points.
* **91/100** overlap distinct regulatory candidates in the [Sarropoulos et al. single-nucleus atlas](../lineage/README.md). Their average reference accessibility is 7.31 counts per million candidate-region counts at P14 in differentiating granule cells, 3.92 in mature granule cells of the same age, then 1.86 in mature P63 cells. The first and last comparisons are 7.33 and 1.95 in the female series, 7.29 and 1.77 in the male series. The corresponding 298/317 below-cutoff sites with an atlas overlap average 11.59, 10.16 and 8.60. These groups differ in starting activity. They leave open immature-state retention and changes in the abundance of cells with different normal profiles.
* In the [local stranded RNA analysis](../local_rna/README.md), the mean change of RNA at the center relative to neighboring intervals shows little evidence for an increase. Some individual changes involve splicing in an already expressed gene. In deep intergenic windows many sites have no accumulated nuclear RNA detected in any adult library. This makes a widespread increase in detectable local RNA an unlikely requirement. Unstable transcription and initiation without persistent RNA remain possible.

[Distances and thresholds](results/summit_distance.tsv) · [Independent activity and methylation](results/summit_groups.tsv) · [All assignments and locus-level measurements](results/ring_early_only.parquet) · [Gene and CAGE annotation](methods.md#genomic-context) · [Full RING1B methods](../valleys/methods.md).

The H3K4me3 observation fits several interpretations. Active early regulatory sites might stay active in a subset of cells, CpG-binding complexes might be recruited to DNA with less modification, or H3K4me3 could affect methylation. Neither joint expression of these marks in one nucleus nor formation of a new promoter is established. [What experiments in other systems establish](../../literature/README.md) and [the critical review](../../reviews/acquisition/assessment.md) explain why direction remains open.
