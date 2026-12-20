<!-- investigations/gene_contacts/scale.md -->
# Where the normal 5hmCG contrast grows after Bap1 loss

**Averaging across a gene can reverse the answer.** In normal granule cells, some genes carry much more H3K27ac than others. Adult mutant cerebellum has less 5hmCG in these highly acetylated genes relative to weakly acetylated genes. Yet within the highly acetylated genes, the positions richest in normal H3K27ac lose **less** 5hmCG than their surroundings.

The distinction matters because even those relatively spared positions lose a larger *share* of 5hmCG among modified CGs. They also gain enough modified CG to offset much of that loss. A decrease in hydroxymethylation at a gene gives little reason to assume that a regulatory element inside the gene lost the most.

[Open the local gene viewer](../../synthesis/genes.html) · [Per-gene values](../../synthesis/data/gene_index.tsv.gz) · [PDF](../../synthesis/figures/scale_contrast.pdf) · [Design and prior exposure](scale_plan.md) · [Independent calculation](../../reviews/synthesis_scale_check/README.md) · [Methods and rerun](scale_methods.md)

![The 5hmCG gap in adult controls and mutants across genes and positions, the local changes in every gene fifth, and the two chemical measurements in the highest fifth](../../synthesis/figures/scale_contrast.png)

## The same ranking, two questions

I took [62,567 eligible 5 kb intervals](activity.md#put-the-measurements-on-the-same-grid) at 2,922 nonoverlapping mouse protein-coding genes. They are the subset with at least six intervals and an external expression identifier from the equal-distance study. All positions have at least ten CGs measured in all 16 DNA pools. Long genes are easier to include. Neither genotype difference nor DNA significance determined which bins ranked high.

For a measure of normal activity I used control H3K27ac from [Zhao et al.](https://doi.org/10.1038/s41556-026-02043-2), in granule nuclei near P20. This is the most informative of three reference ages we had tried in the earlier [prediction study](activity.md). It tells us which regions were active in another laboratory's controls. It cannot tell us when the Bap1 effect began. I evaluated both the P12 and the adult genotype comparisons at these coordinates.

* **Between genes**, compare the 584 genes with the highest mean score to the lowest 584. Each contributes its average over all eligible intervals.
* **Within genes**, compare each gene's highest and lowest fifths of intervals. This uses 11,342 intervals per tail. Average these contrasts over genes. Each gene has one vote at each scale.

The table gives changes in the **high minus low** difference, in percentage points. Each entry is mutant minus control. H is 5hmCG as a fraction of all CGs. Its share is 5hmCG divided by 5mCG plus 5hmCG. Total includes untyped modified CGs as well. Brackets give nominal 95% intervals over the measured pools.

| Measurement | Between genes | Within all genes | Within the highest fifth of genes |
|---|---:|---:|---:|
| P12 H | −0.307 [−0.554, −0.060] | −0.012 [−0.123, +0.098] | −0.080 [−0.256, +0.097] |
| Adult H | **−2.685** [−3.097, −2.272] | **+0.352** [+0.306, +0.399] | **+1.792** [+1.554, +2.030] |
| Adult H share | −4.410 | −0.621 | −1.451 |
| Adult total | +1.902 | +1.718 | +5.132 |
| Adult H effect minus P12 H effect | −2.378 [−2.771, −1.985] | +0.365 [+0.254, +0.475] | +1.872 [+1.633, +2.111] |

[Levels and slopes](results/scale_change.tsv) · [All four pool differences at each fifth](results/scale_fifths.tsv) · [All samples](results/fifth_samples.tsv.gz) · [Age and support checks](../../reviews/synthesis_scale_check/README.md). The highest fifth became a focus **after** seeing the contrast among extreme genes. The within-gene result for H was visible before the between-gene test. The independent reviewer knew my main results before reimplementing them.

In adult control DNA, the between-gene 5hmCG gap is 17.15 points. In mutants it is 14.47. Within genes, the average gap widens from 4.81 to 5.16. The two effects thus differ by **3.04 [2.58, 3.50]** points. That difference grows by **2.74 [2.31, 3.18]** points from P12 to adulthood. These are separate cohorts and assay series. Comparing the two ages cannot separate genotype by age from genotype by processing.

Neither the choice of tails nor a difference in which genes enter fully accounts for the signs. On a continuous scale, per log₂ unit of external signal with the same offset, the H response changes by −1.39 points between genes and +0.95 within them. Limiting the within-gene comparison to the same 1,168 extreme genes gives +0.90. [All populations](results/scale_change.tsv) · [Genomic uncertainty](results/scale_joint_range.tsv).

## What happens in the strongest genes?

In the top fifth, mean gene 5hmCG decreases from 24.91% to 22.63%. In the lowest fifth it rises from 7.76% to 8.16%. This is the between-gene result. Look more closely at the high group.

| Within those 584 genes, 2,441 bins per tail | Lower local H3K27ac | Higher local H3K27ac |
|---|---:|---:|
| Total modified CG, adult control → mutant | 86.47% → 85.89% | 61.23% → 65.78% |
| 5hmCG, adult control → mutant | 20.08% → 17.42% | 26.33% → 25.47% |
| Share, adult control → mutant | 23.97% → 20.95% | 44.72% → 40.26% |
| Change in 5mCG | +2.08 points | +5.40 points |

The high positions show a greater fall in the share, but they also gain 4.55 points of modified CG while the low positions lose 0.59. I separated the local H difference using the [exact identity](scale_methods.md#separating-the-two-terms) for a change in a product. Changes in the amount contribute +2.115 and changes in composition −0.323, net +1.792. The share and total terms are calculated in each bin and stratum before averaging. Multiplying the displayed averages won't reproduce the decomposition.

An [additional chemistry check](chemistry_check.md) supports this difference in total modified CG. Using the earlier random EM-seq sample at 621 shared CpGs across 147 of the 584 genes, the high-minus-low difference in total is +5.63 points by EM-seq and +6.65 by evoC. The same distinction using the whole 5 kb coverage is +5.13. The assays share donors. The small WGBS pilot supports the direction but gives smaller estimates in the two planned comparisons.

Over the other 2,338 genes, the H gap changes by −0.007 [−0.031, +0.017] points. The direct top-minus-rest comparison is +1.800 [1.554, 2.045] points. This is a comparison of averages. The median gap change in the top group is +1.49. In the remainder it is −0.01. [Top, other and all genes](../../reviews/synthesis_scale_check/top_summary.tsv) · [Local chemical terms](results/scale_fifths_terms.tsv) · [Direct tests](results/scale_overlap.tsv).

### How often do these changes occur together?

Here a positive H difference means the H change is larger in the more acetylated bins, including when both changes are negative. For the combined pattern, total and H change more positively at the high positions, while the share changes more negatively. These signs are mathematically related. They do not provide three independent pieces of evidence.

| Adult direction of point estimates | Top fifth | Remaining genes | Ratio of frequencies [chromosome interval] |
|---|---:|---:|---:|
| H difference positive | 447/584 (76.5%) | 1,166/2,338 (49.9%) | 1.53 [1.47, 1.60] |
| Same H direction in both batches | 360/584 (61.6%) | 735/2,338 (31.4%) | 1.96 [1.84, 2.09] |
| Combined pattern | 288/584 (49.3%) | 212/2,338 (9.1%) | 5.44 [4.66, 6.34] |
| Combined pattern in both batches | 169/584 (28.9%) | 60/2,338 (2.6%) | 11.28 [8.56, 14.85] |

The fully reversed combination occurs in 4/584 and 40/2,338 on average, 2 and 3 in both batches. At P12 the combined pattern occurs in 36/584 versus 65/2,338. More stringent recurrence also selects for precision, genotype effect size and the range of acetylation. The two batches each contain two DNA pools per genotype. These are observed signs, without a test of individual genes. [All directions and intervals](results/scale_counts.tsv) · [Per-gene differences by batch](results/scale_genes.parquet).

[Kirrel3](../../synthesis/genes.html#Kirrel3/Adult/H) and [Ank3](../../synthesis/genes.html#Ank3/Adult/H) illustrate why the fraction and share both matter. The high-minus-low genotype difference in total is +5.57 and +5.17 points respectively. The corresponding share differences are −1.56 and −5.91. The H differences are **+1.84 and −1.39**. I chose these examples after inspecting the gene results. Both genes are in the highest fifth using either reference. They do not establish transcriptional or functional consequences.

## Do the strongest genes have a special sensitivity?

I would be cautious. The local H3K27ac difference is much larger in the highest fifth. On the log₂ scale with offset, the mean high-minus-low values across the five groups are 0.22, 0.26, 0.38, 0.73 and **1.80**. In these top genes, local H2AK119ub shifts up by an additional 7.57 percentile points at the higher-acetylation sites. H3K27ac shifts down by an additional 3.92. [Normal and mutant chromatin contrasts](results/scale_fifths_terms.tsv). Neither ranking localizes a biochemical reaction.

I compared genes with similar high and low levels of local acetylation, keeping both differences below 0.1 log₂ unit within each matched stratum.

| Definition of the top 584 | H difference, top minus others | Genes in common support | Same genes before weighting | After matching [pool interval] |
|---|---:|---:|---:|---:|
| Mean normal P20 H3K27ac | +1.80 | 134 and 219 | +0.19 | −0.06 [−0.56, +0.45] |
| P21 H3K27ac relative to input | +1.00 | 423 and 2,131 | +0.26 | −0.14 [−0.27, −0.02] |
| Normal adult granule RNA | +0.73 | 506 and 2,039 | +0.50 | −0.04 [−0.20, +0.12] |

All three rows use P20 acetylation for the **local** comparison. The RNA rank comes from other normal granule nuclei in [Sepp et al.](https://doi.org/10.1038/s41586-023-06884-x). Selecting genes by that RNA gives a larger overlap and retains the same qualification. The additional local H increase in more active genes largely disappears once genes with comparable local acetylation are given the same weight. Selecting and matching on partly shared variables can leave very few informative genes. For the primary P20 comparison the effective counts are just 89 and 101.

[All matches and reference changes](results/scale_overlap.tsv) · [Gene-specific exposures](results/scale_exposures.parquet). Matching on **P21** local levels instead does not eliminate the contrast between the highest P20 genes and the rest (+0.86 [0.61, 1.10]). In that comparison the high P20 positions still differ by 1.00 log₂ unit between groups. The two references do not measure the same thing equally well. The [prior direct DNA matching](activity.md#what-changes-within-an-individual-gene) also shows that tighter control of starting chemistry changes which loci are comparable. This is a better way to locate the phenotype than to argue for a separate susceptibility threshold of an entire gene.

## Can one common attenuation explain the results?

I asked whether every measured control 5hmCG value could be transformed by one curve that keeps positions in order and never enlarges the gap between any two values in percentage points. This allows different local slopes and an arbitrary common shift. It includes a constant additive shift and a uniform reduction toward a fixed baseline. The question is narrower than whether one biological perturbation could account for the observations.

* **H alone.** At P20-ranked positions the largest attainable local gap across all genes is 4.812 points in the average control profile. The mutant gap is 5.164. The excess of +0.351 [0.287, 0.416 over chromosomes] persists when testing the control profiles separately. The lowest single mutant is 5.132, above the highest control ceiling of 4.826. Requiring the curve also to reproduce the between-gene gap reduces the ceiling to 4.484. The change in H is inconsistent with this simple account of the measured 5 kb values.
* **Share alone.** A narrower contrast at each scale does not guarantee the same rule fits both. A common straight line reproducing the between-gene change predicts a local gap of 8.17. A flexible curve meeting that same constraint reaches at most 9.04. The observed 9.31 exceeds that by +0.27 [0.13, 0.40 over chromosomes]. The four pool comparisons give +0.21 to +0.39. But on the highest fifth alone the share contrast inside genes is consistent with such a curve. The full P21 ranking also fits this joint test for the share.
* **Total.** The local contrast is 0.24 point more negative than the joint limit at P20, with a genomic interval of −0.02 to +0.50 for the size of the violation. One of the four sex-by-batch comparisons fits. I would withhold a general claim about total.

[All limits by stage, ranking and pool](results/scale_joint.tsv.gz) · [Chromosome ranges](results/scale_joint_range.tsv) · [Derivation and independent solutions](scale_methods.md#what-a-common-curve-can-fit). The boundary concerns 5 kb means in the observed preparations. A response operating on individual molecules, a curve using both starting quantities at once, differences between genes, measurement error or variable cellular contributions can escape it. Indeed, allowing even a different linear compression in every gene reproduces the **one** within-gene H contrast. The [independent calculation](../../reviews/synthesis_scale_check/README.md) also gives a necessary condition for a specific two-population mixture. It cannot estimate a cell fraction.

### What transfers to a different reference?

The second normal profile uses P21 granule H3K27ac relative to input from [Laas et al., preprint](https://doi.org/10.64898/2026.05.05.722847). Ranking both scales this way gives −1.60 [−1.75, −1.45] between genes and +0.31 [+0.25, +0.37] within genes. The local control gap is now **−0.03** and the mutant gap +0.28. The direction of the change transfers. A pre-existing positive local gap does not. The excess over the local ceiling is only +0.039 [−0.112, +0.191 over chromosomes]. Input alone gives a much smaller local effect (+0.029) and an appreciable between-gene effect (−0.569). Other normal ages, laboratory control acetylation, a higher minimum number of CGs and gene interior restrictions give the two main directions. [Reference comparison](../../reviews/synthesis_scale_check/README.md#what-the-second-ranking-adds) · [Other estimates](results/scale_change.tsv).

The different references select partly different genes, with different baseline levels. All outcomes use the same Bap1 cohorts. Neither the reference ages nor agreement across studies identifies the timing of a critical period. The most direct follow-up would measure the fixed high and low parts of the same genes in a new set of granule-lineage cells matched on state.
