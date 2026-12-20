<!-- reviews/synthesis_gene_check/README.md -->
# Opposite average changes in 5hmCG can hide a shared response along a gene

**In adult Bap1 mutants the 5hmCG fraction rises at H2AK119ub gain peaks and falls elsewhere in the same genes. Yet the change in the hydroxymethylated share of modified CG at those peaks tracks the rest of the gene, even compared with equally distant positions in a different gene.** These observations support a local change in the amount of modified CG superimposed on a more widely shared change in composition. They leave open which enzymes or cell states produced them.

This review independently reconstructs [the Phase 2 chemical analysis](../../investigations/discordance/chemistry.md) and extends it with a targeted test of spatial dependence. I saw the primary results before designing the checks. [Questions and timing](plan.md) · [Methods and reproduction](methods.md) · [Audit](logs/portable_final.log) · [Proposed register entry](register.md)

## What travels with the gene?

The fraction of CGs measured as 5hmCG is H. The 5hmCG **share** is H divided by the sum of 5mCG and 5hmCG. A larger amount of modified DNA can therefore raise H even if the share falls. All changes below are mutant minus control in cerebellar nuclei enriched for granule cells.

![CpGs matched for distance from a measured H2AK119ub gain peak and their changes in 5hmCG share](figures/mirror.png)

[PDF](figures/mirror.pdf) · [Paired changes by batch](results/figure_points.tsv) · [Coordinates of the gain CpGs](results/mirror_anchors.tsv.gz) · [Coordinates compared](results/mirror_pairs.tsv.gz) · [All estimates](results/mirror_test.tsv) · [Figure code](code/figure.py)

I compared changes in the 5hmCG share at a gain peak with changes among CpGs outside the gain peaks in the **same** gene and in **another** gene. I paired the latter two sets on opposite sides of the peak, within 100 bp of equal distance. Across the 746 informative gene pairs the median mean distance was 59 kb. No gene or measured position recurs in another pair. The two DNA batches give separate measurements for the peak and comparison CpGs, with two pools per genotype per batch.

| Peak batch and comparison batch | Pairs | Same gene ρ | Other gene ρ | Difference [95% chromosome interval] |
|---|---:|---:|---:|---:|
| 1 and 2 | 746 | .387 | .113 | .275 [.152, .397] |
| 2 and 1 | 746 | .427 | .161 | .265 [.188, .342] |
| 1 and 2, adjusted for context | 704 | .292 | .074 | .217 [.088, .346] |
| 2 and 1, adjusted for context | 704 | .305 | .079 | .226 [.133, .319] |

The differences are calculated before rounding. The adjustments include control nuclear RNA, P12 control chemistry, gene lengths, position, coverage by ATAC peaks and the number of measured CpGs. They cannot remove every difference between genes. For example, the genes containing the selected peaks are longer (median 104 kb versus 42 kb). The two batch assignments reuse the same eight libraries. The genomic intervals describe sensitivity to location with those samples fixed.

**A regional change shared equally at a given distance from the peak misses something.** The gene containing the peak carries information about changes in the measured chemical balance. Directional changes in local chromatin, transcription, stable differences between gene classes and mixtures of cell states could all contribute. Comparable tests also favor sites in the same gene for total CG and 5mCG. There is no basis here to assign this pattern specifically to TET, RNA or a gene boundary.

* Among 590 pairs with both adjusted RNA effects available, the change in peak share tracks its gene's nuclear RNA better than the other gene's RNA (ρ .306 and .048, difference .258 [.173, .344]). The **DNA positions** were matched for distance. The two transcription start sites could be very different distances away. Adding both RNA changes and context to the DNA comparison leaves gaps of .159 and .156. Measurement error and conditioning on a possible response complicate interpretation.
* An important qualification comes from 352 pairs with similar control RNA. The unadjusted differences fall to .115 [−.025, .255] and .216 [.131, .301]. Conditioning on measured adult DNA from controls of the other sex further weakens a separate, lower-precision test. The four single-sex estimates decline from .125–.186 to .046–.138, with two chromosome intervals crossing zero. Each split uses just **one pool per genotype** at each end. A starting-state explanation remains credible. [Methods](methods.md#distance-and-context) · [Model table](results/mirror_test.tsv)

## Why two regions can disagree in sign

Of the 2,351 original genes, 2,237 have measurable shares throughout. For each comparison within sex and batch, I partitioned the change in H into the effect of the change in total classified modification at the mean share and the effect of the change in share at the mean classified amount. Entries are means over genes in percentage points.

| Region | Change from amount | Change from composition | Net change in 5hmCG | Change in share |
|---|---:|---:|---:|---:|
| In the gain peaks | +0.835 | −0.460 | +0.376 | −2.392 |
| Elsewhere in those genes | +0.171 | −1.508 | −1.337 | −1.886 |

[Per-gene inputs](results/direct_regions.parquet) · [Both chemical forms, intervals and sensitivity tests](results/geography.tsv) · [Counts](results/same_gene_share.tsv). The identity holds before rounding. Amount and composition are arithmetic contributions measured in the same samples. They cannot be treated as separate biochemical pathways.

The share and H can move in different directions within genes too. **505 of 783** genes with higher H at gain peaks and lower H elsewhere, among those with measurable shares, have falling shares on both sides. For all 2,237 with measurable shares, the share changes in the two parts of each gene correlate across disjoint batches at ρ .559 and .571, depending on which batch supplied the gain peaks. The corresponding H correlations are positive but smaller (.240 and .251). The [distance test](#what-travels-with-the-gene) uses a more restricted set of paired positions. [Correlations](results/association.tsv) · [First neighboring-gene check](results/neighbor_ranks.tsv)

For all **2,351 genes**, 819 have a positive H estimate inside and a negative one elsewhere versus 149 in reverse. Both batches agree on the respective signs at 502 versus 61. This is evidence that both directions can occur within a gene. It does **not** mean that knowing H rose at a peak predicts that it fell elsewhere. Randomly pairing the two lists without regard to gene identity would give about 946 and 271 from their marginal counts. Both observed opposing patterns are less common. The comparison to random assignment is descriptive, with no claim of exchangeability. [Counts, ties and other filters](results/recurrence.tsv)

## Initial state and age constrain the explanation

The 2,351 genes' mean H contrast between peak and remainder is +1.718 points in adults and +0.005 at P12. The direct difference between age-specific genotype contrasts is **+1.713 [1.482, 1.944]** over pools. Removing positions within 2 kb of the gene start gives +1.670 [1.546, 1.794] in 1,525 genes. The site definitions are fixed across ages but selected using adult H2AK119ub, and the cohorts and batches differ. The data cannot locate the onset. [Pool and chromosome results](results/development.tsv)

* The within-gene H contrast persists when weighting by read depth (+1.725), including all called gains (+1.716) and requiring at least 100 typed modified observations per pool in both parts (+1.525). Restricting to positions in ATAC peaks in the 645 eligible genes reduces the difference to +0.121 [−0.099, .341 over chromosomes]. The unrestricted gap in these same genes is +2.090. This local contrast is sensitive to the underlying DNA population.
* Comparing only CpGs matched within gene on adult control total, adult control H and P12 control total leaves a gap of +0.676 or +0.736 in the other batch. The same 1,446 and 1,452 genes give +1.715 and +1.570 before matching their positions. Changing which genes enter explains little of the attenuation. The sign inside the peaks after matching is uncertain (−0.057 and +0.210). The measured control H remains 1.54–1.58 points higher inside. [All comparisons](results/geography.tsv)

## Checks on denominators and donors

I recovered all 20,593 autosomal gene and 40,852 peak intervals' integer counts and compared 398,016 same-gene quantities with the primary analysis. The maximum discrepancy is below 0.000009 point. Corrected clean populations before requiring typed denominators are 18,365 genes and 39,990 peaks. The primary investigator updated those two table cells. The outcome estimates were unchanged. [Direct counts](results/count_check.tsv) · [Paired checks](results/site_checks.tsv) · [Decomposition](results/decomposition.tsv) · [Rerun](logs/updated_contrasts.log)

In 3,171 nonoverlapping coding genes at least 50 kb long, the association of CA with total modified CG exceeds the association with 5hmCG share by .598 [.542, .654] using female CA and male CG, or .444 [.381, .506] with sexes reversed. This direct comparison of Spearman correlations uses different donors for CA and CG in each split. The two assays as a whole share [all 24 adult mice](../../investigations/cohorts/README.md). The CA signal has its own [conversion and scale limitations](../../investigations/noncg/technical.md). [Checks and comparisons](results/ca.tsv)
