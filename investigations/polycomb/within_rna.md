<!-- investigations/polycomb/within_rna.md -->
# Where does the intronic RNA change along a long gene?

**The strong association between local H3K36me2 and the RNA response across genes mostly disappears when comparing positions within the same gene.** On the higher H3K36me2 side the average local change in sense intronic RNA is only −0.009 log₂ relative to the lower side. The corresponding H3K27me3 position comparison gives −0.079 log₂ on the mean log-density scale. RNA from the host strand has a small positive association with the local H3K27me1 response.

This follow-up tests the same [two internal positions per gene](within.md) on a different measurement. The earlier [gene RNA comparison](genes.md) asks which genes lose more RNA after Bap1 deletion. Here each gene contributes to both groups and the question is which *parts* of the same transcription unit lose RNA. Expectations for a strictly local transcriptional effect differ from those for a change in total gene output.

## Which RNA is counted?

These are 14 stranded, rRNA-depleted adult bulk nuclear RNA libraries. I used the same mapping and [strict intron annotation](../long_genes/introns.py) as the [long-gene study](../long_genes/checkpoint.md). Eligible sequence lies in one GENCODE vM10 coding gene of length ≥30 kb. The original annotation excludes overlaps with other genes of any type on either strand, removes all annotated exons with a 100 bp buffer, and applies the original artifact masks. It divides each gene into ten genomic segments oriented from the 5′ end.

I split those intervals further at the 25 kb block boundaries and the [precise vM25 retained regions](results/me1_blocks_parts.tsv.gz). I required the same stable Ensembl parent and strand. Of 53,040 intersections with measured regions in expressed genes, four failed that condition. All sequence outside the target blocks retains a separate label so that the original measurement can be checked in the same run.

The [existing compiled reader](../long_genes/intron_pairs.cpp) requires unspliced, unique-mapping pairs with compatible mate coordinates, on one chromosome, with at least one mate at MAPQ ≥30. Each reference-aligned section on both mates must lie entirely in an eligible interval assigned to the same decile and block. The strand call uses the first-strand library orientation. I kept separate counts of pairs oriented with and against the coding gene, and a subset of sense pairs with neither clipping nor insertions. The latter is stringent because clipping is common.

The 14 reruns use the previously identified STAR BAMs. Their source SHA256 digests, index counts, previous intron-reader binary and original region definitions all passed checks. I compared every original decile with its newly split pieces. The 55,742 deciles unaffected by new boundaries give identical counts in all four categories, 3,121,552 exact comparisons. Dividing the other deciles further may remove pairs on opposite sides of a cut. No count increased. Across all 65,516 original deciles and libraries, assigned pairs fell from 68,769,115 to 68,379,111. The targeted blocks in the new classification, including the end blocks, contain 46,933,786 sense pairs and 166,482 opposite pairs.

[Source hashes](results/within_rna_source.json) · [Exact disjoint segments](results/within_rna_parts.tsv.gz) · [Decile crosswalk](results/within_rna_units.tsv.gz) · [Block support](results/within_rna_blocks.tsv.gz) · [Validation by sample](results/within_rna_validation.tsv) · [Counting program](code/within_rna_counts.py) · [Execution log](logs/within_rna_collect.log)

## Does intronic RNA change more at one end of the comparison?

I retained an originally assigned pair of positions only when **both** had at least 10 kb of eligible intronic sequence. I did not require detection of any RNA. I renormalized the original weights across the remaining pairs, separately in every assignment. This retains an average of 97.5% of the H3K36me2-assigned weight and 97.3% of the H3K27me1-assigned weight. In each group a gene retains exactly the same weight on both sides. H3K36me2 separation in the independent samples is +0.107 in log₂(1 + signal) here, compared with +0.108 before requiring intronic coverage. H3K27me1 is assessed in both collection directions. A gene can contribute a different pair across assignments.

The main estimate is the mutant-minus-control difference in the weighted **mean of within-gene log-density contrasts**, with 0.5 added to each count before dividing by length. The density ratio statistic below instead compares the log₂ ratio of the corresponding pooled densities. Library depth cancels in both within-library measures. I included age, sex and birth and collection dates as joint strata, with seven controls and seven mutants and eight residual degrees of freedom. The chromosome intervals resample the same genes by chromosome holding the observed libraries and weights fixed.

| Selected by larger change in | Support for the averaged assignments | Mean log difference [library interval] | Chromosome interval | Pooled log₂ ratio [library interval] |
|---|---:|---:|---:|---:|
| H3K36me2 | 1,439 genes, 6,354 blocks | −0.009 [−0.017, −0.001] | [−0.022, +0.003] | −0.064 [−0.069, −0.059] |
| H3K27me1 | 1,421 genes, 3,953 blocks | +0.032 [+0.022, +0.043] | [+0.018, +0.048] | +0.033 [+0.030, +0.036] |

In the H3K36me2 comparison 727 genes have a smaller local change on the higher side and 708 have a larger change, with four ties in the averaged log-density measurement. The median gene-specific difference is −0.0006 log₂. For H3K27me1 the corresponding counts are 652, 765 and four and the median is +0.0095. The total number of contributing genes exceeds the number in any one assignment, 1,411–1,418 for H3K36me2 and 1,411–1,413 for H3K27me1.

Requiring 5 or 15 kb of intronic sequence gives −0.009 and −0.008 for H3K36me2, and +0.032 and +0.034 for H3K27me1. Removing clipped pairs and those with insertions gives −0.014 [−0.045, +0.016] and +0.057 [+0.037, +0.076]. The latter comparison has many fewer reads. The mean of the logs and the pooled ratio describe different associations, especially where H3K36me2 defined the positions.

[Sense counts](results/within_rna_sense.tsv.gz) · [Stricter counts](results/within_rna_no_clip_or_insertion.tsv.gz) · [Coverage and validation](results/within_rna_support.tsv) · [Block weights](results/within_rna_weights.tsv.gz) · [Per-gene effects](results/within_rna_genes.tsv.gz) · [Every library](results/within_rna_samples.tsv.gz) · [Full estimates](results/within_rna_effects.tsv) · [Implementation](code/within_rna_test.py)

## Which genes contribute to the pooled signal?

I applied the [same relative amount and position decomposition](within.md#how-a-change-across-genes-affects-a-position-comparison) to the two parts of each gene. With H3K36me2 assignment, −0.055 [−0.079, −0.031] of the −0.064 pooled sense RNA contrast reflects a change in how much RNA different genes contribute. The within-gene component is −0.009 [−0.018, +0.0002]. After fixing each gene's weight throughout, the mean share of local intronic signal on the higher H3K36me2 side changes by only +0.007 percentage points [−0.117, +0.131]. These intervals are chromosome jackknife estimates. Removing the five genes with the largest absolute individual influence reduces the pooled ratio effect from −0.064 to −0.037.

For H3K27me1 assignments the +0.033 pooled sense difference contains a +0.017 within-gene component [+0.006, +0.027]. The mean local share changes by +0.376 percentage points [+0.150, +0.602] with fixed gene weights. Removing the five most influential genes leaves +0.031 on the pooled scale.

The local H3K27me3 distinction therefore coexists with little positional difference in sense intronic RNA, particularly for the H3K36me2 assignment. Other properties of a gene can generate the larger gene-level RNA differences. Intronic RNA abundance reflects transcription, splicing, residence and degradation. None of these measurements isolates the elongation rate.

[Decomposition](results/within_rna_decomposition.tsv) · [Gene exclusions](results/within_rna_influence.tsv) · [Per-gene contributions](results/within_rna_influence_genes.tsv.gz)

## Opposite-strand measurements are sparse

In the H3K36me2-selected positions, 84.5% and 83.3% of weighted observations have no opposing fragment on the higher and lower sides. The estimated relative difference in mean log-density is +0.023 [0.010, 0.036] by library and [0.005, 0.039] by chromosome. Counting detection alone gives an increase of 1.07 percentage points [0.34, 1.80] on the high side relative to the low side. This does not imply that detection becomes more frequent there in absolute terms.

I computed the probability of detection after independently retaining a fraction of each library's pairs to give equal expected depth across samples. For the minimum total assigned intronic depth, the difference is +0.87 points [0.32, 1.41]. Requiring at least two pairs gives +0.24 [−0.01, +0.49]. A simple uniform per-library probability that a pair falls on the opposite strand, using the observed all-block fraction and the number of fragments on either strand at each location, predicts a slight shift the other way. The uniform model assumes the same rate at every location and need not describe technical leakage. Detection can vary with local transcript content and mapping.

Removing blocks where the counted intronic regions touch any opposite-strand vM25 gene leaves +0.023 [0.012, 0.034] on the mean log scale in 1,401 genes. Also requiring no contact with any updated buffered exon and no annotated start nearby leaves 726 genes and a less precise +0.025 [−0.003, +0.053]. The pooled density comparison is sensitive to two individual genes and 1,269/1,439 genes have a zero denominator in some library. The opposite-strand finding is exploratory. The data do not identify a particular new transcript or establish antisense initiation in response to Bap1 loss.

[Opposite counts](results/within_rna_opposite.tsv.gz) · [Annotation checks](results/within_rna_annotation.tsv.gz) · [Per-library fractions](results/within_rna_leakage.tsv) · [Sensitivity estimates](results/within_rna_distribution.tsv) · [Support](results/within_rna_restriction_support.tsv) · [Implementation](code/within_rna_sensitivity.py)

