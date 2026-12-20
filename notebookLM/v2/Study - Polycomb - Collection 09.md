# Study - Polycomb - Ring

<!-- investigations/polycomb/ring.md -->
# RING1B gains concentrate at a small set of new H3K27me3 peaks

[Coverage, early history and RING1B figure](figures/ring_history.pdf) · [P12 analysis](early.md)

**Nineteen of the 54 H2AK119ub gain summits newly covered by H3K27me3 also fall in a significant RING1B gain.** The comparable fraction at the other active gain summits is 75/4,698. This is a 22-fold difference. Just 19 of 781 clean autosomal RING1B gains belong to the first group. Both the strong local association and the limited reach of this pattern matter.

This is an exploratory extension of the manuscript in `repos/astra-sources/research/bap1-paper.md`, lines 130 and 217–219. The authors report a modest aggregate RING1B increase at H2AK119ub gains and a larger effect at selected loci including Hist1. They propose that residual H3K27ac and limited accumulation of H3K27me3 may restrict canonical PRC1 recruitment. The new comparison helps identify some of the exceptions. RING1B CUT&RUN cannot identify a specific form of PRC1 or measure residence time. The observed co-occurrence cannot establish recruitment by H3K27me3. A repeated site response in different experiments is also compatible with a shared chromatin change.

## What agrees across the assays?

All 4,752 summits are inside control H3K27ac, outside control H3K27me3, in autosomal regions with coverage and complete primary covariates. Each of the 54 newly marked positions maps to a different adult mutant H3K27me3 consensus interval. A RING1B gain or loss means the **summit base** lies in a peak with an adult three-replicate DiffBind call at FDR below 0.05. The primary raw-data check counts proper paired fragments in a fixed 4,001 bp window using MAPQ ≥30 on both mates. A positive raw change means that the mean fragment count per million autosomal qualifying pairs is greater in mutants. These analyses use the same three RING1B libraries per genotype. I kept the single earlier pair from the four-replicate sheet separate.

| Adult RING1B outcome | Newly marked sites | Other active gain sites | Ratio of frequencies [95% chromosome interval] |
|---|---:|---:|---:|
| Tested peak spans summit | 46/54 | 2,958/4,698 | 1.35 [1.18, 1.54] |
| Significant gain at the summit | 19/54 | 75/4,698 | 22.04 [14.21, 31.46] |
| Significant loss at the summit | 0/54 | 72/4,698 | No losses observed in first group |
| Significant gain among tested peaks | 19/46 | 75/2,958 | 16.29 [10.83, 22.52] |
| Positive raw change | 40/54 | 1,935/4,698 | 1.80 [1.52, 2.04] |
| Negative raw change | 14/54 | 2,763/4,698 | 0.44 [0.27, 0.64] |
| Positive in both primary and earlier data | 32/54 | 838/4,698 | 3.32 [2.73, 3.85] |
| All three primary mutants above all three controls, earlier pair positive | 17/54 | 119/4,698 | 12.43 [7.25, 17.76] |
| Same ordering, also after collapsing duplicate endpoints, and a significant peak gain | 17/54 | 36/4,698 | 41.08 [23.23, 67.08] |

The rows overlap. Treat the last row as a way to define stringent examples. It combines a differential peak call with two quantifications of the same alignments and a comparison using an additional pair of libraries. The earlier run is one additional measurement per condition, with uncertain animal independence. The raw measurements do not supply several independent biological replications.

[Frequency calculations](results/ring_rates.tsv) · [Combined criteria and alternative subsets](results/ring_overlap_sensitivity.tsv) · [Distinct RING1B peaks](results/ring_peak_denominators.tsv) · [Every new site](results/ring_new_sites.tsv) · [All 4,752 sites](results/ring_site_support.tsv.gz) · [All sites with a significant RING1B gain or new H3K27me3 peak](results/ring_events.tsv)

### Does the result depend on one locus?

Removing chr9, which contains the strongest new sites near Zic1/4 and Eomes, leaves 16/51 versus 71/4,572 significant RING1B gains, frequency ratio 20.20 [12.30, 28.81]. Keeping one summit per 25 kb bin by highest control H3K27ac gives 16/43 versus 51/3,900, ratio 28.45 [19.24, 40.18]. Excluding every summit within 10 kb of a control H3K27me3 interval leaves 19/51 versus 74/4,650, ratio 23.41 [15.10, 33.66]. The comparison away from CpG islands and farther than 2 kb from any gene start gives 11/30 versus 60/3,122, ratio 19.08 [12.99, 27.79]. Intervals resample chromosomes with the enrolled sites, peak calls and libraries fixed.

Among new H3K27me3 sites, 29 retain an adult mutant H3K27ac consensus peak. Seven of those retainers also show a significant RING1B gain versus 56/3,560 other retainers (15.34 [6.74, 24.69]). The other 25 lose coverage by an H3K27ac peak, and 12/25 gain RING1B versus 19/1,138 in the comparison (28.75 [16.22, 58.41]). Detection of all marks in the bulk assays does not imply that a single histone tail is both acetylated and trimethylated, or that the marks belong to the same cell. The cluster around Hist1 is a separate illustration of limitations of the exact-peak criterion. Three sites near 23.5–23.8 Mb on chr13 have convincing RING1B gains and ΔH3K27me3 above 1.9 log₂(1 + signal) without a consensus peak spanning the exact base. The same is true of an H2AK119ub gain around chr9:90.69 Mb in the Zic study.

### How large is the RING1B response?

In the 54-site group, the mean rises from 30.2 to 69.7 fragments per million, with group medians of 24.0 and 35.8. Among the other 4,698 sites, the means are 11.38 and 11.37. The median site-level log₂ mutant/control ratio, with 0.25 CPM added to each group mean, is +0.52 versus −0.08. There is substantial variation from site to site. Most of the 54 sites did not have a significant peak gain.

For the next comparison I calculated log₂(mean signal at the new sites / mean signal at the other sites) separately within each library. This ratio cancels a uniform change in library scale. I then subtracted the control-group average of those log ratios from the mutant-group average. The unadjusted contrast was +1.15 [0.47, 1.83] log₂ units across the three primary libraries per genotype (Welch interval). The earlier pair gave +1.30. Excluding chr9 leaves +0.82 [0.12, 1.52]. Removing the five most influential new sites, as identified by leaving each out, leaves +0.72 [0.01, 1.42]. The two most influential summits, near Gm29478 and Eomes, together supplied 29% of the mean mutant signal at the new sites. Capping all site signals at each library's 95th percentile leaves +0.13 [−0.14, 0.40]. **A small number of very high signals accounts for much of the contrast of arithmetic means.**

The comparison also depends on which sites can be matched. Weighting by overlap in H2AK119ub and H3K27ac, initial P12 H3K27me3, accessibility, CpG count and gene-start distance yields +0.78 [0.45, 1.12]. Adding local H2AK119ub change, fraction GC, initial PC1, H3K36me2, H3K27me1 proxy, H2A.Z and RING1B from the earlier control yields +0.16 [−0.03, 0.35]. The effective numbers were 45 and 205, with high weight on some comparison sites. The amount of attenuation is similar if the primary controls are used for matching. Conversely, holding one pair out of baseline matching at a time gives effects of +0.25, +0.13 and +0.09. These three selections overlap and are a sensitivity check only.

The arithmetic mean gives more influence to high-intensity positions. Giving equal importance to each site's log₂(CPM + 0.25) before averaging gives +0.46 [0.37, 0.54] after the extended match with the earlier control, and +0.69 [−0.01, 1.39] before matching. The extended model leaves an excess in the fraction of significant peak gains (weighted 31.8% vs 7.8%, ratio 4.07, chromosome jackknife [0.97, 17.11]). Adding initial adult H3K27me3 gives 32.8% vs 6.3%, ratio 5.21 [1.19, 22.74]. The uncertainty across genomic populations remains important. Logistic overlap models match selected covariate means. They cannot control all differences in detection power, initial chromatin, nuclear composition, local recovery or related assays.

[Site distributions](results/ring_distribution.tsv) · [Influence of individual sites](results/ring_influence.tsv) · [Assay and match sensitivities](results/ring_robustness.tsv.gz) · [Signals by library](results/ring_effect_libraries.tsv.gz) · [Match support](results/ring_match_support.tsv) · [Rates with refitted chromosome omissions](results/ring_matched.tsv) · [Additional fragment conditions](results/fragment_effects_ring.tsv.gz)

## Interpreting the apparent connection to H3K36me3

At the 17 most consistently corroborated sites, the adult H3K36me3 track also rises by an average of 0.71 log₂(1 + signal) while H3K36me2 falls by 0.65. My [assay check](specificity.md) raises a concern that some of the observed increase in the trimethylation track may reflect the H3K27me3 pattern. It would be premature to report biochemical conversion or co-occupancy at the affected nucleosomes.

[Data retrieval](code/bam_sources.py) · [Count construction](code/fragment_quant.py) · [Preliminary contrasts](code/raw_stats.py) · [Peak concordance and sensitivity](code/ring.py) · [Case and adjusted frequency estimates](code/ring_rates.py) · [Selection history](questions.md)


---

# Study - Polycomb - Within RNA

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

