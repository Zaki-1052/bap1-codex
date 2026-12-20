<!-- investigations/polycomb/genes.md -->
# Larger RNA losses can occur with smaller local H3K27me3 gains

**The part of a gene we measure changes the conclusion.** Among genes with similar H2AK119ub gain and H3K27ac change at an active intragenic site, the group with the larger H3K36me2 change has the larger loss of nuclear RNA. Yet this group shows a smaller H3K27me3 increase at that site. At the gene start, H3K27me3 no longer distinguishes the groups clearly. Acetylation and accessibility there give a different view of the RNA response.

![Age and genomic location of the RNA and chromatin differences](figures/gene_effects.png)

[PDF](figures/gene_effects.pdf) · [Gene and site table](results/timing_genes.tsv.gz) · [Panel A measurements](results/timing_gene_rna_samples.tsv) · [Panel B genes](results/gene_illustration.tsv.gz) · [Panel C data](results/gene_cross_location.tsv) · [Panel D data](results/gene_rematch.tsv) · [Figure code](code/plot_gene_effects.py)

## What does a change at an intragenic site predict about the RNA from that gene?

The [original 25 kb RNA contrast](README.md) was a regional observation. It could reflect a different gene in the same region, ambiguity in assigning a site or a response confined to a particular part of the gene. Here I required the entire 4,001 bp window at an H2AK119ub summit to fall within one protein-coding gene and touch no other coding gene in both GENCODE vM25 and vM10. Of the [4,752 primary sites](README.md), 2,026 passed both tests. The gene's stable Ensembl ID and strand agreed for 2,024. Choosing the highest control H3K27ac site per gene gave 949 genes. Of those, 938 entered the [RNA study's adjusted joint age model](../rna/analyze_salmon.R), with 760 above the prespecified minimum overall base mean of 100. No test requires a significant expression difference.

Within the 760 expressed genes, each balanced partition of H3K36me2 libraries selected the upper and lower quarters of the adult genotype difference at the chosen site (190 genes each). I used the [split and balance procedure](timing.md) and also balanced gene length and position of the summit within the gene. The average effective numbers of genes after weighting were 115 and 117. The H3K36me2 difference recurred in the reserved libraries, with a contrast of +0.403 log₂(1 + signal). The first model contains neither RNA nor H3K27me3 as matching variables. The site must be outside a control adult H3K27me3 peak, as in the original population.

The first two columns of the table are weighted averages of gene-specific mutant versus control log₂ fold changes from Salmon and DESeq2. The last column is a separate regression on the 24 RNA libraries, described below.

| RNA comparison | Upper H3K36me2 group | Lower group | Difference [chromosome interval] | Library estimate [interval] |
|---|---:|---:|---:|---:|
| P11/P12 | −0.186 | −0.087 | −0.100 [−0.144, −0.055] | −0.099 [−0.140, −0.058] |
| Adult | −0.372 | −0.096 | −0.276 [−0.360, −0.182] | −0.278 [−0.309, −0.247] |
| Adult minus early genotype effects | −0.186 | −0.010 | −0.176 [−0.256, −0.077] | −0.178 [−0.230, −0.127] |

The H3K27me3 effect has the same numerical sign in the comparison of upper versus lower groups, with **a different biological meaning**. Both groups gain H3K27me3 on average at the intragenic sites. The upper group gains less. The difference in the genotype effect on the log₂ ratio of upper to lower mean signal is −0.246 at P12 and −0.665 in the adult. The direct age difference is −0.419 [−0.677, −0.161] across histone libraries.

Matching the three normal granule cell expression measurements from Mätlik et al. (P7 Math1 TRAP and P7 and P21 Neurod1 TRAP) retained 752 genes. The RNA age contrast remained −0.184 [−0.264, −0.083] and the H3K27me3 age contrast −0.426 [−0.686, −0.167]. Including all 938 jointly analyzed genes without the expression cutoff gave −0.204 [−0.291, −0.108] and −0.396 [−0.633, −0.159], respectively. These comparisons use the original discovery cohorts.

[Gene-level estimates](results/timing_gene_effects.tsv) · [Library models](results/timing_gene_rna_models.tsv) · [H3K27me3 contrasts](results/timing_gene_histone.tsv) · [Splits](results/timing_gene_splits.tsv) · [Weights](results/timing_gene_weights.tsv.gz) · [Source code](code/gene_timing.py) · [Independent normal measurements](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE223486)

### Heterogeneity among individual genes

For panel B I used the same illustrative partition as in the [paired interval analysis](timing.md). This shows unweighted gene counts before balancing. Assignment used only H3K36me2 pairs 2 and 5. A significant result refers to adjusted P below 0.05 in the full RNA analysis, without a new test of the selected gene subset.

| Adult outcome | Upper quarter | Lower quarter | Relative frequency [chromosome interval] |
|---|---:|---:|---:|
| Negative log₂ fold estimate | 152/190 | 100/190 | 1.52 [1.30, 1.80] |
| Log₂ fold estimate below −0.5 | 74/190 | 14/190 | 5.29 [3.47, 8.93] |
| Significant decrease | 96/190 | 41/190 | 2.34 [1.79, 3.13] |
| Positive log₂ fold estimate | 38/190 | 90/190 | 0.42 [0.29, 0.58] |
| Significant increase | 5/190 | 33/190 | 0.15 [0.03, 0.32] |

The individual responses overlap widely. Sites that fail a threshold can have effects in either direction. In the common 701-gene comparison below, using **all** splits and matching weights, 76.6% versus 56.3% of the weighted mass had a negative estimate. The difference was 20.2 percentage points [10.9, 28.5]. For log₂ fold estimates below −0.5, the weighted fractions were 30.0% versus 9.5%, difference 20.5 [12.6, 27.4] points.

[Every direction and threshold](results/gene_illustration_counts.tsv) · [Frequencies](results/gene_illustration_rates.tsv) · [Weighted frequencies](results/gene_cross_rna.tsv)

## The RNA difference is accompanied by distinct changes elsewhere in the gene

I compared three locations within each gene. The first is the ±2 kb intragenic site. The second is the 2 kb interval around the GENCODE vM25 gene start. I required a clean window with no overlap with the intragenic site, leaving 716 genes. The third is a set of 1 kb internal tiles, at least 2 kb from either end of the gene, that overlap no other coding gene, no eligible candidate H2AK119ub summit window and no gap or artifact interval. There must be at least five such tiles (739 genes). The intersection is 701 genes. Gene starts need not represent the only active promoter.

I applied the original 760-gene weights to the same 701 genes and renormalized within each group. For each assay I computed log₂(mean upper / mean lower signal) per library and subtracted the control group mean of these values from the mutant group mean. The table shows the resulting log₂ contrasts and 95% intervals from resampling chromosomes. Comparisons across marks are qualitative.

| Adult assay | At intragenic summit | At gene start | Separate gene interior |
|---|---:|---:|---:|
| H3K27me3 | −0.677 [−0.935, −0.389] | +0.067 [−0.262, +0.331] | −0.109 [−0.270, +0.076] |
| H3K27ac | +0.006 [−0.120, +0.137] | −0.155 [−0.232, −0.065] | −0.171 [−0.296, −0.040] |
| H2AK119ub | +0.014 [−0.065, +0.093] | +0.010 [−0.063, +0.079] | +0.125 [+0.076, +0.173] |
| ATAC | −0.022 [−0.087, +0.060] | −0.048 [−0.078, −0.015] | −0.026 [−0.076, +0.025] |
| H2A.Z | +0.223 [+0.134, +0.313] | +0.097 [+0.058, +0.138] | +0.183 [+0.124, +0.243] |

The **direct intragenic site minus gene-start difference** in the H3K27me3 effect is −0.745 [−1.109, −0.298] across chromosomes, or [−1.113, −0.376] using four nominal histone pairs. It is −0.569 [−0.826, −0.291] relative to the separate gene interior. The weaker spatial difference at P12 gives an age-by-location contrast of −0.518 [−0.866, −0.170] for the site versus gene start. For the adult gene interior, the H3K27me3 contrast of −0.109 is more precisely estimated across the specific libraries [−0.150, −0.068] than across chromosomes. Small effects elsewhere in the gene remain plausible.

The original site selection already favors comparable local H3K27ac and H2AK119ub levels and changes. The direct site-minus-gene-start contrast in H3K27ac is +0.160 [+0.032, +0.291]. A smaller genotype effect need not be a loss. The log₂ change of the weighted mean H3K27ac signal at gene starts was +0.010 in the upper group and +0.164 in the lower group. For H2AK119ub in the interior it was −0.105 and −0.230. The local H3K27me3 and RNA result therefore coexists with differences in other chromatin measurements at a distance from the selected site.

[Separate denominators and per-group effects](results/gene_locations.tsv.gz) · [Location comparisons](results/gene_cross_location.tsv) · [Age interactions](results/gene_location_timing.tsv) · [Per-library data](results/gene_cross_library.tsv.gz) · [Locations and coverage](results/gene_location_sites.tsv.gz) · [Calculation](code/gene_locations.py)

## What survives further matching?

I reranked the 701 eligible genes and re-estimated the weights in each of the 36 partitions. I first matched on the local variables used above. Next I also matched on early nuclear RNA level in controls and the fitted early genotype effect. Added comparisons below always include that early RNA adjustment, and add the stated control values and genotype differences at the corresponding locations.

| Variables in the comparison | Adult RNA difference [chromosome interval] |
|---|---:|
| Local variables | −0.261 [−0.360, −0.156] |
| Also early RNA | −0.205 [−0.305, −0.096] |
| Early RNA and early H3K27me3, H2AK119ub and H3K27ac at the site | −0.191 [−0.290, −0.080] |
| Early RNA and gene-start H3K27me3 | −0.201 [−0.301, −0.092] |
| Early RNA and gene-start H3K27ac | −0.167 [−0.264, −0.058] |
| Early RNA and all five gene-start assays | −0.137 [−0.240, −0.025] |
| Early RNA and all five interior assays | −0.107 [−0.219, −0.002] |
| Early RNA and both panels | −0.088 [−0.218, +0.031] |

The five measurements are the rows of the previous table. Adding both panels changed the contrast by +0.117 [+0.046, +0.199] relative to early RNA matching alone. The more restricted comparison has effective sizes of about 67 and 70 genes per partition, down from 97 and 100 with early RNA alone. The library-level residual contrast is −0.089 [−0.119, −0.059]. The genomic interval is wider and includes zero. The local H3K27me3 difference still appears in this more restricted comparison, with an upper-minus-lower change of −0.178 [−0.276, −0.076] in mean log₂(1 + signal).

These are comparisons of different weighted populations. Changes in transcription could affect the chromatin signals, and conditioning on genotype-responsive variables can induce associations. The attenuation cannot specify a causal path. It does indicate that the measured sites' wider chromatin environments contain information about the RNA contrast that the selected intragenic H3K27me3 measurement alone misses.

[Matching estimates](results/gene_rematch.tsv) · [Adjusted RNA library comparisons](results/gene_rematch_rna.tsv) · [Direct changes between models](results/gene_cross_adjustment.tsv) · [Support by partition](results/gene_rematch_splits.tsv.gz) · [Code](code/gene_contrast.py)

## Sources of uncertainty

The RNA estimates reuse the [public expression reconstruction](../rna/REPORT.md) in enriched bulk cerebellar samples, including five mice per genotype at P11/P12 and seven per genotype from P50 through P126. Early sex counts are unequal. I use the adjusted gene-wise DESeq2 contrasts with age, sex, birth and collection strata and a direct genotype-by-age term. Separately, within each library I calculated a weighted difference in mean log₂(1 + normalized gene counts) and fitted the same stratum indicators, genotype and additional adult genotype term by least squares (13 residual degrees of freedom). The adjusted DESeq2 results and the library model are two analyses of the same material. The gene-level and direct genomic interval RNA profiles also use the same adult sequencing data.

The genomic intervals use 3,000 chromosome bootstrap draws, with the selected genes and fitted weights held fixed. Unweighted frequency intervals use 10,000 draws. Library intervals condition on the selected positions. Neither captures selection across the preceding exploratory analyses. These results establish a relationship between measurements in the sampled populations. Adult H3K36me2 could itself reflect changing transcription. We cannot infer that the intragenic site controls the measured RNA, or that the RNA and histone changes occur in the same cells or animals.

[Annotated RNA inputs](../rna/tables/public_rnaseq_biology.tsv) · [Direct H3K36me2 confirmation](results/timing_gene_splits.tsv) · [Broader histone evidence](timing.md) · [Original and expanded calculations](earlier/gene_separate/) · [Return to main report](README.md)

## The additional reads separate H3K27ac from H3K4me3 at the start of the gene

The 701 genes with disjoint intragenic, gene-start and interior measurements give a second distinction between markers. The high-H3K36me2-change group loses more adult nuclear RNA. **At the start of the gene, the two groups separate in H3K27ac signal but show little difference in the H3K4me3 response.** In the other interior sequence the estimates are similar for both marks.

I applied the original gene weights to fragment midpoint counts from [ten reprocessed H3K27ac](results/gene_fragment_ac_samples.tsv), [seven H3K4me3](results/gene_fragment_k4_samples.tsv) and [eight H3K27me3](results/gene_fragment_adult_samples.tsv) libraries. Counts are corrected for usable region width before taking ratios. As in the earlier comparison, each estimate is the mutant-minus-control difference in the log₂ ratio of the high to low group means. The contrast uses the five H3K27ac sample pairs, the three H3K4me3 pairs with matching dates and sex (omitting unmatched control 1) and all four H3K27me3 pairs. The criteria for selecting and matching sites include H3K27ac properties **at the active site**. The start and other interior measurements are outside that window. Two marks measured at nearby positions may still share a signal.

| Region | H3K27ac | H3K4me3 | H3K4me3 minus H3K27ac [library interval] | Adult H3K27me3 |
|---|---:|---:|---:|---:|
| Active intragenic site | +0.011 | −0.086 | −0.097 [−0.177, −0.017] | −0.649 |
| Transcription start | −0.159 | −0.006 | +0.153 [+0.099, +0.207] | +0.055 |
| Other interior | −0.170 | −0.168 | +0.002 [−0.040, +0.044] | −0.112 |

For H3K4me3 minus H3K27ac, the difference between the start and the rest of the interior is +0.151 [+0.073, +0.229] across libraries and [+0.013, +0.304] across chromosomes. I differenced the two positions within each library, then compared the two assay contrasts using separate sampling errors. The two sets have no common age, sex and collection-date combination. This does not establish the detailed history of each animal. Including the unmatched control gives +0.158 [+0.105, +0.211]. Restricting H3K4me3 to the two P60 female pairs gives +0.152 [−0.012, +0.317]. The latter removes the lower-correlation control samples and leaves little biological replication. Omitting the two H3K27ac pairs with a one-day age difference (P61 controls and P60 mutants) gives +0.186 [+0.103, +0.270]. The estimates concern these selected samples.

In count units, the group means at the starts are 96.8 versus 96.8 for H3K4me3 in controls and 93.5 versus 94.0 in mutants. For H3K27ac they are 29.5 versus 29.6 in controls and 26.1 versus 29.3 in mutants. These are estimated fragments per 4,001 bp equivalent per million passing autosomal fragments. The start measurement itself covers 2,000 bp. Differences between assays in recovery efficiency make their absolute scales incomparable. Retention of the relative H3K4me3 signal at the start does not establish the rates of initiation or elongation. In the H3K27me3 counts, the adult-minus-P12 interaction is −0.435 at the active site [−0.757, −0.114] and +0.031 [−0.085, +0.148] at the start. The direct difference is −0.467 [−0.901, −0.032].

The two earlier control H3K4me3 libraries have lower correlations with both archived proxy tracks than do the two controls collected later. Each proxy is a single [archived file](../../manifests/chromatin_tracks.tsv) per genotype whose replicate composition is uncertain. A higher correlation with one proxy is insufficient to reassign a sample. I kept the submitted sample identities and included the last-date comparison above. The [additional alignment mask](reference_check.md) also deserves attention, especially when comparing sites with other interior sequence. These measurements do not reconstruct the region choices or library assignments under an alternative reference.

[Across-marker differences and sensitivity](results/gene_activity_comparison.tsv) · [Group means and sample IDs](results/gene_activity_arms.tsv) · [H3K27me3 age differences](results/gene_fragment_age.tsv) · [H3K4me3 versus proxy](results/fragment_identity_k4_partial.tsv) · [Direct tests](code/gene_marker_compare.py) · [Gene count source](code/gene_fragments.py) · [Execution](logs/gene_marker_compare.log)
