# Study - Polycomb - Genes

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


---

# Study - Polycomb - Legacy

<!-- investigations/polycomb/legacy.md -->
# What the earlier peak analyses measured

## H3K27me3 at H3K27ac intervals

The conclusion in Figure 4C of the supplied Wang et al. manuscript holds in the closely corresponding archived comparison. In the file `K27me3_inK27ac_Bap1_adult_diffbind_results.txt`, the lab found **1,617 H3K27me3 gains and 71 losses** at FDR below 0.05 among 18,138 adult H3K27ac regions. In all, 14,329 estimates were positive and 3,809 negative. The median reported log₂ fold change was +0.236. The analysis asks how H3K27me3 behaves where acetylation was detected. It does not establish that H2AK119ub directly stimulated trimethylation.

All 17,817 autosomal intervals match coordinates from `220310index25H3K27acLatePeakRegions_subtracted.bed` exactly when its numerical start and end are taken as one-based inclusive for the calculation. The nominal BED denotes a specific historical reference. These coordinates differ from both `P60_ctrl_K27ac.bed` and the control consensus `Epi/K27ac_ctrl.bed`. On all 1,669 significant autosomal intervals, the direction agrees with the independently averaged normalized BigWig signal. Full log₂ fold estimates and log₂ ratios of track means with 0.1 added to both means give a Spearman coefficient of 0.925 across autosomal intervals. Both analyses use related CUT&RUN measurements.

After removing intervals touched by Cre-related or alignment masks, 17,747 remain. Of the 4,961 containing at least one clean adult H2AK119ub gain summit, 1,252 (25.2%) have a significant H3K27me3 increase, 19 have a significant decrease and 4,480 (90.3%) have a positive estimate. A region can contain more than one H2AK119ub summit. The conditional tests use one record per H2AK119ub summit and include sites from another active-region definition.

For comparison, the archived adult DiffBind file for the mark's own 401 bp H3K27me3 summit windows gives 1,373 significant gains and 1,563 losses among 17,609 tested. The exported coordinate lists of 1,361 gains and 1,555 losses correspond exactly after excluding the two masks. The net direction depends on the genomic population. No global abundance estimate follows from either analysis.

[Sources and checksums](results/source_files.tsv) · [Coordinates](results/legacy_coordinates.tsv) · [Exact counts](results/legacy_genotype.tsv) · [Per-region data](results/original_me3_ac.tsv.gz) · [Code](code/audit.py) · [Execution](logs/audit_masks.log)

## What the H3K36 analyses can tell us about methylation

Two previous AI accounts draw different mechanistic conclusions. `biomodal/downstream/peaks/k36me2-3-results.md` suggests that H3K36me3 may point to a DNMT3B contribution. `docs/results/section_38_41_h3k36_dnmt_discrimination.md` in the same tree describes evidence against this mechanism. The underlying analyses use peak assignments and gene-body cytosine estimates. None of these measurements identifies the enzyme depositing a particular methyl group.

### Section 39 chose significant peaks first

The original script examines H3K36me2 peaks passing FDR below 0.05 near the 5 kb immediately outside called H3K27me3 peaks, with any overlap counted. The comparison recovers the two reported medians of +0.636 versus +0.524 and the Wilcoxon result. The set called “away” can include intervals inside an H3K27me3 peak. Restricting the test to significant changes also removes the center of the distribution.

| H3K36me2 peak set | Positive estimates at edges | Elsewhere | Median log₂ fold change at edges | Elsewhere |
|---|---:|---:|---:|---:|
| Significant | 564/660 | 3,612/5,966 | +0.636 | +0.524 |
| All tested | 14,104/25,672 | 181,452/377,451 | +0.019 | −0.007 |
| All tested, exclude overlap with H3K27me3 peaks | 9,682/18,864 | 176,426/368,833 | +0.005 | −0.008 |

Among the 660 significant edge peaks, 311 also touch the H3K27me3 peak set itself. The original large difference describes the tails of the H3K36me2 distribution. A claim of broad gain or reinforcement of a boundary through H3K36me2 needs a direct test of the signal on both sides.

[Original table](earlier/h3k36me2_k27me3_boundary_analysis.tsv) · [Reconstructed, all and restricted populations](results/old_boundary.tsv)

### Section 40 paired different genomic positions

I reproduced the [full 9 × 9 correlation matrix](earlier/h3k36_expanded_correlations.tsv) from the archived per-gene data. The pairs have different [denominators](results/old_corr_n.tsv). For H3K36me2 and H3K36me3, 1,517 of 20,915 entries had both estimates, with Spearman ρ = −0.082. H3K36me2 used the closest peak to the gene start among those passing its FDR threshold. H3K36me3 used the closest annotated peak regardless of FDR. Both sets used 401 bp summit-centered windows with occasional wider intervals in H3K36me2.

The saved fold and FDR together uniquely identify every reported H3K36 entry in the source files. The two intervals in a pair overlap in **109/1,517 cases (7.2%)**. Their median midpoint separation is 40,344 bp, with an interquartile range of 10,970–103,886 bp. In 629/1,517 cases, both touch the assigned gene body. The reported weak association cannot resolve whether H3K36me2 and H3K36me3 vary together at the same sites, or how conversion between the two states changes.

[Recovered coordinates](results/old_pairs.tsv.gz) · [Underlying and assigned measurements](results/old_profile.tsv.gz)

### Section 41 relied on 483 complete cases

The six-mark logistic regression retained **483 genes**, of which 227 passed the lab's significant 5mCG-gain criterion. All retained genes already had at least one significant H3K36me2 peak by construction. I reproduced each regression coefficient to within 0.000001. The reported H3K36me3 odds ratio is 0.998 with a nominal Wald interval of 0.456–2.187. Substantial associations in either direction are compatible with this result in this selected population. The outcome here is a 5mCG call and the input is a histone fold estimate. Neither the coefficient nor the pathway labels provide a measure of enzyme activity.

The 7,513-gene overlap classification uses 1,779 positive H2AK119ub calls, 428 positive H3K36me2 calls and 117 positive H3K36me3 calls. Just 991 have any saved H3K36me2 estimate and 5,286 any H3K36me3 estimate. The rules allocate multiple positive results by priority and treat a missing peak as no positive call. They reproduce the tabulated counts, including the 5,498 assigned to an unknown mechanism. Labeling a gene by overlap cannot quantify the fraction of its methylation attributable to a DNMT.

[Original coefficient table](earlier/extended_logistic_regression_6mark.tsv) · [Recovered model](results/old_recovered_model.tsv) · [Counts by availability and overlap](results/old_hyper_overlaps.tsv)

All three checks use [these source files](results/old_paths.tsv) in the lab's `mariner_hi-c/biomodal/downstream` work. See [the reconstruction](code/legacy.py) and [the successful execution](logs/legacy_width.log). These checks preserve the historical selections and are distinct from the masked, matched analyses of new questions.

## A warning about four P56 peak files outside the samplesheets

The older H3K27ac and H3K27me3 peak labels from the 230927 run appear transposed. The archived H3K27me3-labeled peaks at indices 5 and 6 have Spearman correlations of 0.974 and 0.971 between peak intensity per bp and mean H3K27ac track signal in the corresponding genotypes. The corresponding correlations with H3K27me3 are 0.053 and 0.075. For H3K27ac-labeled indices 7 and 8 the correlations with H3K27me3 are 0.971 and 0.938, and with H3K27ac they are 0.144 and 0.020. The same-genotype signal tends to be stronger than the opposite-genotype signal. In particular, this is not simply a property of the two marks marking nearby regions. Among the 35,175 H3K27me3-labeled, unmasked autosomal peaks from the two files, 27,992 midpoints hit H3K27ac alone and only 219 hit H3K27me3 alone in the 220310 reference pair. Conversely, among the 37,911 H3K27ac-labeled peaks, 23,936 hit H3K27me3 alone and only 197 hit H3K27ac alone. Counts combine two files and can include the same locus twice.

**No call here depends on relabeling the files.** The adult four-pair H3K27me3 and five-pair H3K27ac sample sheets omit all four. All original consensus intervals for those marks have exact reconstructions from the listed samples. In the five-chromosome fingerprint comparison, every accepted plotting track matches its own listed source more strongly than any of these four extra files. The H2AK119ub files in the same batch match their accepted same-mark tracks. I found the K27 labels in old listings in `repos/lab_notes/aws bams_2025-10-29.md` and `repos/lab_notes/outputs_2025-10-20.md`, but no verification of their original experimental identity. I leave them out of the scientific comparisons. The specific cause and history of the mismatch remain unknown.

[Files and checksums](results/plot_sources.tsv) · [Reference overlaps](results/extra_profile.tsv) · [Cross-mark correlations](results/extra_correlations.tsv) · [Individual tracks](results/extra_library.tsv) · [Listed sources](results/plot_best.tsv) · [Consensus coverage](results/consensus_coverage.tsv) · [Calculation](code/extra_peaks.py) · [Successful run](logs/extra_library_gt.log)


---

# Study - Polycomb - Normal Source

<!-- investigations/polycomb/normal_source.md -->
# What do the H3K27me1 source tables show in normal cerebellum?

**Transcript abundance and H3K27me1 have a nonlinear association in the published Fig. 8C data.** Across 15,419 observations, the ordinary linear correlation is small (r = 0.101) while the rank correlation is 0.636. The relationship weakens at high expression. Use of one or both numerical columns changes this conclusion little. These normal samples supply context for [the Bap1 developmental comparison](normal.md).

![Original units and association by RNA decile in Parmar et al. S3 Table](figures/normal_source.png)

[PDF](figures/normal_source.pdf) · [All plotted points](results/parmar_figure8_points.tsv.gz) · [Deciles](results/parmar_figure8_plot.tsv) · [Calculation](code/plot_normal_source.py) · [Figure log](logs/source_figure_caption.log)

## Source and mapping

The source is [Parmar et al., PLOS Genetics 2025](https://doi.org/10.1371/journal.pgen.1011843), [PMID 41021627](https://pubmed.ncbi.nlm.nih.gov/41021627/), PMCID PMC12500107. I used the authors’ [S3 Table](https://pmc-oa-opendata.s3.amazonaws.com/PMC12500107.1/pgen.1011843.s003.xlsx), which the paper identifies as numerical data for the graphs. [Workbook location, size and checksum](results/parmar_supplements.tsv) · [Source retrieval](code/parmar_supp.sh) · [Row-by-row verification](code/normal_rows.py) · [Execution](logs/normal_workbook_rows.log)

| Sheet | Excel rows after header | Columns and interpretation | Retained mapping |
|---|---:|---|---|
| 8C | 2–15,420 | A contains 15,418 distinct gene names and one unnamed row, row 53. B and C are H3K27me1_ctrl1 and H3K27me1_ctrl2. D and E are RNAseq_1 and RNAseq_2. | [Original values and row numbers](results/parmar_sheet8_rows.tsv.gz). The 11,992 rows with a unique exact symbol match in the eligible autosomal vM25 coding set also retain an Ensembl ID. All 15,419 contribute to the main correlations. |
| 9C | 2–20,995 | A and B are early and late. There is no gene ID column. | [Original values and row numbers](results/parmar_sheet9_rows.tsv.gz). No gene or accession was assigned to a row by numerical equality. |

The [Fig. 8 caption](https://doi.org/10.1371/journal.pgen.1011843.g008) specifies late cerebellum, gene-length-normalized H3K27me1, exon-based RNA and exclusion of promoters with H3K27me3. The [methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12500107/) describe protein-coding genes from BioMart, 1 kb upstream promoter regions and exclusion of genes with nearby upstream SEACR H3K27me3 peaks. They describe deepTools scaling of BigWig coverage to gene length and exon RNA abundance in TPM. I used the reported values. I did not infer TPM from the underlying gene counts or remove additional genes to reconstruct the principal result.

## What “uncorrelated” misses

The [Fig. 8 title](https://doi.org/10.1371/journal.pgen.1011843.g008) describes transcript abundance as uncorrelated with H3K27me1. The text also describes less H3K27me1 at some highly expressed loci. That qualification is important. A single raw-scale correlation can miss the structure.

| Observations, selected by mean RNA | Count | Pearson r | Spearman ρ |
|---|---:|---:|---:|
| All | 15,419 | +0.101 | +0.636 |
| Positive | 11,763 | +0.052 | +0.545 |
| Above 1 in submitted units | 9,922 | −0.013 | +0.335 |
| Above 10 | 7,213 | −0.101 | +0.029 |
| Lower half of positive | 5,882 | +0.490 | +0.630 |
| Upper half of positive | 5,881 | −0.130 | −0.093 |

I took the arithmetic mean of the two reported columns per assay. The four combinations of one H3K27me1 and one RNA column give Pearson r from 0.086 to 0.116 and ρ from 0.629 to 0.640 across all rows. Each combination is a comparison across genomic records. Their agreement adds no further biological replicates. Median H3K27me1 signal is 762 in the lowest positive RNA decile, 6,382 in decile 8 and 5,062 in decile 10. Taking log(1 + value) on both scales gives r = 0.656 over all observations. The upper tail compresses the visual range in the linear scatter. The relation is weak and partly reversed at high abundance. Genome position, gene length and other chromatin features may contribute to the association.

In the subset of 11,992 unambiguous matches, Pearson r = 0.099 [0.064, 0.135] and ρ = 0.650 [0.624, 0.676] over chromosome omissions. This also reproduces the first calculation that prompted checking the entire workbook. RNA cutoffs and deciles are descriptive checks prompted by the initial subset. No perturbation data enter these correlations.

[All column combinations](results/parmar_figure8_correlations.tsv) · [Source deciles](results/parmar_figure8_bins.tsv) · [R check](code/normal_figure.R) · [R log](logs/normal_figure_check.log) · [Chromosome intervals and raw age profiles](results/parmar_agreement.tsv)

## Overlap of values between worksheets

The [Fig. 9 caption](https://doi.org/10.1371/journal.pgen.1011843.g009) describes the C scatter as length-scaled H3K27me1 across coding genes at early and late ages. The stated n = 2 in panel B concerns the peak fractions. I found no specification in the C caption of how replicates were combined for the scatter. I counted exact numerical overlap between the independent worksheet columns. I used values as supplied, without additional decimal rounding. The [overlap table](results/parmar_supplement_overlap.tsv) also counts distinct values and multiplicities.

| Sheet 8C comparison, 15,419 rows | Value occurs in 9C early | Value occurs in 9C late | Nonzero value unique in both columns, 9C late |
|---|---:|---:|---:|
| H3K27me1_ctrl1 | 24 | 15,411 | 15,283 |
| H3K27me1_ctrl2 | 31 | 46 | 41 |
| Arithmetic mean of both | 15 | 17 | 15 |

**This establishes extensive numerical overlap between deposited sheets.** It does not identify the file or replicates used to draw the published scatter or a gene mapping from one sheet to the other. I have no plotting program linking these rows to rendered points. The 9C sheet alone lacks the information to recompute its original early- and late-age summaries with two verified replicates per gene. I did not use these numbers to assign a gene or sample in the Bap1 analysis.

## Sensitivity to using both samples in the raw comparison

I separately quantified both P12 and both P94 libraries of [PRJNA1150596](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1150596). The first and second P12 measurements are SRR30339661 and SRR30339660. The two P94 measurements are SRR30339659 and SRR30339658. Across the 11,992 named coding genes, the mean published Fig. 8C H3K27me1 value has rank correlation 0.918 [0.913, 0.922] with the mean P94 count density, versus 0.415 [0.380, 0.451] with P12. The respective P94 column pairs give ρ = 0.915 and 0.917. Reversing the P94 correspondence gives 0.896 and 0.900. Both P94 measurements have strong agreement with the late table. Similarity of profiles cannot identify the input to a published figure.

The published Fig. 9C sheet gives exactly **526/20,994** entries with late greater than twice early, the number in the text. Another 8,527 have less than half, including one row with late zero. In the separate remeasurement, the mean fragment density in the two P94 samples exceeds twice the mean of the two P12 samples at 5,269/17,881 coding genes with a defined ratio. Among 17,936 eligible genes, 55 have zero at both ages. With one P12 and one P94 measurement, the four corresponding totals range from 5,123 to 5,541 of 17,857–17,879. The separate depth-adjusted count model gives 5,248 point estimates above one log₂ unit out of 17,773 fitted genes, versus 4,785 using TMM. These are descriptive fold estimates, without testing the twofold threshold.

These totals are sensitive to the analysis. The earlier publication uses 50 bp coverage scaled by a 99th percentile peak height, length scaling and different gene definitions. The new calculation uses MAPQ-filtered fragment midpoints, relative depth and disjoint retained intervals. The source table and new computation also need not combine replicates in the same way. The difference in totals cannot be assigned to any one of those causes. Neither comparison measures a genome-wide change in molecules per cell. For the present question the relevant result is the association across genes or active sites. Its direction at H2AK119ub gains occurs with either P94 library as well as both, as [the measured single- and two-library sensitivities](results/normal_reference_pairs.tsv) show.

[All twofold counts and denominator details](results/normal_twofold.tsv) · [Raw profiles and matched genes](results/parmar_remeasured.tsv.gz) · [Thresholds](code/normal_thresholds.py) · [Matched names and value counts](code/parmar_check.py) · [Study and limitations](normal.md)

