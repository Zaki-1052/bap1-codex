<!-- investigations/noncg/technical.md -->
# What the EM-seq controls establish

The direction of the average all-CH change depends on the treatment of conversion error. There is much stronger support for the locations of CA gains and losses. These are different questions.

## Recovered laboratory findings

The deep EM-seq cohort has eight libraries, four per genotype and two per sex within each group. The prior pipeline aggregated methylated and total calls over protein-coding gene bodies. Each λ covariate comes from the corresponding sequence class. The estimates below use the original edgeR version, sex adjustment and coverage offsets. The signs come from the fitted genotype coefficients.

| Context | Genes tested | Additional covariate | Significant gains | Significant losses |
|---|---:|---|---:|---:|
| CH | 21,097 | λ CH | 642 | 4,915 |
| CH | 21,097 | None | 90 | 9 |
| CA | 20,369 | λ CA | 1,301 | 7,466 |
| CA | 20,369 | None | 828 | 1,150 |

Omitting λ leaves conversion variability in the measurements and can increase uncertainty. Adjustment estimates the genotype contrast conditional on how λ varies in eight libraries. Neither choice independently calibrates biological abundance. See [all sensitivity models](results/original_edge/edge_sensitivity.tsv), [software comparison](results/edge_sensitivity.tsv), [reproduction log](logs/original_edge.log) and [historical lab outputs](records/legacy/sources.tsv). Restoring edgeR 4.0.16 and limma 3.58.1 reproduced every original FDR label. The private environment's edgeR 4.4.0 with limma 3.62.1 gave different labels for 1,550 CH genes and 694 CA genes. A version change explains the numerical discrepancy and does not resolve conversion.

In 19,600 non-Cre autosomal genes passing coverage filters in CA, CH and CC+CT, the sex-adjusted mean CA change was −0.094 pp, with a model-based 95% interval of −0.401 to +0.213 using the eight library means. Adding λ CA changed it to −0.196 (−0.246 to −0.146). For all CH the corresponding estimates were +0.034 and −0.161. For CA minus CC+CT after subtracting context-matched λ rates, the estimate was −0.035 (−0.130 to +0.060). The CC+CT group includes genuine changes, especially CTC. This sensitivity test does not establish a null biological change. [Library-level models](results/global_means.tsv) and [sample measurements](results/deep_sample_summary.tsv).

## Reproducible regional pattern

In 4,775 genes at least 50 kb long, pilot EM-seq CA differences against the deeper CA estimates gave a slope of 0.967 and Spearman correlation of 0.669. WGBS gave 0.970 and 0.639 in 4,774 genes with observations in all four mice. Short genes were less reliable. [Coverage and correlations](results/pilot_gene_correlations.tsv).

All four pilot mice had Y-to-X read ratios of 0.51–0.56. In the deeper experiment those ratios were 0.50–0.57 in males and 0.009–0.011 in females. To minimize animal reuse, I ranked genes using only the four female deep libraries. Across 3,245 long genes with no overlap with another annotated protein-coding gene, the mm10 blacklist, or the Cre-associated regions, the earlier pilot reproduced the ranking with Spearman correlations of 0.658 by EM-seq and 0.619 by WGBS. In the highest 325 and lowest 324 genes, the pilot CAC contrast differed by 4.25 pp in EM-seq and 4.56 pp in WGBS. Each control–mutant pairing gave a separation above 4 pp in each method. The corresponding CC separation was about 0.10 pp. [Split and omission tests](results/pilot_splits.tsv).

The pilot assays use the same four males by inference. The [lab pilot record](records/legacy/lab_pilot.md.source) explicitly links the two methods by mouse ID. The [adult evoC sample sheet](records/legacy/CG_pooling.csv.source) places 3139 and 3391 in the first adult male control and mutant pools. The [batch 2 records](../cohorts/README.md) assign 3200 and 3201 to the other male pools. All four appear in the adult evoC cohort. The [deep EM workbook and pipeline name check](../cohorts/README.md) now place all four pilot males in deep EM pools as well. All 24 adult evoC tags match the animals assigned to the eight deep EM pools. [Coverage and overlap evidence](results/sex_and_overlap.tsv).

The pilot WGBS control 3139 showed strikingly elevated CH in CpG-rich active regions. At the otherwise below-threshold ATAC peak set, CAC was about 12.1% in its WGBS track and 1.6% in its EM-seq track. This is not a stable calibration of absolute CAC at active centers. The paired-position, regional and chemistry checks are essential, particularly the directional agreement on the flanks rather than a precise center estimate. [Source profiles](results/pilot_group_rates.tsv.gz).

## The pUC19 anomaly is tied to short sequence matches

The [primary control analysis](../assay_qc/em_mask_summary.tsv) shows why whole-plasmid CpG protection can be misleading. In an independent read audit, I required 31 exact bases abutting the pUC19 boundary at zero-based position 237 or 309 and an exact match to at least 20 adjacent bases from the [evoC flank consensus](../assay_qc/clip_hashes.tsv). Each mutant library had at least one such pair. No control library did. Both 40-base flank signatures were found across the mutant assays.

| Assay | Mutant libraries | Control libraries | Junction pairs in mutant / control | Distinct pair sequences in mutants, summed within libraries |
|---|---:|---:|---:|---:|
| Adult ATAC | 6 | 6 | 38 / 0 | 29 |
| Early H3K27ac CUT&RUN | 4 | 4 | 108 / 0 | 90 |

This assay comparison supports a genotype-linked source of DNA carrying the matching segment. It does not locate the insertion. There were unrelated pUC19-like fragments in controls. In [the marker comparison](results/puc19_marker_check.tsv) none of the 108 H3K27ac junction-bearing pairs had an exact 21-base match to the Cre marker or the Atoh1 window. One matched the chromosome 8 neighborhood, but the match was nonunique. See [support per library](results/puc19_summary.tsv), [flank hashes](results/puc19_flank_hashes.tsv), [fragment evidence](results/puc19_fragments.tsv) and [earlier work](records/literature.md).

**The pUC19 CH aggregate needs its own audit.** Thirty of 1,014 CH positions lie within the 72-base exact match. Interpolation of per-strand CpG depth predicts recorded total pUC19 CH coverage within 1.1% in all samples. Assuming a smooth background through the affected segment, excess coverage around the junction could constitute 8.0–17.6% of total CH coverage in each mutant and at most 0.21% in controls. A 1 pp difference between extra DNA and spike-in CH signal would then bias the mean mutant control rate by about 0.14 pp. This [scenario](results/puc_ch_scenarios.tsv) does not determine the sign or size of actual CH bias. The required individual plasmid CH calls were unavailable. The unmasked pUC19 sensitivity models should not be used as a corrected estimate.
