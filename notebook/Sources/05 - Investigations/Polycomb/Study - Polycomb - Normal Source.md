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

