<!-- investigations/polycomb/manuscript.md -->
# The H3K27me1 table counts merged transcript intervals

**Fig. S5B plots 20,526 merged RefSeq intervals, including seven nonsignificant mitochondrial intervals. The label gives the 20,519 nonmitochondrial count. Among those, 2,519 have only noncoding NR_ records, and some other rows span several genes.** At FDR below 0.05 the v2 comparison gives the same 458 gains and 344 losses shown in the figure. The unit and the total number of plotted points both need qualification. The numerical reconstruction below identifies the source table directly.

A separate concern is selection. The main RefSeq intervals for **Lsamp, Zbtb20, Rims1 and Mctp1** are absent from that comparison. All four intersect the mm10 ENCODE v2 blacklist. The manuscript provides locus views and makes no explicit claim of significance in this table for these four. The omission makes a direct check of their profiles particularly useful.

[Version comparison](results/h3k27me1_versions.tsv) · [Input files and checksums](results/h3k27me1_sources.tsv) · [All candidate regions with inclusion status](results/h3k27me1_status.tsv.gz) · [Examples](results/h3k27me1_examples.tsv) · [Test history](questions.md)

## Finding the source comparison

The draft's section on PRC2 reports the numbers above. They also appear in the archived Illustrator/PDF, `Fig S5 - H3K27me1 (1).ai`, in panels B and C. The [source check](code/gene_sets.py) reads the labels from the PDF layer and text from the draft. The available H3K27me1 gene-body DiffBind analysis has three versions.

| Archived table | Total rows | Rows without chrM | Decreases without chrM | Increases without chrM |
|---|---:|---:|---:|---:|
| Original | 20,433 | 20,433 | 343 | 455 |
| v2 | 20,526 | 20,519 | 344 | 458 |
| v3 | 18,385 | 18,385 | 310 | 459 |

The original also contains 18 rows outside chr1–chr19, chrX, chrY and chrM. The seven chrM rows in v2 are all nonsignificant. The three genes shown in panel D, Reck, Plxnb1 and Elovl2, have corresponding significant increases of +1.45, +1.45 and +1.63 log₂ units in v2. Nearly all of each coding gene overlaps the reported interval. The exact script and input flags that produced Fig. S5 have not been recovered. The deposited table and figure are consistent by all three totals, annotations and examples.

## Which values actually appear in Fig. S5?

I traced the vector points in the PDF layer of the supplied Illustrator file and compared them with the v2 results. Panel B contains 802 highlighted and 19,724 other points. After estimating one location and scale per axis, a one-to-one match **preserving color and both coordinates** recovered all 20,526 v2 rows within 0.0015 PDF points. This tolerance is tiny compared with the symbol width of about 0.91 PDF points. Near-coincident points need not have distinguishable row identities. The seven mitochondrial rows are nonsignificant. Hence neither the assignment of significant peaks nor the percentages at the displayed precision change when omitting them. The figure legend should either give the full plotted total or specify the exclusions and display the corresponding subset.

Panel C has a second issue. Its 802 highlighted points match the v2 concentration and Fold columns within 0.0012 PDF points. The axis title specifies log₁₀. The plotted quantity has the **log₂** units of DiffBind's concentration column. I checked this independently of the software. For all 20,350 v2 rows with positive values in both group concentration columns, the log₂ of the arithmetic mean after raising two to the group values gives the reported overall concentration to within 10⁻¹³. Replacing the base with ten gives agreement to 10⁻⁸ on only three rows. The v2 concentration values fit the plotted horizontal ticks with root mean square error 0.024 axis units. Converting the column to base ten would give an error of 6.31. A more precise label would be “log₂ mean normalized H3K27me1 count”.

The eight points in panel A also match the archived v2 PCA after a horizontal reflection and rescaling. The largest discrepancy is 0.000074 PDF points, compared with 0.77 and 2.13 for the two other candidate plots. A PCA axis has no inherent direction. The important issue is selection of regions. Every column of the companion v2 heatmap contains 802 interval entries. The two local fixed-peak scripts request contrast-specific PCA and heatmaps, which by default only use regions below a significance threshold. The [sample and model analysis](me1_design.md) checks whether selecting those regions matters.

[Extraction and source files](results/figure_s5_files.tsv) · [PCA coordinates](results/figure_pca_transform.tsv) · [PCA comparisons and heatmap counts](results/figure_pca_agreement.tsv) · [Panel B reconstruction](results/figure_B_ordered_geometry.tsv) · [Panel B point assignments](results/figure_B_ordered_points.tsv.gz) · [Panel C reconstruction](results/figure_C_ordered_geometry.tsv) · [Axis calibration](results/figure_C_axis_check.tsv) · [Logarithm identity](results/figure_concentration_scale.tsv) · [Drawing extraction](code/figure_shapes.py) · [Coordinate tests](code/figure_match.py) · [One-to-one matching](code/figure_points.py)

## What is counted?

The BED file `mm10_genebodies_refseqcur.bed` contains 45,769 transcripts with 37,867 NM_, 7,889 NR_ and 13 NP_ accessions. Combining overlapping spans irrespective of strand gives 22,440 disjoint intervals. The coordinates of every v2 row are found in that set, matching the start and end integers exactly. Among four candidate annotations and three ways of treating adjacent intervals this is the sole complete reconstruction of the v2 coordinates. A sweep by cumulative maximum end and an independent BEDTools 2.31.1 calculation using `merge -d -1` give the same boundaries, number of records and number of records with nonempty coding spans in every interval. In the original RefSeq source, all and only the NR_ records have identical thickStart and thickEnd. These intervals encode no coding sequence in this annotation.

| Property of a reported nonmitochondrial interval | Number of 20,519 | Among 344 losses | Among 458 gains |
|---|---:|---:|---:|
| Only NR_ records | 2,519 | 37 | 4 |
| At least one coding record | 18,000 | 307 | 454 |
| Both NM_ and NR_ records | 2,565 | 63 | 82 |
| More than one transcript accession | 8,596 | 177 | 249 |
| Both genomic strands | 1,820 | 51 | 51 |

Only the first two rows partition the comparison. Multiple transcripts need not imply multiple genes. To check gene identity separately, I intersected the 19,633 autosomal reported intervals with protein-coding gene spans in GENCODE vM25 and vM10. There are 2,164 intervals with no coding gene under either reference and 2,013 touching multiple coding genes under both. Of the remaining intervals, 12,101 overlap exactly one coding gene by at least 80% of each length in both references, with the same stable Ensembl ID.

The BED and DiffBind **numbers** match exactly. The DiffBind width is end minus start plus one. I interpreted the source BED as zero-based, half-open when joining to other annotations. Adding one base on the left in accordance with the inclusive DiffBind width increases the number of overlapping coding genes for only seven rows in vM25 and six in vM10. None of those rows is significant. The test of the source annotation uses the original unshifted boundary numbers.

[Candidate reconstructions](results/h3k27me1_candidates.tsv) · [Membership summaries](results/h3k27me1_interpretation.tsv) · [Autosomal annotation by row](results/h3k27me1_autosomes.tsv.gz) · [Calculation](code/gene_sets_check.py) · [BEDTools verification](logs/me1_bedtools.log)

## Why some long genes are missing

Of 21,342 autosomal candidate transcript unions, 19,633 occur in the v2 results. **All 1,545 autosomal intervals that touch an ENCODE blacklist v2 region are absent.** Another 164 are absent without that overlap. The blacklist association is exact under both start conventions, and the historical pipeline could have used this filter. The observed discrepancy alone does not establish that all 1,709 absences came from that step. The file tested here is the [public v2 list](https://github.com/Boyle-Lab/Blacklist/blob/master/lists/mm10-blacklist.v2.bed.gz) as distributed with the lab's H2A.Z pipeline. Its path and hash are in the [mask inventory](results/h3k27me1_masks.tsv).

| Length of an autosomal RefSeq union with coding sequence | All candidates | In v2 | Overlap with blacklist v2 |
|---|---:|---:|---:|
| Below 10 kb | 6,393 | 5,997 | 335 |
| 10 to <50 kb | 7,720 | 7,315 | 397 |
| 50 to <100 kb | 2,296 | 2,113 | 181 |
| 100 to <200 kb | 1,329 | 1,167 | 162 |
| 200 to <500 kb | 726 | 533 | 193 |
| 500 kb to <1 Mb | 156 | 91 | 65 |
| 1 Mb and above | 47 | 20 | 27 |

Among the 203 longest unions, 92 are absent. This removes many places where Bap1 loss could matter for transcription. Even a small excluded segment can affect the entire comparison. At Lsamp, the blacklisted span from 41,270,700 to 41,273,100 on chr16 intersects an approximately 2.2 Mb transcript interval. The only reported row inside the vM25 Zbtb20 gene is an 83 bp NR_ transcript with FDR 1. The major interval covering 96% of the gene is absent. Syt1 provides a positive comparison, with log₂ fold change −1.76, FDR 1.3 × 10⁻¹⁷.

[Mask tests](results/h3k27me1_mask_counts.tsv) · [Length groups](results/h3k27me1_length_groups.tsv) · [Mask calculation](code/gene_sets_masks.py) · [Execution](logs/me1_masks.log)

In the first two audits the terms "tested" and "untested" denote presence and absence in the reported v2 table. They do not establish where in the analysis a particular site was excluded. The [complete interval table](results/h3k27me1_status.tsv.gz) uses the clearer "reported" label. No inference about the genome-wide prevalence of true changes follows from dividing significant calls by the number of reported intervals.

[Main report](README.md) · [Previous H3K27me3 analyses](legacy.md) · [Gene-level RNA comparison](genes.md)
