# Study - Polycomb - Manuscript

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


---

# Study - Polycomb - Scale Check

<!-- investigations/polycomb/scale_check.md -->
# What remains after changing the H3K36me2 scale?

**The more negative adult H3K27me3 contrast survives a change of H3K36me2 scale at the active sites. The magnitude of the change in preference within a single gene is less stable.** The first result concerns the log ratio of pooled signals. Once each locus has a fixed contribution, the change in its share or the change in ordering can be small, especially in outer flanks and gene interiors. These quantities answer different questions.

[Initial age and position test](timing.md) · [How the averages differ](position_profiles.md) · [Response versus endpoint](adult.md) · [Scientific history](questions.md#is-the-rank-sensitivity-inside-long-genes-also-present-at-active-h2ak119ub-gains-0309-utc)

## Re-selecting positions from each library

The original H3K36me2 score is the difference of mutant and control means of log₂(1 + normalized signal). A uniform multiplier does not cancel in this expression. I repeated the entire comparison using log₂(signal) where all measurements are positive, and separately after converting each library's regional values to percentiles. The latter measure asks how far each region moves through its sample's distribution. The comparison preserves the earlier separation into marker selection, control and check samples, and preserves all 36 allocations of the same six H3K36me2 control and mutant indices.

I repeated the original orientation and matching procedure, including its held control value on the corresponding scale. At 4,752 H2AK119ub gain centers I compared upper and lower quarters. In the 4,437 neighborhoods with all flanks represented I ranked left and right bands together within a library for each distance, then chose the largest quartile of absolute right-minus-left response differences. I verified all original weights and all corresponding H3K27me3 library scores before estimating alternative scales. In the percentile version, the difference of H3K36me2 changes in the unused measurements, evaluated on the original log₂(1 + signal) scale, remains +0.382 at centers and +0.122, +0.148 and +0.173 at the three distances.

The table reports adult minus P12 in the **genotype difference of log₂ ratios of weighted mean H3K27me3**. Negative means a greater deficit on the higher-H3K36me2-response side in adults. An individual region on that side can still gain H3K27me3. Intervals use the four controls and four mutants at each age, accounting for collection and sex when estimable and allowing separate residual variances at the two ages.

| Region | Original | Ordinary log₂ | Within-library percentile | Percentile minus original [95% library interval] |
|---|---:|---:|---:|---:|
| 4,001 bp center | −0.652 | −0.653 | −0.598 | +0.054 [−0.001, +0.109] |
| Flanks 1–2 kb | −0.238 | −0.205 | −0.213 | +0.025 [−0.010, +0.059] |
| Flanks 3–10 kb | −0.242 | −0.211 | −0.167 | +0.075 [+0.040, +0.111] |
| Flanks 11–50 kb | −0.340 | −0.316 | −0.167 | +0.173 [+0.153, +0.193] |

The ordinary-log analysis uses 4,366 sites at 1–2 kb and 4,403 at 3–10 kb with every H3K36me2 value positive. The original and percentile analyses use all eligible positions. Filtering on positivity uses the verification libraries too. The other comparisons have complete positive support on all scales. The 3–10 and 11–50 kb intervals for the **difference between estimates** by chromosome are [+0.028, +0.123] and [+0.114, +0.237]. The original spatial result is attenuated under percentiles, increasingly so at larger distances.

At the centers, the mean-log H3K27me3 age difference is −0.317 [−0.457, −0.178] under the original scale and −0.257 [−0.385, −0.129] after choosing by percentiles. The latter comparison also gives adult FDR <0.05 H3K27me3 gains at 729 of 2,317 positively weighted positions in the upper group and 1,185 of 2,429 in the lower group. Their weighted frequencies are 34.6% and 51.1%, ratio 0.68 [0.58, 0.77] by chromosome. Decreases occur in 11 and three, respectively. New peak counts are eight and 49, weighted frequencies about 0.3% and 3.4%, ratio 0.09 [0.03, 0.19]. Some sites enter both groups under different assignments.

[Centers](results/k36_metrics_center_effects.tsv) · [Event rates](results/k36_metrics_center_events.tsv) · [Flanks](results/k36_metrics_flanks_effects.tsv) · [Site weights](results/k36_metrics_flanks_weights.tsv.gz) · [Fit diagnostics](results/k36_metrics_flanks_support.tsv.gz) · [Code](code/k36_metrics.py)

## Fractions at the same physical location

On the percentile assignment the mean H3K27me3 share on the higher side falls **1.37, 1.87 and 1.69 percentage points** in adults, for the three distances. These are weighted averages of each site's high-side signal divided by its two-side sum, with a half assigned when neither side has reads. The additional changes from P12 to adult are −0.73 [−2.06, +0.61], −0.56 [−1.95, +0.84] and +0.27 [−1.34, +1.89] points. The larger age contrast in pooled signal need not imply a similarly widespread change of local preference.

For the 11–50 kb percentile-based comparison, simply asking which side has more measured H3K27me3 even reverses the apparent age dependence. The mutant-minus-control probability of more H3K27me3 on the higher side, counting ties half, changes −4.68 points at P12 and −1.10 in adults. This is a difference of +3.58 [+0.02, +7.14] points across libraries and [+1.41, +5.46] across chromosomes. This observation followed several transformations and can be influenced by measurement depth.

## What is changed by an alternate alignment reference?

At the revised stop point I had verified paired alignments of 2 million selected spots in all eight adult libraries and the first five P12 libraries. Only **two P12 control and two P12 mutant samples**, all female and from one collection, formed a complete same-collection comparison. The other P12 control was included only in verification. The original age study includes all eight P12 libraries and remains the basis for the age estimates. The new subset is a technical check on the mapping and sampling procedure. The [reference report](reference_check.md) describes the index and broader adult results.

I compared the same original H3K36me2 locations under both references, and separately sampled each high-quality autosomal midpoint list down to **722,391 pairs**, the minimum across the 24 measurements in the 12 libraries. Each trial retained a random set of physical fragments without replacement for all windows together. This preserves read overlap among sites. Twenty trials with seed 62903 give mean library values and technical ranges. Trials give no extra biological units. I confirmed all eight previously measured adult reference contrasts for the four locations on the original K36 scale.

| Original H3K36me2 assignment | Laboratory index | Full index | Full minus laboratory [library interval] | Full at equal depth [library interval] |
|---|---:|---:|---:|---:|
| Center | −0.879 | −0.775 | +0.104 [−0.024, +0.231] | −0.757 [−1.088, −0.427] |
| 1–2 kb | −0.217 | −0.181 | +0.036 [−0.027, +0.098] | −0.195 [−0.342, −0.048] |
| 3–10 kb | −0.179 | −0.171 | +0.008 [−0.088, +0.103] | −0.169 [−0.359, +0.021] |
| 11–50 kb | −0.347 | −0.339 | +0.008 [−0.041, +0.056] | −0.338 [−0.448, −0.228] |

The estimand is the same log-ratio age contrast as in the first table, conditional on the reduced library set. The outer-flank ordering result is imprecise in the reduced sample. On the percentile-based assignment its age contrast is +1.99 points [−6.26, +10.24] for the lab reference, +2.09 [−1.55, +5.72] for full, and +0.43 [−4.39, +5.25] for full at equal depth. For the latter, individual depth trials range from −2.72 to +2.34 points. This weakens a claim of a robust reversal. These tests hold the K36me2 track itself and the original peak discovery fixed. They cannot recover sites excluded by the original procedure.

[All 13 sources and status](results/mask_subset_sources.tsv) · [Counts](results/mask_subset_counts.tsv.gz) · [Depth draws](results/mask_subset_trials.tsv) · [Comparison table](results/mask_subset_effects.tsv) · [Samples and trials](results/mask_subset_samples.tsv.gz) · [Code](code/mask_subset.py) · [Execution](logs/mask_limited.log)

## What changes within genes?

For positions selected within genes **without** requiring an H2AK119ub gain, the first [scale sensitivity](position_profiles.md#does-the-direction-hold-when-positions-are-chosen-by-rank) found that percentile selection changes the adult H3K27me3 share estimate from −1.05 to −0.31 points in 1,449 genes. The two methods still select exactly the same pair of sites in 34,704 of 52,164 assignments. The ordering reverses for 1,400. The remaining 16,060 use a different pair of positions. I expected that the change in site choice would matter more than the change in weights. A symmetric decomposition found that site choice contributed +0.326 points [+0.084, +0.569] and changed weights +0.412 [+0.148, +0.676]. Both contributions matter. The higher side still had greater H3K36me2 change by +0.096 in the verification samples on the original scale, compared with +0.108 under the original selection.

Switching to percentiles removes differences between the distributions of the input libraries. It also changes how far apart two sites are on that scale. For a separate check, I compared the original log and its pooled percentile, and the within-library percentile and its inverse transformation using the same pooled distribution. The reference distribution used the four samples assigning a pair in each split. One further gene lacked distinct positions after pooling the ranks. In the common 1,448 genes, quantile standardization with log spacing left a −0.938 [−1.317, −0.559] point effect. Symmetrically comparing the alternatives, changing the spacing accounts for +0.487 points of the +0.744 total change of estimate, standardizing the distributions for +0.147, and the change in control adjustment for +0.110. This decomposition addresses the sensitivity of the statistical result. It cannot define the correct biochemical scale.

[Assignment consistency](results/position_components_agreement.tsv) · [Independent H3K36me2 checks across scales](results/position_components_held.tsv) · [Changing positions and weights](results/position_components_summary.tsv) · [Quantile and spacing comparison](results/position_spacing_effects.tsv) · [Additional ties](results/position_spacing_ties.tsv) · [Decomposition](code/position_components.py) · [Transformations](code/position_spacing.py)

