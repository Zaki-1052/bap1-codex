# Study - Polycomb - Me1 Design

<!-- investigations/polycomb/me1_design.md -->
# H3K27me1 changes recur across two collections

**The H3K27me1 genotype signal is supported. Its apparent primacy in Fig. S5A depends on which regions enter the PCA.** Recounting all 19,633 reported autosomal RefSeq intervals, the first component tracks the sample collection. The second tracks genotype. When restricted to the 780 autosomal intervals the lab called differentially bound, the first component tracks genotype and its scores closely reproduce the original plot.

This matters for detection. The coding-gene count model with collection and sex estimates thousands more changes than the corresponding genotype-only model on the same measurements. Modeling the collection removes a large source of variability. Importantly, many of the signals recur when each collection is analyzed separately. These comparisons show **relative redistribution** of H3K27me1. They cannot measure a change in total cellular abundance or isolate a developmental age effect from preparation.

![Selection, collection and the H3K27me1 signal](figures/me1_design.png)

[Figure PDF](figures/me1_design.pdf) · [Source scores](results/me1_pca_samples.tsv) · [Collection estimates](results/me1_figure_collections.tsv.gz) · [Model comparisons](results/me1_coding_designs.tsv) · [Plot code](code/plot_me1_design.py) · [Source figure and unit corrections](manuscript.md)

## What was collected?

Both genotypes have the same observed sample composition.

| Tissue age and collection | Sex | Control | Bap1 mutant |
|---|---|---:|---:|
| P63, 12 Aug 2024 | Male | 1 | 1 |
| P63, 12 Aug 2024 | Female | 1 | 1 |
| P78, 25 Oct 2024 | Male | 2 | 2 |

The public metadata, sample sheet and order of assigned count columns agree on genotype and collection. One of the two P78 mutant libraries used the SRA Normalized archive. The other seven came from the original public FASTQs. All eight [completion records](../fragments/results/) were independently checked by the primary investigator. The source groups limit what is estimable. Neither an independent age effect nor a sex effect in P78 can be extracted from these data. The labels 1–4 within a genotype identify the sequenced libraries. They do not establish individual or litter pairs. My main analysis uses the shared date and sex information. The separate consistency test tries every possible pairing of the two P78 male controls with the two P78 male mutants.

The experiment also has large differences in library composition. In the P63 male libraries the fractions of properly mapped autosomal fragment midpoints falling within the retained coding spans are 65.2% in control and 68.3% in mutant. In the P63 females the fractions are 59.6% and 63.2%. Both sexes also differ in fragment length at P63, with median spans of 171 and 174 bp in males and 144 and 142 bp in females. The two P78 male controls have 76.7–77.3% coverage of these spans and the two mutants 77.5–78.8%. The reported fractions use a minimum alignment quality of 30 in both mates. They condition on passing the same laboratory reference mapping filter. The age and processing differences are large compared with several of the average genotype effects.

[Design by collection](results/me1_balanced_collection.tsv) · [Library composition](results/me1_library_properties.tsv) · [Pairwise distances and correlations](results/me1_library_correlations.tsv) · [Library metadata and source hashes](results/coding_me1_libraries.tsv) · [Public read processing](../fragments/README.md)

## Which PCA was plotted?

Panel A of Fig. S5 contains precisely the pattern of eight points in the archived v2 PCA SVG. After reversal of one axis and rescaling the maximum positional difference is less than 0.00008 PDF points. The [v2 heatmap](results/figure_heatmap_v2.tsv.gz) has 802 interval rows for every sample. These are the number significant, including 22 on sex chromosomes, compared with 20,526 reported. Repeating the check for two other archive versions gives 798 and 769 rows per sample, respectively. These again equal their significant counts.

Both candidate fixed-interval scripts request `dba.plotPCA(dbAnalyze, contrast = 1)`. The [DiffBind manual](https://bioconductor.org/packages/release/bioc/manuals/DiffBind/man/DiffBind.pdf) distinguishes contrast-specific differential regions from the global binding matrix. I checked the locally installed DiffBind 3.16.0 implementation. In that implementation, the relevant defaults are a DESeq2 contrast, FDR ≤0.05 and transformed normalized counts. The plot path obtains a fresh report at that threshold. The earlier explicit call to `dba.report(..., th = 1)` for the full results table does not change the threshold passed to the plot. The PCA routine uses log₂ after clipping small counts to one, then `prcomp` on the sample-by-interval matrix. A separate archive script requests a precontrast PCA in a differently named PDF. It does not have the structure of this fixed-interval workflow. The exact historical program version and command that wrote the v2 file were not found.

I reconstructed the PCA from mapped fragments using the same logarithm and a depth factor relative to the geometric mean library size. There are 19,633 original autosomal intervals including 780 of the 802 significant ones. Sex-chromosome counts are not part of this recount. The original assignment is tested using the order of the four symbols within each archived genotype, with arbitrary PCA axis signs. The original unlabelled PCA points alone would not identify each mouse.

| Regions | PC1 | PC2 | Absolute correlation, PC1 with collection | PC1 with genotype | PC2 with genotype |
|---|---:|---:|---:|---:|---:|
| All 19,633 | 65.5% | 11.8% | 0.974 | 0.051 | 0.955 |
| 780 significant in v2 | 82.9% | 10.7% | 0.108 | 0.979 | 0.076 |
| Remaining 18,853 | 67.0% | 10.0% | 0.975 | 0.046 | 0.942 |

The scores from the 780 selected intervals correlate **0.999988 and 0.999641** by axis with the archived Fig. S5A source points, labeled 82% and 11% in the paper. The corresponding absolute correlations from the 19,633 regions are 0.152 and 0.153. The comparison is stable when counting one fragment per endpoint pair and when retaining all properly mapped pairs. The location of the genotype effect also persists with TMM and median-ratio normalization on all regions. The Python and independent R implementations agree on the depth-normalized sample scores up to the signs of the axes with maximum deviation below 10⁻⁷.

Together, the archived workflow, thresholds, heatmaps, source geometry and independent count reconstruction strongly support interpretation of Fig. S5A as a PCA **after differential selection**. It is a reasonable display of variation within those selected regions. It should not serve as a second test of genotype separation or of the main variance component genome-wide.

[Application and package checks](logs/dba_internal.log) · [Threshold and PCA internals](logs/dba_software_checks.log) · [File hashes](results/figure_s5_files.tsv) · [Source point matching](results/figure_pca_transform.tsv) · [All PCA transformations](results/me1_pca_summary.tsv) · [Reconstruction](code/me1_pca.py) · [Independent R results](results/me1_projection_R.tsv) · [R implementation](code/me1_projection.R)

## Why the choice of design changes the number of detections

I used the same 17,936 protein-coding genes for each comparison below, treating overlapping coding bases and masked sequence as unavailable. Each eligible gene retains ≥50% of its annotated vM25 span and ≥1 kb. Counts are fragment midpoints from properly paired autosomal alignments with both mapping qualities ≥30. A gene must have at least 15 total counts to enter a fit. There are 17,834 such genes across the eight libraries. The Benjamini–Hochberg denominator includes all 17,936 unless explicitly stated. I tested the genotype coefficient with robust quasi-likelihood inference in edgeR 4.4.0. The main model uses collection and sex as additional covariates. The hypothesis threshold is 0.05. A separate test using a worst-case null asks whether the absolute effect is larger than 0.5 log₂.

| Model on identical coding regions | Gains | Losses | Total | Supported beyond 0.5 log₂, either sign |
|---|---:|---:|---:|---:|
| Genotype, mapped depth | 101 | 84 | 185 | 4 |
| Genotype + collection, mapped depth | 2,756 | 1,197 | 3,953 | 328 |
| Genotype + collection + sex, mapped depth | 3,921 | 1,913 | 5,834 | 513 |
| Genotype + collection + sex, TMM | 2,612 | 2,581 | 5,193 | 433 |

The date- and sex-adjusted genotype estimates correlate 0.9991 with those of the genotype-only depth model. The estimated common negative-binomial dispersion drops from 0.0688 to 0.00468 after adjustment. The adjusted model has four residual degrees of freedom before empirical Bayes borrowing. The detection difference primarily concerns estimated precision. These datasets are small and the estimate of dispersion is consequential.

Normalization changes the balance of gain and loss calls. TMM subtracts an average 0.087 log₂ from the mapped-depth estimates, moving the median from +0.050 to −0.037. All 4,525 genes called in both models agree in sign. The two approaches weight assumptions about total mapped fragments and about the typical coding-gene signal differently. Even a small scale change matters for many of the near-zero effects. The evidence for relative differences across genes is stronger than that for a net genomic excess of gains.

I independently fit DESeq2 1.46.0 to the same filtered count matrix. With mapped-depth offsets and the same multiplicity denominator, the genotype-only and fully adjusted models give 564 and 4,953 calls. Of the latter, 4,950 are also called by the adjusted edgeR model, all in the same direction. With DESeq2 median-ratio size factors the adjusted model gives 4,728 calls. The default reporting choices including independent filtering change those numbers. All calls are conditional on the analysis scale. This comparison addresses the inference on one count matrix. It does not recover DiffBind's exact original counting or normalization.

[edgeR models](results/me1_coding_designs.tsv) · [Code and independent reconstruction of earlier effects](code/me1_variability.R) · [Every gene estimate](results/me1_coding_estimates.tsv.gz) · [Normalization and rank changes](results/me1_coding_agreement.tsv) · [Alternate read filters](results/coding_me1_overview.tsv) · [DESeq2 models](results/me1_coding_deseq_summary.tsv) · [Program](code/me1_independent.R) · [Original library environments](logs/me1_design_sources.txt)

## What recurs when a collection or a library is left out?

Excluding the other collection leaves two controls and two mutants. The P63 model accounts for sex and retains one residual degree of freedom per gene before shrinkage. The P78 model uses only genotype and has two. I used one of these collections to select genes at FDR ≤0.05 and looked at the effect in the other **without selecting on the validation estimate**.

| Source calls | Selected | Fitted in other collection | Same sign | Opposite sign | Also called, same sign | Also called, opposite |
|---|---:|---:|---:|---:|---:|---:|
| P63 gain | 3,327 | 3,323 | 3,212 | 111 | 2,145 | 4 |
| P63 loss | 1,235 | 1,227 | 1,105 | 122 | 809 | 3 |
| P78 gain | 3,026 | 3,026 | 2,862 | 164 | 2,145 | 3 |
| P78 loss | 1,797 | 1,797 | 1,643 | 154 | 809 | 4 |

Across all 17,302 genes meeting count requirements at both ages, 12,289 agree in sign. The Pearson correlation is 0.519 [0.476, 0.562] from an autosome jackknife. Among the 2,961 genes significant in both separate analyses, 2,954 agree in sign. The corresponding TMM calculation has 2,177 genes called in both collections, all with the same sign. The between-collection interaction is supported at 266 genes in the depth model and 474 with TMM, including changes of magnitude rather than necessarily of direction. These are simultaneous comparisons of age, sex composition and preparation.

Among the 3,921 gains in the pooled adjusted model, 3,625 have a positive difference for each matching P63 sex and all four P78 mutant-control combinations. Among 1,913 losses, 1,682 have consistently negative differences by this criterion. These count log differences include a 0.5 count offset and the mapped-depth factors. On raw, unnormalized counts the corresponding numbers are 3,746 and 1,406. These are descriptive checks on the same samples used for selection.

Deleting one library at a time gives 4,609–5,434 significant genes in the depth model refits. No previously significant gene has the opposite sign in any deletion fit with sufficient counts. Of 5,834, 5,830 remain eligible in all eight refits and 3,798 remain significant in all eight. The deletion of the normalized-SRA sample is included. The comparisons are dependent. The absence of reversals does not exclude a shared technical factor linked to genotype.

Finally I preserved genotype totals in each sex-by-collection group and evaluated all 24 possible labelings. The actual labels and their complete reversal were the only two with any discoveries, with the same 5,834 adjusted depth calls or 5,193 TMM calls. The 22 labelings mixing genotypes within one or more of the pools produced zero. Reassigning labels moves real response variation into the residuals. This diagnostic helps identify whether one sample or one group drives the result. It supplies limited permutation resolution and cannot establish causal effects under an unverified exchangeability assumption.

[Direction and sign counts](results/me1_coding_directions.tsv) · [Collection validation](results/me1_coding_validation.tsv) · [Model agreement](results/me1_coding_agreement.tsv) · [Library deletion summaries](results/me1_omission_summary.tsv) · [Influence by gene](results/me1_omission_sites.tsv.gz) · [Code](code/me1_check.py) · [All labelings](results/me1_label_design.tsv) · [Mapped-depth refits](results/me1_labels_depth.tsv) · [TMM refits](results/me1_labels_TMM.tsv)

## The two H3K27me1 browser files represent different collections

**The control file matches control 3 at P78, and the mutant file matches mutant 1 at P63. The supplied Fig. S5D uses their same signal profiles in all three illustrations.** Both public samples are male. The control and mutant differ in collection and tissue age as well as genotype. This identifies the profiles used in this panel, without assigning any other manuscript panel.

At H2AK119ub summits the strongest matches to the unnumbered files `H3K27me1Ctrl.bw` and `H3K27me1Mut.bw` are SRR37101540 (control 3, Spearman ρ = 0.994) and SRR37101537 (mutant 1, ρ = 0.979). For confirmation I measured every 50 bp tile on chromosomes 3, 7, 11, 15 and 19, asking which single library contained a proper autosomal fragment spanning that tile. The control BigWig was positive at 37,830/42,115 such positions unique to control 3 versus 62,675/755,438 unique to all other libraries combined, ratio 10.83 [10.39, 11.51] across the five chromosomes. For the mutant the numbers were 90,018/98,704 at positions unique to mutant 1 versus 97,814/698,849 elsewhere, ratio 6.52 [6.39, 6.71]. This confirmation concerns shared sample-specific fluctuations. Adjacent tiles are strongly dependent.

At 4,752 active H2AK119ub gains, the mean supplied BigWig difference in log₂(1 + signal) is −0.421. The raw high-quality midpoint counts allow comparisons on a **different scale**, mean log₂(CPM + 0.25). On that scale mutant 1 minus control 3 gives −0.701 versus −0.317 from all eight libraries. Comparing only the corresponding libraries on the same dates yields −0.333. The remaining −0.369 comes from their mean cross-collection difference, by algebraic decomposition. The other two library strata give −0.302 for the genotype contrast and −0.375 for the date contrast. This difference changes the estimated magnitude but need not reverse the direction. The single-file ranks agree with the actual cross-date count contrast at ρ = 0.979 and with the full dataset at 0.856. A two-file comparison should not stand in for the eight-library analysis.

[Candidate assignments](results/me1_proxy_candidates.tsv) · [Raw matching](code/me1_fingerprint.py) · [Every chromosome](results/me1_proxy_grid.tsv) · [Support counts and ratios](results/me1_proxy_support.tsv) · [Window contrasts](results/me1_proxy_effects.tsv) · [Chromosome intervals](results/me1_proxy_shifts.tsv) · [Source aliases in the shared inventory](../../results/core/reference_identity.tsv)

### Direct test of the manuscript illustrations

I matched the filled coding exons in the vector figure with three local RefSeq transcripts. All 21 coding segments of Reck NM_016678.2, 36 of Plxnb1 NM_172775.2 and eight of Elovl2 NM_019423.2 align. The largest discrepancy at an exon boundary is 1.62 bp after linear coordinate calibration using only exon centers. This calculation does not use the chromatin profiles. Excluding the outer 500 bp of each view, all **2,994** positive H3K27me1 vertices have a corresponding nonzero BigWig run midpoint within 3 bp. Within each gene and genotype the plotted heights correlate 0.99986–0.999998 with those run values. This is strong evidence of the very same signal in the two unnumbered files or data derived identically. The large relative H3K27me1 increases also appear in the full eight-library study. Across retained coding spans, estimated changes are +1.62, +1.84 and +1.84 log₂ in the same gene order.

The other tracks in the same panel provide a technical check. The H3K27ac profiles match the P68 control and mutant files. The H2AK119ub profiles match control 4 at nominal P50 and mutant 2 at P68. All the corresponding positive interior vertices have matching run midpoints. These are selected example genes and individual profiles. The visibility and vertical scales of the different antibodies do not calibrate one mark against another.

[Projected genomic windows](results/figure_D_genomic_positions.tsv) · [Coding exon alignment](results/figure_D_exons.tsv) · [Every projected path](results/figure_D_projected.tsv.gz) · [Signal-source checks](results/figure_D_sources.tsv) · [Control and mutant library crosswalk](results/plot_best.tsv) · [Coordinate code](code/figure_loci.py) · [Profile comparison](code/figure_signals.py) · [Coding estimates](results/coding_me1_examples.tsv)


For H3K27me3, the two unnumbered files account for all 673 positive interior control vertices and all 319 mutant vertices, with correlations between source values and displayed heights of 0.9992 to 0.9999. The positive 50 bp bins in the unnumbered mutant file exactly match those in adult plotting profile 2 across five autosomes (2,443,461 bins), identifying the P68 mutant SRR37101546. The heights differ slightly, which is consistent with rescaling these data.

The control remains unidentified. Of the 3,801,708 bins with positive signal in that file, 502,867 (13.2%) have zero signal in every one of the four adult controls. This excludes a simple combination of their displayed profiles. The same check did not find a match to any P12 plotting file. Comparing individual fragments from all 16 H3K27me3 datasets, or the ranks of signal in earlier normal control and unsampled P56 peak lists, gives no particular source with the support seen for the P68 mutant. A different analysis of one of these samples, a different library or a different combination could still account for it. The four-versus-four analyses in this investigation use the individually identified H3K27me3 data.

[Unnumbered files](results/figure_me3_input.tsv) · [Vector and run comparisons](results/figure_me3_vertices.tsv) · [Whole-grid checks](results/figure_me3_grid_check.tsv) · [Peak list comparisons](results/figure_me3_peak_check.tsv) · [Private bins by library and age](results/figure_me3_identity_native.tsv) · [Combination check](results/figure_me3_identity_mixture.tsv) · [Earlier normal peaks](results/figure_me3_identity_normal.tsv) · [Source reconstruction](code/figure_me3.py) · [Sample matching](code/figure_me3_identity.py)

