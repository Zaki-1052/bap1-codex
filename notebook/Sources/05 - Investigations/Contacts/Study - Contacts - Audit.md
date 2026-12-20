<!-- investigations/contacts/audit.md -->
# Two corrections for the Hi-C figures

## The original Figure 4G reversed H3K27me3 gains and losses

**Update during the final audit.** The laboratory files changed after the initial review. The [new replay](../../reviews/audit_contacts/test_replay.log) found that every one of the 10,233 updated source labels now agrees with the corrected sign, without changing the underlying counts, effects or PC1 summaries. The [file record](../../reviews/audit_contacts/live/verified.tsv) distinguishes the versions. The archived observations below refer to the original staging.

In the [saved panel](source/panel_G_original.pdf), the violin marked “up in cKO” plots the bins with a **decrease** in H3K27me3. The [corrected plot](figures/panel_G_corrected.pdf) uses the same 25 kb bins, same control PC1 and same DiffBind estimates. In adults, bins gaining H3K27me3 sit farther toward A on average. Most bins in both groups sit in A at the early timepoint.

![Corrected plot of H3K27me3 changes and compartment](figures/panel_G_corrected.png)

| Age | Correct direction | 25 kb bins | Positive control PC1 | Median PC1 |
|---|---|---:|---:|---:|
| Early | Gain | 2,645 | 1,948 (73.6%) | +0.781 |
| Early | Loss | 2,733 | 1,956 (71.6%) | +0.634 |
| Adult | Gain | 1,877 | 1,174 (62.5%) | +0.337 |
| Adult | Loss | 2,978 | 1,320 (44.3%) | −0.149 |

Early joins P12 H3K27me3 to the P13-labeled Hi-C. Adult joins the adult datasets. A positive PC1 denotes A, supported by [positive correlations](results/pc1_orientation.tsv) with corresponding control H3K27ac peak counts on all 19 autosomes in all 12 age × genotype × library combinations (Spearman range +0.289 to +0.543). Gene density was a weaker orientation check. For early mutant chr7 it gave near-zero or slightly negative correlations, while the H3K27ac check was positive.

### What happened

The [source excerpts](source/panel_G_excerpts.txt) show where the staging code treats negative Fold as a gain. The plotting notebook uses this call directly. The source plot counts **bins**. An earlier description in the Figure 4 README instead counts **peaks**. We reproduced every row of the current plotted data from the two source workbooks and six labeled Hi-C PC1 columns per age. Each autosomal summit maps to a 25 kb bin. The bin direction is the sign of the mean Fold of its H3K27me3 peaks with FDR < 0.05. Nineteen early and ten adult bins contain both signs. Masking the Cre, lab and mm10-v2 blacklists and removing these mixed bins yields similar medians. See [counts and sensitivity](results/direction_summary.tsv) and [all bins](results/direction_bins.tsv.gz).

**Fold is positive for a gain in mutant.** At all 10,249 early and 7,063 adult significant autosomal peaks, the sign agrees with Conc_mut minus Conc_ctrl. The Upregulated and Downregulated workbook tabs agree too. In P12, I reconstructed the reported concentrations as the log2 of the mean normalized counts over four libraries per genotype, within 0.000000005 for all 25,169 autosomal entries. All 16 pairwise comparisons of a mutant and control library agree with the Fold sign at 2,430 of 3,182 gains and 4,393 of 7,067 losses. These comparisons reuse the same libraries. See [pairwise results](results/direction_P12_replicates.tsv).

The H3K27me3 reference BigWigs labeled by genotype provide a signal check over the 401 bp summit windows. The primary investigator’s [hash comparison](../../results/core/reference_identity.tsv) identifies both P12 inputs as single tracks, P12_me3_ctrl_230815_2 and P12_me3_mut_230815_2. The adult tracks did not match an individual input byte for byte. Treat them as one track per genotype with unresolved contributors. Mutant minus control agrees with Fold at 9,529 of 10,249 significant early peaks (93.0%) and 6,544 of 7,063 adult peaks (92.7%). Agreement across all autosomal peaks drops to 77.4% and 75.9%. The narrow windows and normalized signal tracks can differ from full-peak differential estimates. I did not establish an exact adult normalized count file for these full peaks. See [sign checks](results/direction_checks.tsv) and [peak-level data](results/direction_peaks.tsv.gz).

This correction applies to the initial export staged for the Hi-C figure under `/data2/rs_256/hic/cool/paper/Figure4_development`. Several earlier exploratory scripts already used the correct convention. I found no reason here to reverse the lab's other histone results. The Figure 4H and 4I data use control peak membership, a separate definition. The plot alone cannot test an age-by-genotype interaction or show whether a mark causes a compartment change. The tested peak sets differ by age. I did not edit the shared source.

**Coordinate check.** The historical bin assignment divides the workbook midpoint by 25,000 without subtracting one. Converting to the zero-based summit first moves one significant adult peak to the preceding bin. Counts, fractions and medians remain unchanged. I also corrected a one-base mask discrepancy affecting one significant peak in my secondary clean-peak validation. The plotted bin tables are byte-identical before and after this correction. [Boundary cases](results/direction_edge_cases.tsv) · [Sensitivity](results/direction_coordinate_sensitivity.tsv) · [Execution note](logs/environment_notes.md)

**When using older exports**, verify that `scripts/stage_fig4_data.py` panel G uses `g.Fold > 0` for up and that plot labels and descriptions reflect the bin counts. The live export now uses this convention. Confirm that future workbooks use the same direction.

[Reconstruction code](code/panel_direction.py) · [validation and figure code](code/direction_figure.py) · [workbook, track, source and PC1 paths with hashes](results/direction_files.tsv) · [additional inputs](results/direction_validation_files.tsv) · [reconstruction log](logs/panel_direction-full_peak_mask.log) · [validation log](logs/direction_figure-full_peak_mask.log)

## The newer 3 × 3 loop tables used TMM

The earlier Hi-C Figure 2 README described loess offsets. Its revision now describes TMM. The generating script, now under `/data2/rs_256/hic/cool/diffhic/diffhic_troubleshoot/scripts/10_build_loop_table.R`, calls edgeR's calcNormFactors with the default TMM. A [separate implementation](code/loops.R) explicitly using TMM reproduces the saved log2 fold changes and FDRs to numerical precision, including **all 76,907 calls** across the two ages. The tables are labeled “diffhic” but this analysis does not call diffHic's loess normalization function.

| Hi-C label | Tested | Higher in mutant | Lower in mutant | FDR ≥ 0.05 |
|---|---:|---:|---:|---:|
| P13 | 38,854 | 283 | 222 | 38,349 |
| Adult | 38,053 | 4,835 | 3,519 | 29,699 |

Each test uses raw observed counts summed across a 3 × 3 window centered on a loop in its native 5, 10 or 25 kb map. Three libraries per genotype were fit by robust edgeR quasi-likelihood, with filtering, normalization and multiple-testing correction per resolution. Separate FDR < 0.05 within each resolution and age defines the counts above. The underlying HiCCUPS opportunities and filtering differ by age. An increase in the number of discoveries alone is insufficient evidence for a developmental interaction. The 3 × 3 window includes both a contact and surrounding chromatin. Earlier mariner outputs used a different processing path. Keep the two populations distinct.

[Source environment reproduction](results/loop_reproduction_source.tsv) used edgeR 4.8.2 from the lab's diffHiC Conda prefix. Maximum absolute log2 fold change error was 5.2 × 10⁻¹⁵ or less. A [private-environment rerun](results/loop_reproduction.tsv) with edgeR 4.4.0 gave one changed FDR call at 25 kb in adults and nearly identical fold estimates. [Source log](logs/loops-reference.log) · [alternate environment log](logs/loops-initial.log). The difference concerns the stated method. I did not infer an effect of changing normalization on the biology from this comparison.
