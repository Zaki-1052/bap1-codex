# Review - Opus Audit - Igg New - Overview

Source file: research/reviews/opus_audit/igg_new/README.md
# IgG negative-control bigWigs from Cole: identity, genotype and the O4/O5 background checks redone

Audit unit `igg_new`, wave 3 of the [Opus closing audit](../README.md). Delegate of primary Opus. Work done 19:29–20:12 UTC, December 19, 2026. All checks come after O4 and O5 were seen. They are sensitivity and provenance checks, not new prospective tests.

## Question

Cole sent two IgG CUT&RUN bigWigs, placed by Zara in `repos/new/igv/` ([PI notes](../../../memory/pi_notes.md)). The unit had three parts:

1. Characterize the files. What scale and naming do they use, and are they the same as the 2023 IgG tracks used in O5? Do the Cre and Bap1 markers reveal their genotype?
2. Redo O5 with them:
   - class shares and enrichment over territory;
   - the bound b ≤ min_c s_c/g_c;
   - the 1 Mb shape of the IgG signal in unmarked chromatin against the control H2AK119ub map and the mutant/control H2AK119ub map.
3. Does anything in O4 or O5 change?

## Answer in brief

- **No new data arrived. Both files are byte-identical to the 2023 tracks O5 already used** (major for interpretation). `IgGnegCtrl1.bw` = `IgG_aligned_reads_ctrl.bw` and `IgGnegCtrl2.bw` = `anjali_tests/pearson_corr/IgG_aligned_reads_mut.bw` (md5 `a803d4e2…` and `84c59a53…`; `cmp` identical; [log](logs/identity.log)). None of the analyses below is an independent replication of O5. The task's path `/media/rs_256/pearson_corr/IgG_aligned_reads_mut.bw` does not exist; the "mut" file exists only under `anjali_tests/`.
- **New provenance information.**
  - **Neither track is a Bap1 mutant.** The Bap1 floxed core is not depleted in either (core/flank 1.52 and 2.56, against 0.02–0.23 in 12 known adult mutant bigWigs). The IgG pair therefore carries no *Bap1*-genotype contrast. O5's "IgG mut vs ctrl" columns are not a Bap1 comparison. O5 and Fable had already withdrawn that reading, and this result confirms the withdrawal.
  - **Cre status is consistent with a carrier, but not proven.** A sharp pileup at chr6:64,733,500–64,735,000 reaches 50–54× the flanking density. In lab bigWigs of known Bap1 genotype it appears only in Cre carriers: the 6 ATAC mutants, the 6 H2AK119ub mutants and the Cre-positive Ctrl3. No Cre-negative IgG exists to compare. Several "control" tracks of unknown Cre status show the same sharp bins: H3K9me3, SUZ12, EZH2, H3K27me3, one of two old H2AK119ub and one of two H3K27me1. Within one mark, one library shows the pileup and its partner does not, which suggests a property of the sample DNA rather than of the mark ([atoh1_other_marks.tsv](results/atoh1_other_marks.tsv)).
  - **Sex.** The chrY pattern matches the 6 female H2AK119ub libraries.
  - **Log match is uncertain.** The lab Bowtie 2 logs found by a shallow search list two cerebellar IgG libraries from late 2022, both named `young_CDH1_ctrl_1_IgG` (221121 index 47; 221129 index 7). The file-to-log match is not established:
    - the merged 221121 log is dated 2023-02-06, four days after both bigWigs (2023-02-02);
    - the two track sums differ 1.5-fold, while the logged concordant pairs differ 1.04-fold.
  - **Open questions.** It is not established whether the two tracks come from one animal. The "mut" label could be a genuine CDH1-experiment label: a CDH1 conditional mutant would also be Cre-positive and Bap1-intact. The CDH1 genotype was not tested.
- **O5 reproduces exactly** with an independent implementation: every class share agrees to <1e-5 ([o5_reproduction.tsv](results/o5_reproduction.tsv)).
- **O4 and O5 conclusions are unchanged. Small refinements:**
  - *Background shape.* The background is close to territory-shaped. With the lab blacklist and Cre regions removed and 50 bp bins capped at the 99.99th percentile, IgG enrichment over territory is 0.94–1.48× across classes (O5 reported 0.95–1.37×). Unmarked chromatin holds 66.9% and 67.5% of IgG signal on 69.7% of territory (0.96–0.97×). O5 reported 68.8% (0.985×), inflated by artifact pileups in quiet intergenic DNA.
  - *Class-level bound.* b ≤ 0.66 (O5, exact) becomes 0.69–0.71 on like-for-like coverage (0.70–0.71 masked). Over individual control libraries it is 0.61–0.77. It is not tighter.
  - *Megabase bound (O4 with the IgG shape).* After capping IgG pileups and dropping low-mappability windows, the 1st percentile is 0.46–0.50 and the 5th is 0.61–0.62. A territory shape gives 0.48 and 0.61. Uncapped IgG gives a spuriously lower 1st percentile (0.39–0.40) because of IgG artifact pileups. **b up to about 40–60% stays admissible.**
  - *Pure-background reference.* Domain signal per background read changes by −0.0036 to −0.0048 log2 with the IgG shape (O5: −0.004 with territory). Any other background model reduces to log2(b_ctrl/b_mut), the per-nucleus scale.
  - *Megabase map.* The 1 Mb IgG shape in unmarked chromatin is nearly flat (SD 0.11 log2, against 0.72 for control H2AK119ub) and does not correlate with the H2AK119ub mutant/control map (Pearson −0.03).
  - *Background-change model.* A change in background fraction with the IgG shape explains at most 28–44% of map variance (territory shape: 24–39%). Residuals still replicate between disjoint dates (r 0.86–0.97). O3's conclusion holds.
- **Technical caveat for any future use of these tracks** (minor). They are unnormalized 50 bp count tracks. They are not MAPQ≥30 filtered: they keep signal in megabases where all 12 MAPQ≥30 H2AK119ub libraries are nearly empty. They also contain classic mm10 artifact pileups, with one 10 kb window at chr5:62.21 Mb holding 0.95% of all autosomal signal. Comparisons with the MAPQ≥30 fragment shares of O1–O5 are therefore not fully like-for-like.

## Inputs

| Input | Path | Use |
|---|---|---|
| New IgG tracks | `/data2/codex/repos/new/igv/IgGnegCtrl{1,2}.bw` | everything |
| 2023 IgG tracks | `/media/rs_256/pearson_corr/IgG_aligned_reads_ctrl.bw`, `/media/rs_256/anjali_tests/pearson_corr/IgG_aligned_reads_{ctrl,mut}.bw` | identity |
| Lab Bowtie 2 logs | `/data/rs_256/workdir/logs/*young_CDH1_ctrl_1_IgG*.bowtie2`, `current_config.json` (read length 42) | provenance ([copy](logs/cdh1_igg_bowtie2.log)) |
| Class labels | `/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz` (O1 encoding, [composition.py](../../../investigations/ub_composition/code/composition.py)) | classes, readable mask |
| Control and mutant H2AK119ub | MAPQ≥30 fragment shares [library_shares.tsv](../../../investigations/ub_composition/results/library_shares.tsv); plotted coverage `/data/rs_256/genomewide_plots/H2AK119ub{Ctrl,Mut}{1-6}.bw` | s_c, calibration |
| Calibration bigWigs | `/data/rs_256/genomewide_plots/ATAC{ctrl,mut}{1-6}.bw` | Cre and Bap1 markers |
| Megabase maps | [regional_maps_1mb_by_date.tsv.gz](../../../investigations/ub_composition/specific/results/regional_maps_1mb_by_date.tsv.gz); O4 windows [background_bound_windows_0.55.tsv.gz](../../../investigations/ub_composition/results/background_bound_windows_0.55.tsv.gz) | part 2 |
| Masks | `repos/mariner_hi-c/tads/cre_artifact_blacklist.bed`, `/data2/rs_256/workdir/Func_annotation_v2/250123blacklist.bed`, lab hard-masked mm10 | masks, readable bp |
| Young active elements | `repos/early-modality/data/fullpeak/P12_H3K27ac_fullpeak_{up,down,invariant}.bed` | Atoh1 specificity |

## Method

Bin sums come from the exact cumulative integral of each bigWig ([bwsum.py](code/bwsum.py)). This is an implementation independent of O5's `np.add.at` painting. All scripts ran with `/data2/codex/work/environments/astra/bin/python -I` and at most 4 threads. Logs record UTC start times and full commands.

| Script | What it does | Log |
|---|---|---|
| [characterize.py](code/characterize.py) | header, contigs, bin grid, integer check, per-chromosome sums, isolated-event read/fragment structure, top 50 bp and 10 kb pileups | [log](logs/characterize.log) (first run failed on a column-name bug after all outputs except the 10 kb table; [log](logs/characterize_attempt1_failed.log)) |
| [genotype_markers.py](code/genotype_markers.py) | Atoh1 (10 kb and sharpest 500 bp bin) and insertion-site markers; Bap1 core chr14:31,254,033–31,256,791 against flanks 31,243,400–31,253,400 and 31,257,400–31,267,400 per non-N bp; calibrated on 24 lab bigWigs of known genotype | [log](logs/genotype_markers.log) |
| [atoh1_vs_active.py](code/atoh1_vs_active.py) | IgG 1.5 kb centre/±1 Mb at 28,771 P12 H3K27ac full peaks against the Atoh1 3′ window | [log](logs/atoh1_vs_active.log) |
| [atoh1_other_marks.py](code/atoh1_other_marks.py) | the same Atoh1 500 bp profile in 12 other control tracks of unknown Cre status (advisor check) | [log](logs/atoh1_other_marks.log) |
| [isolated_event_check.py](code/isolated_event_check.py) | share of isolated single-run events at value 2 over three bins | [log](logs/isolated_event_check.log) (an identical inline first run: [log](logs/isolated_event_check_inline_first_run.log)) |
| [sex_check.py](code/sex_check.py), [sex_calibration.py](code/sex_calibration.py) | chrX and chrY:0.5–3 Mb dosage, calibrated on 6 female and 6 male H2AK119ub tracks | [log](logs/sex_check.log), [log](logs/sex_calibration.log) |
| [classes_maps.py](code/classes_maps.py) | class shares in three mask variants (all readable; minus blacklist/Cre; plus 99.99th-percentile cap); b bounds; pure-background reference and b_ctrl × b_mut grid; 1 Mb and 10 kb tables; genome-wide correlations | [log](logs/classes_maps.log) |
| [mb_analysis.py](code/mb_analysis.py) | 1 Mb quiet-chromatin shapes; correlations with control density and the map; O3's disjoint-date spline design with an IgG-shaped background; exact two-parameter background-change fit | [log](logs/mb_analysis.log) (run 1, with the exact fit only on all megabases: [log](logs/mb_analysis_run1_exactfit_unrestricted.log)) |
| [mb_bound_frag.py](code/mb_bound_frag.py), [mb_bound_robust.py](code/mb_bound_robust.py) | O4 per-window bound with the IgG shape; pileup capping, blacklist and mappability sensitivity | [log](logs/mb_bound_frag.log), [log](logs/mb_bound_robust.log) (first robust run gave NaN from an index-alignment bug; [log](logs/mb_bound_robust_attempt1_nan.log)) |

## Results

### 1. Characterization

| | IgGnegCtrl1 | IgGnegCtrl2 |
|---|---|---|
| Identical to | `IgG_aligned_reads_ctrl.bw` | `IgG_aligned_reads_mut.bw` |
| Contigs | 66, UCSC `chr` names | same |
| Interior intervals on 50 bp grid | 99.999% | 99.999% |
| Values | integers; maximum 17,950 | integers; maximum 11,998 |
| Autosomal sum (value × bp) | 1.344 × 10⁹ | 0.896 × 10⁹ |
| Approx. fragments (300 or 150 value·bp each) | 4.5–9.0 M | 3.0–6.0 M |
| chrX / chrY:0.5–3 Mb density relative to autosomes | 1.10 / 1.26 | 1.12 / 1.29 |

[characterize_summary.tsv](results/characterize_summary.tsv).

**Scale.** These are raw count coverage tracks, not normalized: values are integers on a 50 bp grid.

**Read or fragment units.**
- 64% of isolated events (≥2 kb from other signal, ≤1 kb long) are single runs.
- Single-run events at value 1 span exactly 150 bp (5th–75th percentile), i.e. three bins.
- 13–16% of single-run events have value 2 over exactly three bins ([check](logs/isolated_event_check.log)). Those are two units on the same span: both mates of one pair, or a duplicate.
- This fits reads extended to about 100–150 bp, perhaps with both mates counted. The bamCoverage settings are not recorded.
- Fragment counts are therefore a range. The Bowtie 2 logs give 7.77 M and 7.46 M concordant pairs before MAPQ and duplicate filtering, compatible with the range.

**Top pileups** are the same windows in the same order in both tracks: chr5:62.21 Mb (0.95% of autosomal signal), chr8:75.36, chr2:95.15, chr18:88.62, chr2:22.55 Mb and others ([top_10kb.tsv](results/top_10kb.tsv), [top_bins.tsv](results/top_bins.tsv)).

**Correlations** (per readable bp, readable autosomal bins; [correlations_10kb_1mb.tsv](results/correlations_10kb_1mb.tsv)):

| Comparison | 10 kb Spearman | 1 Mb Spearman |
|---|---|---|
| IgG1 vs IgG2 | 0.12 (shot-noise dominated, ~20–30 fragments per 10 kb) | 0.76 |
| IgG vs the six control H2AK119ub tracks | 0.12–0.22 | 0.44–0.62 |
| Control vs control H2AK119ub | 0.91 | 0.94 |

The comparison with the 2023 tracks is trivially 1 because the files are identical.

### 1b. Genotype, sex and provenance

**Bap1 (not deleted in either).** Calibration on 24 lab bigWigs, 6 control v 6 mutant per mark ([genotype_markers.tsv](results/genotype_markers.tsv)):

| Group | Bap1 core/flank density ratio (median, range) |
|---|---|
| ATAC controls | 0.43 (0.23–0.77) |
| ATAC mutants | 0.063 (0.018–0.23) |
| H2AK119ub controls | 0.65 (0.33–0.95) |
| H2AK119ub mutants | 0.09 (0.026–0.22) |
| IgGnegCtrl1 | 1.52 (exact 95% 0.64–3.22; ≈9 core / 34 flank fragments at the conservative 300 value·bp per fragment) |
| IgGnegCtrl2 | 2.56 (1.27–4.75; ≈15 / 34) |

- Deletion would put an IgG at roughly 0.15–0.35 of its intact ratio.
- Against a deletion-level ratio of 0.35, one-sided P = 7 × 10⁻⁴ (IgG1) and < 10⁻⁵ (IgG2).
- The two IgG ratios also agree with each other, so they cannot be one intact and one deleted track.
- If both were deleted, IgG would need an intact core/flank ratio of 4–7. That is implausible for a background whose class enrichments stay ≤1.5×.

**Cre transgene (consistent with a carrier in both; see the caveat below).**
- The sharpest 500 bp bin in the Atoh1 window is 53.9× and 49.8× the ±1 Mb flank density.
- It falls at 64,733,500–64,734,500, the same bins where the 6 ATAC mutants (23–96×, median 85×) and the Cre-positive H2AK119ub libraries (Ctrl3 226×, mutants 139–246×) pile up.
- ATAC controls show 2.1× and 4.1× in those two bins (median) and at most 14.6× anywhere in the window.
- The profile is in [atoh1_profile_500bp.tsv](results/atoh1_profile_500bp.tsv).

**Is it just an accessible enhancer in young tissue?** No.
- Across 28,771 P12 H3K27ac full peaks, the IgG 1.5 kb centre/flank ratio has median 1.7–1.9× and 99.9th percentile 8.2×.
- The Atoh1 window is 36× and 41×. Only 3 and 2 peaks exceed it, all short invariant peaks that look like pileups ([atoh1_vs_active.tsv](results/atoh1_vs_active.tsv)).
- Ordinary IgG background at an active element does not explain this.

**Other marks on the same bins** ([atoh1_other_marks.py](code/atoh1_other_marks.py), [log](logs/atoh1_other_marks.log), [atoh1_other_marks.tsv](results/atoh1_other_marks.tsv)). "Sharpness" below is the mean of the three 3′ bins over the rest of the 10 kb window. The tracks come from `anjali_tests/pearson_corr` and are labelled controls, Cre status unknown.

| Track | Sharpness | 3′ bins / flank |
|---|---|---|
| IgG | 18–20 | 36–41 |
| H3K9me3 ctrl1, ctrl2 | 43, 22 | 37–53 |
| SUZ12 | 65 | 722 |
| EZH2 | 51 | 274 |
| H3K27me3 ctrl1, ctrl2 | 33–34 | 1,301–1,449 |
| H2AK119ubOldCtrl1 | 12.8 | 259 |
| H2AK119ubOldCtrl2 | 1.4 | 25 |
| H3K27me1ctrl1 | 37 | 11 |
| H3K27me1ctrl2 | 4.7 | 2.8 |
| H2AK119ubP12ctrl1, ctrl2 | 1.1–1.5 | 14–15 |

Two readings remain:
- These bins are a hotspot for many antibodies, including IgG, even in Cre-negative tissue. Then the IgG pileup says nothing about Cre.
- Those "control" samples are Cre carriers, and the hotspot is extra transgene copies, perhaps heterochromatinized, which would explain the very high Polycomb and H3K9me3 values.

Two observations favour the second reading:
- In the Bap1 cohort, where Cre status is known through genotype, controls show no sharp bins (ATAC controls 2–4×; H2AK119ub controls equal to the broad Polycomb level).
- Libraries of the same mark and label split: OldCtrl1 vs OldCtrl2, and H3K27me1 ctrl1 vs ctrl2.

It is still a carrier call by analogy. A Cre-negative IgG, or the lab's genotype records, would settle it. In O1's 10 kb fragment marker ([cre_marker.tsv](../settle_ctrl3/cre_marker.tsv)), low-background marks separate: late H3K27me1 controls 0.4–1.7, mutants 2.4–5.9; late H3K27ac controls 2.6–4.3, mutants 6.3–8.4. IgG gives 7.2–7.8 on the same window and flank, but background fractions differ between marks, so the scales are not interchangeable.

**Insertion-site marker (inconclusive).** IgG gives 1.28 and 1.14. In ATAC calibration it does not separate genotypes (controls 0.66–0.98, mutants 0.71–1.06).

**Sex (female).**
- chrY:0.5–3 Mb signal sits in 20–21 of 250 10 kb windows, 99.8% in the top 10. That is the pattern of the 6 female H2AK119ub tracks (11–46 windows, top-10 share ≥0.997) and not of the 6 males (170–202 windows, 0.88–0.94).
- chrX density is 1.10–1.12× autosomal.
- The two tracks are nearly identical in every marker.
- [sex_calibration.tsv](results/sex_calibration.tsv).

**Provenance.**
- A shallow name search (maxdepth 3; [log](logs/find_igg_shallow.log)) found only the files above, one small different file `anjali_tests/pearson_corr/IgG_aligned_ctrl.bw` (425 kB, not examined), unrelated 2025 rabbit IgG and RPE1 logs, and the two `young_CDH1_ctrl_1_IgG` Bowtie 2 logs. The merged logs are dated 2023-02-01 and 2023-02-06; the bigWigs, 2023-02-02.
- No IgG BAM or fragment file was found at that depth.

**Inference.**
- Established: two female IgG libraries with intact Bap1, so the pair carries no Bap1-genotype contrast.
- Consistent with, not proven: both come from Cre (Atoh1-enhancer transgene) carriers.
- Plausible, not established:
  - the two `young_CDH1_ctrl_1_IgG` libraries of a late-2022 CDH1 experiment;
  - one animal;
  - "mut" being a mislabel rather than a CDH1-experiment mutant.
- Not tested: CDH1 genotype, and which gene "CDH1" denotes.
- Lab records should confirm age, genotype, animal and the file-to-library mapping.

### 2. O5 redone

**Reproduction.** All 8 class shares of both tracks match O5's [igg_class_shares.tsv](../../../investigations/ub_composition/results/igg_class_shares.tsv) to <1e-5 ([o5_reproduction.tsv](results/o5_reproduction.tsv)).

**Class enrichment over territory** ([class_compare.tsv](results/class_compare.tsv), [class_shares.tsv](results/class_shares.tsv)):

| Class | Territory | IgG1 / IgG2, all readable (O5) | IgG1 / IgG2, blacklist+Cre removed, capped | Control H2AK119ub (fragments) |
|---|---|---|---|---|
| quiet intergenic | 0.395 | 1.02 / 1.03 | 0.94 / 0.95 | 0.67 |
| quiet genic | 0.304 | 0.94 / 0.95 | 0.98 / 0.99 | 0.73 |
| flank ≤5 kb | 0.187 | 0.95 / 0.95 | 0.99 / 0.98 | 1.15 |
| other ub peaks | 0.037 | 1.13 / 1.10 | 1.22 / 1.20 | 2.61 |
| active | 0.045 | 1.25 / 1.18 | 1.34 / 1.27 | 2.25 |
| bivalent | 0.0014 | 1.37 / 1.25 | 1.48 / 1.35 | 5.74 |
| H3K27me3-only domains | 0.031 | 1.10 / 1.08 | 1.19 / 1.17 | 2.96 |
| all unmarked (quiet) | 0.699 / 0.697 | 0.985 / 0.992 | 0.960 / 0.968 | 0.70 |

The blacklist (288,899 bins, mostly quiet intergenic) holds IgG artifact pileups. Removing it lowers the quiet-intergenic IgG share from 0.402 to 0.371.

**Bound b ≤ min_c s_c/g_c** ([b_bounds.tsv](results/b_bounds.tsv)):

| Mask | s source | IgG1 shape | IgG2 shape | Territory shape |
|---|---|---|---|---|
| all readable | control fragment mean | 0.662 (O5) | 0.655 | 0.674 |
| all readable | control coverage mean | 0.699 | 0.692 | 0.712 |
| minus blacklist/Cre | control coverage mean | 0.709 | 0.702 | 0.668 |
| per control library | | 0.61–0.77 (all variants) | | |

- The binding class is always quiet intergenic.
- Fragment rows in masked variants mix masks: the fragment shares include blacklist bins. Use the coverage rows there.

**Megabase bound** (O4's windows ≥55% readable, MAPQ≥30 fragment enrichment s_k over IgG enrichment g_k; [mb_bound_frag.tsv](results/mb_bound_frag.tsv), [mb_bound_robust.tsv](results/mb_bound_robust.tsv); medians over the six controls):

| Variant | 1st pct, IgG shape | 1st pct, territory | 5th pct, IgG shape | 5th pct, territory |
|---|---|---|---|---|
| uncapped | 0.39–0.40 | 0.47 | 0.61 | 0.60 |
| IgG capped at 10 kb 99.9th pct | 0.46–0.47 | 0.47 | 0.61 | 0.60 |
| + blacklist-touching windows dropped | 0.47 | 0.47 | 0.61 | 0.60 |
| + windows with control MAPQ≥30 enrichment <0.3 dropped | 0.49–0.50 | 0.48 | 0.62 | 0.61 |

- The uncapped IgG tail comes from windows holding IgG pileups: chr8:128, chr9:37, chr17:64, chr12:13, chr9:16, chr8:68 Mb, where IgG reaches 2.4–5.3× territory.
- The minima (≈0.04) are chr14:3–6 Mb and chr7:59 Mb. There all 12 MAPQ≥30 ub libraries are at 0.04–0.14×, while IgG is at 1.04–1.33× and the plotted ub coverage at 0.36–0.69× ([mb_lowmap_check.tsv](results/mb_lowmap_check.tsv)). Neither bigWig type is MAPQ≥30 filtered.

**Pure-background reference and the per-nucleus scale** ([background_reference.tsv](results/background_reference.tsv), [background_grid.tsv](results/background_grid.tsv)).
- Treating all unmarked reads as background, the IgG shape gives b_ctrl 0.70–0.73 and b_mut 0.63–0.65.
- Domain signal per background read changes by −0.0036 (fragments) to −0.0048 (masked coverage) log2. O5 found −0.0035 with territory.
- Over a grid of b_ctrl and b_mut, the change is −0.17 to −0.22 on the diagonal. It ranges from −3.1 to +2.7 off it, tracking log2(b_ctrl/b_mut). The task's approximation −0.17 + log2(b_ctrl/b_mut) is exact only when b·g_domain is small (largest deviation 0.40 at b ≈ 0.6).
- The IgG shape does not change the reduction: domain specificity depends on the unknown genotype ratio of background fractions, i.e. the per-nucleus scale.

**1 Mb IgG shape in unmarked chromatin** (2,343 megabases with ≥200 kb quiet; quiet mask identical to O3's, max |Δbp| = 0; [mb_correlations.tsv](results/mb_correlations.tsv), [mb_shapes.tsv.gz](results/mb_shapes.tsv.gz)):

| Comparison | Pearson (log) | Spearman |
|---|---|---|
| IgG1 vs IgG2 | 0.72 | 0.60 |
| IgG vs mean readable fraction | 0.36 | 0.50 |
| IgG vs control H2AK119ub density | 0.15 | 0.37 |
| IgG vs mutant/control H2AK119ub map | −0.03 | 0.05 |
| IgG2/IgG1 ratio vs map | 0.02 | 0.03 |
| Control density vs map | 0.52 | 0.61 |

- The IgG2/IgG1-vs-map row reproduces O5's 0.015.
- The IgG shape varies little: SD 0.11 log2, against 0.72 for control H2AK119ub.

**Could a genotype change in background fraction produce the map?** Under s_k = b g_k + (1 − b) σ_k, the map must be a monotone function of r_k = g_k/s_ctrl,k ([mb_bchange_models.tsv](results/mb_bchange_models.tsv), [mb_bchange_fit.tsv](results/mb_bchange_fit.tsv)).

| Background model, disjoint-date design (O3) | Variance explained | Residual correlation between disjoint dates |
|---|---|---|
| IgG shape | 0.28–0.44 | 0.86–0.97 |
| Territory shape (O3) | 0.24–0.39 | 0.88–0.97 |

- The exact two-parameter fit on all megabases is pinned at b_ctrl ≤ 0.005 by one low-mappability megabase.
- On the 2,062 mappable megabases, the IgG shape gives R² 0.24 at b_ctrl 0.23, b_mut 0.005, and the territory shape gives R² 0.20 at b_ctrl 0.43, b_mut 0.30. The IgG solution needs an implausible mutant library with almost no background.

## 3. What changes in O4/O5

| O4/O5 conclusion | Status with the "new" IgG |
|---|---|
| Background near territory-shaped | **Holds.** 0.94–1.48× after masking pileups (O5: 0.95–1.37×). Slightly more open-chromatin bias once the quiet-intergenic artifacts are removed. |
| Bound on b | **Holds.** Class-level 0.66 → 0.69–0.71 like-for-like (per library 0.61–0.77). Megabase level 1st pct 0.46–0.50, same as territory. b of 40–60% stays admissible. |
| Background models reduce to the per-nucleus scale | **Holds.** −0.004 log2 under pure background with the IgG shape; otherwise log2(b_ctrl/b_mut). |
| IgG "mut vs ctrl" class identity and megabase r = 0.015 | **Already withdrawn; confirmed.** Both tracks are Bap1-intact (and female, consistent with Cre carriers). The pair carries no Bap1-genotype information. Whether "mut" refers to a CDH1-experiment mutant is open. |
| O3: background-fraction change cannot make the bulk of the map | **Holds** with a measured background shape. |

## Limitations

- These are two libraries of uncertain origin (candidate: a young animal of a late-2022 CDH1 experiment), processed as count bigWigs without MAPQ filtering. They are not processed beside the adult H2AK119ub libraries. Their shape is a proxy for the adult libraries' background, not a measurement of it.
- Without BAMs, the bigWigs cannot be MAPQ≥30 filtered or converted to exact fragment counts. Fragment numbers are ranges.
- Genotype rests on DNA markers in about 10–40 fragments (Bap1) and one pileup (Atoh1) whose transgene attribution is by analogy with the Bap1 cohort. Lab records should confirm age, genotype, animal and which log belongs to which file.
- The mixture model treats the background shape as identical in both genotypes and in every library. A genotype difference in background shape could not be tested, because no mutant IgG exists.

## Recommendations and proposed corrections

1. **[OPUS_REPORT.md](../../../OPUS_REPORT.md) line 58** and **[ub_composition/README.md](../../../investigations/ub_composition/README.md) line 22.** Replace "Two cerebellar IgG tracks from 2023 (provenance unconfirmed) … 69% … 0.95–1.37×" with:

   > Two IgG CUT&RUN libraries, which Cole later supplied as IgGnegCtrl1/2 (byte-identical to the 2023 tracks), come from female mice with intact Bap1. They are consistent with Cre carriers and probably belong to a late-2022 experiment. They put 67–69% of signal in unmarked chromatin (70% of territory). After removing blacklist pileups they lie within 0.94–1.48× territory in every class.

   This is minor: no direction changes.
2. **Do not record Cole's bigWigs as new or independent IgG evidence** (major for interpretation). They are the O5 inputs.
3. **Add a note** to [igg_class_shares.tsv](../../../investigations/ub_composition/results/igg_class_shares.tsv) and [igg_megabase_map.tsv](../../../investigations/ub_composition/results/igg_megabase_map.tsv): `IgG_mut` is Bap1-intact, so "mut vs ctrl" there is not a Bap1 genotype contrast. Whether it is a CDH1-experiment mutant or a second control is open. The O5 log text in hypotheses.md is already caveated.
4. **For the normalization stretch goal.** These tracks can stand in for a background *shape* only after MAPQ filtering and blacklist masking. An IgG processed beside each genotype's libraries, together with Cole's planned quantification of DNA remaining at the end of the reaction, is still needed for the *amount*. Ask the lab for the BAMs or FASTQs of `221121 index 47` and `221129 index 7`, and the animal record for `young_CDH1_ctrl_1`.

### Proposed entry for memory/hypotheses.md (primary Opus to integrate)

> *O5 follow-up, IgG bigWigs from Cole (audit unit igg_new, 20:12 UTC).*
> - IgGnegCtrl1/2.bw are byte-identical to the 2023 O5 tracks, so no new data arrived.
> - DNA markers: both are female with intact Bap1, so the pair has no Bap1-genotype contrast. Both are consistent with Atoh1-enhancer-transgene (Cre) carriers; that is not proven, because no Cre-negative IgG exists and other "control" marks share the pileup bins.
> - Two `young_CDH1_ctrl_1_IgG` Bowtie 2 logs are candidate sources. The file mapping, animal and CDH1 genotype are open.
> - O5 reproduces exactly. After masking IgG artifact pileups: class enrichment 0.94–1.48×; class bound b ≤ 0.69–0.71 (per library 0.61–0.77); megabase bound (1st percentile) 0.46–0.50, no tighter than with a territory shape. Background models still reduce to log2(b_ctrl/b_mut).
> - The 1 Mb IgG shape is nearly flat and uncorrelated with the H2AK119ub map (−0.03). A background-fraction change explains ≤28–44% of the map, and residuals replicate between dates (0.86–0.97).
> - No O4/O5 conclusion changes. [igg_new](../reviews/opus_audit/igg_new/README.md).
