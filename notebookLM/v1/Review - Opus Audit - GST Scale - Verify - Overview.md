# Review - Opus Audit - GST Scale - Verify - Overview

Source file: research/reviews/opus_audit/gst_scale/verify/README.md
# Adversarial verification of unit `gst_scale`

Verifier for primary Opus's closing audit. The auditor's report is [../README.md](../README.md). I re-read the cited lab code and data and recomputed the main numbers with my own code. Where I could, I used different counting routes from the auditor's:

- **Gene bodies:** samtools read counts and pyBigWig exact sums, not the auditor's fragment HDF5 files or 50 bp caches.
- **Statistics:** z-statistics recovered from the lab's DiffBind table, not a DESeq2 refit.

Every check was run after the auditor's results had been seen.

## Verdicts

| ID | Auditor severity | Verdict | One line |
|---|---|---|---|
| GS1 | major | **partly confirmed** | The lab's −0.32 (96% of genes) is mostly a percentile-scale plus pooling effect: reproduced, with the depth scale at about −0.10. The depth-scale decrease is not resolved inside any batch, so "the direction survives in every batch" is overstated. |
| GS2 | minor | **confirmed** | The −0.021 is an apeglm-shrunk fold. Unshrunk Conc-weighted median is −0.135 (n = 8,309). No-sig aggregate by batch: +0.004, −0.183, +0.359. |
| GS3 | minor | **confirmed** (support restated) | UP≫DOWN and the adult scale-free enrichment hold. A 250917-only set of the auditor's size reproduces +1.47, +1.63, +0.23 and +0.05. P12 alone cannot be tested at 2 v 2. Young animals pooled (P12 × P13) differ from zero: stratified p = 0.006–0.034, and matched windows do not rise. |
| GS4 | note | **partly confirmed** | The library size (exact) and the 14-library set (ranked first) are reproduced. The 99.2% figure is not reproduced with my counting (76–81%). |
| GS5 | note | **unverifiable** | No check run. |
| GS6 | note | **unverifiable** | A suspicion only; no recount. |

## Inputs (absolute paths)

- **Lab DiffBind table:** `/data2/codex/repos/mariner_hi-c/peaks/mecp2/MeCP2_annotated.txt` (202,650 windows; 199,515 autosomal).
- **Section tables:**
  - `/data2/codex/repos/mariner_hi-c/biomodal/downstream/plots/visualizations/tables/59_quadrant_master.tsv`
  - section code `/data2/codex/repos/mariner_hi-c/biomodal/downstream/scripts/viz_sections/section_{59,65,75}*.R`
  - `_shared_config.R`. Section 65e reads `MECP2_FILES$ctrl_bw` and `mut_bw` = `.../sdsc/bigwigs/MeCP2{Ctrl,Mut}.bw`.
- **Pooled tracks:** `/data2/codex/repos/sdsc/bigwigs/MeCP2{Ctrl,Mut}.bw`. md5 is identical to `/media/rs_256/normalization/MeCP2{Ctrl,Mut}.bw` (c50228f7…, 4e346b1d…).
- **Per-library tracks:** `/media/rs_256/normalization/sorted_*GST-MeCP2*_aligned_reads.bam_norm.bw` (RPKM) and `..._norm_rnorm.bw` (percentile).
- **Lab rule:** `/media/rs_256/normalization/master_files/ap_master_normalization_v2.r`. Its mask file is byte-identical to the repos copy.
- **BAMs:** `/data2/rs_256/workdir/aligned.aug10/sorted/*GST-MeCP2*_aligned_reads.bam`, 30 libraries. Labels follow the auditor's `../results/lib_table.tsv`. I checked every genotype and batch label against the BAM file name.
- **Gene bodies:** the run-5 gene-body DMR BED (gencode vM25), one row per gene with the smallest q value (`dedup_by_gene`), chr1–19: 20,087 genes.
- **Lab DiffBind setup:**
  - Sample sheet `/data2/rs_256/workdir/DPA/samplesheets/MeCP2_adult_Fall2025.csv`.
  - Script `/data2/rs_256/workdir/DPA/diffbind.R`.
- **Software:** astra Python 3.12 (numpy, pandas, scipy, pyBigWig), samtools 1.22 and bedtools from `mariner_env`.

## Method and results

### GS1. Gene-body "drop" from the pooled percentile tracks

**Provenance, reproduced.**

- **What the pooled tracks are.** The gene-body means of `MeCP2Ctrl.bw` equal the mean of the 8 adult control rnorm tracks, 260404 included (slope 1.000000, largest relative difference 2×10⁻⁶ over 20,083 genes). The 7-track mean without 260404 fails (largest relative difference 25%). The mutant track behaves the same way. [v_pooled_provenance.tsv](results/v_pooled_provenance.tsv). This is a gene-level check, separate from the auditor's chr19 bin fit.
- **The adult tracks were normalized as one set of 16.** I re-applied the lab rule myself: union-nonzero 50 bp bins, the manual mask, then the 99th percentile.
  - Over the 16-track set every adult rnorm track has p99 = 9.58.
  - Over the 14 DiffBind libraries the values run from 9.58 to 10.32.
  - [v_p99.tsv](results/v_p99.tsv) · [log](logs/v_p99.log).
- **Per-track factors.** `nf = norm/rnorm`, from chr1 intervals and from autosome totals: controls 0.78–1.72, mutants 0.99–1.72. These match the auditor's values. [v_bigwig_nf.tsv](results/v_bigwig_nf.tsv).

**Track-total offsets.** Log2 mutant/control of whole-autosome exact bigWig sums; the auditor used readable bins only. [v_bigwig_offsets.tsv](results/v_bigwig_offsets.tsv).

| Batch | Percentile (rnorm) | RPKM (norm) | Percentile − RPKM | Auditor (rnorm / norm) |
|---|---:|---:|---:|---:|
| 250917 (5 v 5) | −0.145 | −0.015 | −0.130 | −0.145 / −0.015 |
| 250724 (2 v 2) | −0.065 | +0.037 | −0.101 | −0.065 / +0.036 |
| 260404 (1 v 1) | −0.760 | −0.072 | −0.688 | −0.759 / −0.071 |
| pooled tracks | −0.211 | — | — | −0.211 |

**What the UP windows contribute to the offset.** I re-applied the p99 rule to the 16 RPKM tracks. [v_p99_upmask.tsv](results/v_p99_upmask.tsv) · [run 1, autosomal windows](results/v_p99_upmask_run1.tsv) · [log](logs/v_p99_upmask.log).

- **Lab rule as written:**
  - Autosome-total definition: −0.131 (250917), −0.101 (250724), −0.686 (260404).
  - Auditor: −0.133, −0.094, −0.686.
- **With the lab UP windows also excluded:** −0.080, −0.043 and −0.575.
  - The UP windows therefore account for 39% of the offset in 250917, 57% in 250724 and 16% in 260404. The auditor's "40–60% in the two larger batches" is reproduced.
- **With every DiffBind window excluded:** 250917 and 260404 agree with the auditor (−0.062 and −0.484). 250724 does not: −0.084 here against the auditor's −0.014.
- **Second p99 run.** I used the auditor's geometric definition, −(mean log2 p99_mut − mean log2 p99_ctrl), and window masks that include the lab's chrX windows. [Per-track p99](results/v_p99_upmask_tracks.tsv).
  - Lab rule: −0.0936, −0.1329, −0.6862 (250724, 250917, 260404). Minus UP windows: −0.0359, −0.0803, −0.5752. **Both are identical to the auditor's** −0.094/−0.133/−0.686 and −0.036/−0.080/−0.575. Masking the 115 chrX UP windows changes nothing.
  - Minus all windows: with autosomal windows only, 250724 gives −0.082. Adding the 3,027 chrX windows gives −0.0135, the auditor's −0.014.
  - So the auditor's statement that excluding every DiffBind window brings the 250724 offset to −0.014 depends entirely on whether chrX windows are masked.
  - **Cause (observed, per track):** only one library's p99 moves, `adult_gst_mut_250724_2`, from 13.356 to 12.142 (−0.1375 log2). Every other track's p99 is unchanged ([log](logs/v_p99_chrX_tracks.log)).
  - RPKM bin values are discrete, so in this low-depth library the 99th percentile crosses a value step when a few thousand bins are removed. The "all windows" value for 250724 is a fragile p99 in a 2 v 2 batch, not a sex or chrX effect. This explanation is a suspicion beyond the observed single-track jump.
  - This is minor and does not affect the UP-window statement.

**Gene-body medians.** Values are the median over genes of log2(mut/ctrl), with the fraction of genes negative. [v_genebody_summary.tsv](results/v_genebody_summary.tsv) · [log](logs/v_genebody.log).

- The bigWig columns use exact pyBigWig sums divided by gene length, with uncovered bases counted as 0, as in section 65e's `coverage(weight=score)` and `viewMeans`.
- The read-share column counts reads with MAPQ ≥ 30 overlapping each gene body (`samtools bedcov -c -Q 30`), divided by the library's MAPQ ≥ 30 autosomal reads.
  - These are reads, not fragments, with no endpoint deduplication and no proper-pair filter. The auditor counted unique fragments by midpoint.

| Pool | Pooled bigWigs / percentile | RPKM | Read share (mine) | Auditor's share |
|---|---:|---:|---:|---:|
| Pooled tracks (8 v 8) | **−0.319 (96.1%, n = 20,083)** | — | — | −0.319 (96%) |
| 8 v 8 | −0.319 (96.1%) | −0.123 (83.6%) | −0.117 (82.3%) | −0.111 (82%) |
| 7 v 7 (DiffBind's 14) | −0.228 (92.8%) | −0.100 (78.4%) | −0.100 (78.5%) | −0.094 (78%) |
| 250917 | −0.242 (93.1%) | −0.119 (82.2%) | −0.101 (77.8%) | −0.097 (78%) |
| 250724 | −0.157 (72.4%) | −0.043 (57.0%) | −0.094 (64.6%) | −0.077 (63%) |
| 260404 | −0.969 (98.1%) | −0.281 (78.8%) | −0.208 (72.7%) | −0.212 (74%) |

- Section 65e group medians from my pooled-track means are 1.335 → 1.097 (hyper), 1.691 → 1.375 (hypo) and 1.424 → 1.146 (not significant). The auditor had 1.340 → 1.100, 1.691 → 1.376 and 1.427 → 1.148. [v_sec65e.tsv](results/v_sec65e.tsv).
- "About two-thirds of the plotted size is scale plus pooling" is reproduced. The share is 63% measured on the 8 v 8 share scale (−0.319 → −0.117) and 69% on the 7 v 7 share scale (−0.319 → −0.100).

**Refutation attempt: is the depth-scale decrease resolved at all?** A per-library composition shift, such as a change in FRiP, moves every gene's share together, so the right reference is library-to-library variation within a batch.

- **Same-genotype contrasts in 250917.** 2 v 2 splits within controls give medians of 0.000 to +0.118; within mutants −0.066 to +0.208. Single-library comparisons reach +0.36.
- **Same-genotype contrasts in 250724.** ctrl1 vs ctrl2 gives −0.251 and mut1 vs mut2 +0.110. Both are larger than the genotype contrast. [v_genebody_noise.tsv](results/v_genebody_noise.tsv).
- **Genotype labels permuted within batch** ([v_genebody_perm.tsv](results/v_genebody_perm.tsv)):
  - 250917: the observed −0.101 ranks 14th of 252 assignments (one-sided p = 0.056; two-sided 0.11).
  - 250724: the observed value ranks 2nd of 6 (one-sided p = 0.33).
  - 260404 (1 v 1) cannot be tested.
- **Batch-stratified permutation over all three batches** (252 × 6 × 2 = 3,024 assignments; [v_genebody_perm_strat.tsv](results/v_genebody_perm_strat.tsv)):
  - The pooled 8 v 8 median is −0.117: one-sided p = 0.020, two-sided 0.040.
  - The mean of the three batch medians is −0.134: one-sided p = 0.042.

**Verdict on GS1: partly confirmed.**

- **Main claim confirmed.** The lab's −0.32 (96% of genes) is a percentile-scale and pooling result. On depth scales the gene-body change is about −0.10, so most of the plotted size is scale, not binding.
- **Sub-claim overstated.** "The direction survives in every batch" is too strong.
  - The point estimate is negative in every batch, but no batch resolves it against library-to-library variation.
  - Pooled across batches the evidence is weak (stratified p = 0.02 one-sided).
- **Corrected statement.** "Depth-scale gene-body median about −0.10 to −0.12 (pooled 8 v 8 −0.117, stratified label-permutation p = 0.02 one-sided). It is negative in each batch but within library-to-library variation in each batch."
- **Severity.** Major stands, since the plotted size falls by about two-thirds.
- **Wording.** "Gene-body MeCP2 signal drops genome-wide" should be dropped or reworded as a small relative composition shift.

### GS2. Section 75's −0.021

[v_sec75.py](code/v_sec75.py) · [v_sec75.tsv](results/v_sec75.tsv) · [log](logs/v_sec75.log)

- **Reproduction.** I re-implemented section 59's Conc-weighted `Fold` per SYMBOL and section 75's gene classes (FDR < 0.05) from the lab table.
  - It matches `59_quadrant_master.tsv` `mecp2_mean_fold` for 9,820 genes (largest difference 5.6×10⁻¹⁵).
  - Class medians are +0.2243 (UP, n = 1,204), −0.1284 (DOWN only, n = 307) and −0.0211 (no sig, n = 8,309).
- **Shrinkage.**
  - DiffBind 3.16 `pv.DESeq2ContrastResults` has `shrink = TRUE`, using apeglm (auditor's [defaults log](../logs/diffbind_defaults.log)).
  - Window `Fold` correlates only 0.845 with the unshrunk `Conc_mut − Conc_ctrl`, and its median is −0.007 against −0.076 unshrunk.
- **Unshrunk gene values.** Conc-weighted `Conc_mut − Conc_ctrl` gives +0.318 (UP), −0.321 (DOWN only) and **−0.135 (no sig; 76% negative)**. That is 6.4 times −0.021, consistent with the auditor's "5–7 times".
- **No-sig window aggregate by batch** (read share, log2 mut/ctrl; [v_heldout_contrasts.tsv](results/v_heldout_contrasts.tsv) column `NS_aggregate_share`):
  - Mine: +0.004 (250917), −0.183 (250724), +0.359 (260404).
  - Auditor: −0.004, −0.168 and +0.315.
  - A uniform-thinning description does not fit.
- **Caveat.** The depth-scale decrease of about −0.1 to −0.14 for the no-sig genes has the same library-composition sensitivity as GS1, so it should not be read as reduced binding.
- **Verdict: confirmed.**

### GS3. Increased binding: relative only; young effect weaker

**Robustness of UP≫DOWN to a change in per-library scale.** This approximation uses no refit ([v_tipping.py](code/v_tipping.py) · [v_tipping.tsv](results/v_tipping.tsv)).

- Method: the unshrunk log2 fold L = `Conc_mut − Conc_ctrl`; the standard error is recovered from the lab's two-sided p-value (SE = |L|/|z|); every L is shifted by δ; BH is then recomputed.
- **Calibration at δ = 0:** 7,612 UP and 1,090 DOWN, against the lab's 7,686 and 1,200.
- **Percentile offsets for the 14 DiffBind libraries** (δ = −0.08 to −0.13): 6,878–6,474 UP against 2,159–2,969 DOWN. The auditor's DESeq2 refit gave 6,725 against 2,032.
- **Tipping point:** UP and DOWN equalise at about δ = −0.24, at the edge of the auditor's −0.26 to −0.35.
- My DOWN counts are higher than the auditor's because I applied one uniform shift, whereas the real percentile factors differ by library.
- The conclusion holds: the largest percentile offset among the 14 libraries is 0.13. The 260404 offset (0.69) would exceed the tipping point, but those libraries are not in the DiffBind run.

**Held-out, scale-free enrichment.** This uses my own window counts ([v_wincov.sh](code/v_wincov.sh): reads with MAPQ ≥ 30 in each of the 199,515 autosomal windows, all 30 BAMs; [v_heldout.py](code/v_heldout.py)).

- **Statistic.** E = log2(reads in the set / reads in all windows), mutant mean minus control mean.
- **Set A, mine.** Selected on 250917 only by a fixed rule: Welch p < 0.001 and |Δ log2 share| > 0.5, giving 1,976 UP and 105 DOWN windows. 1,855 of the 1,976 UP windows are lab UP.
- **Sets C and D, also mine.** Added after the first run because set A is about 3.4 times smaller than the auditor's 6,755-window set.
  - C uses BH < 0.05 on the same Welch p values (1,066 UP).
  - D is the 6,755 eligible windows with a positive difference and the smallest Welch p, the same size as the auditor's set.
  - The first run's contrasts are kept in [v_heldout_contrasts_run1.tsv](results/v_heldout_contrasts_run1.tsv).
- **Set B, the lab's.** Selected on 250724 and 250917, so 250724 is in-sample.
- **Matched NS.** For every UP window, one NS window from the same stratum of control level: the 250917 control mean for set A, `Conc_ctrl` for set B.

| Batch | E_up, set D (6,755; mine) | Matched NS, D | E_up, set A | Matched NS, A | E_up, set B (lab) | Matched NS, B | Auditor E_up |
|---|---:|---:|---:|---:|---:|---:|---:|
| adult 250917 (5 v 5; in-sample) | +1.74 | −0.10 | +2.29 | −0.11 | +1.84 | −0.05 | +1.73 |
| adult 250724 (2 v 2) | **+1.47** (held out) | −0.34 | **+2.04** (held out) | −0.29 | +1.89 (in-sample) | −0.18 | +1.45 |
| adult 260404 (1 v 1) | **+1.63** | −0.15 | **+2.12** | −0.18 | **+1.74** | −0.11 | +1.64 |
| P12 260404 (2 v 2) | **+0.23** (ranges disjoint) | −0.05 | **+0.30** (disjoint) | −0.08 | **+0.26** (disjoint) | −0.00 | +0.25 |
| P13 260226 (5 v 5) | +0.05 (ranges overlap) | −0.06 | +0.09 (overlap) | −0.06 | +0.06 (overlap) | −0.01 | +0.06 |

Set D, the same size as the auditor's set, reproduces the auditor's held-out values within 0.03: +1.47, +1.63, +0.23 and +0.05, against +1.45, +1.64, +0.25 and +0.06. Set C gives +2.29, +2.31, +0.31 and +0.10.

[Per library](results/v_heldout_libraries.tsv) · [contrasts](results/v_heldout_contrasts.tsv) · [log](logs/v_heldout.log)

- **Adult.** The adult redistribution replicates in held-out adult batches, with UP-set enrichment of about 2 log2 at the stricter set. It is specific: control-level-matched NS windows fall (−0.1 to −0.3).
- **Refutation attempt for "P12 not zero".** I tested whether a generic shift in signal-to-noise between weak and strong windows could produce the P12 increase.
  - That explanation failed. Control-level-matched NS windows do not rise at P12 (−0.05 to −0.08 in sets A, C and D; −0.00 in B), while P12 FRiP falls (−0.14).
- **Noise floor from `v_heldout_libraries.tsv`, set D** ([v_young_noise.tsv](results/v_young_noise.tsv)):
  - P12: the gap between groups is about 0.12 (control maximum −5.35, mutant minimum −5.22). Within-group ranges are 0.08 and 0.12.
  - P13: within-group ranges are 0.24 for both genotypes, larger than the +0.05 contrast.
  - Adult 250724: the gap is 1.05, against within-group ranges of 0.34–0.50.
- **Permutation tests** ([v_young_perm.tsv](results/v_young_perm.tsv)):
  - Within batch, 2 v 2 gives a smallest attainable one-sided p of 1/6 for P12, and the same holds for adult 250724. Every 2 v 2 statistic sits at that limit.
  - P13 (5 v 5): E_up p = 0.12–0.21. UP minus matched NS p = 0.036–0.13.
  - **Young animals stratified, P12 × P13 (1,512 assignments; mean of the two batch contrasts):** E_up gives +0.14 to +0.21, p = 0.020–0.034 one-sided. UP minus matched NS gives +0.17 to +0.27, p = 0.006–0.021, across sets A–D.
- **Verdict: confirmed, with a sharper statement of the support.**
  - The direction is robust to scale, and the effect is identifiable only as relative redistribution.
  - The young effect is much weaker but not absent when young animals are taken as a class (stratified p ≈ 0.01–0.03).
  - The auditor's own support for "P12 not zero" (+0.25 with disjoint 2 v 2 ranges) cannot carry this alone: P12 by itself cannot be tested.
  - Suggested wording: "much weaker in young animals: P12 +0.23 to +0.30 (2 v 2), P13 +0.05 to +0.10 (5 v 5). Detectable only when the two young batches are combined (stratified permutation p ≈ 0.02)."

## Notes (GS4–GS6)

- **GS4, provenance. Rechecked and not refuted.**
  - The sample sheet lists exactly 14 libraries: 250724 ×4 and 250917 ×10.
  - `diffbind.R` has `dba.count(dbObj, summits=TRUE)` and no `dba.normalize`.
  - I counted MAPQ ≥ 15 records for P13 ctrl1 myself: 20,946,438, half of which is 10,473,219. That equals the DiffBind `Reads` value. [log](logs/v_libsize_p13ctrl1.log).
  - Matching my read counts to the lab's `Conc` columns ranks the 14-library set first (r = 0.992 and 0.992). The 16-library set is next (0.986), then 250917 only (0.90/0.94) and 250724 only (0.59). [v_provenance.tsv](results/v_provenance.tsv).
  - My counts differ from DiffBind's (reads at MAPQ ≥ 30 against fragments at MAPQ ≥ 15). After removing the offset, 80.7% (control) and 76.4% (mutant) of windows fall within 0.1, so I could not reproduce the auditor's 99.2%. Only the ranking agrees, and the 14 versus 16 separation is thin (r 0.992 against 0.986; MAD 0.05 against 0.07–0.08).
- **GS5. Not tested.** I did not repeat the class-share analysis. The matched-NS decreases in adults (−0.1 to −0.3) are consistent with a composition shift toward UP windows.
- **GS6. Unverifiable.** The auditor marks it as a suspicion with no recount, and I did not recount it.

## What I could not check

- I did not refit DESeq2. The tipping point is an approximation that holds standard errors fixed.
- My depth counts are reads, not deduplicated fragments.
- I did not recompute the auditor's six alternative scales, section 54 or section 62.
- Absolute binding per nucleus cannot be measured from these data: there is no spike-in, IgG or yield reference.
- **Process note.** The first launch of `v_bedcov.sh` rewrote `genes4.bed` inside each of the first four parallel jobs, a race. All 16 outputs have 20,087 rows, and gene order and starts were asserted identical to `genes.bed` before use (`v_genebody.py`). The first `v_bigwig.py` run failed because `multiprocessing` could not create semaphores ([log](logs/v_bigwig_attempt1_failed.log)); it was rerun as one track per process.

## Proposed corrections to the auditor's report

1. **GS1.** Replace "The direction survives in every batch" with: "Negative point estimate in each batch (share −0.10, −0.09, −0.21), not resolved within any batch against library-to-library variation (250917 permutation p = 0.056 one-sided; 250724 2 v 2; 260404 1 v 1). Pooled stratified permutation p = 0.02 one-sided." Keep the magnitude correction.
2. **GS3.** Replace "The P12 effect is about 17% of adult, not zero" with: "Much weaker in young animals: P12 +0.23 to +0.30 (2 v 2, not testable alone), P13 +0.05 to +0.10 (5 v 5, not distinguishable alone). The two combined differ from zero (stratified permutation p ≈ 0.02), and control-matched windows do not rise."
3. **GS3.** Note that the tipping shift is about −0.24 under a uniform-shift approximation, at the edge of the −0.26 to −0.35 range. The conclusion is unchanged.
4. **GS1 mechanism (minor).** "Excluding every DiffBind window reduces them to −0.014, …" holds for 250724 only when chrX windows are masked as well. With autosomal windows the value is −0.082. The difference is one library's discrete p99 step. Say that this value is fragile, or drop the "all windows" variant for 250724.
5. **GS4.** Do not cite "99.2% within 0.1" as independent confirmation. It depends on matching DiffBind's exact counting; with another counting the 14-library set still ranks first, but by a small margin over 16.

## Proposed register entry (for primary Opus)

- **gst_scale verification.**
  - GS1: pooled = mean of 8 rnorm (with 260404); 16-track p99 9.58; −0.319/96% reproduced; depth scale −0.10 to −0.12. The direction is not resolved within batches (stratified p = 0.02).
  - GS2: confirmed (−0.021 shrunk, −0.135 unshrunk).
  - GS3: adult robust; held-out values reproduced with a same-size 250917 set. Young animals weaker but not absent when pooled (stratified p ≈ 0.02). P12 alone cannot be tested.
  - GS4: library size and set ranking reproduced; 99.2% not reproduced with another counting.

## Reproduce

Run from this folder with `/data2/codex/work/environments/astra/bin/python`. Scratch is in `/data2/codex/work/scratch/opus_audit/gst_scale_verify/`, and each step has a log in `logs/`.

Job lists, with L = `../results/lib_table.tsv` and S the scratch folder:

- `awk -F'\t' 'NR>1 && $2=="adult"{print $1"\t"$7}' L > S/adult_jobs.tsv`
- `awk -F'\t' 'NR>1{print $1"\t"$7}' L > S/all_jobs.tsv`
- `awk -F'\t' 'NR>1 && $2=="adult"{print $1"|rnorm\t"$10"\t"$9; print $1"|norm\t"$9}' L > S/bw_jobs.txt`, then `sed -i 's/|/__/'`, then append the two pooled tracks (`pooled_ctrl` and `pooled_mut`, with the sdsc paths).

Steps:

1. `code/v_sec75.py`
2. `code/v_genes.py` (writes `genes.bed`), then `cut -f1-4 genes.bed > genes4.bed`
3. `xargs -P 4 -L 1 bash code/v_bedcov.sh < adult_jobs.tsv`
4. `xargs -P 2 -L 1 python code/v_bigwig.py < bw_jobs.txt`, then `code/v_bigwig_summary.py`, `code/v_sec65e.py`
5. `code/v_genebody.py`, `code/v_genebody_perm.py`, `code/v_genebody_perm_strat.py`
6. `code/v_p99.py`, `code/v_win_withX.py`, `code/v_p99_upmask.py`. Run 1 used only autosomal windows: [results](results/v_p99_upmask_run1.tsv), [log](logs/v_p99_upmask_run1.log). Run 2 added the chrX variants and the geometric definition.
7. `code/v_tipping.py`
8. `code/v_heldout_beds.py`, then `bedtools merge`; `code/v_win_ids.py`, then `sort -k1,1 -k2,2n win_all_id.bed > win_all_id.sorted.bed`. The window-ID step first ran inline; saving and rerunning it gave byte-identical output ([log](logs/v_win_ids.log)).
9. `xargs -P 2 -L 1 bash code/v_wincov.sh < all_jobs.tsv`, then `code/v_heldout.py`, `code/v_young_perm.py`, `code/v_provenance.py`. The second runs added sets C and D and the stratified young test; the first-run logs are `logs/*_run1.log`.

`code/v_heldout_count.sh` was written but not used; it was replaced by `v_wincov.sh`.
