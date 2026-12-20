# Review - Opus Audit - Norm Compare - Verify - Overview

Source file: research/reviews/opus_audit/norm_compare/verify/README.md
# Adversarial verification of unit norm_compare

The verifier is an Opus 5.5 delegate of primary Opus. It ran on 2026-12-19 from 20:58 to 21:35 UTC. It wrote only in this folder and in `/data2/codex/work/scratch/opus_audit/norm_compare_verify/` (about 1.3 GB, regenerable).

**Question.** Do findings N1–N9 of [norm_compare](../README.md) survive an independent recount from the raw fragments and a deliberate attempt to refute each one?

**Short answer.**

- **N2, N3, N4, N5, N6: confirmed.** Every number checked reproduces from my own counts. N4 also survives a test for selection circularity.
- **N1: partly confirmed.**
  - *Headline confirmed:* no retrospective method recovers the calibrated ESC H2AK119ub change in both pairs. This holds under either calibration definition.
  - *Conditional sub-claims:* three depend on including the input term in the ChIP-Rx truth (far-unmarked recovers H3K27me3; far-unmarked errs on the H3K36me2 null; H3K36me2 is a null). A fourth, ChIPseqSpikeInFree's shortfall, shrinks to −0.07 for pair 1 at 10 kb under the fly-only truth.
- **N7: partly confirmed.**
  - *Reproduced:* the 1 kb and 5 kb ESC values, the 10 kb pair 1 value and the adult 1 kb values, all exactly.
  - *Not reproduced:* the 10 kb pair 2 H2AK119ub value. It moves from +0.93 to +0.58 when 6 of 231,395 blocks differ. That is new evidence for the instability N7 describes.
  - *Not rechecked:* the depth sensitivity.
- **N8, N9:** not checked separately.

## Refutation criteria (recorded 20:58 UTC, before any recomputation; verbatim)

- **Counts.** My own pass over the fragment parquets must give the unit's N per library exactly (same filter rules). A mismatch is a finding in itself.
- **Offsets.** A recomputed genotype offset S (log2, mean over dates) agrees if within 0.02. A difference of 0.02–0.10 means "partly confirmed". A difference above 0.10, or a different sign, refutes that number.
- **Class effects.** Depth-scale share effects agree if within 0.01.
- **edgeR calls.** Call counts agree if within 5% (or 50 calls) under the same design and scale. The qualitative claim (the range of down calls across scales spans more than an order of magnitude) is refuted only if my range is narrower than 10-fold.
- **ESC benchmark.** The truth is re-derived from `conway_ev_scales.tsv`, with and without the input term. A sub-claim of the form "method X does (not) recover" is refuted if it flips under the fly-only definition. Such a flip leads to "partly confirmed" for N1, not to a full refutation, unless the anchor-method headline flips too.
- **N4 bound windows.** The claim that the bound "anchors on windows losing most share" is refuted if windows selected on **control libraries only** (no mutant data in the selection) have a mean share change within 0.1 of the all-window mean.
- **N6.** The attribution "quantization" is refuted for the 0.15 per-date gap if ±1 count at p99 in both libraries cannot span it.

Two checks go beyond these pre-recorded criteria; both were added after the 20:58 record and before I saw their outcomes: the held-out-date selection in N4 and the ChIPseqSpikeInFree bin-size rerun.

## Inputs, independence and method

**Independent of the unit.**
- The counts are mine, read directly from the parquets:
  - adult H2AK119ub (12) and H3K27ac (10): `/data2/codex/work/retained/fragments/`;
  - adult H3K27me3 (8): `/data2/codex/work/retained/opus/fragments_me3_adult/`;
  - ESC (14): `/data2/codex/work/retained/polycomb/conway/full/aligned/`.
- The unit's scratch `counts/` and `matrices/` were not used, except where a comparison is explicitly labelled.
- **Fragment rules:**
  - adult: MAPQ ≥ 30, unique on (ch, left, span), midpoint `left + span//2`, readable = label ≠ unreadable;
  - ESC: all fragments, midpoint `left + (span−1)//2`, readable = 'esc' mask bit clear.
- **Implemented separately from the unit:**
  - the R scripts for TMM and QL calls (edgeR 4.4.0, `mariner_env`, unmodified);
  - the bp-weighted totals of the plotted lab tracks;
  - the bp-weighted IgG binning (the unit assigns each bin a single interval value).
- **The adult far-unmarked mask is built differently on purpose:** the control peak BEDs in `/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/`, dilated by 100 kb. The ESC mask uses the same label core classes as the unit, so its ESC far-unmarked counts are identical by construction.

**Shared with the unit (not independent):**
- the class label files `labels_50bp.npz` and `esc_labels_50bp.npz`;
- the consensus peak BEDs;
- the Hox region table;
- the lab mask;
- `conway_ev_scales.tsv`;
- the IgG bigWig;
- the ChIPseqSpikeInFree v1.2.6 source the unit downloaded (I sourced its functions and ran them on my own counts);
- the mapping of plotted track N to library by trailing digit (e.g. `H2AK119ubCtrl1.bw` ↔ `H2AK119ubLateCtrl1`).

**Code.** All of it is in [code/](code/):
- library list: [build_libs.py](code/build_libs.py);
- counting: [count_v.py](code/count_v.py);
- offsets, share effects, N4 selection test, ESC truths and N6: [analyze_v.py](code/analyze_v.py);
- R matrices and lab-track totals: [export_v.py](code/export_v.py);
- edgeR: [r_verify.R](code/r_verify.R), [r_extra.R](code/r_extra.R);
- peak-count rule check: [peak_rule_check.py](code/peak_rule_check.py), [tmm_allmid.R](code/tmm_allmid.R);
- ChIPseqSpikeInFree: [export_csif.py](code/export_csif.py), [csif_verify.R](code/csif_verify.R), [export_csif_bins.py](code/export_csif_bins.py), [csif_bins_verify.R](code/csif_bins_verify.R), [csif_turns_check.R](code/csif_turns_check.R);
- the rest: [tallies_v.py](code/tallies_v.py), [esc_p99.py](code/esc_p99.py), [esc_two_truths.py](code/esc_two_truths.py), [block_diff_check.py](code/block_diff_check.py).

**Logs** are in [logs/](logs/) and carry UTC timestamps.

### Commands (in order)

```
PY=/data2/codex/work/environments/astra/bin/python; export OMP_NUM_THREADS=1
export R_LIBS_USER=/data2/codex/work/environments/mariner_env/astra-R R_LIBS_SITE=/data2/codex/work/environments/mariner_env/lib/R/library; unset R_LIBS
RS="conda run --no-capture-output --prefix /data2/codex/work/environments/mariner_env Rscript"
$PY code/build_libs.py
tail -n +2 /data2/codex/work/scratch/opus_audit/norm_compare_verify/libs.tsv | awk -F'\t' '{print $1,$2,$3,$4}' | xargs -P 4 -n 4 $PY code/count_v.py
$PY code/analyze_v.py; $PY code/export_v.py
for m in H2AK119ub H3K27ac H3K27me3; do $RS code/r_verify.R $m; done
$PY code/export_csif.py; $RS code/csif_verify.R
$PY code/tallies_v.py; $RS code/r_extra.R; $PY code/esc_p99.py; $PY code/esc_two_truths.py
$PY code/peak_rule_check.py; $RS code/tmm_allmid.R
$PY code/export_csif_bins.py; $RS code/csif_bins_verify.R; $RS code/csif_turns_check.R; $PY code/block_diff_check.py
```

## Gate

[gate_counts.tsv](results/gate_counts.tsv) covers all 40 libraries in the unit's table.

- **N, Hox counts and every readable class count** are identical to the unit's `library_counts.tsv`. The only difference is the unreadable class, which I do not count.
- **Adult far-unmarked counts** differ by at most 0.07% (my BED-derived mask). ESC counts are identical.
- **Depth-scale share effects** for adult H2AK119ub reproduce O1 and the unit to 3 decimals ([adult_ub_depth_effects.tsv](results/adult_ub_depth_effects.tsv)): active +0.330, H3K27me3-only −0.165, DiffBind up +0.711, DiffBind down −0.512, Hox −0.622, quiet intergenic −0.126, quiet genic −0.210.
- **Peak counts** ([peak_count_rule_check.tsv](results/peak_count_rule_check.tsv)).
  - My counts in consensus peaks total 2,300–22,000 fewer fragments per library than the unit's matrices. I count readable midpoints only; the unit counts every kept midpoint inside the peak.
  - Recounting H3K27ac with all midpoints reproduces the unit's column sums exactly in all 10 libraries.

## Verdicts

### N1: partly confirmed (major). No retrospective method recovers the calibrated ESC change.

**Headline confirmed under both truths.** Results: [esc_recomputed.tsv](results/esc_recomputed.tsv), [esc_two_truths.tsv](results/esc_two_truths.tsv), [csif_verify.tsv](results/csif_verify.tsv), [csif_bins_verify.tsv](results/csif_bins_verify.tsv).

**What reproduces exactly.**
- **Truth.** a = log2(N × 10⁶ × fly_input / (fly_IP × mouse_input)) gives:
  - H2AK119ub +1.434/+1.716;
  - H3K27me3 +0.458/+0.581;
  - H3K36me2 +0.088/−0.075.
- **Methods recomputed on my counts:**
  - median of ratios −0.001/−0.015;
  - far-unmarked +0.264/+0.107 (H3K27me3 +0.587/+0.571; H3K36me2 −0.260/−0.257);
  - uniform bound at 0.5th/1st/5th percentile: +0.41/+0.65, +0.38/+0.36, +0.31/+0.22.
- **ChIPseqSpikeInFree on my counts:**

| Bin | H2AK119ub | H3K27me3 | H3K36me2 |
|---|---|---|---|
| 1 kb | +0.923/+0.661 | +1.130/+0.476 | −0.175/−0.030 |
| 5 kb | +1.022/+0.845 | +1.406/+0.915 | −0.297/−0.166 |
| 10 kb | +1.058/**+0.585** (unit +0.934) | +1.320/+0.748 | QC fail |

**Refutation attempt: the definition of the truth.** Each genotype has one input, and their fly/mouse ratios differ by 0.31 log2. Under the fly-only truth (fly reads in the IP alone), the targets become:

| Mark | Fly-only truth (pair 1 / pair 2) |
|---|---|
| H2AK119ub | +1.126 / +1.408 |
| H3K27me3 | +0.151 / +0.274 |
| H3K36me2 | −0.220 / −0.383 |

**Under the fly-only truth:**
- **The headline holds.**
  - Every H2AK119ub method other than ChIPseqSpikeInFree misses by at least 0.71 in each pair; the closest is the uniform bound at the 0.5th percentile, −0.715/−0.758.
  - ChIPseqSpikeInFree at 10 kb is within −0.07 for pair 1 but misses pair 2 by −0.47 (unit's value) or −0.82 (mine). At 1 kb it misses by −0.20/−0.75.
  - So no method recovers both pairs.
- **These sub-claims flip:**
  - "far-unmarked recovers H3K27me3": it overshoots by +0.44/+0.30;
  - "far-unmarked errs by −0.26 on the H3K36me2 null": the error becomes −0.04/+0.13;
  - "H3K36me2 is a null".
- **ChIPseqSpikeInFree on H3K27me3** overshoots by up to +1.26 (5 kb, pair 1).

**Which truth is preferable.** The input-corrected definition is the standard for comparing genotypes, and it puts H3K36me2 near zero. But "H3K36me2 is unchanged in Bap1-KO ESCs" is itself an assumption, so the two support each other without being independent evidence.

**Wording.** The unit's Inputs table says the calculation "reproduces the published values of +1.434 and +1.716". The [esc_control README](../../../../investigations/ub_composition/esc_control/README.md) traces those numbers to its own and Astra's calculation. I did not find them stated by Conway et al.; they are not shown to be published values.

**Corrected statement.** No retrospective method recovers the calibrated ESC H2AK119ub change in both pairs, under either the input-corrected or the fly-only ChIP-Rx definition. The H3K27me3 recovery by far-unmarked, and the H3K36me2 null behaviour, hold only under the input-corrected definition.

### N2: confirmed (major). The adult offset spans −0.28 to +0.65, and class signs change within it.

[adult_offsets.tsv](results/adult_offsets.tsv) · [r_offsets_H2AK119ub.tsv](results/r_offsets_H2AK119ub.tsv) · [track_totals.tsv](results/track_totals.tsv) · [n2_tallies.tsv](results/n2_tallies.tsv)

**Offsets recomputed from my own counts and track totals.**

| Method | Unit | Mine |
|---|---:|---:|
| Lab percentile, plotted tracks | −0.276 | −0.2758 |
| TMM peaks | −0.181 | −0.1809 |
| TMM, all 10 kb bins | +0.221 | +0.2210 |
| Median of ratios | +0.217 | +0.2170 |
| Far-unmarked | +0.322 | +0.3217 |
| IgG1 bound, 0.5th / 1st percentile | +0.251 / +0.579 | +0.2516 / +0.5797 |
| Uniform bound, 1st percentile | +0.653 | +0.6541 |

- The flip thresholds equal −(depth effect).
- Hox loses under 21 of 22 variants and DiffBind-down under 16 of 22. These tallies use my depth effects and the unit's 22 offsets; 10 of the 22 offsets were recomputed by me.

**Refutation attempt: dropping the background bounds.** The +0.65 upper end comes from the background-bound family, which the unit itself rejects in N4. Without the nine bound variants, the range is −0.28 to +0.38. The +0.38 upper end is the unit's M6b, which I did not recompute; my M6a is +0.32. Sign changes persist within that range:
- domains −0.44 to +0.21;
- quiet intergenic −0.40 to +0.25;
- quiet genic −0.49 to +0.17;
- flank −0.11 to +0.54;
- other control H2AK119ub peaks −0.08 to +0.57.

Without the bounds, Hox and DiffBind-down lose under all 13 remaining variants. Active sites and DiffBind-up gain under all 22.

**Suggested wording.** Quote both ranges: "−0.28 to +0.38 for non-background methods; +0.65 including the unsupported background bounds".

### N3: confirmed (major). Peak calls are dominated by the scale.

Results: [r_calls_H2AK119ub.tsv](results/r_calls_H2AK119ub.tsv), [r_calls_H2AK119ub_extra.tsv](results/r_calls_H2AK119ub_extra.tsv), [r_calls_H3K27ac.tsv](results/r_calls_H3K27ac.tsv), [r_calls_H3K27me3.tsv](results/r_calls_H3K27me3.tsv).

Setup: my own peak counts; edgeR QL, ~genotype, filterByExpr with depth library sizes; the same peaks tested (40,768/25,110/18,171). Every count is within 1% of the unit's.

| Mark | Scale | Unit (up / down) | Mine (up / down) |
|---|---|---|---|
| H2AK119ub | Depth | 15,940 / 4,609 | 15,936 / 4,594 |
| H2AK119ub | Lab tracks | 10,086 / 12,082 | 10,080 / 12,068 |
| H2AK119ub | Lab rule on fragments | 8,640 / 11,125 | 8,636 / 11,114 |
| H2AK119ub | Far-unmarked | 21,284 / 312 | 21,291 / 312 |
| H2AK119ub | IgG1 bound, 1st percentile | 31,009 / 104 | 31,029 / 103 |
| H2AK119ub | Uniform offset S = −1 | 1,425 / 33,147 | 1,423 / 33,146 |
| H2AK119ub | Uniform offset S = +0.6 | 32,819 / 101 | 32,827 / 101 |
| H3K27me3 | Depth | 1,993 / 3,366 | 1,995 / 3,385 |
| H3K27me3 | Lab tracks | 2,772 / 1,469 | 2,771 / 1,474 |
| H3K27ac | Depth | 4,438 / 6,474 | 4,423 / 6,449 |
| H3K27ac | Far-unmarked | 23 / 871 | 23 / 863 |

- The H3K27me3 change in dominant direction reproduces.
- **Centering check.** Adding +5 to every lab-track a leaves the calls identical (10,080/12,068). The uncentred scale therefore does not matter.

### N4: confirmed (minor). The background bound anchors on the regions that lose the most share.

[n4_bound_windows_selection.tsv](results/n4_bound_windows_selection.tsv) · [duplicate_background_diffs.tsv](results/duplicate_background_diffs.tsv) · [per_library_background_scales.tsv](results/per_library_background_scales.tsv)

**What reproduces.**

| Quantity | Mine | Unit |
|---|---|---|
| In-sample windows (IgG1 shape, at or below the 1st percentile in ≥1 library) | 221 | 220 |
| Their mean share change | −0.458 | −0.46 |
| Mean share change, all windows | −0.121 | −0.12 |
| Chemosensory content, bound windows / all windows | 10.4% / 0.70% | 10.5% / 0.7% |

**Refutation attempt: selection circularity.** The unit's selection uses mutant libraries, which forces a negative share change. I reselected:
- **Pre-recorded test** (control libraries only, all dates): −0.395, against −0.121.
- **Held out:** select on 2 dates and evaluate on the other 2, over all 6 splits.
  - Selected on both genotypes: −0.433 (split range −0.512 to −0.330).
  - Selected on controls only: −0.381 (range −0.457 to −0.290). Regression to the mean pushes this toward positive values, yet the result stays strongly negative.
- **Uniform shape, held out:** −0.51 and −0.45.

The bound windows are a real, reproducible low-share tail that loses share, and they are enriched for chemosensory and secretory clusters (6–10% against 0.7%).

**Other sub-claims reproduce:**
- the bound S jumps from +0.25 to +0.58 between the 0.5th and 1st percentiles;
- H3K27ac far-unmarked is +0.453 on 2024-01-03 against −0.374 and −0.360 on the other dates;
- the H3K27ac IgG1 bound at the 1st percentile is +0.839 against −0.415 and −0.565;
- H3K27me3 duplicates (Mut3/Mut4) differ by 1.12 log2 under the IgG1 bound at the 1st percentile.

### N5: confirmed (minor). The "new" IgG files are byte-identical to the 2023 tracks.

[sha256.log](logs/sha256.log)

- `IgGnegCtrl1.bw` has sha256 6d7992f2…7872, identical to `/media/rs_256/pearson_corr/IgG_aligned_reads_ctrl.bw` and `/media/rs_256/anjali_tests/pearson_corr/IgG_aligned_reads_ctrl.bw` (2023 mtimes).
- `IgGnegCtrl2.bw` has 8a6206c7…8c91, identical to `/media/rs_256/anjali_tests/pearson_corr/IgG_aligned_reads_mut.bw`.
- `/media/rs_256/pearson_corr/IgG_aligned_reads_mut.bw` does not exist. O5's `pearson_corr/IgG_aligned_reads_{ctrl,mut}.bw` notation is right for the mut track only under `anjali_tests`. The unit states this correctly.

### N6: confirmed (minor). The lab percentile rule is quantized and degenerate at low depth.

Results: [n6_p99.tsv](results/n6_p99.tsv), [n6_m2b_by_date.tsv](results/n6_m2b_by_date.tsv), [n6_pm1_first_pair.tsv](results/n6_pm1_first_pair.tsv), [p99_low_depth.tsv](results/p99_low_depth.tsv).

- **Per-date S.** My fragment coverage gives −0.448, −0.290, −0.209 and −0.152 (mean −0.2745), identical to the unit.
- **p99 values.**
  - H2AK119ub: 12–25 (mine).
  - H3K27ac and H3K27me3: 20–33 and 14–34, from the unit's `lab_percentile.tsv`. I did not recompute these, so "12–34 across marks" is taken from the unit's table.
- **±1 count on 2023-09-27.** Mut1 p99 = 15 and Ctrl1 p99 = 17. A ±1 change in both moves S over −0.27 to −0.63. That range contains the plotted-track value (−0.30), so quantization alone can account for the 0.15 gap. It is not shown to be the only cause, because the plotted tracks come from another read set.
- **Low depth.** At ESC depth p99 = 3 in all four ESC H2AK119ub libraries. Adult libraries thinned to 1.45 M fragments (one seed, no lab mask) give 2–3.
- **Wording.** "Degenerate" fits better than "undefined": the value can be computed, but quantization dominates it.

### N7: partly confirmed (minor). ChIPseqSpikeInFree is unstable and not calibrated.

Results: [csif_verify.tsv](results/csif_verify.tsv), [csif_bins_verify.tsv](results/csif_bins_verify.tsv), [csif_turns_check.tsv](results/csif_turns_check.tsv).

**What reproduces.**
- **Sign convention.** The package README says that a larger SF means less total mark, and that the effective library is N × SF. So a = −log2 SF; the unit's sign is correct.
- **On my counts:**
  - ESC at 1 and 5 kb, and pair 1 at 10 kb: exact;
  - adult per-date S at 1 kb: −0.447, −0.410, +0.171, +0.352 (SD 0.406);
  - Ctrl3 against Ctrl4: 0.617;
  - duplicate SD: 0.248.
- **Error ranges** against the input-corrected truth: −1.06 to +0.95, and −0.39 on the null.

**Discrepancy, and new evidence of instability.** At 10 kb, ESC H2AK119ub pair 2 gives +0.585 on my blocks against the unit's +0.934. The two inputs differ in only 6 of 231,395 blocks. All 6 have a mean readable fraction within 10⁻⁶ of the 0.5 cut-off, so they sit on a floating-point boundary ([block_diff_check.py](code/block_diff_check.py), [log](logs/block_diff_check.log)). The parsed cumulative curves differ by at most 9 × 10⁻⁶. Yet CalculateSF moves the KO rep2 first turning point from CPMW 0.35 to 0.55, and SLOPE changes from 0.679 to 0.624. The H3K36me2 10 kb pair 2 value (QC fail) also changes, from +0.092 to +0.215.

**Not rechecked:** depth sensitivity (+0.12 shift, seed range 0.15).

Under the fly-only truth the method still misses pair 2 and overshoots H3K27me3 (see N1).

### N8 and N9 (notes)

Not checked separately. My depth-scale calls (H2AK119ub 15,936 up, 4,594 down) are consistent with N9's agreement with the DiffBind labels (16,710 and 5,086).

## Notes and minor discrepancies

1. **H3K27ac TMM-on-peaks offset.**
   - Mine is +0.011 against the unit's +0.040, a gap of 0.029, above my 0.02 tolerance. Per date: −0.207/+0.147/+0.094 against −0.186/+0.168/+0.137.
   - **Cause, tested.** I recounted with all kept midpoints instead of readable ones only ([tmm_allmid.log](logs/tmm_allmid.log)). That gives −0.186/+0.168/+0.137 (mean +0.0397), the unit's value exactly.
   - The two rules differ only in whether a fragment whose midpoint falls on an unreadable 50 bp bin inside a peak is counted. TMM on H3K27ac peaks is sensitive to that choice by 0.03. No finding depends on this row.
2. **"Published values"** should read "esc_control's calculated values" (see N1).
3. **The +0.65 upper end of N2** should be quoted together with +0.38 for non-background methods (see N2).
4. **The truth definition.** N1 and N7 statements on H3K27me3 recovery and the H3K36me2 "null" should be marked as conditional on the input-corrected ChIP-Rx truth.
5. **The ChIPseqSpikeInFree 10 kb pair 2 value** (+0.93) is fragile: it falls to +0.58 under a negligible change in bin set. Do not quote it as a stable number.

## Proposed register text (for primary Opus)

> **O6 verification (norm_compare/verify).** All numbers were recounted independently from the raw fragments: N, class counts, 10 adult offsets, ESC truths and methods, edgeR calls under 9 scales, ChIPseqSpikeInFree at 1, 5 and 10 kb, and the M2b p99.
>
> - Offsets agree within 0.003 log2 and calls within 1%, with two exceptions. The H3K27ac TMM-on-peaks offset (+0.03) is explained by the peak-midpoint counting rule. ChIPseqSpikeInFree at 10 kb pair 2 moves 0.35 log2 when 6 of 231k blocks change.
> - The N4 anchor-window result survives held-out and control-only selection (−0.43 and −0.38 against −0.12).
> - The headline of N1 survives a fly-only ChIP-Rx truth (+1.13/+1.41) in both pairs. Its H3K27me3 and H3K36me2 sub-claims do not: far-unmarked overshoots H3K27me3 by +0.44/+0.30 and is near-correct on the null. They hold only with the input term.
> - Without the rejected background bounds, the adult range is −0.28 to +0.38. The sign changes for domains, quiet chromatin, flanks and other control H2AK119ub peaks persist.
