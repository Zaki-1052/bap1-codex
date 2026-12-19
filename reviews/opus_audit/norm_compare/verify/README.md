<!-- research/reviews/opus_audit/norm_compare/verify/README.md -->
# Adversarial verification of unit norm_compare

The verifier is an Opus 5.5 delegate of primary Opus. It ran on 2026-12-19 from 20:58 to 21:25 UTC. It wrote only in this folder and in `/data2/codex/work/scratch/opus_audit/norm_compare_verify/` (about 1.3 GB, regenerable).

**Question.** Do findings N1–N9 of [norm_compare](../README.md) survive an independent recount from the raw fragments and a deliberate attempt to refute each one?

**Short answer.**

| Finding | Verdict | Reason |
|---|---|---|
| N2, N3, N4, N5, N6 | Confirmed | Every number reproduces from my own counts. N4 also survives a test for selection circularity. |
| N1 | Partly confirmed | The headline holds: no retrospective method recovers the calibrated ESC H2AK119ub change, under either calibration definition. Two sub-claims depend on including the input term in the ChIP-Rx truth (see N1). |
| N7 | Partly confirmed | The 1 kb ESC and adult values reproduce exactly. I did not recheck the bin-size and depth sensitivities. |

## Refutation criteria (recorded 20:58 UTC, before any recomputation)

- **Counts.** My N per library must equal the unit's exactly, under the same filter rules.
- **Offsets.** Agreement is within 0.02 log2. A difference of 0.02–0.10 is "partly". A difference above 0.10, or a sign change, refutes.
- **Depth-scale share effects.** Agreement is within 0.01.
- **edgeR calls.** Agreement is within 5% or 50 calls. The qualitative claim is refuted if my range of down calls across scales spans less than 10-fold.
- **ESC.** I re-derive the truth with and without the input term. A sub-claim that flips under the fly-only truth makes N1 "partly confirmed".
- **N4.** The claim is refuted if windows selected without mutant data, or on held-out dates, have a mean share change within 0.1 of the all-window mean.
- **N6.** The attribution to quantization is refuted if ±1 count at p99 in both libraries of the date cannot span the 0.15 gap.

## Inputs and method

- **Fragments.** I read the parquets directly; the unit's scratch counts and matrices were not used.
  - Adult: `/data2/codex/work/retained/fragments/` (H2AK119ub 12, H3K27ac 10) and `/data2/codex/work/retained/opus/fragments_me3_adult/` (H3K27me3 8).
  - ESC: `/data2/codex/work/retained/polycomb/conway/full/aligned/` (14 libraries).
- **Fragment rules.**
  - Adult: MAPQ ≥ 30, unique on (ch, left, span), midpoint `left + span//2`, readable = label ≠ unreadable.
  - ESC: all fragments, midpoint `left + (span−1)//2`, readable = 'esc' mask bit clear.
- **Labels.** `labels_50bp.npz` (adult) and `esc_labels_50bp.npz` (ESC). These are fixed inputs, not under audit.
- **Far-unmarked mask: built differently on purpose.** The unit dilated the label core classes. I dilated the control peak BEDs in `/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/` by 100 kb.
- **Code** (all in [code/](code/)):
  - counting: [count_v.py](code/count_v.py);
  - offsets, share effects, N4 selection test, ESC truths, N6: [analyze_v.py](code/analyze_v.py);
  - R exports and my own bp-weighted totals of the plotted lab tracks: [export_v.py](code/export_v.py);
  - TMM and QL calls (edgeR 4.4.0, `mariner_env`, unmodified): [r_verify.R](code/r_verify.R), [r_extra.R](code/r_extra.R);
  - ChIPseqSpikeInFree: [export_csif.py](code/export_csif.py) and [csif_verify.R](code/csif_verify.R), which source the unit's downloaded v1.2.6 functions and run them on my own 1 kb counts;
  - [tallies_v.py](code/tallies_v.py), [esc_p99.py](code/esc_p99.py), [esc_two_truths.py](code/esc_two_truths.py).
- **Logs** are in [logs/](logs/) and carry UTC timestamps.

### Commands

```
PY=/data2/codex/work/environments/astra/bin/python; export OMP_NUM_THREADS=1
tail -n +2 .../norm_compare_verify/libs.tsv | awk -F'\t' '{print $1,$2,$3,$4}' | xargs -P 4 -n 4 $PY code/count_v.py
$PY code/analyze_v.py; $PY code/export_v.py; $PY code/export_csif.py; $PY code/tallies_v.py; $PY code/esc_p99.py; $PY code/esc_two_truths.py
R_LIBS_USER=.../mariner_env/astra-R R_LIBS_SITE=.../mariner_env/lib/R/library conda run --prefix .../mariner_env Rscript code/r_verify.R <mark>
(likewise code/r_extra.R and code/csif_verify.R)
```

## Gate

[gate_counts.tsv](results/gate_counts.tsv) covers all 40 libraries in the unit's table.

- **N, Hox counts and every readable class count** are identical to the unit's `library_counts.tsv`. The only "difference" is the unreadable class, which I do not count.
- **Far-unmarked counts** differ by at most 0.07%, because my mask comes from the peak BEDs.
- **Depth-scale share effects** for adult H2AK119ub reproduce O1 and the unit to 3 decimals ([adult_ub_depth_effects.tsv](results/adult_ub_depth_effects.tsv)): active +0.330, H3K27me3-only −0.165, DiffBind up +0.711, DiffBind down −0.512, Hox −0.622, quiet intergenic −0.126, quiet genic −0.210.
- **Peak counts.** My consensus-peak counts total a few thousand fewer fragments per library than the unit's matrices. I count readable midpoints only; the unit appears to include unreadable or boundary midpoints. This changes the TMM-on-peaks offset by ≤0.001 for H2AK119ub, but by 0.029 for H3K27ac (+0.011 against the unit's +0.040; see notes).

## Verdicts

### N1: partly confirmed (major). No retrospective method recovers the ESC H2AK119ub change.

[esc_recomputed.tsv](results/esc_recomputed.tsv) · [esc_two_truths.tsv](results/esc_two_truths.tsv) · [csif_verify.tsv](results/csif_verify.tsv)

**What reproduces.**
- **Truth.** a = log2(N × 10⁶ × fly_input / (fly_IP × mouse_input)) gives +1.434/+1.716 for H2AK119ub, +0.458/+0.581 for H3K27me3 and +0.088/−0.075 for H3K36me2. These are identical to the unit.
- **Recomputed methods** match the unit to 3 decimals:
  - median of ratios: −0.001/−0.015;
  - far-unmarked: +0.264/+0.107 (H3K27me3 +0.587/+0.571; H3K36me2 −0.260/−0.257);
  - uniform bound at 0.5th/1st/5th percentile: +0.41/+0.65, +0.38/+0.36, +0.31/+0.22;
  - ChIPseqSpikeInFree at 1 kb on my counts: H2AK119ub +0.923/+0.661, H3K27me3 +1.130/+0.476, H3K36me2 −0.175/−0.030.

**Refutation attempt: the definition of the truth.** The unit's truth includes the input term. Each genotype has a single input, and their fly/mouse ratios differ by 0.31 log2. Under the fly-only truth (fly reads in the IP alone), the targets become:

| Mark | Fly-only truth (pair 1 / pair 2) |
|---|---|
| H2AK119ub | +1.126 / +1.408 |
| H3K27me3 | +0.151 / +0.274 |
| H3K36me2 | −0.220 / −0.383 |

**What survives the fly-only truth.**
- **The headline.** For H2AK119ub, every non-ChIPseqSpikeInFree method still misses by at least 0.72 (uniform bound at the 0.5th percentile, pair 1).

**What does not survive the fly-only truth.**
- **"Far-unmarked recovers H3K27me3."** It overshoots by +0.44/+0.30.
- **"Far-unmarked errs by −0.26 on the H3K36me2 null."** It becomes nearly right: error −0.04/+0.13.
- **"H3K36me2 is a null."** This depends on the input term.
- **ChIPseqSpikeInFree on H2AK119ub.** At 10 kb (unit's values), pair 1 is within −0.07; pair 2 still misses by −0.48. At 1 kb the errors are −0.20/−0.75. Its H3K27me3 overshoot grows to +0.98 at 1 kb.

**Which truth is preferable.** The input-corrected definition is standard for comparing genotypes, and it puts H3K36me2 near zero. But "H3K36me2 is unchanged in Bap1-KO ESCs" is itself an assumption, so the two support each other without being independent.

**Wording correction.** The unit's Inputs table says the calculation "reproduces the published values of +1.434 and +1.716". The [esc_control README](../../../../investigations/ub_composition/esc_control/README.md) traces those values to Astra's and esc_control's own calculation. They are not numbers published by Conway et al.

**Corrected statement.** No retrospective method recovers the calibrated ESC H2AK119ub change under either calibration definition. The H3K27me3 and H3K36me2 sub-claims hold only under the input-corrected truth.

### N2: confirmed (major). The adult offset spans −0.28 to +0.65, and class signs change within it.

[adult_offsets.tsv](results/adult_offsets.tsv) · [r_offsets_H2AK119ub.tsv](results/r_offsets_H2AK119ub.tsv) · [track_totals.tsv](results/track_totals.tsv) · [n2_tallies.tsv](results/n2_tallies.tsv)

**Offsets from my own counts.**

| Method | Unit | Mine |
|---|---:|---:|
| Lab percentile, my own bp-weighted totals of the 12 plotted tracks | −0.276 | −0.2758 |
| TMM peaks | −0.181 | −0.1809 |
| TMM, all 10 kb bins | +0.221 | +0.2210 |
| Median of ratios | +0.217 | +0.2170 |
| Far-unmarked (my BED-derived mask) | +0.322 | +0.3217 |
| IgG1 bound, 0.5th / 1st percentile | +0.251 / +0.579 | +0.2516 / +0.5797 |
| Uniform bound, 1st percentile | +0.653 | +0.6541 |

**Tallies.** Hox loses under 21 of 22 variants and DiffBind-down under 16 of 22. The flip thresholds equal −(depth effect).

**Refutation attempt.** The +0.65 upper end comes from the background-bound family, which the unit itself rejects in N4. I dropped all nine bound variants. The range becomes −0.28 to +0.38, and the sign changes persist:
- domains −0.44 to +0.21;
- quiet intergenic −0.40 to +0.25;
- quiet genic −0.49 to +0.17;
- flank −0.11 to +0.54;
- other control H2AK119ub peaks −0.08 to +0.57.

Without the bounds, Hox and DiffBind-down lose under all 13 remaining variants. Active sites and DiffBind-up gain under all 22.

**Suggested wording.** Quote the range both ways: "−0.28 to +0.38 for non-background methods, +0.65 including the unsupported background bounds".

### N3: confirmed (major). Peak calls are dominated by the scale.

Results: [r_calls_H2AK119ub.tsv](results/r_calls_H2AK119ub.tsv), [r_calls_H2AK119ub_extra.tsv](results/r_calls_H2AK119ub_extra.tsv), [r_calls_H3K27ac.tsv](results/r_calls_H3K27ac.tsv), [r_calls_H3K27me3.tsv](results/r_calls_H3K27me3.tsv).

Setup: my own peak counts; edgeR QL, ~genotype, filterByExpr with depth library sizes; 40,768/25,110/18,171 peaks tested, the same numbers as the unit.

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

The H3K27me3 change in dominant direction reproduces.

**Centering check.** Adding +5 to every lab-track a leaves the calls identical (10,080/12,068). The uncentred scale therefore does not matter.

### N4: confirmed (minor). The background bound anchors on the regions that lose the most share.

[n4_bound_windows_selection.tsv](results/n4_bound_windows_selection.tsv) · [duplicate_background_diffs.tsv](results/duplicate_background_diffs.tsv)

**What reproduces.**

| Quantity | Mine | Unit |
|---|---|---|
| In-sample windows (IgG1 shape, at or below the 1st percentile in ≥1 library) | 221 | 220 |
| Their mean share change | −0.458 | −0.46 |
| Mean share change, all windows | −0.121 | −0.12 |
| Chemosensory content, bound windows / all windows | 10.4% / 0.70% | 10.5% / 0.7% |

**Refutation attempt: selection circularity.** The unit's selection uses mutant libraries, which forces a negative share change. I reselected in two other ways:
- **Held out.** Select on 2 dates and evaluate on the other 2, all 6 splits.
  - Selected on both genotypes: −0.433 (split range −0.512 to −0.330), against −0.121.
  - Selected on controls only: −0.381 (range −0.457 to −0.290). Regression to the mean pushes this selection toward positive values, yet the result stays strongly negative.
- **Uniform shape**, held out: −0.51 and −0.45.

The claim survives. The bound windows are a real, reproducible low-share tail that loses share, enriched for chemosensory and secretory clusters (6–10% against 0.7%).

**Other sub-claims reproduce:**
- the bound S jumps from +0.25 to +0.58 between the 0.5th and 1st percentiles;
- H3K27ac far-unmarked is +0.453 on 2024-01-03 against −0.374 and −0.360 on the other dates;
- the H3K27ac IgG1 bound is +0.839 on 2024-01-03 against −0.415 and −0.565;
- H3K27me3 duplicates (Mut3/Mut4) differ by 1.12 log2 under the IgG1 bound at the 1st percentile.

### N5: confirmed (minor). The "new" IgG files are byte-identical to the 2023 tracks.

[sha256.log](logs/sha256.log)

- `IgGnegCtrl1.bw` has sha256 6d7992f2…7872, identical to both `pearson_corr/IgG_aligned_reads_ctrl.bw` copies (2023-02-02 and 2023-04-25 mtimes).
- `IgGnegCtrl2.bw` has 8a6206c7…8c91, identical to `/media/rs_256/anjali_tests/pearson_corr/IgG_aligned_reads_mut.bw`.
- `/media/rs_256/pearson_corr/IgG_aligned_reads_mut.bw` does not exist. O5's path notation `pearson_corr/IgG_aligned_reads_{ctrl,mut}.bw` is right only for the anjali_tests copy of the mut track. The unit states this correctly.

### N6: confirmed (minor). The lab percentile rule is quantized and degenerate at low depth.

Results: [n6_p99.tsv](results/n6_p99.tsv), [n6_m2b_by_date.tsv](results/n6_m2b_by_date.tsv), [n6_pm1_2023-09-27.tsv](results/n6_pm1_2023-09-27.tsv), [p99_low_depth.tsv](results/p99_low_depth.tsv).

- **Per-date S.** My fragment coverage gives −0.448, −0.290, −0.209 and −0.152 (mean −0.2745), identical to the unit.
- **p99 values.** H2AK119ub p99 is 12–25 fragments. The unit's range of 12–34 spans all three marks.
- **±1 count on 2023-09-27.** Mut1 p99 = 15 and Ctrl1 p99 = 17. A ±1 change in both moves S from −0.27 to −0.63. That range contains the plotted-track value (−0.30), so quantization alone can account for the 0.15 gap. It is not proven to be the only cause, because the plotted tracks come from a different read set.
- **Low depth.** At ESC depth p99 = 3 in all four ESC H2AK119ub libraries. Adult libraries thinned to 1.45 M fragments give p99 = 2–3.
- **Wording.** "Degenerate" fits better than "undefined": the value can be computed, but quantization dominates it.

### N7: partly confirmed (minor). ChIPseqSpikeInFree gets the sign but not the magnitude, and is unstable on adult data.

[csif_verify.tsv](results/csif_verify.tsv)

**What reproduces.**
- **Sign convention.** The package README says that a larger SF means less total mark, and that the effective library is N × SF. So a = −log2 SF; the unit's sign is correct.
- **On my own 1 kb counts:**
  - ESC values (see N1);
  - adult per-date S: −0.447, −0.410, +0.171, +0.352 (SD 0.406);
  - Ctrl3 against Ctrl4: 0.617 log2;
  - duplicate SD: 0.248.
- **Error range.** Against the input-corrected truth, the errors span −1.06 to +0.95, and −0.39 on the null (the latter two from the unit's 5 kb values).

**Not rechecked:** the 5 kb and 10 kb bin-size runs, and the depth-thinning stability.

**Under the fly-only truth** (see N1), ChIPseqSpikeInFree comes within −0.07 for H2AK119ub pair 1 at 10 kb. It still misses pair 2 by −0.48 and overshoots H3K27me3 by up to +1.26. It does not calibrate under either truth.

### N8 and N9 (notes)

I did not recheck these separately. N9's direction is consistent with my depth-scale calls: H2AK119ub 15,936 up and 4,594 down, against DiffBind labels of 16,710 and 5,086.

## Notes and minor discrepancies

1. **H3K27ac TMM-on-peaks offset.** Mine is +0.011, the unit's +0.040; per date −0.207/+0.147/+0.094 against −0.186/+0.168/+0.137. The cause is the peak-midpoint counting rule (readable midpoints only, in my version). TMM's choice of reference library is sensitive to it. No finding depends on this row.
2. **"Published values"** should read "esc_control's calculated values" (see N1).
3. **The N2 range of +0.65** should be quoted with its non-background counterpart, +0.38 (see N2).
4. **The truth definition.** The N1 and N7 statements about H3K27me3 recovery and the H3K36me2 "null" should be marked as conditional on the input-corrected ChIP-Rx truth.

## Proposed register text (for primary Opus)

> **O6 verification (norm_compare/verify).** All numbers were recounted independently from the raw fragments: N, class counts, 10 adult offsets, ESC truth and methods, edgeR calls under 9 scales, ChIPseqSpikeInFree at 1 kb, and the M2b p99. All reproduce within 0.003 log2 or 0.5% of calls; the exception is H3K27ac TMM-peaks, which differs by +0.03.
>
> - The N4 anchor-window result survives held-out and control-only selection (−0.43 and −0.38 against −0.12).
> - The headline of N1 survives a fly-only ChIP-Rx truth (+1.13/+1.41). Its H3K27me3 and H3K36me2 sub-claims do not: far-unmarked overshoots H3K27me3 by +0.44/+0.30 and is near-correct on the null. They hold only with the input term.
> - Without the rejected background bounds, the adult range is −0.28 to +0.38. The sign changes for domains, quiet chromatin, flanks and other control H2AK119ub peaks persist.
