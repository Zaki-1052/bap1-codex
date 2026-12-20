# Review - Opus Audit - Code Main - Verify - Overview

Source file: research/reviews/opus_audit/code_main/verify/README.md
# Verification of unit code_main (adversarial re-check)

Delegate of primary Opus, closing audit, December 19, 2026, 19:58–20:30 UTC. I tried to refute each of the auditor's eight minor findings (CM-F1 to CM-F8) with my own code, and I recomputed ten of its key numbers. I changed no file outside this folder. Scratch: `/data2/codex/work/scratch/opus_audit/code_main_verify/` (unused; all outputs are small and live here).

## Bottom line

- **No finding was refuted.** Seven are confirmed: F1, F2, F3, F4, F5, F6 and F8. F7 is partly confirmed: the report's range is too narrow, but the auditor's replacement range is also too narrow.
- **Every key number I recomputed agrees** with the auditor to three decimals or better. The only exceptions are small definitional differences, noted below.
- **Two refinements to the auditor's account:**
  - **F1.** The uniform +0.03 shift in `ctrl_dev_ub` is mostly reproduced by halving the pseudocount on the half-depth files, and deduplication cannot account for it. "Precision, not bias" is true of which fragments were kept. `ctrl_dev` still carries a small depth-dependent offset. The small P12 effect shifts are not explained by the pseudocount and look like sampling noise.
  - **F7.** Assuming an equal background fraction b in both genotypes, the binding constraint is the mutant library's (b < 0.608), not the control-only 0.66. The contrast reaches +1.69, not +1.46.
- **Some audited files changed while I worked.** I did not see who made the changes; I saw modification times and new docstrings.
  - `p99_other_marks.py` gained a 1↔2 swap and float64 sums at 20:04 UTC, and its outputs were regenerated at 20:22.
  - `research/code/opus/bam_fragments.py` was rewritten with the fix at 20:29:53. Its docstring says the half-pair outputs will be kept in `work/retained/opus/fragments_halfpair_superseded/`. At 20:30 the half-pair files were still in `work/retained/opus/fragments/`.
  - All my F1 checks read those half-pair files as audited, between 20:00 and 20:25.
  - The other cited files (`temporal.py`, `level_strata.py`, `compartment_axis.py`, `composition.py`, `figure_main.py`, OPUS_REPORT) were unchanged since 10:03–14:32 UTC when I re-checked at 20:30. OPUS_REPORT line 109 still read −0.170 ([`logs/scope_and_state.log`](logs/scope_and_state.log)).
- **Outside this unit.** The 20:22 rerun also moved the H3K27ac date-paired offsets (−0.042/+0.345/+0.162 to −0.046/+0.341/+0.161; mean +0.155 to +0.152). This follows from the float64 fix, which belongs to another unit.

## Question

Do the eight minor findings of the code_main audit hold up under independent re-implementation? Are the auditor's key numbers right?

## Inputs (absolute paths, read only)

- **Audited code.**
  - `/data2/codex/research/code/opus/bam_fragments.py`
  - `/data2/codex/research/investigations/temporal_order/code/{temporal,level_strata,p12_by_date}.py`
  - `/data2/codex/research/investigations/ub_composition/code/{composition,compartment_axis,compartment_matched,figure_main,p99_other_marks,igg_background}.py`
- **Auditor's report and outputs.** `/data2/codex/research/reviews/opus_audit/code_main/` (README, `results/`, `code/bam_fragments_fixed.py`).
- **Half-pair fragment files (audited state).** `/data2/codex/work/retained/opus/fragments/*.parquet`
- **All-pair fragment files from other routes.**
  - P12 H3K27ac: `/data2/codex/work/retained/fragments/original/H3K27acEarly*.parquet`
  - P12 H3K27me3 and RING1B: `/data2/codex/work/retained/polycomb/bam_fragments/*.parquet`
  - **Scratch, not retained:** P12 H2AK119ub `/data2/codex/work/scratch/opus/other_assays/fragments/H2AK119ubEarly*.parquet`, and the auditor's rebuilt files `/data2/codex/work/scratch/opus_audit/code_main/fragments_fixed/*.parquet`. My F1 reruns depend on the first. The second was used only for the 2/32 spot check.
- **Adult fragments.**
  - H2AK119ub: `/data2/codex/work/retained/fragments/SRR*.parquet`
  - H3K27me3: `/data2/codex/work/retained/opus/fragments_me3_adult/SRR*.parquet`
- **BAMs.**
  - `/data2/rs_256/workdir/aligned.aug10/sorted/P12/sorted_H3K27acEarlyCtrl1_SRR37101517_aligned_reads.bam`
  - `/data2/rs_256/workdir/aligned.aug10/sorted/sorted_260810_index_2_Bap1Math1_adult_mut_RING1B_S10_aligned_reads.bam`
- **Labels and annotations.**
  - `/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz`
  - `/data2/codex/work/retained/contacts/pc1_bins.parquet`
  - `/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/{K27ac,K27me3,K4me3,ATAC}_ctrl.bed`
- **Plotted tracks.** `/data/rs_256/genomewide_plots/H3K27me3{ctrl,mut}{1-4}.bw`
- **Metadata.**
  - `/data2/codex/research/investigations/fragments/results/public_metadata.tsv`
  - `/data2/codex/research/investigations/ub_composition/other_assays/results/me3_identity.tsv`
- **Original outputs compared.**
  - `/data2/codex/research/investigations/temporal_order/results/{peak_counts.tsv.gz,libraries.tsv,heldout_summary.tsv,level_strata.tsv,element_effects.tsv.gz}`
  - `/data2/codex/research/investigations/ub_composition/results/{figure_panelD.tsv,counts_H2AK119ubLate.tsv,igg_class_shares.tsv,igg_background_sweep.tsv,p99_other_marks_offsets.tsv}`
  - `/data2/codex/research/investigations/ub_composition/results/superseded/p99_other_marks_offsets.float32_swapped.tsv`
  - `/data2/codex/research/investigations/ub_composition/compartment/matched_contrasts.tsv`
- **Report.** `/data2/codex/research/OPUS_REPORT.md`, lines 60 and 109.

## Findings

| ID | Verdict | My severity call | Corrected effect |
|---|---|---|---|
| F1 `bam_fragments.py` keeps half the pairs | confirmed | minor | as auditor; the ctrl_dev shift is reproduced mostly by the pseudocount |
| F2 H3K27me3 bigwigs 1↔2 swapped | confirmed | minor | per-date labels; after primary's float64 rerun +0.159 (2024-01-03), +0.379 (2024-07-25), +0.172; mean +0.236 |
| F3 `ctrl_dev` uses selection-date controls | confirmed | minor | as auditor; part of the "neither" shift may be pooling rather than selection (untested) |
| F4 `level_strata` ac not held out | confirmed | minor (register only) | −0.06 → −0.12 at decile 1 |
| F5 mean of logs vs ratio of sums | confirmed | minor (estimand wording) | as auditor, within 0.01 |
| F6 me3_only is bin-level | confirmed | minor (wording) | −0.001 → −0.014 |
| F7 IgG sweep range understated | partly confirmed | minor | upper end +1.69 at b = 0.607, binding bound 0.608 (mutant) |
| F8 −0.170 vs −0.172 | confirmed | minor | −0.172 |

### F1. `bam_fragments.py` keeps only pairs whose read 1 is the left mate — confirmed

**Code.** `/data2/codex/research/code/opus/bam_fragments.py`, in the 10:17 UTC version I audited (rewritten at 20:29), runs `samtools view -f 66`, then `awk '$9>0'`. The `-f 66` filter already returns one read-1 record per proper pair. The awk filter then drops every pair whose read 1 has TLEN < 0.

**BAM-level check (my code, `code/bam_tlen_halves.sh`).** On chr19 I split proper-pair read-1 records by TLEN sign.

| Library | TLEN > 0 | TLEN < 0 | TLEN = 0 | Opus parquet rows on chr19 |
|---|---:|---:|---:|---:|
| H3K27acEarlyCtrl1 | 208,331 | 208,136 | 0 | 208,331 (exact match) |
| RING1B_260810_2_mut | 318,835 | 318,231 | 0 | 318,835 (exact match) |

- The two halves have nearly identical profiles:
  - fragment-length classes: <120, 120–250 and >250 bp shares each agree within 0.3 percentage points;
  - MAPQ ≥ 30 fractions: 97.9% vs 97.9%, and 98.1% vs 98.1%;
  - pairs with identical mate positions: 5,822 vs 6,086, and 67,108 vs 66,286.
- Logs: [`logs/bam_tlen_halves_H3K27acEarlyCtrl1_chr19.log`](logs/bam_tlen_halves_H3K27acEarlyCtrl1_chr19.log), [`logs/bam_tlen_halves_RING1B_260810_2_mut_chr19.log`](logs/bam_tlen_halves_RING1B_260810_2_mut_chr19.log).
- **Denominator:** the randomness test covers 2 libraries on chr19 only.

**Kept fraction.**

| Libraries | Files | Whole-file Opus/all-pair row ratio | Reference files | Evidence |
|---|---:|---|---|---|
| P12 | 24/24 | 0.4973–0.5004 | other routes | [`results/parquet_chr19_counts.tsv`](results/parquet_chr19_counts.tsv) |
| P12 H3K27ac | 8/8 | 0.4995–0.5003 | Astra's `original/` | same table |
| RING1B | 8/8 | 0.5000–0.5022 | polycomb all-pair files, mapped by 100% containment of chr19 keys (next best ≤ 8.5%) | [`logs/small_checks.log`](logs/small_checks.log) |

**Multiset identity of the auditor's rebuilt files.** I checked 2 of the 32 directly (H2AK119ubEarlyMut4 and RING1B_260810_2_mut). Both multisets are equal and their MAPQ ≥ 30 counts are equal ([`logs/fixed_vs_reference_spot.log`](logs/fixed_vs_reference_spot.log)). For the other 30 libraries I did not test identity directly. My corrected numbers below come from other routes' all-pair files, and they reproduce the auditor's corrected numbers to four decimals.

**Consumers.**
- A grep of `research/` for readers of `retained/opus/fragments` finds only `temporal_order/code/temporal.py` and `ub_composition/code/compartment_axis.py`.
- `other_assays/` uses its own `bam_pairs.py` route and public files.
- `hox_snr_check.py` and `figure_polycomb.py` read only `other_assays` outputs.

**Effect, recomputed with my own counter.**
- The counter is `code/verify_temporal.py`, an interleaved-edge `searchsorted`. On the half files it reproduces the original P12 counts exactly: maximum difference 0 and identical readable totals for all 16 libraries.
- The all-pair inputs were Astra's `original/` (H3K27ac) and the other_assays scratch files (H2AK119ub).
- Sources: [`results/temporal/`](results/temporal/), [`logs/verify_temporal.log`](logs/verify_temporal.log), [`logs/verify_p12_by_date.log`](logs/verify_p12_by_date.log).

| Quantity | Original (mine) | Corrected (mine) | Auditor corrected |
|---|---:|---:|---:|
| P12 canonical ub / ac (mean of 36 splits) | +0.4571 / −0.4264 | +0.4504 / −0.4343 | +0.450 / −0.434 |
| ctrl_dev_ub canonical / neither | 0.4207 / 0.1322 | 0.4485 / 0.1606 | 0.449 / 0.161 |
| ctrl_dev_ac canonical / neither | 1.4382 / 0.8246 | 1.4487 / 0.8389 | 1.449 / 0.839 |
| Per date, canonical ub (2023-08-15 / 2024-12-06) | +0.4329 / +0.4879 | +0.4370 / +0.4696 | +0.437 / +0.470 |
| Per date, canonical ac | −0.4759 / −0.3868 | −0.4838 / −0.3946 | −0.484 / −0.395 |
| acDown_ubFlat ub, 2024-12-06 | −0.0088 | +0.0197 (sign change) | same |

**Matched contrasts, re-implemented.**
- My own annotation and weighting are in `code/verify_matched_fullpairs.py`; I did not import `compartment_axis.py`. Sources: [`results/matched_fullpairs_summary.tsv`](results/matched_fullpairs_summary.tsv), [`logs/verify_matched_fullpairs.log`](logs/verify_matched_fullpairs.log).
- RING1B domains minus quiet (all / A / B): half files give −0.4241 / −0.5946 / −0.1755, which reproduces the original exactly. All-pair files give −0.4152 / −0.5797 / −0.1725, which agrees with the auditor.
- P12 H3K27me3 domains minus quiet: −0.5369 → −0.5306.
- Sign counts are unchanged: RING1B 3/4 negative; me3 2/2 negative.

**Refinement: the ctrl_dev shift is a pseudocount effect.**
- The auditor proposed two causes and left them unseparated: deduplication at peaks, or the fixed 0.5 pseudocount at half depth.
- For H2AK119ub, the full/half ratio of peak sums equals the readable-total ratio within 0.3% (for example 1.9799 vs 1.9816), so deduplication cannot explain a +0.03 shift.
- Rerunning the half files with a 0.25 pseudocount on P12 libraries gives ctrl_dev_ub 0.462 / 0.165, against 0.449 / 0.161 from all pairs ([`results/pseudocount_ctrl_dev.tsv`](results/pseudocount_ctrl_dev.tsv), [`logs/pseudocount_ctrl_dev.log`](logs/pseudocount_ctrl_dev.log)).
- For `ctrl_dev`, the shift is therefore mostly the depth-dependent pseudocount, which makes it systematic rather than random. The 0.25 rerun overshoots slightly: 0.462 against 0.449 (canonical).
- The pseudocount does not explain the P12 genotype effects. With the half files and a 0.25 pseudocount, P12 canonical ub moves to +0.462, the wrong direction relative to the all-pair +0.450. P12 ac moves to −0.440 against −0.434. These ≤0.01 shifts are best treated as sampling noise from using a different half of the fragments.

**Severity: minor.**
- Quoted values move by ≤0.02.
- One near-zero group mean moves by more than 20%: ctrl_dev_ub "neither" goes from 0.132 to 0.161. The canonical-minus-neither difference is unchanged (0.289 vs 0.288).
- One unquoted per-date value crosses zero.

### F2. Plotted H3K27me3 bigwigs 1 and 2 are swapped — confirmed

**Independent method.** I used a different chromosome (chr18), 200 bp bins, full-span fragment pileup rather than midpoints, and correlations both raw and genotype-centred (`code/me3_track_identity_chr18.py`, [`results/me3_track_identity_chr18_best.tsv`](results/me3_track_identity_chr18_best.tsv), [`logs/me3_track_identity_chr18.log`](logs/me3_track_identity_chr18.log)).

| Track | Best library (log r) | Next best (log r) | Centred r, best vs next |
|---|---|---|---|
| ctrl1.bw | Ctrl2, 2024-07-25 (0.937) | 0.795 | 0.779 vs 0.078 |
| ctrl2.bw | Ctrl1, 2024-01-03 (0.934) | 0.779 | 0.767 vs 0.021 |
| mut1.bw | Mut2, 2024-07-25 (0.891) | 0.788 | 0.683 vs 0.042 |
| mut2.bw | Mut1, 2024-01-03 (0.932) | 0.763 | 0.794 vs 0.055 |

- Tracks 3 and 4 match their own numbers (log r 0.945–0.966; centred r 0.75–0.84).
- `mut1.bw` has the weakest raw best match (0.89), but its centred r is unambiguous.
- **Dates.** `other_assays/results/me3_identity.tsv` matches each public library to one lab library by input pair count, with exactly one candidate within 3%:
  - Ctrl1 (SRR37101551) is `240103_index_5_…ctrl_1` and Mut1 is `240103_index_6_…mut_1`;
  - Ctrl2 (SRR37101550) is `240725-index-9-…ctrl-1` and Mut2 is `240725-index-10-…mut-1`.

  The dates in the lab names agree with the public collection dates.
- **Offsets.** In the audited state (12:18 outputs, now in `results/superseded/*.float32_swapped.tsv`), the ctrl1/mut1 totals give log2(2644287616/2040253896) = +0.374, which belongs to 2024-07-25 and not 2024-01-03. The ctrl2/mut2 totals give +0.164, which belongs to 2024-01-03.
- **Primary's rerun.** The rerun at 20:22 UTC applied the swap and also float64 sums, a separate fix from another unit. It gives 2024-01-03 +0.159, 2024-07-25 +0.379, 2025-04-01 +0.172, mean +0.236 ([`ub_composition/logs/p99_other_marks_fixed.log`](../../../../investigations/ub_composition/logs/p99_other_marks_fixed.log)).
- **Consumers.** The only quote of the swapped per-date labels is `memory/hypotheses.md` line 577. Astra's `code/core/track_catalog.py` lists these tracks by number with "batch identity unverified". I did not trace whether any Astra analysis joins them to animals.

**Severity: minor.** Only the labels change; the pairing and the mean are unaffected.

### F3. `ctrl_dev` uses all adult controls, including the selection dates — confirmed

**Code.** `temporal.py` lines 117–120 average all adult controls.

**Recomputed values** ([`results/temporal/verify_temporal_summary.tsv`](results/temporal/verify_temporal_summary.tsv), [`results/estimators_summary.tsv`](results/estimators_summary.tsv)):

| Controls used | ac canonical / neither | ub canonical / neither |
|---|---:|---:|
| All (original) | 1.438 / 0.825 | 0.421 / 0.132 |
| Held-out dates only | 1.444 / 0.801 | 0.422 / 0.096 |
| Selection dates only | 1.462 / 0.824 | 0.402 / 0.125 |
| Held-out, with both F1 and F3 fixes | 1.454 / 0.816 | 0.450 / 0.125 |

All match the auditor.

**Suspicion, untested: the shift may be only partly selection.**
- For ub "neither", the all-controls value (0.132) lies outside the range between the selection-only value (0.125) and the held-out value (0.096).
- Selection-only and held-out averages weight the dates equally across the 36 splits, so their gap (0.029) estimates the selection effect.
- The all-controls mean draws on selection-date controls for only part of its weight, so selection alone would place it between those two values. Its position outside that range suggests that a pooling difference also contributes: the log of the mean of all six controls is not the same quantity as the log of the mean of two or three held-out controls.
- I did not run a check that separates pooling from selection. The held-out estimate is the clean one either way.

**Severity: minor.** The canonical-minus-neither contrast grows slightly (ub 0.29 → 0.33; ac 0.61 → 0.64). The 0.13 → 0.10 change exceeds 20% of a small number, but no interpretation changes.

### F4. `level_strata.py` H3K27ac column is not held out — confirmed

**Code.**
- `level_strata.py` line 23 stratifies on `E.ctrl_adult_ac_cpm`, the mean of all adult control libraries.
- Line 26 measures `ac_eff = E.adult_ac`, computed on all dates with the same controls.

**Values.**
- The saved `level_strata.tsv` decile means are −0.0615 (decile 1), −0.4147 (decile 9) and −0.3712 (decile 10) ([`logs/small_checks.log`](logs/small_checks.log)).
- Panel D in `figure_main.py` holds out the effect dates. My reimplementation reproduces it to 1.7e−16: −0.1203 → −0.3822 ([`results/estimators_panelD.tsv`](results/estimators_panelD.tsv)).
- The less negative not-held-out decile 1 is the direction regression to the mean predicts.
- The register (`hypotheses.md` line 550) still quotes "−0.06 to −0.41". OPUS_REPORT and the figure already use held-out values.

**Severity.** By the rubric's numeric rule this would count as major, because a quoted endpoint changes by a factor of 2. I rate it minor because the endpoint is near zero, the trend and interpretation are unchanged, and only the register entry is affected.

### F5. Mean of per-element log ratios vs ratio of sums — confirmed

My code is `code/verify_estimators.py`. Results: [`results/estimators_panelD.tsv`](results/estimators_panelD.tsv), [`results/estimators_summary.tsv`](results/estimators_summary.tsv).

| Quantity | Mean of logs (pc 0.5) | Ratio of sums, mine | Ratio of sums, auditor |
|---|---:|---:|---:|
| Panel D ub, decile 1 → 10 | +0.076 → +0.456 | +0.146 → +0.519 | +0.146 → +0.519 |
| Panel D ac, decile 1 → 10 | −0.120 → −0.382 | −0.008 → −0.276 | −0.011 → −0.274 |
| Canonical adult held-out ub / ac | — | +1.024 / −1.166 | +1.024 / −1.157 |
| P12 canonical ub / ac | — | +0.467 / −0.429 | +0.466 / −0.430 |
| P12 fraction of adult, ac | 32.9% | 36.8% | 37% |

- **Pseudocount sensitivity.** P12 canonical ac is −0.449 at pc 0.1 and −0.358 at pc 2, as the auditor states.
- My ratios of sums differ from the auditor's by up to 0.009, probably from the treatment of the pseudocount in the sums.
- **Severity: minor.** This is an estimand that should be named in the text, not a bug. Endpoints move more than 20%, but the trend and signs do not change.

### F6. `me3_only` and `bivalent` are bin-level classes — confirmed

**Code.** `composition.py` lines 129–131 assign classes per 50 bp bin.

**Values** (my sweep-based overlap code, `code/verify_me3_only_peaklevel.py`; [`results/me3_only_peaklevel_effects.tsv`](results/me3_only_peaklevel_effects.tsv), [`logs/verify_me3_only_peaklevel.log`](logs/verify_me3_only_peaklevel.log)):
- 1,707 of 15,091 control H3K27me3 peaks overlap an active peak.
- 5.282 Mb of the 41.373 Mb `me3_only` territory (12.77%) lies in those peaks. They hold 17.9% of control `me3_only` fragments.
- My counter reproduces the original `me3_only` and quiet counts exactly in all 12 libraries.
- With the peak-level definition:
  - the adult H2AK119ub `me3_only` effect is −0.1777 (bin-level −0.1646);
  - domains minus quiet is −0.0137 (bin-level −0.0006).

**Severity: minor (wording).** The docstring is ambiguous rather than wrong for a stated 50 bp partition.

### F7. Signal-pool range from the IgG-shape sweep — partly confirmed

OPUS_REPORT line 60 says "−0.57 to +0.44". The +0.44 is the b = 0.50 row of `igg_background_sweep.tsv`, and the table continues to +1.456 at b = 0.60. That part is confirmed.

The auditor's replacement ("bound b ≤ 0.66, up to about +1.46") is wrong in two ways ([`code/igg_sweep_bound.py`](code/igg_sweep_bound.py), [`results/igg_sweep_bound.tsv`](results/igg_sweep_bound.tsv), [`logs/igg_sweep_bound.log`](logs/igg_sweep_bound.log)):
- The 0.66 bound uses control shares only. With the same b in both genotypes, mutant quiet_inter signal becomes negative at b ≥ 0.6077, so the mutant bound is the binding one.
- +1.46 is an artefact of the 0.05 grid. On a fine grid the contrast reaches +1.687 at b = 0.607.

The `background_reference.log` line "check 3 … False" fails only at b = 0 (domains −0.165 vs quiet −0.162). It is cosmetic, as the auditor says.

**Corrected effect:** the admissible range under the equal-b IgG model runs to about +1.69. The conclusion ("unresolved") is unchanged. **Severity: minor.**

### F8. Numeric slip in OPUS_REPORT — confirmed

OPUS_REPORT line 109 (file time 14:32 UTC; re-read at 20:24) lists the 2024-07-25 lab-scale offset as −0.170. Both `verify_lab_scale.log` and primary's rerun of `p99_other_marks` give −0.172.

The auditor attributed the separate −0.297/−0.299 difference for 2023-09-27 to masking. After primary's float64 rerun, `p99_other_marks` gives −0.299, so that small difference was float32 summation. Either way it is within 0.002.

## Key numbers recomputed independently

| Key number (auditor) | Mine | Agrees |
|---|---|---|
| Opus/all-pair fraction, P12 H3K27ac, 0.4995–0.5003 | 0.49953–0.50029 (8/8) | yes |
| P12 canonical ub/ac, +0.457/−0.426 → +0.450/−0.434 | +0.4571/−0.4264 → +0.4504/−0.4343 | yes |
| ctrl_dev_ub canonical/neither, 0.421/0.132 → 0.449/0.161 | 0.4207/0.1322 → 0.4485/0.1606 | yes |
| ctrl_dev_ac all vs held-out, 1.438/0.825 vs 1.444/0.801 | 1.4382/0.8246 vs 1.4439/0.8012 | yes |
| RING1B matched all/A/B, −0.424/−0.595/−0.176 → −0.415/−0.580/−0.173 | −0.4241/−0.5946/−0.1755 → −0.4152/−0.5797/−0.1725 | yes |
| H3K27me3 swap, chr19 r 0.93–0.96 vs 0.80–0.84 | chr18 log r 0.89–0.94 vs ≤0.80; centred 0.68–0.79 vs ≤0.08 | same identities |
| H3K27me3 per-date offsets after correction, +0.164/+0.374/+0.171 | +0.164/+0.374 from audited totals; primary's float64 rerun gives +0.159/+0.379/+0.172 | yes for labels; values shift ≤0.005 from the float64 fix |
| Panel D ac decile 1 → 10, per-element vs ratio of sums | −0.120 → −0.382 vs −0.008 → −0.276 | within 0.003 |
| me3_only territory in mixed peaks, 5.29/41.37 Mb; domains minus quiet −0.014 vs −0.001 | 5.282/41.373 Mb; −0.0137 vs −0.0006 | yes |
| P12 per-date canonical values | identical to four decimals | yes |

## What I could not check

- **Multiset identity** of the auditor's rebuilt files for 30 of the 32 libraries. These were checked only indirectly, through matching downstream numbers.
- **`compartment_summary.py`** (the unmatched tables) with corrected fragments, and the zero-count-cell behaviour (CM-N3).
- **Number-based joins in Astra's analyses.** I did not check whether any Astra analysis joins the plotted H3K27me3 tracks to animals by number.
- **Notes N1 and N2**, which the task did not require. I did confirm that the PC1 table has no NaN on autosomes and 6,946 rows with `clean` = False.

## Proposed register entries for primary Opus

1. **Audit code_main verification.**
   - All eight findings stand. F7 holds only in part: the IgG-shape signal-pool contrast reaches about +1.69 at b = 0.607, which is the mutant bound. Neither "+0.44" nor "+1.46" bounds it.
   - F1's uniform +0.03 shift in `ctrl_dev_ub` is mostly the 0.5 pseudocount at half depth. A half-depth rerun with pseudocount 0.25 gives 0.462/0.165, against 0.449/0.161 from all pairs.
   - Combined F1 and F3 correction: "+1.44 vs +0.83; +0.42 vs +0.13" becomes **+1.45 vs +0.82; +0.45 vs +0.12**.
2. **H3K27me3 per-date offsets after primary's 20:22 rerun:** 2024-01-03 +0.159, 2024-07-25 +0.379, 2025-04-01 +0.172 (mean +0.236). Update `hypotheses.md` line 577.

## Rerun

Run from this folder with `P=/data2/codex/work/environments/astra/bin/python`.

```bash
bash code/bam_tlen_halves.sh <BAM> chr19
$P -B code/parquet_chr19_counts.py results/parquet_chr19_counts.tsv
$P -B code/verify_temporal.py results/temporal          # about 5 min
$P -B code/verify_p12_by_date.py results/p12             # writes results/p12_p12_full_counts.tsv.gz
$P -B code/pseudocount_ctrl_dev.py                       # needs the two outputs above
$P -B code/verify_estimators.py results/estimators
$P -B code/me3_track_identity_chr18.py results/me3_track_identity_chr18   # about 10 min
$P -B code/verify_me3_only_peaklevel.py results/me3_only_peaklevel
$P -B code/verify_matched_fullpairs.py results/matched_fullpairs
$P -B code/igg_sweep_bound.py
$P -B code/fixed_vs_reference_spot.py
$P -B code/small_checks.py                               # needs results/matched_fullpairs_libraries.tsv
```

Most logs record UTC times; the command lines are given here and in the first line of the longer logs.
