# Review - Opus Audit - Code Delegates 2 - Verify - Overview

Source file: research/reviews/opus_audit/code_delegates_2/verify/README.md
# Verification of audit unit code_delegates_2

Adversarial verifier for primary Opus. December 19, 2026, 19:56–20:15 UTC. I tried to refute each critical, major or minor finding in [../README.md](../README.md) and recomputed several of its key numbers with my own code. I wrote only in this folder and in `work/scratch/opus_audit/code_delegates_2_verify/`, which stayed empty. Every script, command and UTC-stamped log is under [code/](code/) and [logs/](logs/). Results are under [results/](results/).

## Short answer

| Finding | Auditor severity | Verdict | One line |
|---|---|---|---|
| CD2-1 four-date vs library interval, ESC "one-eighth" | major | **confirmed** | The library-level interval [−0.120, +0.120] reproduces from integer counts in both the primary and the blind tables. The four date contrasts agree more closely than replicate scatter predicts (lower-tail p = 0.015), so the 3-df interval is unusually narrow. The claim appears only in esc_control/README.md and hypotheses.md:549, not in OPUS_REPORT.md. |
| CD2-3 RING1B gains vs deletion call S2 | major | **partly confirmed** | Every number reproduces. The finding was correct when made, and it prompted primary to withdraw S2 at 19:58. The conflict has since resolved toward an underpowered DNA call. Two qualifications remain. The "equal scaled gains" compare nearly raw values (mut1, mut2) with a heavily rescaled one (mut3). The "separating losses" of mut1 and mut2 lie within the control-versus-control null. RING1B restated on the three 260810 pairs, per the PI's note: ub-up +0.42, ub-down −0.24, Hox −0.43, domains −0.08. |
| CD2-2 adult H3K27me3 "4/4 pairs", library interval crosses 0 | minor | **confirmed** | The alternative pairing gives 3/4 for both domain share and domains − quiet. Date-level and library-level intervals reproduce. The active∩ub-up contrast is 4/4 under both pairings. |
| CD2-5 `bam_fragments.py` keeps only TLEN>0 read-1 | minor | **confirmed** | On chr19 of one BAM, the parquet holds exactly the 94,305 TLEN>0 records; 93,751 TLEN<0 records are dropped. Effects on RING1B pairs ≤0.028 (≤0.039 with bivalent); means ≤0.010. Same defect as register U1/M1. |
| CD2-4 ESC input term, IP-fly-only values omitted | minor | **confirmed** | Input term +0.3077 on every KO/WT ratio. IP-fly-only H3K27me3 domains −0.431 and −0.081. The input term is part of the published ChIP-Rx method, so IP-only is a sensitivity analysis, not an equal alternative. |

CD2-6a and CD2-6b are notes and I did not try to refute them. I did not re-run the spike recount, the identity checks, route parity or the class×overlay cells (for example "H3K27me3-only∩ub-up +0.92/+0.91/+0.67").

## Inputs (read-only)

* `/data2/codex/research/investigations/ub_composition/results/library_shares.tsv` (primary adult H2AK119ub counts)
* `/data2/codex/research/investigations/ub_composition/verify/library_shares.tsv` (blind interval-arithmetic reimplementation, written before the original code was read)
* `/data2/codex/research/investigations/ub_composition/other_assays/results/{library_shares,class_overlay_counts,hox_regions,territory_shares}.tsv`
* `/data2/codex/work/retained/polycomb/bam_fragments/Ring1B{ctrl,mut}{1..4}.parquet` (full-pair files) and `/data2/codex/work/retained/opus/fragments/RING1B_*.parquet` (Opus's converter output)
* `/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz` (shared class labels; not independently rebuilt)
* `/data2/rs_256/workdir/aligned.aug10/sorted/sorted_260430_index_10_Bap1Math1_adult_mut_RING1B_S40_L002_aligned_reads.bam`
* `/data2/codex/research/investigations/polycomb/results/conway_ev_scales.tsv`, `/data2/codex/research/investigations/ub_composition/esc_control/results/pair_effects.tsv`, `/data2/codex/research/investigations/polycomb/conway_record.md`
* Deletion evidence (other units; modification times at reading in brackets): `reviews/opus_audit/settle_ctrl3/` (README 19:59:15, ring1b_dedup 19:58:15, cre_marker.tsv 16:14:45), `reviews/opus_audit/ring1b_propagation/results/` (deletion_retention_overdispersed.tsv 16:28:37, opus_pair_summary.tsv 16:27:28, genotype_axis_* 19:57–19:58), `reviews/opus_audit/genotype_sweep_chromatin/README.md` (19:57:09), register `reviews/opus_audit/README.md` rows S2, U1, M1.

## Checks and results

### CD2-1. Interval for adult H2AK119ub domains − quiet — confirmed

[v1_intervals.py](code/v1_intervals.py) → [v1_intervals.tsv](results/v1_intervals.tsv), [log](logs/v1_intervals.log). The first run failed because a module variable named `C` shadowed patsy's `C()` ([log](logs/v1_intervals_attempt1_failed_patsy_name_clash.log)). Per library, L = log2(n_me3_only / (n_quiet_inter + n_quiet_genic)) from integer counts, fitted with statsmodels.

| Model (12 libraries, 4 dates) | Estimate [95%] | df | Lower bound / ESC mean (−0.4395) |
|---|---|---:|---:|
| Date-level t (as reported) | −0.0006 [−0.0535, +0.0523] | 3 | 12% |
| Library OLS L ~ date + genotype (auditor) | +0.0001 [−0.1195, +0.1198] | 7 | 27% |
| Same, blind reimplementation counts | +0.0001 [−0.1197, +0.1199] | 7 | 27% |
| Pure-error GLS (within-date replicate variance only, SD 0.114) | +0.0001 [−0.183, +0.183] | 4 | 42% |
| Date-level t without Ctrl3 (Cre-positive control) | −0.028 [−0.117, +0.061] | 3 | 27% |
| Library OLS without Ctrl3 | −0.029 [−0.141, +0.083] | 6 | 32% |

* **Why the date interval is narrow.** Same-date control replicates differ by 0.220 and 0.218 in L; same-date mutants by 0.075 and 0.050. From that scatter, the 1-v-1 date contrasts should have SD about 0.16 and the 2-v-2 contrasts about 0.11. The four observed contrasts (+0.036, −0.042, +0.013, −0.010) have SD 0.033. A homogeneity test gives F = 0.046 on (3, 4) df, lower-tail p = 0.015 ([v4 log](logs/v4_esc_and_homogeneity.log), [table](results/v4_date_homogeneity.tsv)). The 3-df variance estimate is therefore probably too small by chance. The library-level interval is the more defensible basis for an exclusion statement. Even at date level, dropping Ctrl3 gives the same 27% bound.
* **What survives.** Every model with at least 2 df still excludes the full ESC contrast (−0.44).
* **The homogeneity test is post hoc.** I chose it after seeing the gap between date-level and library-level intervals.
* **No recorded covariate explains the gaps.** Within each date, sex, age and birth date are constant (public_metadata.tsv), so none of them explains the 0.22 control gaps.
* **Where the claim lives.** "One-eighth" appears only at `esc_control/README.md:11` and at `memory/hypotheses.md:549`. The proposed entry at `esc_control/README.md:115` says only that the date interval "excludes ESC-type differential depletion". That statement remains true; the fix there is to quote the wider interval. OPUS_REPORT.md contains neither the interval nor "eighth".
* **Severity.** Major by the rubric, because the reported bound more than doubles. It changes neither a direction nor a headline.

### CD2-2. Adult H3K27me3 domain loss — confirmed

Same script, plus [v5_me3_active_pairings.py](code/v5_me3_active_pairings.py) ([table](results/v5_me3_active_pairings.tsv), [log](logs/v5_me3_active_pairings.log)).

* **Domain share.** Date-level −0.249 [−0.365, −0.134] (2 df). Library-level −0.237 [−0.507, +0.032] (4 df). Pure-error GLS has only 2 df and gives [−0.82, +0.34].
* **Domains − quiet.** Date-level −0.320 [−0.632, −0.007]. Library-level −0.292 [−0.769, +0.185].
* **Pairing of the 2025-04-01 libraries** ([v1_me3_pairings.tsv](results/v1_me3_pairings.tsv)):
  * Reported pairing, domain share: −0.253, −0.294, −0.086, −0.316 (4/4 negative).
  * Alternative pairing, domain share: −0.253, −0.294, −0.444, +0.042 (3/4).
  * Domains − quiet, from the per-library values in the log: −0.293, −0.457, −0.009, −0.410 (4/4) under the reported pairing; −0.293, −0.457, −0.629, +0.210 (3/4) under the alternative.
* **Active sites.** Active∩ub-up minus active∩no-call is +0.769, +0.388, +0.884, +0.594 under the reported pairing and +0.769, +0.388, +0.455, +1.024 under the alternative. Both are 4/4, mean +0.659.
* **Note.** The library-level residual is dominated by the single Mut3–Mut4 disagreement (0.358 in domain share; same-date controls differ by 0.128). Register entry P3 notes that H3K27me3LateCtrl2 may be Cre-positive; I did not test it.
* **What is new.** The record had already corrected part of this. The 12:52 hypotheses entry states "three collection dates, not four independent pairs, and one pair is −0.01", and the 13:51 entry withdrew "clearly falls". New here are the pairing dependence of the raw domain share and the library-level interval crossing zero. Both bear on "robust to nulls" at `OPUS_REPORT.md:116`.

### CD2-3. RING1B per mutant and deletion call S2 — partly confirmed

[v2_ring1b_recount.py](code/v2_ring1b_recount.py) recounts all eight RING1B libraries from both fragment sets: MAPQ≥30, numpy-unique dedup on a packed key, midpoint bins. Outputs: [shares](results/v2_ring1b_shares.tsv), [mutant vs pooled and vs each control, plus control-vs-control nulls](results/v2_ring1b_pooled.tsv), [territory](results/v2_territory.tsv), [log](logs/v2_ring1b_recount.log). My shares match other_assays to the printed precision (for example Ring1Bctrl1 s_quiet 0.34522 vs 0.345217). The overlay territory 0.033878 confirms that ov_* territory counts unreadable bins in the numerator.

**Reproduced exactly** (mean over the three same-date controls [range]):

| Library | R_quiet | adj ub-up | adj Hox | adj ub-down | adj domains | raw domains |
|---|---:|---:|---:|---:|---:|---:|
| mut1 | 0.99 | +0.41 [+0.31, +0.50] | −0.27 | −0.14 | +0.03 | +0.01 |
| mut2 | 1.05 | +0.43 | −0.35 | −0.19 | −0.03 | +0.02 |
| mut3 | 0.55 | +0.41 | −0.65 | −0.39 | −0.25 | −0.93 |

* Raw ub-up enrichment: controls 3.25, 3.39, 3.03; mut1 3.90, mut2 4.12, mut3 2.61.
* Same-date control-vs-control |adj ub-up|: 0.093–0.191.
* Also checked in the source files, and as cited:
  * Cre insertion-site densities 1.74 / 1.59 / 1.24 against 0.76–0.95 (settle_ctrl3/cre_marker.tsv).
  * Overdispersed retention 0.28–2.06 and 0.26–3.37 (ring1b_propagation, "all" fragments; the deduplicated rows are wider still, 0.37–3.71 and 0.22–4.14).
  * BAM core reads 22 and 12 (settle_ctrl3/ring1b_bam_bap1_counts.tsv; PCR duplicates included).
  * Pairs 3+4 restatement: raw domains −0.57, raw Hox −0.93, adj ub-up +0.38, adj Hox −0.34 (opus_pair_summary.tsv).
* Mapping Ring1Bmut1/2/3 = 260810 index 2/4/6 is confirmed by other_assays/manifests/RING1B_adult_pairs.tsv and work/retained/opus/fragments/jobs2.txt.

**Status of the finding:**

1. **The finding was correct when made; the conflict has since resolved toward an underpowered DNA call.** settle_ctrl3/README.md ("Correction", 19:58 UTC) says this audit prompted the recheck. Primary then withdrew S2. The lab RING1B BAMs keep PCR duplicates unflagged. Deduplicated core/flank counts give a pooled mutant/control odds ratio of 0.67 (0.27–1.55), so the Bap1 genotype of any RING1B library cannot be determined from DNA in these data (ring1b_dedup_pair_odds.tsv). genotype_sweep_chromatin §5 independently finds every RING1B library unresolved after collapsing, and all four mutants Cre-carrying (chr8 marker above the same-run control in every pair). The PI's note is quoted in `memory/pi_notes.md:6`: "the ring1b from 260810 are good (3 control-mutant pairs) and can be used, ignore all the other ring1b data." The auditor's proposed fix, to request genotype records, is therefore already answered. A restatement from pairs 3 and 4 is not warranted as a correction.
2. **What the labels now rest on.** The PI record, plus a peak-level axis from another unit that I did not recompute: ring1b_propagation/results/genotype_axis_pair_correlations.tsv and genotype_axis_projection.tsv (mtime 19:57–19:58).
   * The axis is defined by the 260430 pair (p4).
   * The labelled 260810 contrasts correlate with it at 0.34 (p1), 0.28 (p2) and 0.20 (p3). Null contrasts give −0.08 to +0.01.
   * Each 260810 mutant library projects positive (0.29, 0.22, 0.11) and each control negative (−0.26, −0.26, −0.22).
   * This is the model-free evidence that the gains in mut1 and mut2 are mutant-like, and it favours the "underpowered deletion call" reading over "gains not Bap1-dependent".
3. **"Equal scaled gains" is model-dependent.** For mut1 and mut2, R_quiet ≈ 1, so adj ub-up is essentially raw: raw +0.27 and +0.35 against pooled controls. For mut3, R_quiet = 0.54 and the raw ub-up change is −0.31; its +0.42 exists only after uniform-background rescaling. The auditor's own CD2-6a shows RING1B adj ub-up ranging from +0.36 to +0.55 across background shapes and anchors. Within these class shares, the only model-free evidence is that mut1 and mut2 exceed all three controls in raw ub-up enrichment. That has p = 1/10 for two of five libraries, and the statistic was chosen after inspection.
4. **"Scaled losses separate" is within control noise for mut1 and mut2.** I scored each 260810 control against the other two (leave-one-out, pooled shares). That gives adj ub-up +0.15, −0.15 and +0.01; adj Hox −0.25, +0.33 and −0.12; adj ub-down −0.15, +0.14 and −0.01. Ring1Bctrl2 is unusually high in Hox, ub-down and domain shares.
   * The Hox and ub-down losses of mut1 and mut2 (−0.27/−0.35 and −0.14/−0.19) lie inside that range.
   * mut3's −0.65 and −0.39 lie outside it.
   * Only the ub-up gains of mut1 and mut2 (+0.41/+0.43) exceed the leave-one-out control null (|adj ub-up| ≤ 0.15). The pairwise control-control values quoted by the auditor are 0.09–0.19.
   * Why the losses are clear only in mut3 is unexplained. Its library enrichment is lower (R_quiet 0.54), and register U1 notes that between-pair RING1B variation tracks the within-pair library-complexity gap.

**Restatement on the PI's three 260810 pairs** ([v6_ring1b_260810_only.py](code/v6_ring1b_260810_only.py), [summary](results/v6_ring1b_260810_only.tsv), [by pair](results/v6_ring1b_by_pair.tsv), [log](logs/v6_ring1b_260810_only.log)). Labelled pairs, same algebra as snr_diagnostic.py.

| | adj ub-up | adj ub-down | adj Hox | adj domains | raw Hox | raw domains |
|---|---:|---:|---:|---:|---:|---:|
| Reported, all four pairs (reproduced) | +0.397 | −0.203 | −0.343 | −0.051 | −0.655 | −0.311 |
| 260810 pairs p1–p3 | +0.417 | −0.242 | −0.426 | −0.085 | −0.682 | −0.300 |

**Corrected statement.** RING1B gains at H2AK119ub-gained sites are present in all three 260810 mutants: raw in mut1 and mut2, rescaled in mut3. Losses at Hox and ub-down sites beyond control scatter appear only in mut3, for reasons not established.

* The DNA-based deletion call is withdrawn; from these data the genotype cannot be determined.
* The labels rest on the PI record and the peak-level axis above.
* The relevant restatement is on the three 260810 pairs, per the PI's note: ub-up +0.42, ub-down −0.24, Hox −0.43, domains −0.08. It is not pairs 3 and 4.
* Severity now: minor, for reporting per mutant and per date.

### CD2-5. Half-pair converter — confirmed

* **Code.** `research/code/opus/bam_fragments.py` runs `samtools view -f 66` (read 1 in a proper pair) and then awk `$9>0`.
* **Direct check** ([v3_tlen_sign_chr19.sh](code/v3_tlen_sign_chr19.sh), [log](logs/v3_tlen_sign_chr19.log)). In the 260430 index-10 RING1B BAM, chr19 has 94,305 read-1 records with TLEN>0, 93,751 with TLEN<0 and 0 with TLEN=0. The converted parquet has exactly 94,305 chr19 rows, so 49.85% are dropped.
* **Effect on RING1B** (v2; [v2_half_vs_full.tsv](results/v2_half_vs_full.tsv)). Rows are 50.0–50.2% of the full files; unique fragments 60–76%. Over the auditor's columns (quiet, me3_only, active, ov_up, ov_down, Hox), the largest pair-effect difference is 0.028 (p3, active). Including bivalent, the largest is 0.039 (p1). Mean differences are ≤0.010, for example ub-up +0.0706 (half) against +0.0605 (full).
* **Downstream use.** `compartment_axis.py:23` and `temporal.py:24` read these files. `temporal.py:121` applies its count threshold to adult libraries only, which come from full public files, so halving the P12 files does not change element inclusion. I saw no inclusion threshold in the counting step of `compartment_axis.py`, but I did not check its summarize step.
* **Overlap with other units.** Register entries U1 and M1 already report this defect. M1 reports corrected reruns for the finer strata the auditor left open: P12 canonical +0.450/−0.434, fractions 45%/33%, and RING1B and P12 matched cells ≤0.015. Those reruns are marked "verifier pending" in the register, and I did not verify them.

### CD2-4. ESC ChIP-Rx input term — confirmed

[v4_esc_and_homogeneity.py](code/v4_esc_and_homogeneity.py) ([terms](results/v4_esc_rx_terms.tsv), [domains](results/v4_esc_me3_domains.tsv), [rebuilt factors](results/v4_esc_rx_rebuilt.tsv)).

* **Factors.** All 14 rx factors rebuild from raw mouse and fly counts as 10⁶·fly(input)/[fly(IP)·mouse(input)] (max difference 2.7×10⁻¹⁵).
* **Input term.** log2[(fly/mouse)_KO input / (fly/mouse)_WT input] = +0.3077 for every mark and replicate, because both submissions use the same two inputs.
* **H3K27me3 domains.**

  | | rep1 | rep2 |
  |---|---:|---:|
  | Share change | −0.582 | −0.355 |
  | With input term | −0.123 | +0.227 |
  | IP fly only | −0.431 | −0.081 |

  The IP-fly-only values are already in esc_control `pair_effects.tsv` (column log2_fly).
* **Qualifications to the finding.**
  * Astra's `polycomb/conway_record.md` (lines 25 and 31) says the published ChIP-Rx scale includes the input mouse-to-fly ratio and uses one input per cell line. −0.12/+0.23 is therefore the published-method value, and IP-only is a sensitivity analysis. This rests on Astra's reading of the paper; I did not open the paper.
  * The WT H3K27me3 spike difference between submissions is 2.64-fold in raw fly reads (102,142 vs 38,689) and 2.86-fold per mouse read (0.0718 vs 0.0251). The KO differs 3.11-fold per mouse read.
  * The share fall exceeds the calibrated change on both scales, so the report's point stands. "Compatible with flat domains" holds for the published method and is weaker under IP-only (rep1 −0.43).

## Key numbers recomputed

| Number | Auditor | Mine | Agrees |
|---|---|---|---|
| H2AK119ub domains − quiet, date vs library level | −0.001 [−0.053, +0.052] vs 0.000 [−0.119, +0.120] | −0.0006 [−0.0535, +0.0523] vs +0.0001 [−0.1195, +0.1198] (blind counts [−0.1197, +0.1199]) | yes |
| Adult H3K27me3 domain share, date vs library | −0.249 [−0.365, −0.134] vs −0.237 [−0.507, +0.032] | identical to 3 decimals | yes |
| RING1B adj ub-up / Hox, mut1, mut2, mut3 vs controls | +0.41/−0.27, +0.43/−0.35, +0.41/−0.65 | +0.406/−0.274, +0.431/−0.350, +0.415/−0.652 (mean over controls); pooled-share reference +0.410/−0.298, +0.435/−0.375, +0.419/−0.676 | yes |
| ESC input term; IP-fly-only H3K27me3 domains | +0.308; −0.43/−0.08 | +0.3077; −0.4308/−0.0812 | yes |
| Half-file effect, max pair / mean (RING1B) | 0.028 / 0.011 (all assays) | 0.028 (same columns; 0.039 with bivalent) / 0.010 | yes (RING1B only) |
| Half-file row fraction | 0.497–0.502 | RING1B 0.500–0.502; chr19 BAM check 94,305/188,056 | yes |

Not recomputed: spike libraries (20/20), species counts (154), identity checks (114), route parity (0.0074).

**Independence limits.** My checks share upstream inputs with the auditor: the interval checks use the same count tables, and the RING1B recount uses the same 50 bp label array and fragment files. They test arithmetic, model choice and filters, not the class definitions. The half-file check covers RING1B only; the P12 libraries were not recounted.

## Proposed register text (for primary)

* CD2-1 confirmed (verifier). Library-level 95% interval for adult H2AK119ub domains − quiet [−0.12, +0.12]. The date-level [−0.053, +0.052] rests on unusually homogeneous date contrasts (F lower-tail p 0.015). Restate "one-eighth" as "about one-quarter" in esc_control/README.md:11 and :115 and hypotheses.md:549. The exclusion of an ESC-sized depletion stands.
* CD2-2 confirmed. Use "3/3 dates" and give both intervals.
* CD2-3 partly confirmed. Numbers reproduce. The finding prompted S2's withdrawal at 19:58, and the conflict has resolved toward an underpowered DNA call. The labels rest on the PI note and ring1b_propagation's peak-level genotype axis. Report RING1B on the three 260810 pairs (ub-up +0.42, ub-down −0.24, Hox −0.43, domains −0.08) and per mutant: gains in all three, losses beyond control scatter only in mut3 (unexplained). Do not restate from pairs 3+4.
* CD2-4 confirmed (minor). Add the IP-only sensitivity (−0.43/−0.08) and keep the published-method value as primary.
* CD2-5 confirmed. Duplicate of U1/M1; fix the converter.
