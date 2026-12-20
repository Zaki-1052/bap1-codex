# Review - Opus Audit - Fix Rerun - Overview

Source file: research/reviews/opus_audit/fix_rerun/README.md
# Fix and rerun: full-pair fragment files, held-out control changes and the affected Opus analyses

Delegate of primary Opus, closing audit, December 19, 2026, 20:24–21:20 UTC. This unit applies fixes that earlier audit units verified (register rows A2, U1, M1, D4) and reruns what depends on them. It comes after every audited outcome had been seen; it is a correction and sensitivity record, not a new test. I edited no report, register or handoff file. Proposed wording changes are listed below for primary Opus.

## Bottom line

- **All 32 lab-BAM fragment files now hold every proper pair.** They are the P12 H2AK119ub, H3K27ac and H3K27me3 libraries and the adult RING1B libraries.
  - The half-pair files are in `work/retained/opus/fragments_halfpair_superseded/`.
  - The old files hold 49.73–50.22% of the new rows.
  - In 32 of 32 libraries, the old rows equal exactly the new rows whose read 1 is the leftmost mate. Every old key is present in the new file, and each new file is byte-identical (md5) to the auditor's independent rebuild.
- **No conclusion changes.** No quoted number changes sign, and no unit-level sign count in a quoted cell changes. Changes in quoted numbers are at most 0.03 log2, except where the level_strata fix replaces a non-held-out estimate.
  - P12 share of the adult effect at canonical elements: H2AK119ub 46% → 45%, H3K27ac 33% → 33.5%.
  - P12 values: ub +0.457 → +0.450, ac −0.426 → −0.434.
- **Two estimator fixes are applied.**
  - `temporal.py`: the developmental change in controls now uses held-out-date adult controls. Canonical vs unchanged elements are H3K27ac +1.454 vs +0.816 and H2AK119ub +0.450 vs +0.125, against the quoted +1.44 vs +0.83 and +0.42 vs +0.13.
  - `level_strata.py`: the H3K27ac stratifier and H3K27ac change are now held out, and its H3K27ac-level rows now reproduce panel D exactly. The H3K27ac loss runs −0.12 → −0.42 (quoted −0.06 to −0.41), and the H2AK119ub gain +0.08 → +0.46 (quoted +0.06 to +0.44).
- **Everything built only from adult public libraries is unchanged, byte for byte.** That covers:
  - panel D (`figure_panelD.tsv`);
  - the main figure and the Polycomb figure (PNG bytes identical; the PDFs are identical once `/CreationDate` is removed);
  - summit profiles, the adult held-out effects and the adult compartment cells.

  The other_assays results, the Hox scaling check and the Polycomb figure data do not read `work/retained/opus/fragments/` at all; a scratch replay reproduced all 24 other_assays tables byte for byte.
- **RING1B on the three 260810 pairs only** (PI note):
  - matched domains minus quiet −0.422 [2/3 negative], against −0.415 [3/4] on all four pairs;
  - scaled DiffBind-up +0.417, DiffBind-down −0.242, Hox −0.426, against +0.397, −0.203 and −0.343;
  - full table below.

## Fixes applied

| File | Change | Finding |
|---|---|---|
| `research/code/opus/bam_fragments.py` | Keeps every read-1 record of a proper pair (`samtools view -f 66 -F 2304`, `RNEXT == "="`), with left = min(POS, PNEXT) − 1, span = \|TLEN\|, 0 < span < 65535, chr1–19. The first version kept only TLEN > 0. Output columns are the same (`ch, left, span, mapq`) plus `tlen_pos`. The header comment describes the fix and date. The code body is identical to the audited replacement `code_main/code/bam_fragments_fixed.py`; only line wrapping differs. | A2, U1, M1 (code_main F1) |
| `investigations/temporal_order/code/temporal.py` | `ctrl_dev_ub`/`ctrl_dev_ac` in `heldout_groups.tsv` and `heldout_summary.tsv` are computed inside the split loop from the adult controls of the held-out dates (`hu` for ub, `ha` for ac). The all-control version is kept only for the per-element full-data table `element_effects.tsv.gz`, where nothing is selected. | M1 (CM-F3) |
| `investigations/temporal_order/code/level_strata.py` | For each H3K27ac collection date, the level comes from that date's control libraries and the H3K27ac effect from the other H3K27ac dates, as in panel D. The stratifier is renamed `ctrl_ac_level_onedate`. The H2AK119ub-level rows are unchanged. | M1 (CM-F4) |
| `investigations/ub_composition/code/compartment_axis.py` | Docstring note only; the logic is unchanged. | — |

Diff against the committed versions (commits 35ef0c8 and 4e9ece6; HEAD e776d0d): [results/code_changes.patch](results/code_changes.patch). No other analysis logic was changed. The Cre-region relabelling proposed by `upstream/` (U1, ≤0.02) was **not** applied, because it changes the class definitions and was outside this assignment.

## Fragment regeneration and validation

- **Build.** [code/run_bam_fragments.sh](code/run_bam_fragments.sh) ran the fixed converter on the 32 BAMs listed in `work/retained/opus/fragments/jobs.txt` and `jobs2.txt`, two jobs at a time, into staging. Log: [logs/bam_fragments_fixed.log](logs/bam_fragments_fixed.log), 20:30–20:48 UTC, exit 0.
- **Preflight.** Before the build, all 32 BAMs passed `samtools quickcheck` ([logs/commands.log](logs/commands.log)).
- **Validation.** [code/validate_fragments.py](code/validate_fragments.py) produced [results/fragments_validation.tsv](results/fragments_validation.tsv) ([log](logs/validate_fragments.log)). All 32 libraries pass:
  - The old/new row ratio is 0.4973–0.5022, and the MAPQ≥30 ratio 0.4972–0.5019. In total, 213,516,694 old rows against 426,809,532 new rows.
  - The old rows equal the new `tlen_pos == 1` rows as a sorted multiset of (ch, left, span, mapq).
  - 100% of old (ch, left, span) keys are present in the new files.
  - The new md5 equals the md5 of `work/scratch/opus_audit/code_main/fragments_fixed/` in 32 of 32 libraries.
- **Swap.** No process held the old files open. Each old file was moved to `work/retained/opus/fragments_halfpair_superseded/`, which has a README, and the new file moved in directly after it. `jobs*.txt` stay in place. Checksums: [new](results/md5_fullpair_fragments.txt), [superseded](results/md5_halfpair_superseded_fragments.txt). Disk use: 2.1 GB new, 1.1 GB superseded.

## Reruns, in dependency order

Old versions of every overwritten result, log and figure were first copied, with `cp -n -p`, to a `superseded/` folder beside them, with the suffix `.halfpair`. The folders are:
- `temporal_order/results/superseded/` and `temporal_order/logs/superseded/`
- `ub_composition/compartment/superseded/`, which sits outside the `counts_*.tsv.gz` glob
- `ub_composition/results/superseded/`, `ub_composition/logs/superseded/` and `ub_composition/figures/superseded/`

The driver is [code/run_reruns.sh](code/run_reruns.sh). Each step writes a log with a UTC start line, the command and a UTC exit line.

| Stage | Script (log) | Reads opus fragments or temporal outputs? | Outcome |
|---|---|---|---|
| temporal | `temporal.py` (`temporal_order/logs/temporal_v1.log`) | P12 ub and ac parquets | P12 columns and ctrl_dev change. Adult columns, `n` and groups are identical (guard). |
| | `p12_by_date.py` (`p12_by_date.log`) | temporal outputs | P12 per-date values change by ≤0.028. One unquoted sign change: acDown_ubFlat ub on 2024-12-06, −0.009 → +0.020. |
| | `level_strata.py` (`level_strata.log`) | temporal outputs | Held-out H3K27ac rows equal panel D exactly (guard). |
| | `summit_profiles.py` (`summit_profiles.log`) | `libraries.tsv`, adult rows only | Identical. Zone table byte-identical; profile content identical, only the gzip header differs. |
| compartment | `compartment_axis.py` me3, ring1b, ub, ac (`compartment_{m}.log`) | P12 and RING1B parquets | Adult rows of counts_ub and counts_ac identical; `territory_bins.tsv` byte-identical. k4 and me1 were not rerun (adult public only). |
| | `compartment_summary.py`, `compartment_matched.py` | counts | Over 144 unmatched P12/RING1B cells: max change 0.029, 5 n_neg changes, none in a quoted cell (below). Over 64 matched P12/RING1B cells: max change 0.0149, no n_neg change. Adult public cells identical. |
| figures | `figure_main.py` (`ub_composition/logs/figure_main.log`, new) | panel D reads temporal outputs (adult columns only); panel C reads adult matched cells | `figure_panelD.tsv` byte-identical; PNG byte-identical. |
| | `hox_snr_check.py`, `figure_polycomb.py` | no: other_assays results only | Data tables byte-identical; PNG byte-identical. |
| checks | `code_main/code/temporal_audit.py` (read-only reuse) on the new counts ([log](logs/temporal_audit_newcounts.log)) | — | Reproduces p12 and adult columns exactly. Its `ctrl_dev_*_heldout_ctrls` equal the fixed `temporal.py` in all 5 groups. |
| | [ring1b_260810.py](code/ring1b_260810.py) ([log](logs/ring1b_260810.log)) | compartment counts, other_assays results | With all units it reproduces both matched tables (128/128 cells, max diff 1e-16). |
| | [compare_outputs.py](code/compare_outputs.py) ([log](logs/compare_outputs.log)) | — | 38 regression guards, 0 failures. Writes [number_changes.tsv](number_changes.tsv) and the `results/*_compare.tsv` tables. |

**other_assays was not rerun in place.** Its manifests point at full-pair files: `work/retained/polycomb/...`, `work/scratch/opus/other_assays/fragments/` and the BAMs read through a read-1 route without the TLEN filter. None points at `work/retained/opus/fragments/`. A grep of its code, `hox_snr_check.py`, `figure_polycomb.py` and `figure_main.py` finds no reference. As a check, [code/replay_other_assays.sh](code/replay_other_assays.sh) replayed stages 4–10 of `run_all.sh` on a scratch copy (`work/scratch/opus_audit/fix_rerun/other_assays_replay/`). All 24 result tables were byte-identical to the in-place results ([log](logs/replay_other_assays.log)). `verify_me3_identity.py` was not replayed: it is an identity check, and the adult H3K27me3 scratch BAMs it would need are gone.

The five unquoted n_neg changes are:
- RING1B active, PC1 q2: 3/4 → 4/4;
- RING1B quiet, q0: 0/4 → 1/4;
- RING1B quiet >500 kb: 0/4 → 1/4;
- RING1B quiet >500 kb in A: 1/4 → 2/4;
- P12 ub quiet 20–100 kb, mid: 2/2 → 1/2.

[Table](results/compartment_summary_compare.tsv).

## Quoted numbers: old and new

[number_changes.tsv](number_changes.tsv) has 52 rows, each with the quoted text, the source document, the reason for any change, the evidence file and, for RING1B, the value on the three 260810 pairs. The main changes:

| Quantity | Quoted | Old | New |
|---|---|---:|---:|
| P12 ub gain at canonical elements, mean of 36 splits (range) | +0.46; 0.42–0.48 | +0.457 (+0.423 to +0.481) | +0.450 (+0.419 to +0.471) |
| P12 ac loss at canonical elements (range) | −0.43; −0.38 to −0.45 | −0.426 (−0.451 to −0.384) | −0.434 (−0.458 to −0.392) |
| P12 fraction of held-out adult effect, ub / ac | 46% / 33% | 45.7% / 32.9% | 45.0% / 33.5% |
| ub-up/ac-flat at P12: ub; ac | +0.33; −0.09 | +0.328; −0.085 | +0.330; −0.080 |
| ac-down/ub-flat at P12: ub; ac | +0.14; −0.21 | +0.139; −0.213 | +0.145; −0.213 |
| P12 per date, canonical ub (2023-08-15 / 2024-12-06) | +0.43 / +0.49 | +0.433 / +0.488 | +0.437 / +0.470 |
| P12 per date, canonical ac | −0.48 / −0.39 | −0.476 / −0.387 | −0.484 / −0.395 |
| Control developmental change, ac, canonical / neither | +1.44 / +0.83 | +1.438 / +0.825 | +1.454 / +0.816 |
| Control developmental change, ub, canonical / neither | +0.42 / +0.13 | +0.421 / +0.132 | +0.450 / +0.125 |
| level_strata ac loss by control H3K27ac decile | −0.06 to −0.41 | −0.062 → −0.371 (min −0.415) | −0.120 → −0.382 (min −0.416) |
| level_strata ub gain by control H3K27ac decile | +0.06 to +0.44 | +0.064 → +0.436 | +0.076 → +0.456 |
| RING1B domains minus quiet, matched: all / A / B | −0.42 / −0.60 / −0.18 | −0.424 / −0.595 / −0.176 | −0.415 / −0.580 / −0.173 (3/4 each) |
| RING1B active minus quiet, matched | −0.50 (4/4) | −0.501 | −0.498 (4/4) |
| P12 H3K27me3 domains minus quiet, matched: all / A / B | −0.54 / −0.56 / −0.50 | −0.537 / −0.556 / −0.497 | −0.531 / −0.551 / −0.493 (2/2) |
| P12 ub domains minus quiet, matched | "weak" | −0.018 | −0.019 |

**The developmental change moves in two separate steps.**
- Full-pair P12 fragments alone shift `ctrl_dev` up by +0.01 to +0.03. With all adult controls the values become ac +1.449 / +0.839 and ub +0.449 / +0.161.
- Using held-out controls then lowers the value at unchanged elements, to ac +0.816 and ub +0.125.

For ub at unchanged elements the two steps nearly cancel (+0.132 → +0.161 → +0.125), so a net change of −0.007 hides two shifts of about 0.03 each. The canonical-minus-neither difference is +0.289 → +0.288 → +0.325 for ub and +0.613 → +0.610 → +0.638 for ac (old → fragments only → new), so the contrast keeps its direction and grows slightly with held-out controls.

**Unchanged, verified identical:**
- held-out adult canonical effects (+1.001; +0.830 to +1.133 and −1.298; −1.585 to −1.021) and the canonical n (3,647);
- panel D (+0.076 → +0.456; −0.120 → −0.382, min −0.416);
- level_strata by H2AK119ub level (+0.231 to +0.309);
- summit profiles (+0.249 / +0.417 / +0.479 / +0.379);
- adult H2AK119ub matched A/B (−0.148 / +0.212);
- Hox after scaling (−1.164, −0.881, −0.343, −0.271, −0.016);
- RING1B scaled values (−0.051, −0.343, −0.203, +0.397);
- P12 raw class shares from other_assays (ub-up +0.340, ub-down −0.136, Hox −0.445; P12 H3K27me3 quiet +0.197);
- Polycomb figure data (30 rows).

## RING1B: all four pairs vs the three 260810 pairs

Units are same-run pairs. The fourth pair is 260430. Sources: [compartment](results/ring1b_matched_all4_vs_260810.tsv) (full-pair rerun), [other_assays](results/ring1b_other_assays_all4_vs_260810.tsv) (full-pair route, unchanged by this fix) and [unmatched compartment tables](results/ring1b_summary_all4_vs_260810.tsv). Cells are mean [negative units / units].

| Quantity | All four pairs | Three 260810 pairs |
|---|---:|---:|
| Matched domains minus quiet, all | −0.415 [3/4] | −0.422 [2/3] |
| Matched domains minus quiet, A / B | −0.580 / −0.173 | −0.584 / −0.179 |
| Matched active minus quiet | −0.498 [4/4] | −0.448 [3/3] |
| Raw share: domains / active / quiet | −0.311 / −0.237 / +0.186 | −0.300 / −0.197 / +0.204 |
| Raw share: DiffBind up / down | +0.060 / −0.478 | +0.109 / −0.469 |
| Raw Hox | −0.655 [4/4] | −0.682 [3/3] |
| Scaled: domains / active | −0.051 / −0.007 | −0.085 / +0.021 |
| Scaled: DiffBind up / down | +0.397 [0/4] / −0.203 [4/4] | +0.417 [0/3] / −0.242 [3/3] |
| Scaled Hox | −0.343 [4/4] | −0.426 [3/3] |

The 260810-only scaled values reproduce D4 (+0.42, −0.24, −0.43). Restricting to 260810 changes no direction of a mean; the matched domain contrast keeps one positive unit (2/3 negative). The RING1B genotype caveat (S2: 260810 mutants 2 and 4 undeterminable after duplicate collapse) is unchanged by this rerun.

## Remaining caveats

- **Not done in this unit.**
  - The Cre-region relabelling (U1 action) is still open.
  - The quintile-weighting ranges (A2) and the D4 wording items were not recomputed.
  - other_assays was replayed in scratch, not rerun in place, so `other_assays/figures/class_shares.png` was neither regenerated nor inspected. Its input tables were byte-identical in the replay.
  - `verify_me3_identity.py` was not replayed.
  - Nothing was committed. The four code edits and all rerun outputs sit uncommitted in the working tree; HEAD moved to e776d0d during the run.
  - `research/manifests/retained_files.tsv` needs rows for `work/retained/opus/fragments/` (now 2.1 GB, full pairs) and `fragments_halfpair_superseded/` (1.1 GB). That manifest is outside my write scope.
- **Build log.** `temporal_order/logs/bam_fragments.log` now holds the full-pair build log. The half-pair build log is `logs/superseded/bam_fragments.log.halfpair`.

- **level_strata `dev_ac` under the H3K27ac stratifier.** It still uses all adult control H3K27ac libraries, including those of the level date. I left this as written (minimal change) and quantified it: [code](code/level_strata_devac_leak.py), [table](results/level_strata_devac_leak.tsv). With held-out controls, the lowest decile changes by +0.052 and every other decile by ≤0.016. The column is not quoted anywhere.
- **Audit scripts that describe the half-pair state now point at full-pair files.** About 30 scripts under `reviews/opus_audit/` name `work/retained/opus/fragments/`, for example `settle_ctrl3/`, `me3_matching/make_manifest.py`, `upstream/`, `code_main/` and `rederive_*`. They would now read the new files. To reproduce their recorded numbers, point them at `work/retained/opus/fragments_halfpair_superseded/`. `me3_matching/code/make_manifest.py` points its P12 inputs at this folder, so any P12 numbers that unit recorded were computed on half pairs (not rerun here).
- **Elements at P12.** P12 effects of individual elements correlate r = 0.84 (ub) and 0.93 (ac) between the half-pair and full-pair inputs ([table](results/element_effects_compare.tsv)). Any element-level use had extra noise before.
- **Estimators unchanged.** Panel D and the temporal effects remain per-element means with a 0.5 pseudocount (code_main F5).

## Proposed wording for primary Opus (not applied)

- **OPUS_REPORT.md finding 2.**
  - "the gain is 0.42–0.48 and the H3K27ac loss −0.38 to −0.45 across splits" → "0.42–0.47 and −0.39 to −0.46".
  - "(about 46% and 33%)" → "(about 45% and 33%)".
  - Findings table "46% / 33%" → "45% / 33%".
- **investigations/ub_composition/README.md, interpretation.** "RING1B −0.42, H3K27me3 −0.54 after matching" → "RING1B −0.42 (−0.42 on the three 260810 pairs), P12 H3K27me3 −0.53".
- **memory/hypotheses.md, O2.**
  - "ub +0.46 and ac −0.43 … 46% and 33%" → "+0.45 and −0.43 … 45% and 33%".
  - Per date: "+0.44/+0.47, −0.48/−0.39".
  - Flat groups: "ub +0.33 and ac −0.08", "ac −0.21 and ub +0.14" (ub +0.145; unchanged at two decimals).
  - Control development: "+1.45 log2 vs +0.82 … +0.45 vs +0.12 (held-out-date controls)" (unrounded +1.454 vs +0.816 and +0.450 vs +0.125).
  - All two-decimal proposals were rounded from the unrounded tables (`results/*_compare.tsv`).
- **memory/hypotheses.md, activity scaling (10:31).** "+0.06 … to +0.44 … (−0.06 to −0.41)" → "+0.08 to +0.46 … (−0.12 to −0.42)", now held out and identical to panel D.
- **memory/hypotheses.md, O3.**
  - "RING1B −0.60 in A, −0.18 in B, −0.42 overall" → "−0.58, −0.17, −0.42".
  - "P12 H3K27me3 −0.54 overall, −0.56 A, −0.50 B" → "−0.53, −0.55, −0.49".
- **REPRODUCE.md step 3.** Note that `bam_fragments.py` was fixed on December 19 to keep all proper pairs. The superseded half-pair files are in `work/retained/opus/fragments_halfpair_superseded/`.

## Figures

I rendered and inspected both PNGs after the rerun: `ub_composition/figures/ub_composition_main.png` and `polycomb_classes.png`. Neither shows clipping, overlapping labels or misplaced panels. Both are byte-identical to the pre-rerun versions, as expected, because every plotted value comes from adult public libraries or from other_assays.

## Rerun

```bash
FR=/data2/codex/research/reviews/opus_audit/fix_rerun; P=/data2/codex/work/environments/astra/bin/python
bash $FR/code/run_bam_fragments.sh $FR/results/jobs_all.txt /data2/codex/work/scratch/opus_audit/fix_rerun/fragments_staging
$P -B $FR/code/validate_fragments.py $FR/results/jobs_all.txt /data2/codex/work/retained/opus/fragments_halfpair_superseded \
   /data2/codex/work/retained/opus/fragments /data2/codex/work/scratch/opus_audit/code_main/fragments_fixed $FR/results/fragments_validation.tsv
bash $FR/code/run_reruns.sh all       # temporal -> compartment -> figures -> checks (temporal_audit, ring1b_260810, compare_outputs)
bash $FR/code/replay_other_assays.sh /data2/codex/work/scratch/opus_audit/fix_rerun/other_assays_replay   # needs a copy of other_assays code, manifests and counts
$P -B $FR/code/level_strata_devac_leak.py $FR/results/level_strata_devac_leak.tsv
```

- **Validation after the swap.** As first run, before the swap, the old directory argument was `work/retained/opus/fragments` and the new one the staging folder. After the swap, use the superseded folder as old and `fragments/` as new, as in the command above.
- **compare_outputs.py.** It compares in-place outputs with the `.halfpair` copies, so it is meaningful only while those copies exist.
- **Logs.** Every command that wrote or changed a file is in [logs/commands.log](logs/commands.log) with UTC times. Read-only inspection commands are summarized there in one retroactive entry.
- **Failed attempt.** The first `ring1b_260810.py` run failed with a UnicodeDecodeError: pandas does not infer gzip from `.tsv.gz.halfpair`. That log is kept as [logs/ring1b_260810_attempt1_failed.log](logs/ring1b_260810_attempt1_failed.log). Both comparison scripts now pass `compression="gzip"`.
