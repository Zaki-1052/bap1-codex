# Review - Opus Audit - Fix Rerun - Verify - Overview

Source file: research/reviews/opus_audit/fix_rerun/verify/README.md
# Verification of the fix-and-rerun unit (full-pair fragments, held-out control changes)

Delegate of primary Opus. December 19, 2026, 21:21–21:55 UTC. This unit checks [the rerun](../README.md). It reads the rerun's outputs and writes only here and in `work/scratch/opus_audit/fix_rerun_verify/`. It changes no analysis, report or register file. Every command is in [commands.log](commands.log), with UTC times.

## Bottom line

All five checks pass, and none produced a mismatch.

- **Converter.** On two BAMs, the fixed `bam_fragments.py` matches an independent pysam route row for row. It keeps one record per proper pair, and its new/old row ratio is 2.000.
- **Held-out fixes.** Both exclude the selection dates. I reproduced the held-out and the all-controls values from my own counts.
- **Headline numbers.** All 228 recomputed comparisons fall within a tolerance of 0.002 that I fixed before computing. Peak counts and readable totals are identical.
- **Superseded copies.** Every overwritten non-code file has a `.halfpair` copy equal to its pre-rerun version in git.
- **Figures.** The rerun's figures render correctly and match their tables.

Four points qualify the rerun report:

1. **"Nothing was committed" is stale.** Another session committed the rerun as `f3e434e` at 21:22:16 UTC, with parent `e776d0d`. I used that commit as ground truth.
2. **The live figures are no longer the rerun's.** At 21:38–21:39 UTC another session changed `figure_main.py` and `figure_polycomb.py`. It regenerated both figures and `figure_polycomb_data.tsv`, which now splits panel C into the 260810 pairs and the 260430 pair.
   - **What differs from `f3e434e`.** At 21:45 UTC the full list of paths under `code/opus`, `investigations/temporal_order` and `investigations/ub_composition` that differ from `f3e434e` was: the two figure scripts; both figures (PNG and PDF); `logs/figure_main.log` and `logs/figure_polycomb.log`; `results/figure_polycomb_data.tsv`; and `ub_composition/README.md`, `REPRODUCE.md` and `other_assays/README.md`. All are uncommitted working-tree edits. The new `.preaudit` copies are untracked. See [results/changed_since_f3e434e.txt](results/changed_since_f3e434e.txt).
   - **What is still the rerun's.** Everything under `temporal_order/` (code, results, logs) and `ub_composition/compartment/`, plus `figure_panelD.tsv` and `hox_snr_check.tsv`.
   - **Where the rerun's figure versions are.** In `f3e434e` and as the `superseded/*.preaudit` copies; the md5s are in [results/check5_figures.tsv](results/check5_figures.tsv).
   - My figure check covers the rerun's versions, which I viewed at about 21:35. **I did not verify the newer live figures.**
3. **The md5 match with the auditor's rebuild is not an independent test.** The fixed converter has the same code body as the auditor's replacement. Check 1 below is the independent test.
4. **Panel D equals the `level_strata` held-out H3K27ac rows by construction.** Averaging over the two H2AK119ub splits gives the all-date H2AK119ub effect; the bins and the H3K27ac effect are the same. They agree to 1e-12. Treat this as a consistency check, not a validation.

**Inputs I shared with the original.** My code is independent, but these inputs are the same:
- the fragment parquets;
- `labels_50bp.npz`, which defines the classes and readable bins;
- `pc1_bins.parquet`;
- `K27ac_ctrl.bed`;
- the GENCODE vM25 gene BED;
- `public_metadata.tsv`, for names, dates and accessions.

The definitions are also shared: MAPQ ≥ 30, unique (ch, left, span), midpoint = left + span // 2, a 0.5 offset, the `base_ok` ≥ 60 threshold, the split scheme and the class weights. An error in a shared input or definition would not show up here.

## Check 1. The fixed converter against the BAM

Code: [code/check1_converter.py](code/check1_converter.py). Results: [results/check1_H2AK119ubEarlyMut4.tsv](results/check1_H2AK119ubEarlyMut4.tsv) and [results/check1_RING1B_260430_9_ctrl.tsv](results/check1_RING1B_260430_9_ctrl.tsv). Logs: `logs/check1_*.log`.

pysam reads every primary record on chr1–19 and pairs the mates by QNAME within each chromosome. It does not use the converter's samtools | awk route. A separate `samtools view -c -f 66 -F 2304` gives the count per chromosome.

| | P12 H2AK119ub Mut4 | RING1B 260430 ctrl (idx 9) |
|---|---:|---:|
| samtools read-1 proper-pair records | 6,722,356 | 6,587,891 |
| pysam read-1 / read-2 records | 6,722,356 / 6,722,356 | 6,587,891 / 6,587,891 |
| distinct QNAMEs among read-1 records | 6,722,356 | 6,587,891 |
| dropped: mate on another chromosome / TLEN 0 / span ≥ 65,535 | 0 / 0 / 0 | 0 / 0 / 0 |
| parquet rows | 6,722,356 | 6,587,891 |
| parquet (left, span, mapq) = pysam read-1 route, all 19 chromosomes | yes | yes |
| parquet (left, span) = read-2 route, all 19 chromosomes | yes | yes |
| left = min(start1, start2) and span = max(end1, end2) − left (aligned coordinates, no TLEN) | 100% | 100% |
| read-1 MAPQ ≥ 30 vs pair-minimum MAPQ ≥ 30 | 6,352,017 = 6,352,017 | 6,046,788 = 6,046,788 |
| new / superseded rows | 1.99996 | 1.99967 |
| superseded rows = new rows with `tlen_pos == 1` (multiset, each chromosome) | yes | yes |

**How these rows support the claims.**
- *One record per pair.* The QNAMEs are unique and the read-2 route agrees, so no pair is counted twice.
- *Fragment definition.* The outer span from the two mates' aligned coordinates equals |TLEN| in every pair, including under `--dovetail`.
- *MAPQ claim.* The pair minimum can only be lower than or equal to the read-1 MAPQ, so equal MAPQ ≥ 30 counts mean the two sets are identical. The docstring claims this for all 32 libraries. I verified it on 9: the H2AK119ub BAM plus the eight RING1B libraries (check 1b), which include the RING1B BAM.
- *Why nothing was filtered.* Both BAMs were already filtered with `samtools view -f 3 -F 4 -F 8` (their `@PG` lines, [logs/pg_headers.log](logs/pg_headers.log)), so the converter's filters have nothing to remove.

**Comparison with the other RING1B route** ([code/check1b_polycomb_keys.py](code/check1b_polycomb_keys.py), [results/check1b_polycomb_keys.tsv](results/check1b_polycomb_keys.tsv)). I compared all eight new RING1B parquets with `work/retained/polycomb/bam_fragments/Ring1B*.parquet`. Those files were built by a different route and use pair-minimum MAPQ; other_assays reads them. In all eight libraries, the row counts, the MAPQ ≥ 30 counts and the set of unique MAPQ ≥ 30 (ch, left, span) keys are identical. Values that other_assays derived from them, such as the Hox scaling, therefore also hold for the new files (check 3).

## Check 2. The held-out fixes exclude the selection dates

**Code reading** ([patch](../results/code_changes.patch)).
- **`temporal.py`.** `dev_h` is computed inside the split loop as `dev_change("ub", hu)` and `dev_change("ac", ha)`. Here `hu` and `ha` are the adult dates not in `su` and `sa`. P12 controls come from other animals and are used whole. The all-controls `dev` remains only in `element_effects.tsv.gz`, where no element is selected.
- **`level_strata.py`.** For each H3K27ac date `dsel`, the level comes from that date's controls and the H3K27ac effect from `ac.date != dsel`. The H2AK119ub effect comes from the held-out ub dates, a separate assay.

**Executed assertions.** My reimplementation, [code/check3_temporal.py](code/check3_temporal.py), builds the library sets in every one of the 36 splits. It asserts that the selection libraries are disjoint from the held-out measurement libraries and from the adult controls used for the developmental change, and that every `level_strata` level date is disjoint from its effect dates. All assertions passed.

The library lists are in [results/recomputed/my_split_libraries.tsv](results/recomputed/my_split_libraries.tsv) and [my_level_libraries.tsv](results/recomputed/my_level_libraries.tsv). For example, with ub selected on 2023-09-27 and 2024-01-03 and ac on 2024-01-03:
- the H2AK119ub selection uses Ctrl1/2 and Mut1/2, and the developmental change uses adult Ctrl3–6;
- the H3K27ac selection uses Ctrl1 and Mut1, and the developmental change uses Ctrl2–5.

**Numbers from my own counts.** The "all controls" column reproduces the rerun's intermediate step, full-pair fragments without the held-out fix. The difference between the two columns shows what the fix changes.

| Control developmental change | Held-out (mine) | Reported (new) | All controls (mine) | Reported intermediate |
|---|---:|---:|---:|---:|
| H2AK119ub, canonical | +0.4502 | +0.450 | +0.4485 | +0.449 |
| H2AK119ub, neither | +0.1248 | +0.125 | +0.1606 | +0.161 |
| H3K27ac, canonical | +1.4543 | +1.454 | +1.4487 | +1.449 |
| H3K27ac, neither | +0.8155 | +0.816 | +0.8389 | +0.839 |

`level_strata`, by H3K27ac decile 1 → 10 (mine). The old rule is reproduced from the adult data, which did not change.

| Rule | H3K27ac change | H2AK119ub gain |
|---|---|---|
| Held out (new) | −0.120 → −0.382 (minimum −0.416 at decile 9) | +0.076 → +0.456 |
| Old (all controls) | −0.062 → −0.371 (minimum −0.415) | +0.064 → +0.436 |

Both rows match the reported values.

**Remaining minor points.**
- Under the H3K27ac stratifier, `dev_ac` still uses the level date's controls. The rerun reported this and left it unquoted.
- `base_ok`, a total count ≥ 60 per mark, uses all adult libraries, including held-out ones. This is a threshold on total counts and does not depend on genotype, so I do not count it as leakage.

## Check 3. Headline numbers recomputed from the parquets

Code: [check3_temporal.py](code/check3_temporal.py) and [check3_classes.py](code/check3_classes.py). Comparison: [compare_reported.py](code/compare_reported.py) and [results/compare_reported.tsv](results/compare_reported.tsv).

The recomputation reads neither `peak_counts.tsv.gz`, `counts_*.tsv.gz`, `territory_bins.tsv`, `hox_regions.tsv` nor any other_assays result. It assigns peaks with a point-to-interval lookup; the peaks were first verified to be non-overlapping. Distance strata use a single sorted edge array with a parity test.

The reported values are the tables committed in `f3e434e`, extracted with `git show` because the live polycomb table changed later. The tolerance of 0.002 was fixed beforehand. **All 228 comparisons pass.** The largest difference, 0.00045, comes from comparing my values with values quoted to three decimals. After the comparison I also checked my 38 × 19,105 peak counts and 38 readable totals against `peak_counts.tsv.gz` and `libraries.tsv`; both are identical.

| Quantity | Mine | Reported |
|---|---:|---:|
| P12 H2AK119ub at canonical elements, mean (range) over 36 splits | +0.4504 (+0.4189 to +0.4714) | +0.450 (+0.419 to +0.471) |
| P12 H3K27ac at canonical elements, mean (range) | −0.4343 (−0.4580 to −0.3917) | −0.434 (−0.458 to −0.392) |
| Canonical n (mean); `base_ok` elements | 3,647.17; 19,050 | 3,647.17; 19,050 |
| RING1B matched domains − quiet: all / A / B | −0.4152 / −0.5797 / −0.1725 (3/4 negative each) | −0.415 / −0.580 / −0.173 |
| … three 260810 pairs only | −0.4216 (2/3 negative) | −0.422 (2/3) |
| RING1B matched active − quiet: all / 260810 only | −0.4984 (4/4) / −0.4479 (3/3) | −0.498 / −0.448 |
| P12 H3K27me3 matched domains − quiet: all / A / B | −0.5306 / −0.5511 / −0.4934 (2/2) | −0.531 / −0.551 / −0.493 |
| Adult H2AK119ub matched A / B (unchanged data; checks the implementation) | −0.1479 / +0.2122 | −0.148 / +0.212 |
| RING1B Hox after signal-fraction scaling, from the **new opus** parquets: all 4 / 260810 | −0.3429 / −0.4255 | −0.343 / −0.426 |
| RING1B raw Hox share, log2 | −0.6554 | −0.655 |

Per-pair values for RING1B are in [my_matched_units.tsv](results/recomputed/my_matched_units.tsv) and [my_hox_scaled_ring1b.tsv](results/recomputed/my_hox_scaled_ring1b.tsv). The domains-minus-quiet values per pair are p1 +0.250, p2 −0.356, p3 −1.159 and p4 (260430) −0.396.

The Hox value of −0.343 was originally computed from the polycomb parquets. It now reproduces from the new opus parquets as well, to 1e-5. The difference comes from the 5-significant-digit rounding of `hox_snr_check.tsv`.

My Hox regions, rebuilt from GENCODE, are identical to `hox_regions.tsv`. My quiet territory share, 0.698570, matches `territory_shares.tsv`.

## Check 4. Superseded copies

Code: [check4_superseded.py](code/check4_superseded.py) ([table](results/check4_superseded.tsv), [added copies](results/check4_superseded_added.tsv)) and [check4_parquets.py](code/check4_parquets.py) ([table](results/check4_parquets.tsv)).

- **Overwritten files under `code/opus` and `investigations/`.** Git reports 35 paths modified in `f3e434e`.
  - The 31 non-code files each have `superseded/<name>.halfpair`. Its blob hash equals the parent-commit (`e776d0d`) version, and the copy is committed.
  - The 4 code files (`bam_fragments.py`, `temporal.py`, `level_strata.py`, `compartment_axis.py`) have git history as their only old copy, which is as the report says.
  - None is missing.
- **Copies of unchanged files.** The 38 added `.halfpair` files all equal the parent version of their live file. Seven are copies of files the rerun did not change: `summit_zone_effects.tsv`, `territory_bins.tsv`, both PNGs, `figure_panelD.tsv`, `figure_polycomb_data.tsv` and `hox_snr_check.tsv`.
- **Fragment parquets.** For all 32 superseded half-pair parquets:
  - the md5 matches the rerun's list;
  - the row count equals the count printed by the **original** half-pair build log (`logs/superseded/bam_fragments.log.halfpair`, 10:17–10:56 UTC);
  - the row count equals `n_opus` recorded earlier in `upstream/results/fragment_parity_libraries.tsv`;
  - the mtimes (10:17–10:56) were preserved by the move.

  All 32 new files match the rerun's md5 list. New/old ratios are 1.9914–2.0109.
- **Sweep for unlisted overwrites.** I ran `find -newermt '2026-12-19 20:24'` over `investigations/`, `code/opus` and `work/retained/opus` at about 21:25, excluding `superseded/` folders ([results/newer_files_sweep_2124.txt](results/newer_files_sweep_2124.txt)). It found 76 files:
  - 36 of the 43 research files are paths in the rerun commit: the 35 modified files and the new `figure_main.log`.
  - The other 7 were rewritten with bytes identical to the parent version: `summit_zone_effects.tsv`, `territory_bins.tsv`, both PNGs, `figure_panelD.tsv`, `figure_polycomb_data.tsv` and `hox_snr_check.tsv`.
  - The 33 work files are the 32 new parquets and the superseded-folder README.

  Nothing else was overwritten.

## Check 5. Figures

- **The rerun's files.** [code/check5_figures.py](code/check5_figures.py), [results/check5_figures.tsv](results/check5_figures.tsv) and [logs/check5_figures.log](logs/check5_figures.log) take the rerun's versions from git `f3e434e`.
  - Both PNGs, `figure_panelD.tsv` and `figure_polycomb_data.tsv` are byte-identical to their `.halfpair` copies (md5 `b48041c7…` main, `df62ddec…` polycomb).
  - With the `/CreationDate` lines removed, both PDFs are identical to their `.halfpair` copies.
  - All six files are identical to the `.preaudit` copies. Only `figure_panelD.tsv` is still identical to the live file.
- **Hard-coded text.** I searched both scripts for numbers the rerun could have changed. The only annotations are "~0.28" in panel A, "19,050 elements; level from 1 ac date, 3 splits" in panel D, and sample counts. The rerun does not affect "~0.28". My recount confirms `base_ok` = 19,050, and there are 3 H3K27ac dates.
- **Visual check.** I viewed both PNGs at about 21:35, before the 21:38 change.
  - Main figure, panel D: H2AK119ub runs from 0.08 to 0.46 and H3K27ac from −0.12 to −0.38, with its lowest point at decile 9. This matches `figure_panelD.tsv`.
  - Main figure, panel C: the matched A and B points sit at about −0.15 and +0.21, as in `matched_contrasts.tsv`.
  - Polycomb figure, panel C (RING1B): Hox ≈ −0.66, quiet ≈ +0.19 and domains ≈ −0.31, as in `figure_polycomb_data.tsv`.
  - Polycomb figure, panel E: P12 H3K27me3 quiet ≈ +0.20.
  - No clipping, overlapping labels or misplaced panels.
- **Not checked.** The live figures written at 21:38–21:39, which include the split RING1B panel, were not checked; see point 2 above.

## Not checked in this unit

"All five checks pass" covers only the items above. I did not recompute or verify:

- the rerun's 38 `compare_outputs.py` regression guards, apart from the overlap with check 3;
- the scratch replay of other_assays stages 4–10, which reported 24 byte-identical tables;
- the `p12_by_date.py` outputs: the P12 per-date values and the one unquoted sign change;
- the unmatched `compartment/summary.tsv` cells, the five changes in negative-unit counts and the 144-cell maximum change of 0.029;
- the scaled RING1B DiffBind-up and DiffBind-down values on the 260810 pairs (+0.417 and −0.242), the scaled domain and active values, and the raw class shares in `ring1b_other_assays_all4_vs_260810.tsv`. Only the Hox values were recomputed;
- the 32 parquets against the BAM, beyond the two BAMs in check 1 and the eight RING1B libraries in check 1b. The other 22 P12 libraries rest on the rerun's own validation, which is the multiset relation with the half-pair files and the md5 match with the auditor's rebuild of the same code;
- `summit_profiles.py` and the `level_strata` `dev_ac` leak quantification (`level_strata_devac_leak.py`);
- the rows of `number_changes.tsv` not listed in check 3;
- the wording proposals for primary Opus;
- the live figures and figure scripts changed at 21:38–21:39.

## Failed attempts (kept)

- [logs/check3_temporal_attempt1_failed.log](logs/check3_temporal_attempt1_failed.log). Counting and all disjointness assertions completed. The summary step then failed because `groupby.agg` included the string columns `ub_sel` and `ac_sel`. I dropped those columns and reran the post-count stage with `reuse`, which reloads the counts that attempt 1 had written.
- [logs/compare_reported_attempt1_failed.log](logs/compare_reported_attempt1_failed.log). The live `figure_polycomb_data.tsv` had been restructured by the 21:38 writer, so the panel C class index was duplicated. I switched all reported tables to the `f3e434e` versions and added a uniqueness assertion.

## Rerun

```bash
V=/data2/codex/research/reviews/opus_audit/fix_rerun/verify; P=/data2/codex/work/environments/astra/bin/python; S=/data2/codex/work/scratch/opus_audit/fix_rerun_verify
cd $V
$P -B code/check4_superseded.py results/check4_superseded.tsv        # needs research git with f3e434e
$P -B code/check4_parquets.py results/check4_parquets.tsv
$P -B code/check5_figures.py results/check5_figures.tsv       # needs f3e434e and the .halfpair/.preaudit copies
$P -B code/check1_converter.py <BAM> /data2/codex/work/retained/opus/fragments/<lib>.parquet \
      /data2/codex/work/retained/opus/fragments_halfpair_superseded/<lib>.parquet results/check1_<lib>.tsv
$P -B code/check1b_polycomb_keys.py results/check1b_polycomb_keys.tsv
$P -B code/check3_temporal.py $S/temporal          # ~7 min; add 'reuse' to skip recounting
$P -B code/check3_classes.py $S/classes            # ~5 min
# reported tables as committed in the rerun:
for f in <paths listed in commands.log>; do mkdir -p $S/reported_f3e434e/$(dirname $f); git -C /data2/codex/research show f3e434e:$f > $S/reported_f3e434e/$f; done
$P -B code/compare_reported.py $S results/compare_reported.tsv
```
