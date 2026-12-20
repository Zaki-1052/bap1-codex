# Review - Opus Audit - Code Delegates 1 - Overview

# Code audit of four delegate folders (code_delegates_1)

This is a line-by-line review, for primary Opus, of the delegate code behind O1–O3 in four folders:

- `investigations/ub_composition/specific/`
- `investigations/ub_composition/lab_trace/`
- `investigations/ub_composition/sensitivity/`
- `investigations/ub_composition/verify/`

The aim was to find bugs that could change a reported number. The work ran on December 19, 2026, 16:15–16:35 and 19:21–19:30 UTC. Each check first reproduces the original number, then changes one thing.

- Code, logs and tables are in this folder.
- Scratch is in `/data2/codex/work/scratch/opus_audit/code_delegates_1/`.
- Originals were not edited. Three Python bytecode caches were written by imports; see [Incidental writes](#incidental-writes-outside-this-folder-for-primary-to-clean-up).

## Bottom line

**No headline direction changes.**

**F1 is a reproduced defect that changes reported numbers materially (major).**
- The lab_trace "depth scale" divides fragment-bin coverage by fragment count. Coverage per fragment varies with fragment length, so this is not the share scale that the lab_trace README and OPUS_REPORT assume. The mutant/control bias is log2 +0.194 on 2023-09-27 and −0.108 on 2024-01-03.
- Corrected values:
  - gene-territory aggregate −0.01 becomes −0.04;
  - per-gene median −0.20 (68% negative) becomes −0.23 (70%);
  - H3K27me3 regions and quiet windows: −0.15 becomes −0.18;
  - date-1 per-date values change sign;
  - limma call counts on the depth scale rise by 4–43% (up) and 21–50% (down).
- After correction, the lab-scale and depth-scale results close with the lab offset to within 0.02 log2 on every date; uncorrected, the gap reaches 0.22.
- Within-library contrasts are unaffected.

**F4 is an outcome-conditioned filter that changes an interpretation (major).**
- In lab_trace, `strict5` quiet windows look "roughly flat at matched density" only because 444 windows near H2AK119ub peak sets were removed. Those sets were built from the same 12 libraries, and the removed windows gain +0.49 on held-out dates.
- Without that family of sets, matched quiet windows gain +0.10 to +0.13 in deciles 6–7. The quoted gap between H3K27me3 regions and quiet windows of matched density, −0.33 to −0.38, becomes −0.36 to −0.43. It was conservative.

**Minor issues.**
- F2: the offset prediction (0.273 versus 0.276) used the same per-fragment scale. On the share scale it is 0.24, with much tighter per-date agreement.
- F3: density matched per bin rather than per non-N base moves the gap to −0.31 to −0.35.
- F5: the sensitivity "outside any DiffBind peak" restriction shifts the distance gradient by 0.02–0.04.
- F6: null readable bp in `specific` changes density strata by ≤0.05.

**Clean.**
- Defining quiet on the outcome control libraries (F7): in-sample residual +0.001.
- Held-out dates in the T filter (F8): ≤0.005.
- Genotype and date maps, coordinate conversions and held-out separation all check out.
- Independent reproductions of the main specific and sensitivity numbers agree.

## Findings

Severity follows the brief:
- critical: changes a headline claim or its direction;
- major: changes a reported number materially (more than about 20%, or across zero) or an interpretation;
- minor: small numeric or wording error;
- note: no effect.

"Reproduced" means I reran the defect and measured its effect on a reported number.

### F1. lab_trace "depth" scale is coverage per fragment, not a share (major, reproduced)

**Location.** `lab_trace/code/region_stats.py` `load()` divides by `n_all` or `n_unique`, which are fragment counts. The resulting `region_matrix_*_depth_*.tsv.gz` files feed `heldout_density.py`, `density_match.py`, `density_match_A.py`, `tail_check.py`, `quiet_overlay_check.py` and `region_limma.R`.

**Defect.** `frag_coverage.py` adds each fragment to every 50 bp bin it overlaps. Coverage per fragment therefore rises with fragment length: readable coverage per unique fragment ranges 3.19–4.34 across the 12 libraries ([table](results/c2_coverage_per_fragment.tsv)).

The resulting mutant/control bias in log2:

| Date | Bias |
|---|---:|
| 2023-09-27 | +0.194 |
| 2024-01-03 | −0.108 |
| 2024-07-25 | +0.030 |
| 2025-05-14 | +0.004 |
| Mean | +0.030 |

The lab_trace README calls this the depth (share) scale and states "lab = share + offset". On that scale, rnorm minus depth minus offset leaves per-date residuals of up to 0.22. After dividing by readable coverage, the residual is ≤0.019 for every region set and fragment filter ([closure](results/c17_f1_closure.tsv), [log](logs/c17_f1_closure.log)).

**Fix tested.** Divide by each library's readable coverage total from `class_sums.tsv`.
- Code: [c2_region_stats_share.py](code/c2_region_stats_share.py) ([log](logs/c2_region_stats_share.log), [table](results/c2_region_stats_share.tsv)).
- limma rerun on the corrected matrices: [c6_make_share_matrices.py](code/c6_make_share_matrices.py), with an [unchanged copy of region_limma.R](code/c6_region_limma_copy.R) ([log](logs/c6_region_limma_share.log)). The rnorm rows reproduce the original exactly.

| Quantity | Original | Corrected |
|---|---|---|
| pcgenes, all fragments: median per-gene log2FC (fraction negative) | −0.199 (0.681) | −0.230 (0.704) |
| pcgenes, all: ratio of sums, mean of dates (6 v 6) | −0.002 (−0.014) | −0.036 (−0.037) |
| pcgenes, q30u: median (fraction negative); ratio of sums | −0.216 (0.690); −0.013 | −0.242 (0.713); −0.043 |
| pcgenes, q30u: ratio of sums per date | +0.137, −0.127, −0.009, −0.052 | −0.057, −0.019, −0.039, −0.056 |
| me3late, q30u: ratio of sums (per date) | −0.146 (+0.043, −0.318, −0.140, −0.170) | −0.176 (−0.151, −0.210, −0.170, −0.175) |
| me3ctrl, q30u: ratio of sums | −0.137 | −0.167 |
| quiet windows, q30u: ratio of sums (median) | −0.151 (−0.383) | −0.181 (−0.406) |
| limma `~genotype`, q30u, up / down: me3late | 868 / 3,517 | 1,241 / 5,292 |
| limma, me3ctrl | 962 / 3,439 | 1,295 / 5,001 |
| limma, pcgenes | 1,657 / 4,437 | 1,942 / 6,244 |
| limma, quiet windows | 784 / 2,714 | 813 / 3,279 |
| heldout_density, H3K27me3 minus quiet, any decile | see F3/F4 | unchanged within 0.01 ([C3](results/c3_heldout_density_summary.tsv)) |
| heldout_density, absolute change (e.g. strict quiet, deciles 4–6) | −0.19, −0.07, +0.04 | about 0.03 lower: −0.22, −0.10, +0.00 |

**Downstream use.**
- OPUS_REPORT lines 127–128 quote −0.15, −0.15, "−0.20 (68% negative)" and "−0.31 versus −0.01". The corrected values are −0.18, −0.18, −0.23 (70%) and −0.31 versus −0.04.
- The interpretation survives: the percentile scale roughly doubles the typical decrease (−0.48 against −0.23) and does not create it.
- The corrected region-level depth values agree with the class-level midpoint shares of about −0.16 in OPUS_REPORT line 18.
- The spread of ratio of sums across dates shrinks from 0.36 to 0.06, so most of the original date-to-date variation was this artifact.
- The limma counts appear only in the lab_trace README.

**Proposed correction.**
1. Normalize by readable coverage, using `class_sums.tsv` or readable midpoint counts.
2. Rerun `region_stats.py`, `region_limma.R`, `tail_check.py`, `density_match*.py`, `quiet_overlay_check.py` and `heldout_density.py`.
3. Update the lab_trace README tables and OPUS_REPORT lines 127–128.

### F2. The offset prediction "0.273 vs 0.276" uses the same per-fragment scale (minor, reproduced)

**Location.** `lab_trace/code/analyze_trace.py`, `offset_summary.tsv` and README bottom line 2. The z99 values used are per million fragments. The offset to be predicted is minus the log2 ratio of z99 to the readable total.

**Share-scale prediction** ([code](code/c11_offset_prediction.py), [log](logs/c11_offset_prediction.log)):

| Version | Per date | Mean | RMS residual |
|---|---|---:|---:|
| Share scale, all fragments | −0.280, −0.413, −0.130, −0.132 | −0.239 | 0.042 |
| Share scale, q30u | — | −0.245 | 0.039 |
| Original, per fragment | — | −0.273 | 0.11 |
| Observed | −0.299, −0.435, −0.170, −0.200 | −0.276 | — |

The close match of the original mean was partly coincidental. The README's "per-date agreement is loose" was mostly this scale. On the share scale the percentile rule tracks each date closely, which strengthens the mechanism.

**Proposed wording.** "The lab rule on readable-share coverage predicts a mutant scale-down of log2 0.24 (per date 0.28, 0.41, 0.13, 0.13); the tracks show 0.276 (0.30, 0.44, 0.17, 0.20)."

### F3. heldout_density matches density per bin, counting masked bins (minor, reproduced)

Quiet windows are 72.5% non-N on average; late H3K27me3 peaks are 94.6%. Matching on control density per non-N base gives the following ([code](code/c3_heldout_density_variants.py), [log](logs/c3_heldout_density_variants.log), [summary](results/c3_heldout_density_summary.tsv)):

| Comparison | Per bin (original) | Per non-N base |
|---|---|---|
| H3K27me3 minus `strict5` quiet, deciles 4–6 | −0.333, −0.375, −0.358 | −0.305, −0.350, −0.347 |
| Same, decile 7 | — | −0.278 |
| H3K27me3 minus all quiet windows | — | −0.34 to −0.42 |

- Within each pooled decile, H3K27me3 regions are 0.04–0.12 log2 denser than quiet windows. Change rises with density, so this imbalance makes the reported gap conservative.
- The quoted −0.33 to −0.38 sits inside a defensible range of about −0.28 to −0.44, depending on density unit and filter.

### F4. `strict5` quiet windows are filtered on peak sets built from the outcome libraries (major, interpretation; reproduced)

The `EXCL` list in `heldout_density.py` has three families ([code](code/c15_strict_family_split.py), [log](logs/c15_strict_family_split.log), [groups](results/c15_strict_family_groups.tsv), [matched](results/c15_strict_family_matched.tsv)):

- **H2AK119ub sets from the outcome libraries:** `K119ub_mut`, `K119ub_mut_v3`, `K119ub_consensus`, `K119ub_consensus_v3`, and the DiffBind up, down and invariant full peaks. These were built from the same 12 libraries that supply the outcome.
- **Other marks:** H3K27me3, H3K27ac, H3K4me3 and ATAC `*_mut` and `*_consensus`. These come from other libraries.
- **RING1B:** `*_mut` and `*_consensus`, also from other libraries.

The first run of the check stopped on a partition test. `EXCL` does not include `K119ub_ctrl_v3.bed` or `adult_ctrl_Ring1B.bed`, although the lab_trace README says strict windows exclude "any control … peak" of RING1B. That wording point is a note.

**Held-out ratio of sums by group** (mean over 6 splits, range):

| Group | Windows | Held-out ratio of sums |
|---|---:|---|
| All windows | 15,000 | −0.152 |
| Kept by `strict5` | 13,813 | −0.206 |
| Touching any H2AK119ub outcome set | 444 | **+0.491** (+0.41 to +0.58) |
| Removed only by other marks or RING1B | 743 | −0.121 (no selection effect) |

**Matched deciles** with a filter that keeps the other-mark and RING1B exclusions but drops the H2AK119ub outcome sets:

| Filter | Quiet, deciles 5–7 | H3K27me3 minus quiet, deciles 4–7 |
|---|---|---|
| `strict5` (original) | −0.069, +0.035 (deciles 5–6) | −0.33 to −0.38 |
| Without H2AK119ub outcome sets | −0.025, +0.105, +0.128 | −0.36 to −0.43 |

- **Interpretation affected.** The lab_trace README states that strict matched quiet windows are "roughly flat", that "the apparent quiet gains come largely from windows near mutant-called or tested peaks", and that quiet chromatin with signal gains should be treated as "not established". This conclusion follows from removing windows where the outcome libraries called H2AK119ub peaks. Those windows gained by selection.
- The +0.49 is itself inflated by that selection, so the filter without the H2AK119ub outcome sets is the less biased estimate.
- **Headline.** The `strict5` domain gap is conservative. OPUS_REPORT does not repeat the "flat" claim.
- **Proposed correction.** Report the filter without the H2AK119ub outcome sets as primary. Label `strict5` as outcome-conditioned. Withdraw "quiet gains not established" or restate it as unresolved.

### F5. Sensitivity: "outside any DiffBind peak" is outcome-conditioned (minor, reproduced)

Quiet intergenic share change by distance to control H3K27ac ([code](code/c8_sensitivity_diffbind_restriction.py), [log](logs/c8_sensitivity_diffbind_restriction.log), [table](results/c8_quiet_by_distance_diffbind_restriction.tsv)):

| Distance | Reported (`ovl == 0`) | No restriction |
|---|---:|---:|
| 5–10 kb | +0.364 | +0.404 |
| 10–20 kb | +0.188 | +0.215 |
| 50–100 kb | −0.097 | −0.077 |
| >500 kb | −0.285 | −0.260 |

- The excluded bins (0.35–0.61 Mb per stratum, mostly DiffBind up peaks) gain +0.62 to +0.95.
- The gradient and its sign change are robust. The quoted "+0.36 to −0.29" (sensitivity README, OPUS_REPORT finding 4, hypotheses O1) shifts by 0.02–0.04.
- **Proposed correction.** State that the restriction is outcome-conditioned, and give +0.40 to −0.26 alongside.

### F6. Null windows in `specific` count every quiet bin as fully readable (minor, reproduced)

`null_table()` sets `readable_bp = L*50`, while domains use rf-weighted readable bp. The true non-N fraction of null windows is 0.971 (5th percentile 0.951). Density strata, global reference, deciles 1–3 ([code](code/c4_specific_null_readable.py), [log](logs/c4_specific_null_readable.log), [summary](results/c4_density_strata_corrected_summary.tsv)):

| Null windows | Original | Corrected |
|---|---|---|
| All | +0.314, +0.390, +0.385 | +0.307, +0.385, +0.384 |
| Not touching a ub peak | +0.220, +0.262, +0.243 | +0.218, +0.265, +0.268 |

- Window counts change from 1,070 / 194 / 40 to 1,254 / 250 / 49.
- Decile 4 (about 20 windows) changes from +0.340 to +0.392.
- The domain-versus-quiet density gap of 0.23–0.36 is unchanged in substance.

### F7. The quiet class was defined from the outcome control libraries (note; tested; no effect)

**Provenance.** All 33,265 intervals of `Epi/K119ub_ctrl.bed` overlap the union of the six adult control libraries' own SEACR peaks. The file spans 101 Mb, against 95 Mb called in at least 2 of 6 ([script](code/c13_ctrl_peak_provenance.sh), [log](logs/c13_ctrl_peak_provenance.log)).

**Test.** I rebuilt quiet with H2AK119ub peaks from one control library at a time, keeping every other rule ([code](code/c5_quiet_selection_bias.py), [table](results/c5_quiet_selection_bias.tsv)).
- The consensus build reproduces the original quiet shifts exactly: −0.1381, −0.2036, −0.1759, −0.1413.
- I fitted an additive model, quiet shift ~ peak source + outcome date, on the 18 out-of-sample cells and predicted the 6 in-sample cells ([code](code/c16_f7_interaction.py), [log](logs/c16_f7_interaction.log)).
- In-sample residuals average +0.0009 (range −0.0003 to +0.0023). The out-of-sample residual SD is 0.0020. Selection on the control libraries moves the quiet shift by no more than about 0.002.

### F8. The T ≥ 10 filter and T-decile weights use held-out dates (note; tested; no effect)

I recomputed T from the selection dates only, for domains and nulls ([code](code/c9_specific_tfilter_heldout.py), [log](logs/c9_specific_tfilter_heldout.log)).

| Cell (`me3_no_active`, 5% tail) | Original | Selection-date T |
|---|---:|---:|
| Global reference (q01) | −0.063 | −0.064 |
| Intergenic reference (q0) | −0.095 | −0.098 |

The 10% and 20% tails also change by ≤0.005. The original values reproduce the README: −0.06, −0.10, −0.01, +0.06.

### F9. Mean of logs versus log of sums in the domain aggregate (note)

`specific` README item 1 says "the all-domain aggregate stays at the block". That holds for the fragment-weighted set excess: +0.030, −0.024, +0.027, −0.006. The per-domain median against the same global reference is −0.041, −0.135, −0.012, −0.019, negative on 4/4 dates ([log](logs/c1_specific_aggregate.log)). The typical domain therefore sits below the block, which fits the density dependence. The sentence should say "fragment-weighted". The local ±250 kb values reproduce: +0.163, +0.089, +0.099, +0.081.

### F10. The HoxB window omits Hoxb13 (note, reproduced)

`HOX["HoxB"]` is chr11:96.2–96.4 Mb. Hoxb13 lies at 96,194,315–96,197,446. Starting the window at 96.15 Mb changes the HoxB excess from −0.776, −0.856, −0.696, −1.023 to −0.806, −0.886, −0.703, −1.032 ([log](logs/c10_hoxb_window.log)). The other three windows contain all their annotated Hox genes.

### F11. Region-set overlaps (note)

- `K27me3_ctrl.bed`, the 220310 late H3K27me3 peaks and the DiffBind consensus have no duplicates or overlaps, so their unmerged use is safe.
- The UCSC protein-coding set has 3 exact duplicates, which the code removes, and 980 overlapping rows. Ratio-of-sums aggregates double-count 0.94% of its bp ([log](logs/c7_overlap_checks.log)).

### F12. Wording of the lab rule (note)

The lab_trace bottom line, OPUS_REPORT and the hypotheses register say the script takes "the 99th percentile of all non-zero 50 bp bins". The script (`backup_backupnormalization.r` lines 66–68) drops bins that are zero in all 12 samples. Each library's percentile then includes that library's own zero bins. `trace_rnorm.py` implements the script correctly.

## Checked and clean

- **Genotype and date maps** agree with `public_metadata.tsv`, in public names and `collection_date`:
  - `specific.py` (`LIBS`), `cache_bins.py` and `heldout_density.py` (`DATES`);
  - `density_match_A.py`, the `region_limma.R` date vector and `verify_composition.py` (`LIBRARIES`);
  - date pairing built from metadata in `regional_maps.py`, `summarize_variants.effects()` and `check_far.py`, where unpaired dates are skipped.
- **Coordinates.**
  - Half-open BED to 50 bp bins: `[s//50, (e-1)//50+1)`.
  - Midpoints: `left + span//2` on the parquets' 0-based `left`. The parquets hold autosomes only (`ch` 1–19).
  - The lab-mask conversion in `trace_rnorm.mask_bins` matches the R script.
  - bigWig expansion asserts 50 bp alignment.
  - `composition_copy.py` differs from `composition.py` only in the flank and FASTA parameters (diff inspected).
- **Held-out separation.**
  - In `specific.heldout()`, selection uses selection dates only; held-out set excess uses held-out dates only; the z-rank variance uses selection dates only.
  - `density_strata` and `heldout_density.py` take density from selection-date controls only.
  - In `density_check` part b, the map and the density come from disjoint date pairs.
- **Local reference ring.** Outer window minus the region ±5 kb, clipped to the chromosome; the arithmetic is correct.
- **Reproduced here exactly or within rounding.**

  | Quantity | Check |
  |---|---|
  | `date_shifts` quiet shifts | C5 |
  | Domain aggregates per date | C1 |
  | `specific` density strata | C4 |
  | `specific` held-out tails | C9 |
  | HoxB excess | C10 |
  | lab_trace `heldout_density_summary` | C3, C15 |
  | rnorm limma counts | C6 |
  | "1.9 million readable quiet runs averaging 490 bp": 1,915,128 runs, mean 487 bp | [C12](logs/c12_quiet_runs.log) |
  | `quiet_runs_q01`: 31,096 vs 31,095 | C12 |

- **Sensitivity numbers**, reproduced with my own decoding and date-pairing code from the delegate's per-library counts ([code](code/c14_sensitivity_reproduce.py), [log](logs/c14_sensitivity_reproduce.log)):

  | Quantity | Reproduced value |
  |---|---|
  | Silent quiet gene bodies | −0.380 |
  | me3_only − quiet, 5–10 kb | −0.2245 |
  | me3_only − quiet, >500 kb | +0.2381 |
  | me3_only − quiet, other strata | all |
  | Read-filter me3_only − quiet | −0.040 to +0.025 (within ±0.04) |
  | Flank 2 kb | −0.0435 |
  | Flank 20 kb | +0.0685 |

## Coverage of the review

- **Read in full:**
  - specific: `specific.py`, `cache_bins.py`, `summarize.py`, `regional_maps.py`, `density_check.py`, `down_peaks.py`, `probe_null_windows.py`.
  - lab_trace: `trace_rnorm.py`, `analyze_trace.py`, `region_stats.py`, `quiet_windows.py`, `heldout_density.py`, `frag_coverage.py`, `binarr.py`, `ratio.py`, `tail_check.py`, `density_match.py`, `density_match_A.py`, `density_readable.py`, `quiet_overlay_check.py`, `region_limma.R`.
  - sensitivity: `labels_extra.py`, `count_variants.py`, `matched.py`, `summarize_variants.py` (all), `check_far.py`, `over50.py`, `verify_arrays.py`, and `composition_copy.py` (by diff).
  - verify: `verify_variants.py` and `compare.py`.
  - Also the shared `code/composition.py` and the lab R script.
- **Read only in part:**
  - `verify/verify_composition.py`: library map, fragment filter, midpoint and statistic sections only; its interval arithmetic was not traced line by line.
  - `specific/code/make_figure.py`: grep only.
  - `sensitivity/code/figures.py`: not opened (plotting only).
  - lab_trace `code/diffbind_probe/*.R`: not opened (probes of DiffBind defaults).
- **Not rerun:** the full `specific.py` build (null placement), `regional_maps.py`, `verify_composition.py` and `verify_variants.py`, and the full-mm10 rows of `summarize_variants.py`.

## What I could not check

- The lab's actual Figure 1J/1M/1N limma notebooks are not on EC2. F1 concerns only the delegate's reimplementation.
- The construction rule of the `*_consensus` and DiffBind-tested sets. F4 and F5 treat them as outcome-derived; that holds for any rule that uses the 12 H2AK119ub libraries.
- Mappability and blacklist effects on the 1 Mb map were examined in `reviews/opus_redteam/` and not repeated here.

## Incidental writes outside this folder (for primary to clean up)

Importing the delegates' modules (`composition`, `heldout_density`, `summarize_variants`) made Python write three bytecode caches into the audited trees. They hold no data and change no result. I was not permitted to use `rm`, so they remain:

- `/data2/codex/research/investigations/ub_composition/code/__pycache__/composition.cpython-312.pyc` (new directory)
- `/data2/codex/research/investigations/ub_composition/lab_trace/code/__pycache__/heldout_density.cpython-312.pyc` (existing directory)
- `/data2/codex/research/investigations/ub_composition/sensitivity/code/__pycache__/summarize_variants.cpython-312.pyc` (new directory)

`specific/code/__pycache__/specific.cpython-312.pyc` already existed at 10:52 UTC and was not rewritten. Later runs used `PYTHONDONTWRITEBYTECODE=1`.

## Proposed entries for `research/memory/hypotheses.md` (for primary Opus)

**Audit code_delegates_1 (16:15–19:30 UTC).**

- **lab_trace "depth" scale.** It was coverage per fragment, not a share. Corrected to readable share:
  - genes: median −0.23 (70% negative), aggregate −0.04 (was −0.01);
  - H3K27me3 regions and quiet windows: −0.18 (was −0.15);
  - date-1 per-date values change sign;
  - limma calls rise by 4–43% (up) and 21–50% (down);
  - closure with the lab offset is within 0.02.
- **Offset prediction.** The share-scale lab rule predicts the offset as 0.24 and tracks each date within an RMS of 0.04.
- **"Strict quiet windows are flat at matched density".** This is an artifact of excluding H2AK119ub peak sets built from the outcome libraries (the 444 removed windows gain +0.49). Without them, matched quiet windows gain +0.10 to +0.13, and H3K27me3 minus quiet is −0.36 to −0.43 (quoted: −0.33 to −0.38).
- **Quiet distance gradient.** +0.40 to −0.26 unrestricted, against +0.36 to −0.29 with the DiffBind restriction.
- **Clean.** Defining quiet on the control libraries: +0.001. T filter: ≤0.005. Null readable bp: ≤0.05.

## Reproduce

```bash
cd /data2/codex/research/reviews/opus_audit/code_delegates_1
PY=/data2/codex/work/environments/astra/bin/python; export OMP_NUM_THREADS=4 PYTHONDONTWRITEBYTECODE=1
$PY code/c1_specific_aggregate.py
$PY code/c2_region_stats_share.py
$PY code/c3_heldout_density_variants.py
$PY code/c4_specific_null_readable.py          # needs /data2/codex/work/scratch/opus/specific/null_v2_*.tsv.gz
$PY code/c5_quiet_selection_bias.py            # needs /data2/codex/work/scratch/opus/specific/bins/*.npz (~1.5 min)
$PY code/c6_make_share_matrices.py
env -u R_LIBS R_LIBS_USER=/data2/codex/work/environments/mariner_env/astra-R \
  R_LIBS_SITE=/data2/codex/work/environments/mariner_env/lib/R/library \
  /data2/codex/work/environments/mariner_env/bin/Rscript code/c6_region_limma_copy.R results/c6_share_matrices
$PY code/c7_overlap_checks.py
$PY code/c8_sensitivity_diffbind_restriction.py
$PY code/c9_specific_tfilter_heldout.py
$PY code/c10_hoxb_window.py
$PY code/c11_offset_prediction.py
$PY code/c12_quiet_runs.py
bash code/c13_ctrl_peak_provenance.sh          # bedtools; writes scratch ctrl6_union.bed
$PY code/c14_sensitivity_reproduce.py
$PY code/c15_strict_family_split.py            # first attempt stopped on the family partition check (logged)
$PY code/c16_f7_interaction.py                 # after c5
$PY code/c17_f1_closure.py                     # after c2
```

**Inputs (all read-only):**
- `/data2/codex/research/investigations/ub_composition/{specific,lab_trace,sensitivity}/results/`
- `/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz`
- `/data2/codex/work/scratch/opus/specific/{bins,null_v2_*}`
- `/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/` (per-library and consensus peaks)
- `/data2/codex/repos/early-modality/data/PI/adult/K119ub_fullpeak_*.bed`
- `/data2/codex/repos/mariner_hi-c/biomodal/downstream/modality/mm10/gencode.vM25.mouse.genes.annotation.bed.gz`
- `/data2/codex/research/investigations/fragments/results/public_metadata.tsv`

The first runs of c1–c12 used an environment without `PYTHONDONTWRITEBYTECODE`; their logs carry UTC timestamps.
