# Review - Opus Audit - Code Delegates 1 - Verify - Overview

# Adversarial verification of audit unit code_delegates_1

This folder checks the six critical/major/minor findings (F1–F6) of the code audit in `../README.md`, which covered the delegate folders `specific/`, `lab_trace/`, `sensitivity/` and `verify/` under `investigations/ub_composition/`. Work ran on December 19, 2026, 19:30–19:46 UTC.

**Method.** Each finding was re-derived with code written here, not the auditor's. The base quantity is my own fragment-midpoint share:
- unique MAPQ≥30 fragments from the public parquets;
- midpoint 50 bp bin;
- divided by the library's readable midpoints.

This is a third definition, alongside the delegate's coverage per fragment and the auditor's coverage per readable coverage. Genotype and date come from `public_metadata.tsv`. Only region coordinates and, in V10/V11, the delegate's raw coverage sums are reused. Scratch is in `/data2/codex/work/scratch/opus_audit/code_delegates_1_verify/`.

## Verdicts

| ID | Auditor severity | Verdict | What I found |
|---|---|---|---|
| F1 | major | **confirmed** | Coverage per fragment biases the delegate's "depth" scale by +0.194, −0.108, +0.030, +0.004 log2 (mut/ctrl, per date). This matches the auditor exactly. Midpoint shares independently reproduce the corrected values. |
| F2 | minor | **confirmed** | With my own z99 rebuilt from the parquets, the share-scale prediction is −0.245 (RMS 0.040). The per-fragment prediction is −0.275 (RMS 0.108). Observed: −0.276. |
| F3 | minor | **partly confirmed** | The numbers are confirmed: quiet windows are 72.5% non-N and H3K27me3 regions 94.6%, and per-non-N matching shrinks the gap by 0.01–0.07. The explanation is not: the reported per-bin gap was slightly *overstated*, not conservative. |
| F4 | major | **partly confirmed** | The defect is real: the excluded H2AK119ub sets derive from the outcome libraries. The claimed consequence is refuted. A non-circular, held-out mutant-peak filter reproduces strict5, and the removed windows gain on held-out dates. |
| F5 | minor | **confirmed** | Reproduced exactly: +0.364/−0.285 restricted, +0.404/−0.260 unrestricted. |
| F6 | minor | **partly confirmed** | The code line and the 0.970 non-N fraction are confirmed. The effect on the density strata was not recomputed; it is bounded at about log2(1/0.97) ≈ 0.044 in density. |

F7–F12 (notes) and the auditor's "+0.62 to +0.95" gain of the excluded DiffBind bins (F5) were not re-tested.

### F1. The depth scale is coverage per fragment: confirmed

**Coverage per fragment** ([V1](code/v1_midpoint_bins.py), [V9](code/v9_cov_per_fragment_bias.py), [table](results/v9_cov_per_fragment_bias.tsv)).
- Readable coverage per unique fragment ranges 3.191–4.339 across libraries.
- Per date, mut/ctrl log2 is +0.1940, −0.1081, +0.0298, +0.0044 (mean +0.0300).
- The bias follows fragment length: Ctrl1 has a mean span of 113 bp, against Mut1's 136 bp.

**Midpoint shares** ([V2](code/v2_region_midpoint_stats.py), [table](results/v2_region_midpoint_stats.tsv)), q30u, readable denominator:

| Set | Delegate (per fragment) | Auditor corrected | My midpoint share |
|---|---|---|---|
| me3late ROS, mean of dates | −0.146 (+0.043, −0.318, −0.140, −0.170) | −0.176 (−0.151, −0.210, −0.170, −0.175) | −0.175 (−0.142, −0.240, −0.156, −0.163) |
| pcgenes median (fraction negative) | −0.216 (0.690) | −0.242 (0.713) | −0.250 (0.725) |
| pcgenes ROS, mean of dates | −0.013 | −0.043 | −0.042 |
| quietwin ROS | −0.151 | −0.181 | −0.183 |

**Like-for-like with OPUS_REPORT's all-fragment numbers** ([V11](code/v11_allfrag_genes.py), [table](results/v11_allfrag_genes.tsv)). I computed my own readable coverage totals for all fragments. They give:
- pcgenes median −0.2305 (70.4% negative);
- ROS 6 v 6 −0.0375, mean of dates −0.0355;
- me3late −0.167 and quiet windows −0.179.

These match the auditor's corrected values exactly.

**Closure** ([V10](code/v10_closure.py), [table](results/v10_closure.tsv)). I divided the delegate's raw coverage sums by my readable totals. The residual ROS(rnorm) − ROS(share) − lab offset is at most 0.019 on the share scale and up to 0.203 on the per-fragment scale.

**limma** ([V8](code/v8_limma_midpoint.R), [table](results/v8_limma_midpoint.tsv)). An independent run on midpoint matrices, `~genotype`, up / down:

| Set | Midpoint (mine) | Auditor corrected | Original |
|---|---|---|---|
| me3late | 1,253 / 5,401 | 1,241 / 5,292 | 868 / 3,517 |
| me3ctrl | 1,308 / 5,126 | 1,295 / 5,001 | 962 / 3,439 |
| pcgenes | 1,883 / 6,437 | 1,942 / 6,244 | 1,657 / 4,437 |
| quietwin | 858 / 3,782 | 813 / 3,279 | 784 / 2,714 |

**Severity.**
- For the lab_trace tables it is major: a per-date sign flip, and call counts that rise 40–50%.
- For OPUS_REPORT lines 127–128 the shifts are ≤0.035 log2 and the interpretation is unchanged: −0.48 against −0.23 still "roughly doubles".
- Corrected values for OPUS_REPORT: −0.18/−0.18, −0.23 (70%), and −0.31 against −0.04.
- Under the midpoint (q30u) definition the median would read −0.25 (72%).

### F2. Offset prediction: confirmed

[V5](code/v5_offset_prediction.py), [table](results/v5_offset_prediction.tsv), [z99 by library](results/v5_z99_by_library.tsv).
- I rebuilt fragment coverage and applied the lab rule: bins non-zero in any of the 12 libraries, manual mask removed, numpy linear 99th percentile, autosomes.
- q30u share-scale prediction per date: −0.252, −0.399, −0.179, −0.148 (mean −0.245, RMS residual 0.040).
- Per-fragment prediction: mean −0.275, RMS 0.108.
- Observed: −0.299, −0.435, −0.170, −0.200 (mean −0.276).
- F2 is a corollary of F1. On the per-fragment scale the means match because per-date errors of opposite sign cancel, not because the prediction tracks each date.

### F3. Density per bin versus per non-N base: partly confirmed

**Non-N fractions confirmed** ([V6](code/v6_rf_checks.py), [log](logs/v6_rf_checks.log)): quiet windows 0.7251, me3late 0.9464.

**Matched gap**, H3K27me3 minus quiet, deciles 4–6, mean of 6 splits ([V7](code/v7_density_unit.py), [summary](results/v7_density_unit_summary.tsv)):

| Matching unit | strict5 | Held-out filter |
|---|---|---|
| Per bin | −0.383, −0.396, −0.407 | −0.377, −0.381, −0.380 |
| Per non-N base | −0.311, −0.378, −0.385 | −0.304, −0.366, −0.366 |

Decile 7 per non-N base is −0.31 (strict5) and −0.28 (held-out).

**The explanatory sentence is wrong for the reported gap.** The auditor writes that H3K27me3 regions are 0.04–0.12 denser within deciles and that this makes the gap conservative.
- Under the original per-bin matching, quiet windows are denser *per readable base* within each decile: me3 minus quiet is −0.22, −0.12, −0.12 log2.
- Change rises with density, so the reported per-bin gap was slightly overstated.
- The auditor's +0.08 to +0.12 is measured in the per-bin unit itself.
- After per-non-N matching the residual imbalance is +0.04 to +0.05 (me3 denser). That makes the *corrected* gap mildly conservative.

### F4. strict5 filter built from outcome libraries: partly confirmed (consequence refuted)

**Provenance confirmed** ([log](logs/v0_mut_peak_provenance.log); cite the RERUN block, because the first block's glob used only 4 of the 6 mutant files):
- Every interval of `K119ub_mut`, `K119ub_mut_v3` and the DiffBind up set overlaps the union of the six adult mutant libraries' SEACR peaks.
- Every interval of the consensus, down and invariant sets overlaps the 12-library union.

**Group counts reproduced** ([V3](code/v3_strict_filter.py), [groups](results/v3_groups.tsv)).
- 444 windows touch the H2AK119ub outcome sets, 743 are removed only by other marks, and 13,813 are kept.
- On the midpoint scale the 444 gain **+0.473** (per date +0.555, +0.530, +0.384, +0.421). The auditor reported +0.491 on the biased scale.
- The 743 change −0.146, against −0.183 for all windows.

**Held-out filter.** The decisive test the auditor did not run. For each split, I removed windows within 5 kb of mutant H2AK119ub SEACR peaks called *only in the two selection-date mutant libraries*, plus the other-mark sets. The outcome was measured on the other two dates ([held-out groups](results/v3_heldout_mutpeak_groups.tsv), [matched](results/v3_matched_summary.tsv)).
- **The removed windows (277–410 per split) gain +0.594 on held-out dates (range +0.537 to +0.649).** The gain replicates in libraries that did not define the filter, so it is not a selection artifact.
- Matched quiet deciles 4–6 under this filter: −0.225, −0.107, +0.008. Under strict5 on the same scale: −0.218, −0.091, +0.034.
- H3K27me3 minus quiet: −0.377 to −0.381 (split range −0.28 to −0.49). strict5: −0.383 to −0.407.

**Conclusion on F4.**
- "Quiet flat at matched density holds by construction" is refuted. A non-circular filter gives the same result within 0.03.
- The auditor's fix should not be adopted as primary. Its "other_only" filter gives quiet −0.047, +0.099, +0.196 in deciles 5–7 and a gap of −0.41 to −0.48 on my scale. But it re-includes windows at reproducible new mutant peaks, which is a change of definition, not a bias correction.
- The lab_trace sentence "the apparent quiet gains come largely from windows near mutant-called peaks" is supported.
- "Treat quiet chromatin with signal gains as not established" should be reworded. Control-quiet windows near new mutant peaks gain +0.59, replicated on held-out dates. Away from them, matched quiet windows are about flat.
- Severity: minor (a wording and design note).

### F5. DiffBind restriction in the sensitivity gradient: confirmed

[V4](code/v4_distance_gradient.py), [table](results/v4_distance_gradient.tsv). This is an independent distance implementation on midpoint shares.

| Restriction | 5–10 kb | >500 kb |
|---|---:|---:|
| Outside DiffBind peaks (as reported) | +0.3640 | −0.2848 |
| No restriction | +0.4037 | −0.2605 |

- Removed territory per stratum: 0.35–0.58 Mb.
- Every stratum beyond 50 kb is negative on 4/4 dates under both versions.
- The shift is 0.02–0.04 log2, so the finding stays minor.

### F6. Null readable bp in `specific`: partly confirmed

- `specific.py` `null_table()` sets `readable_bp = L*50` (line 279). Domains use rf-weighted bp from `cs_rbp` (line 152).
- Bin-weighted mean rf over quiet bins is 0.970 ([log](logs/v6_rf_checks.log)).
- I did not rebuild the nulls. The auditor's stratum shifts (≤0.05; decile 4 +0.34 to +0.39 on about 20 windows) are plausible given a 3–4% density error, but they are unverified here.

## Key numbers recomputed

| Number | Auditor | Mine | Method |
|---|---|---|---|
| Coverage-per-fragment bias by date | +0.194, −0.108, +0.030, +0.004 | +0.1940, −0.1081, +0.0298, +0.0044 | From parquets |
| pcgenes corrected median, all fragments (fraction negative); ROS | −0.230 (0.704); −0.036 | −0.2305 (0.704); −0.0355 | My readable totals ÷ delegate raw sums |
| me3late / quietwin corrected ROS, q30u | −0.176 / −0.181 | −0.176 / −0.181 (coverage share); −0.175 / −0.183 (midpoint) | V10; V2 |
| Closure residual | ≤0.019 vs ≤0.216 | ≤0.019 vs ≤0.203 | q30u only |
| limma me3late, up / down | 1,241 / 5,292 | 1,253 / 5,401 | Midpoint matrices |
| Share-scale offset prediction, q30u | −0.245 | −0.245, RMS 0.040 | My own z99 |
| Windows touching ub outcome sets | +0.491 (n = 444) | +0.473 (n = 444) | Midpoint scale |
| Quiet intergenic, unrestricted | +0.404 / −0.260 | +0.4037 / −0.2605 | Independent distance code |
| H3K27me3 − quiet without ub outcome sets | −0.36 to −0.43 | −0.41 to −0.48 | Midpoint, per bin. Same direction; scale differs. |

## Reconciled comparator range for primary

Across density unit, quiet filter (strict5, held-out, none) and scale (per fragment, coverage share, midpoint):
- **H3K27me3 regions fall about 0.28–0.41 log2 more than quiet windows of matched density**, as decile means;
- split ranges are about −0.17 to −0.49;
- the quoted −0.33 to −0.38 lies inside.

The least assumption-laden version is the held-out filter with per-non-N-base density: −0.30, −0.37, −0.37 (deciles 4–6).

## Proposed register entries (for primary to integrate)

- **F1 verified.** The lab_trace region "depth" scale is coverage per fragment. Corrected values come from three independent definitions; update lab_trace sections 5–6 and OPUS_REPORT lines 127–128.
- **F4 revised.** The strict5 filter is outcome-built, but a held-out mutant-peak filter reproduces it. Gains near new mutant peaks replicate on held-out dates (+0.59). Reword the lab_trace interpretation instead of dropping the filter.
- **F3 revised.** The per-bin matching gap was slightly overstated, not conservative.

## What I could not check

- The effect of F6 on the `specific` density strata (nulls not rebuilt).
- The auditor's corrected `heldout_density` absolute values on their coverage-share scale. I used midpoint shares instead.
- F7–F12.
- `verify_composition.py`.

## Files

- **Code:** `code/v1`–`v11`.
- **Logs** (UTC timestamps): `logs/`. Failed first attempts are kept:
  - `v1_midpoint_bins_attempt1_failed.log`: no `/dev/shm` for `multiprocessing`;
  - `v3_strict_filter_attempt1_failed.log`: the glob missed the hyphenated 240725 files;
  - the first block of `v0_mut_peak_provenance.log`: the same glob error.
- **Results:** `results/`.
- **Scratch** (midpoint arrays, limma matrices, peak unions): `/data2/codex/work/scratch/opus_audit/code_delegates_1_verify/`.
- No writes outside these two locations. Python ran with `-I`, and `-B` where it imported my own module.
