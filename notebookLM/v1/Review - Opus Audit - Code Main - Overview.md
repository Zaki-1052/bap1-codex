# Review - Opus Audit - Code Main - Overview

Source file: research/reviews/opus_audit/code_main/README.md
# Code audit, unit code_main: Opus O1–O5 scripts, temporal_order and bam_fragments.py

Delegate of primary Opus, closing audit, December 19, 2026. These checks were made after the audited outcomes had been seen. They look for defects and measure sensitivity. They are not new prospective tests. I changed no original file. All reruns went into this folder (`results/`, `logs/`) or into scratch (`/data2/codex/work/scratch/opus_audit/code_main/`).

## Bottom line

I found and reproduced two defects. Neither changes any reported number materially.

- **`research/code/opus/bam_fragments.py` keeps only half of each library's fragments.** All 32 BAM-derived fragment files are affected: P12 H2AK119ub, P12 H3K27ac, P12 H3K27me3 and adult RING1B. The kept half is random, with the same length and MAPQ profile, so precision is lost but nothing is biased. After the fix, all 32 files match independent all-pair routes exactly. Group means of P12 effects move by 0.02 or less. The developmental change `ctrl_dev_ub` moves by +0.03 to +0.04 in every group, so its group difference does not change. The compartment-matched cells move by 0.015 or less. No quoted number changes sign, and no conclusion changes. One unquoted per-date value crosses zero.
- **The plotted H3K27me3 tracks 1 and 2 are swapped relative to the public library numbers**, in both genotypes. As a result, two per-date H3K27me3 offset labels are swapped. The pairing and the mean (+0.236) are unchanged.
- **The other items are small selection leaks, estimator choices or wording.** Each is quantified below.
- **Several reproductions came out exact:**
  - the 50 bp label array rebuilds byte for byte;
  - `heldout_groups.tsv` reproduces exactly;
  - panel D reproduces to 1e-16;
  - the compartment-matched contrasts reproduce exactly.

## Question

Do the scripts behind O1–O5 contain bugs that could change a reported number? The audit checked coordinate conventions, bin painting and class priority, the readable mask, fragment filters, library-to-date matching, log-ratio direction, held-out leakage, the estimator and stale paths. For figures, only panels A and D of the main figure were checked against their tables.

## Inputs (absolute paths, read only)

- **Code reviewed.**
  - `/data2/codex/research/investigations/ub_composition/code/*.py` (22 scripts)
  - `/data2/codex/research/investigations/temporal_order/code/*.py` (4 scripts)
  - `/data2/codex/research/code/opus/bam_fragments.py`
- **Fragment parquets.**
  - `/data2/codex/work/retained/fragments/SRR*.parquet` (adult public; Astra's `pairs.cpp`)
  - `/data2/codex/work/retained/fragments/original/H3K27acEarly*.parquet` (Astra, all pairs from the same lab BAMs)
  - `/data2/codex/work/retained/opus/fragments/*.parquet` (Opus, from lab BAMs)
  - `/data2/codex/work/retained/opus/fragments_me3_adult/*.parquet`
- **Lab BAMs.** Listed in `code/fixed_jobs.txt`, under `/data2/rs_256/workdir/aligned.aug10/sorted/`.
- **Labels.** `/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz`.
- **Peaks.**
  - Control peaks: `/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/*.bed`
  - DiffBind peaks: `/data2/codex/repos/early-modality/data/PI/adult/K119ub_fullpeak_*.bed`
- **Plotted tracks.** `/data/rs_256/genomewide_plots/*.bw`.
- **PC1.** `/data2/codex/work/retained/contacts/pc1_bins.parquet`.
- **Metadata.** `/data2/codex/research/investigations/fragments/results/public_metadata.tsv`.
- **Original outputs compared.** Under `investigations/temporal_order/results/` and `investigations/ub_composition/{results,compartment}/`.

## Findings

### 1. Defect, reproduced: `bam_fragments.py` drops every pair whose read 1 is the right-hand mate (minor)

The script runs `samtools view -f 66`, which selects proper-pair read-1 records. That already gives one record per pair. It then keeps only `$9>0` (TLEN > 0), which discards every pair in which read 1 is the right-hand mate. Its docstring says the filter exists "to count each pair once", but `-f 66` has already done that.

**Evidence**
- On chr1–3 of `index_28_early_mut_4_H2AK119ub`, read-1 TLEN>0 is 727,987 and TLEN<0 is 729,750 ([script](code/tlen_and_overlay_checks.sh), [log](logs/tlen_and_overlay_checks.log)).
- In all 8 of 8 P12 H3K27ac libraries, the Opus file holds 49.95–50.03% of Astra's all-pair file from the same BAM. For example, H3K27acEarlyCtrl1 has 8,771,522 against 17,533,340.
  - In all 8 libraries, 100% of Opus keys (ch, left, span) are present in Astra's file, so the coordinate convention is the same.
  - The `opus_equals_astra_fwd_r1_multiset` column in [half_pairs_check.tsv](results/half_pairs_check.tsv) is False in every row, and this is expected. TLEN > 0 means "read 1 is the leftmost mate". Astra's `fwd_r1` means "read 1 is on the forward strand". The two agree for 99.5% of kept pairs in the long-fragment libraries but only 60–84% in the short-fragment libraries (Ctrl1, Ctrl2, Mut1, Mut2) ([table](results/validation_opus_vs_astra.tsv), [log](logs/validation_checks.log)).
- **The kept half is a random half.** The kept and dropped halves have the same fragment-length distribution (median span and the shares below 120 bp, 120–250 bp and above 250 bp agree within 0.002) and the same MAPQ ≥ 30 fraction (within 0.001), in 8 of 8 libraries ([code](code/half_selection_bias.py), [table](results/half_selection_bias.tsv), [log](logs/half_selection_bias.log)). The loss is precision, not bias.
- **The tested replacement works.** [`code/bam_fragments_fixed.py`](code/bam_fragments_fixed.py) keeps every read-1 record of a proper pair, with left = min(POS, PNEXT)−1 and span = |TLEN|. I rebuilt all 32 libraries with it ([log](logs/run_fixed_jobs.log); files in scratch `fragments_fixed/`). In **32 of 32** libraries the rebuilt (ch, left, span) multiset equals an independent all-pair route built with `samtools collate` + Astra's `pairs.cpp`, and so do the MAPQ ≥ 30 counts:
  - P12 H3K27ac against Astra's `work/retained/fragments/original/`;
  - P12 H2AK119ub against the other_assays scratch `work/scratch/opus/other_assays/fragments/`;
  - P12 H3K27me3 and RING1B against `work/retained/polycomb/bam_fragments/`.

  [Table](results/validation_fixed_vs_reference.tsv) · [log](logs/validation_checks.log). Correct all-pair files therefore already exist for every affected library.

**What it affects**

Only `temporal_order/code/temporal.py` (P12 ub and ac; also feeds `p12_by_date.py`) and `ub_composition/code/compartment_axis.py` (P12 ub, ac and me3; RING1B) read these files. A grep of `research/` for the `opus/fragments` path finds no other reader. The `other_assays/` delegate built its own full-pair route (collate + `pairs`, or Astra's polycomb files) and noted this pitfall, so its P12 and RING1B numbers (Hox, overlays, SNR, `figure_polycomb.py` panels B–E) do not depend on the defective files. The red-team scripts read `temporal_order/results/element_effects.tsv.gz`, but use only `base_ok` and `ctrl_adult_ac_cpm`, which are adult columns ([log](logs/sign_checks.log)).

**Effect on reported numbers** (corrected minus original)

| Reported number | Original | Corrected fragments | Change |
|---|---:|---:|---:|
| P12 ub gain at canonical elements (mean of 36 splits) | +0.457 (0.423–0.481) | +0.450 (0.419–0.471) | −0.007 |
| P12 H3K27ac loss at canonical elements | −0.426 (−0.451 to −0.384) | −0.434 (−0.458 to −0.392) | −0.008 |
| P12 fraction of the held-out adult effect, ub / ac | 46% / 33% | 45% / 33% | ≤1 point |
| P12 per-date canonical values (`p12_by_date.py`; quoted in the register): ub 2023-08-15 / 2024-12-06 | +0.433 / +0.488 | +0.437 / +0.470 | ≤0.018 |
| Same, ac | −0.476 / −0.387 | −0.484 / −0.395 | −0.008 |
| RING1B domains minus quiet, matched: all / A / B | −0.424 / −0.595 / −0.176 | −0.415 / −0.580 / −0.173 | ≤0.015 |
| RING1B active minus quiet, matched | −0.501 | −0.498 | +0.003 |
| P12 H3K27me3 domains minus quiet, matched: all / A / B | −0.537 / −0.556 / −0.497 | −0.531 / −0.551 / −0.493 | ≤0.006 |
| P12 ub domains minus quiet | −0.018 | −0.019 | 0.000 |
| Unit sign counts (n_neg), 64 P12 and RING1B matched cells | | | unchanged in every cell |
| ctrl_dev_ub (all adult controls), canonical / neither ("+0.42 vs +0.13") | +0.421 / +0.132 | +0.449 / +0.161 | +0.028 / +0.029 |
| ctrl_dev_ac, canonical / neither | +1.438 / +0.825 | +1.449 / +0.839 | +0.010 / +0.014 |
| Any group mean over the 36 splits (5 groups, 8 quantities) | | | ≤0.037 |
| Any single split and group (including groups of about 20 elements) | | | ≤0.10 |
| P12 per-date values, all 16 (unquoted groups included) | | | ≤0.028; one sign change (acDown_ubFlat ub 2024-12-06, −0.009 → +0.020) |

[temporal, original counts](logs/temporal_audit_original_counts.log) · [temporal, corrected](logs/temporal_audit_fixedfrag.log) · [ranges](logs/validation_checks.log) (section D) · [per date, corrected](logs/p12_by_date_fixedfrag.log), [table](results/effects_by_date_fixedfrag.tsv) · [96 matched cells compared (64 P12 or RING1B; the 32 adult ub and ac cells are unchanged by construction)](results/matched_contrasts_compare.tsv), [log](logs/compare_matched.log) · [all bounds](logs/fixedfrag_change_bounds.log), [code](code/fixedfrag_change_bounds.py). The largest change in any P12 or RING1B cell is 0.0149.

**Why `ctrl_dev` moves uniformly.** It compares adult controls with the P12 controls, and only the P12 side changes. Two mechanisms are consistent with the size of the shift. First, deduplicating the full pairs removes 1–2% more fragments at peaks than genome-wide. Second, the 0.5-count pseudocount weighs twice as much at half depth, which links F1 to F5. In the corrected files both lower P12 control CPM at peaks, which raises `ctrl_dev`. I have not separated the two.

**Two further consequences**

- Readable totals were about half (the ratios are 1.95–2.00). Within-file deduplication at half depth collapses fewer duplicates at peaks: the ratio for peak counts runs 1–2% below the ratio for readable totals ([log](logs/temporal_recount_p12.log)).
- The defective and fixed extractors both use the documented read-1 MAPQ, not the pair minimum. In 32 of 32 libraries the read-1 MAPQ ≥ 30 count equals the pair-minimum MAPQ ≥ 30 count of the independent route ([table](results/validation_fixed_vs_reference.tsv)), so this documented difference has no effect.

**Proposed correction.** Replace the awk filter in `bam_fragments.py` with the fixed version, or reuse Astra's `pairs` route, and update the docstring. Then point the `OWN` paths in `temporal.py` and `compartment_axis.py` at full-pair files and rerun both. The numbers above give the expected outcome. Two sources of full-pair files are available:
- the identical files already on disk: Astra `original/`, `retained/polycomb/bam_fragments/`, and the other_assays scratch, which should first be moved to `retained/`;
- my rebuilt files in scratch.

In OPUS_REPORT, the P12 fractions can stay (about 45–46% and 33%). In the register, "ub +0.43/+0.49, ac −0.48/−0.39" becomes +0.44/+0.47 and −0.48/−0.40.

### 2. Defect, reproduced: the plotted H3K27me3 track numbers 1 and 2 are swapped relative to the public numbers (minor)

`p99_other_marks.py` assumes that track `H3K27me3{ctrl,mut}N.bw` is public `H3K27me3Late{Ctrl,Mut}N` when it assigns collection dates. I tested this with the lab_trace method: Pearson correlation on chr19 of each 50 bp track against the 50 bp fragment coverage of every public library ([code](code/track_identity_chr19.py), [table](results/track_identity_chr19.tsv), [matrix](results/track_identity_chr19_matrix.tsv), [log](logs/track_identity_chr19.log)).

| Mark | Result |
|---|---|
| H2AK119ub | All 12 tracks match their own public number (r 0.964–0.988, next best ≤0.90). This is a positive control and agrees with lab_trace. |
| H3K27ac | All 10 tracks match their own number (r 0.962–0.987, next best ≤0.93). The date-paired offsets −0.042, +0.345 and +0.162 stand. |
| H3K27me3 | Tracks 3 and 4 match (r 0.974–0.981). Tracks 1 and 2 are swapped in both genotypes: `ctrl1` is public Ctrl2 (r 0.961 against 0.840 for Ctrl1), `ctrl2` is Ctrl1, `mut1` is Mut2 and `mut2` is Mut1. |

Both genotypes are swapped together. Each track pair is therefore still a same-date pair, and the mean offset (+0.236) is unchanged. Only the date labels move. The +0.374 offset belongs to the libraries the public metadata dates 2024-07-25. The +0.164 offset belongs to 2024-01-03. The register lists "+0.374, +0.164, +0.171" in date order. The corrected order is 2024-01-03 +0.164, 2024-07-25 +0.374, 2025-04-01 +0.171.

**Where the swap sits.** `other_assays/results/me3_identity.tsv` matches each realigned SRR to a lab Bowtie 2 log by input pair count. Public H3K27me3LateCtrl1 (SRR37101551) maps to `240103_index_5_BAP1_P68_ctrl_1`, and Ctrl2 (SRR37101550) maps to `240725-index-9-BAP1-P51-ctrl-1`, each the only candidate within 3%. Mut1 and Mut2 follow the same pattern. The dates in the lab library names agree with the public collection dates.

The realigned parquets are therefore labelled consistently with the lab BAMs, which rules out mislabelled fragment files. The discrepancy is in the bigwig file names: `H3K27me3ctrl1.bw` and `mut1.bw` are the 240725 libraries, and `ctrl2.bw` and `mut2.bw` are the 240103 libraries. In their own runs, both lab libraries are called replicate 1.

The `research/manifests/chromatin_tracks.tsv` rows for these tracks already say "Full batch identity unverified". Anyone who joins the plotted H3K27me3 tracks to public or lab metadata by number will get the wrong animal for numbers 1 and 2.

My first attempt used per-peak mean signal, which correlates at only 0.45–0.75 and does not tell libraries apart. It is kept as [`code/track_identity_peakmeans_weak.py`](code/track_identity_peakmeans_weak.py) and [log](logs/track_identity_peakmeans_weak.log), and superseded by the chr19 bin method.

### 3. Selection leak, reproduced: `temporal.py` `ctrl_dev_*` uses all adult controls, including the selection dates (note)

The developmental change in controls (adult controls minus P12 controls) is averaged over groups selected on `sel_ub ≥ 0.5` and `sel_ac ≤ −0.5`. Those groups were defined with the same control libraries on the selection dates, so regression to the mean can enter. I recomputed it with held-out-date controls only ([groups](results/temporal_audit_original_counts_groups.tsv), [log](logs/temporal_audit_original_counts.log)).

| Quantity | Original (all adult controls) | Held-out-date controls only | Selection-date controls only |
|---|---:|---:|---:|
| ctrl_dev_ac, canonical / neither | +1.438 / +0.825 | +1.444 / +0.801 | +1.462 / +0.824 |
| ctrl_dev_ub, canonical / neither | +0.421 / +0.132 | +0.422 / +0.096 | +0.402 / +0.125 |

The statement "+1.44 log2 vs +0.83; ub +0.42 vs +0.13" becomes +1.44 vs +0.80 and +0.42 vs +0.10 with held-out controls (original fragments). With corrected P12 fragments it is +1.45 vs +0.84 and +0.45 vs +0.16 using all adult controls (the original definition), and +1.45 vs +0.82 and +0.45 vs +0.13 using held-out controls ([log](logs/temporal_audit_fixedfrag.log)). The direction and size of the contrast are unchanged.

**Shared date.** 2024-01-03 is both an H2AK119ub date and an H3K27ac date, with the same birth date and sex, so probably the same animals. When it falls on the selection side for one mark and the held-out side for the other, the canonical held-out effects are ub +0.998 and ac −1.291 (18 splits). When it falls on the same side they are +1.003 and −1.304 (18 splits). There is no detectable leak.

### 4. Not held out: the H3K27ac column of `level_strata.py` (note; superseded by panel D but still quoted)

`level_strata.py` stratifies on control H3K27ac from all adult control libraries. It also measures the H3K27ac effect from all dates, which use the same control libraries. This is the textbook setup for regression to the mean. Panel D in `figure_main.py` fixes it by taking the level from one date and the effect from the others. I reproduced panel D exactly (max difference 8e−17) and compared the two ([table](results/panelD_audit_original_counts.tsv), [log](logs/panelD_audit_original_counts.log)).

| Decile | 1 (lowest) | 5 | 9 | 10 |
|---|---:|---:|---:|---:|
| level_strata, not held out | −0.062 | −0.308 | −0.415 | −0.371 |
| Panel D, held out | −0.120 | −0.307 | −0.416 | −0.382 |

The hypothesis register still quotes "the ac loss rises with it (−0.06 to −0.41)" from `level_strata`. The held-out values are −0.12 to −0.42. In OPUS_REPORT and the README, the panel D numbers ("−0.12 to −0.42") are already the held-out version.

### 5. Estimator choice: mean of per-element log ratios with a 0.5 pseudocount vs ratio of sums (minor: not a bug, but quoted numbers move more than 20%)

`temporal.py`, `level_strata.py` and panel D average per-element log2 ratios, each computed from library-mean CPM with a 0.5-count offset. These are averages of element-level effects, not the change in the group's total share. Both are legitimate, but the text should say which one is reported.

| Quantity | Reported (mean of logs, pseudocount 0.5) | Pseudocount 0.1 / 2 | Ratio of sums |
|---|---:|---:|---:|
| Panel D ub, decile 1 → 10 | +0.076 → +0.456 | +0.073 → +0.457 / +0.085 → +0.453 | +0.146 → +0.519 |
| Panel D ac, decile 1 → 10 | −0.120 → −0.382 | −0.122 → −0.382 / −0.116 → −0.381 | −0.011 → −0.274 |
| Canonical adult held-out ub / ac | +1.001 / −1.298 | — | +1.024 / −1.157 |
| Canonical P12 ub / ac (original files) | +0.457 / −0.426 | +0.464 / −0.449 and +0.434 / −0.358 | +0.466 / −0.430 |
| P12 fraction of adult, ub / ac | 46% / 33% | — | 46% / 37% |

The monotonic trend with control H3K27ac holds under every version. Signs never change. As a ratio of sums, the H3K27ac curve in panel D is 0.1–0.13 less negative, the lowest H3K27ac decile is −0.01 rather than −0.12, and the lowest H2AK119ub decile is +0.15 rather than +0.08. The ends of the quoted ranges therefore depend on the estimator.

### 6. Bin-level `bivalent` and `me3_only` vs the peak-level description (note)

`composition.py` labels 50 bp bins:
- `bivalent` means H3K27me3-peak bins that also lie in an active-peak bin;
- `me3_only` means H3K27me3-peak bins that do not.

The README describes `me3_only` as a "control H3K27me3 peak, no control H3K27ac/H3K4me3/ATAC peak", which reads as a peak-level rule. Of the 41.37 Mb of `me3_only`, 5.29 Mb (12.8%) lies in H3K27me3 peaks that overlap an active peak somewhere. These bins hold 18.0% of control `me3_only` fragments. Restricting to peaks without any active overlap changes the adult H2AK119ub domain effect from −0.165 to −0.178. Domains minus quiet goes from −0.001 to −0.014 ([code](code/bivalent_definition.py), [effects](results/bivalent_definition_effects.tsv), [log](logs/bivalent_definition.log)). **Proposed wording:** "50 bp bins inside a control H3K27me3 peak and outside every active control peak".

### 7. Numeric and label slips (note)

- **OPUS_REPORT findings table.** It lists the 2024-07-25 lab-scale offset as −0.170. The log gives −0.172 (`verify_lab_scale.log`, `p99_other_marks.log`).
- **First-date offset.** `p99_other_marks.py` gives −0.297 for 2023-09-27 and `verify_lab_scale.py` gives −0.299. They mask readable bins slightly differently: label-array truncation (`lab[:n]`) in one, bp-exact bins in the other. Both are within 0.002.
- **`map_rna_quintiles.tsv`.** The column `frac_down_sig` is the fraction with padj < 0.05 in either direction. The report correctly uses `frac_down` and `frac_up` (1.2% → 9.3%; 2.5–3.5%).
- **`summit_profiles.py`.** It centres on the midpoints of ATAC peak intervals. The text calls them "summits", so "ATAC peak centres" would be more accurate.
- **IgG sweep range.** `igg_background.py` sweeps the background fraction b up to the IgG-shape bound of 0.66. Its table runs to b = 0.60, where domains minus quiet is +1.456 (+0.710 at 0.55). OPUS_REPORT line 60 and the README give the signal-pool range as "−0.57 to +0.44"; +0.44 is the b = 0.50 row. The admissible range is wider, up to about +1.46 at b = 0.60. The conclusion ("unresolved") stands ([source](../../../investigations/ub_composition/results/igg_background_sweep.tsv)).
- **Failed self-check.** `background_reference.log` prints "check 3 … False". The check is "quiet falls at least as much as domains at every b in the equal-fraction sweep", and it fails only at b = 0 (quiet −0.162, domains −0.165). The register's "+0.02 at b = 0.1" holds. The script's output was not acted on, so this is cosmetic.

### 8. Checks that found no defect

| Check | Result | Evidence |
|---|---|---|
| Rebuild `labels_50bp.npz` from the inputs (`composition.py --build` into scratch) | all 57 arrays identical | [build log](logs/labels_rebuild.log); comparison in [validation log](logs/validation_checks.log) (section C) |
| `temporal.py` held-out groups | 165/165 rows reproduced, maximum difference 0 | [log](logs/temporal_audit_original_counts.log) |
| `compartment_matched.py` rerun on the original counts | 128/128 cells identical | [run log](logs/compartment_matched_original_rerun.log); comparison in [validation log](logs/validation_checks.log) (section E) |
| Panel A mixes the log of mean totals (lab scale) with the mean of logs (shares) | lab − offset − share ≤ 0.0037 per date and class | [log](logs/panelA_averaging.log), [table](results/panelA_averaging.tsv) |
| PC1 `clean` flag loaded but unused in `compartment_axis.py` | excluding unclean 25 kb bins changes matched cells by ≤0.018, with no sign-count change (adult ub A −0.148 → −0.143, B +0.212 → +0.209) | [code](code/compartment_axis_cleanonly.py), [compare](results/matched_contrasts_clean_compare.tsv), [validation log](logs/validation_checks.log) (section E; 64 cells, no sign-count change) |
| `map_rna_adjusted.py` searches unsorted peak ends | 16,710 up peaks, none overlapping, ends monotone; 0/20,672 own-peak flags differ from the sorted version | [log](logs/small_checks.log) |
| `me3_selection_check.py` non-control region sets overlap the quiet comparator | 4.6% (mutant set), 7.6% (P12 set), 5.0% (2022 set) of territory is quiet-labelled; this can only pull domain minus quiet toward 0 | [table](results/me3_set_composition.tsv) |
| DiffBind overlay counts include fragments in unreadable bins while the denominators exclude them | 0.17–0.19% of overlay fragments, equal by genotype | [log](logs/tlen_and_overlay_checks.log); negligible |
| Fragment coordinates (0-based left, outer span, autosome codes 1–19), BED half-open painting, midpoint rule, MAPQ ≥ 30 then dedup on (ch, left, span), `Mut` genotype parsing, mut/ctrl direction of every log ratio | consistent across `composition`, `crosstab`, `compartment_axis`, `temporal`, `map_*`, `background_bound` and `me3_selection_check` | code reading; confirmed by the exact multiset match in finding 1 |
| `verify_lab_scale.py` hard-coded `DATES` | matches the public metadata, given the track numbering verified in finding 2 | [table](results/track_identity_chr19.tsv) |
| Imported signs: PC1 `adult_change` and `P13_change`; RNA `log2FoldChange` | `adult_change = adult_mut − adult_ctrl` exactly (max difference 0), and likewise for P13. In the adult RNA table, Eomes is −1.45 and Dnmt1 +0.32, matching Astra's record (mutant minus control). | [code](code/sign_checks.py), [log](logs/sign_checks.log) (the first attempt failed on the gene-name column: [log](logs/sign_checks_attempt1_failed.log)) |
| Stray `ub_composition/code/__pycache__/composition.cpython-312.pyc` (16:26 UTC) | Not from this unit: every run here used `python -B`, and none imported `composition`. The label rebuild ran it as a script at 16:29. | — |

## What I could not check

- **Delegated folders.** I did not review the scripts inside `specific/`, `sensitivity/`, `lab_trace/`, `other_assays/`, `esc_control/`, `spike/` and `verify/`, which belong to another unit. Several scripts in my scope consume their outputs: panel B, the panel C density row, the megabase maps, `hox_snr_check` and `igg_background`. I checked only the joins and the arithmetic in my scripts.
- **H3K27me3 numbering.** Lab-log input counts support the public and lab-BAM labels (finding 2). Whether the bigwig names are wrong, or were deliberately numbered in another order, is not documented. An animal-level marker, such as SNP blocks, could confirm it independently.
- **Zero-count cells.** `compartment_axis.py` writes only cells with n > 0, so a library with zero fragments in a cell drops out of that cell's log mean (`compartment_summary.py`) or of the cell (`compartment_matched.py` adds 0.5 only to the rows present). I did not quantify this. It can matter only in small cells. The matched contrasts weight cells by focal territory, and the corrected-fragment rerun (doubled counts) moved them by at most 0.015.
- **Other consumers of plotted H3K27me3 tracks by number.** I did not survey other units' scripts.
- **`compartment_summary.py` with corrected fragments.** It was not rerun. Its unmatched P12 and RING1B tables, such as quiet by PC1 quintile, would shift by amounts comparable to the matched cells. I did not quantify this.
- **Main figure panels B and C.** Not checked against tables. One display point: panel C's equal-density bar spans the smallest split minimum to the largest split maximum over deciles 4–6 (about −0.43 to −0.24), while the text quotes decile means (−0.33 to −0.38).

## Proposed register entries (for primary Opus)

1. **Audit code_main F1.** `bam_fragments.py` keeps only read-1-leftmost pairs (TLEN > 0 after `-f 66`), a random 50% of fragments, in 32 of 32 P12 and RING1B files.
   - After the fix, all 32 files equal independent all-pair routes.
   - Corrected reruns change the P12 canonical ub/ac values from +0.457/−0.426 to +0.450/−0.434, and the per-date values from +0.43/+0.49 and −0.48/−0.39 to +0.44/+0.47 and −0.48/−0.40.
   - `ctrl_dev_ub` moves by +0.03 in every group ("+0.42 vs +0.13" becomes +0.45 vs +0.16), with the group difference unchanged.
   - The RING1B and P12 H3K27me3 matched contrasts change by ≤0.015 (64 P12 and RING1B cells; no sign-count changes). No quoted number changes sign, and no conclusion changes.
   - Action: fix the code and repoint `temporal.py` and `compartment_axis.py` to full-pair files.
2. **Audit code_main F2.** The plotted bigwigs `H3K27me3{ctrl,mut}1` and `{ctrl,mut}2` are the 2024-07-25 and 2024-01-03 libraries, the reverse of public and lab-library numbering.
   - Evidence: chr19 r 0.93–0.96 against 0.80–0.84; lab logs confirm the SRR-to-library labels.
   - The per-date H3K27me3 offset labels in `p99_other_marks` are swapped: 2024-01-03 +0.164 and 2024-07-25 +0.374. The mean of +0.236 and the date pairing are unaffected.
   - H3K27ac (10 of 10) and H2AK119ub (12 of 12) numbering is verified.
3. **Audit code_main F3/F4.** The `ctrl_dev` selection leak changes "+1.44 vs +0.83" to "+1.44 vs +0.80". The `level_strata` H3K27ac column is not held out; quote panel D (−0.12 to −0.42) instead of −0.06 to −0.41.
4. **Audit code_main F5/F6.** State in the text that panel D and the temporal effects are per-element means. A ratio of sums gives ub +0.15 → +0.52 and ac −0.01 → −0.27, with the trend unchanged. `me3_only` is a bin-level class; the peak-level version gives domains minus quiet −0.014.
5. **Audit code_main notes.** The IgG-shape sweep admits domains minus quiet up to about +1.46 at b = 0.60, so the signal-pool range "−0.57 to +0.44" understates its upper end. The interpretation (unresolved) is unchanged. The 2024-07-25 lab-scale offset is −0.172, not −0.170.

## Rerun

All commands are run from this folder, with `P=/data2/codex/work/environments/astra/bin/python`. Each log records its exact command and UTC start and end times.

```bash
$P -B code/check_half_pairs.py results/half_pairs_check.tsv
bash code/run_fixed_jobs.sh                                   # 32 BAMs -> scratch fragments_fixed/ (~1 min each)
$P -B code/temporal_audit.py /data2/codex/research/investigations/temporal_order/results results/temporal_audit_original_counts --check /data2/codex/research/investigations/temporal_order/results/heldout_groups.tsv
$P -B code/temporal_recount_p12.py /data2/codex/work/scratch/opus_audit/code_main/fragments_fixed results/temporal_fixedfrag
$P -B code/temporal_audit.py results/temporal_fixedfrag results/temporal_audit_fixedfrag
$P -B code/panelD_audit.py /data2/codex/research/investigations/temporal_order/results results/panelD_audit_original_counts /data2/codex/research/investigations/ub_composition/results/figure_panelD.tsv
$P -B code/compartment_matched_audit.py /data2/codex/research/investigations/ub_composition/compartment results/matched_contrasts_original_rerun.tsv
bash code/run_compartment_fixed.sh && $P -B code/compare_matched.py
bash code/run_compartment_clean.sh
$P -B code/track_identity_chr19.py results/track_identity_chr19
$P -B /data2/codex/research/investigations/ub_composition/code/composition.py --build --labels /data2/codex/work/scratch/opus_audit/code_main/labels_rebuild.npz
$P -B code/bivalent_definition.py; $P -B code/panelA_averaging.py; $P -B code/small_checks.py
$P -B code/p12_by_date_fixedfrag.py; $P -B code/sign_checks.py; $P -B code/half_selection_bias.py
bash code/tlen_and_overlay_checks.sh
$P -B code/fixedfrag_change_bounds.py
$P -B code/validation_checks.py   # consolidated: Opus vs Astra keys, 32 fixed files vs independent routes, labels, ranges, matched compares
```

Large intermediates are in `/data2/codex/work/scratch/opus_audit/code_main/`. They are 32 corrected fragment parquets and a rebuilt label array, all reproducible from the commands above.
