# Review - Opus Audit - Upstream - Verify - Overview

Source file: research/reviews/opus_audit/upstream/verify/README.md
# Adversarial verification of the `upstream` audit unit

Written 2026-12-19, 19:53–20:25 UTC, by a verifier delegate of primary Opus. Everything here was done after reading the auditor's README and result tables, so these are checks of claims already made, not blind tests.

**Rule for independence.** Every recomputed value comes from the BAMs, fragment parquets, label arrays and BED files listed under Inputs, using scripts written for this check. I did not import or run Opus's modules (`composition.py`, `temporal.py`, `compartment_axis.py`, `compartment_matched.py`) or the auditor's scripts. Their result tables were used only for comparison.

**Anchoring.** Each recomputation first had to reproduce an archived Opus value before I compared the variant. All four archive files were written between 12:59 and 13:02 UTC, before the audit began at about 16:15 ([times and differences](logs/anchors_and_mechanism.log)). All anchors held:

| Archived file | Maximum difference |
|---|---:|
| `temporal_order/results/heldout_summary.tsv` | 2.8 × 10⁻¹⁴ |
| `ub_composition/results/date_effects.tsv`, H2AK119ubLate, 8 classes × 4 dates | 3 × 10⁻¹⁶ |
| `compartment/summary.tsv`, ub quiet >500 kb | 2.8 × 10⁻¹⁷ |
| `compartment/matched_contrasts.tsv`, RING1B me3_only and active, all | 0 |

## Verdicts

| ID | Auditor severity | Verdict | Summary |
|---|---|---|---|
| UP1 | minor | **confirmed** | The half-pair defect is real (chr19, 32/32 libraries). The O2 and O3 RING1B matched numbers reproduce to ≤1e-4 with an independent full-pair extraction. **Severity minor** (one call): one register-only value moves +21.5%, but no report number, headline or group contrast changes. |
| UP2 | minor | **confirmed** | The Cre regions are not excluded. The consensus sets have 0 peaks there, so 7.45 Mb is labelled quiet. The O1 and O3 shifts reproduce exactly. |
| UP3, UP4, UP5 | note | partly confirmed | Spot checks of one key number each agree: the union rule, the overlay row counts and the PC1 orientation. I did not check the other consensus rules, the DiffBind FDR threshold, run attribution or the HOMER provenance. |
| UP6, UP7 | note | not re-opened | Not checked. |

## UP1. `bam_fragments.py` keeps only pairs whose read 1 is the leftmost mate

**Code** (`/data2/codex/research/code/opus/bam_fragments.py`): `samtools view -f 66` followed by `awk '$9>0'`. The docstring says "TLEN > 0 to count each pair once". The `-f 66` filter already selects one record per pair, so the TLEN filter discards every pair whose read 1 is the right mate.

**V1. Retention on chr19, all 32 BAMs** ([code](code/retention_chr19.py), [table](results/retention_chr19.tsv), [log](logs/retention_chr19.log)). For each BAM in `work/retained/opus/fragments/jobs*.txt` I counted three things on chr19:
- A = `-f 66 -e 'tlen>0'`, the `bam_fragments.py` rule;
- B = `-f 66`;
- C = `-f 2 -F 0x900 -e 'tlen>0'`, one record per proper pair from either read.

Results:
- The parquet's chr19 row count equals A in **32/32 libraries, exactly**.
- B equals C in every library, so each proper pair has exactly one read-1 record.
- A/C ranges from **0.4965 to 0.5027**.
- No secondary or supplementary records pass `-f 66`.

Scope: chr19 only. The auditor's genome-wide range (49.7–50.2%) is consistent with this; the chr19 range is slightly wider because the counts are smaller.

**V3. O2 with an independent full-pair extraction** ([extract](code/fullpair_extract.py), [recompute](code/o2_recompute.py), [half vs full](results/o2/o2_half_vs_full.tsv), [split ranges](results/o2/o2_split_ranges.tsv), [log](logs/o2_recompute.log)).
- **Extraction.** I extracted one record per proper pair (`-f 2 -F 0x900 -e 'tlen>0'`) from the 16 P12 H2AK119ub and H3K27ac BAMs. MAPQ is the leftmost mate's. That differs from both read-1 MAPQ (Opus) and the pair minimum (Astra's public route).
- **Anchor.** My reimplementation of the O2 definitions reproduced the archived half-pair summary to 2.8 × 10⁻¹⁴.
- **Library sizes.** Unique MAPQ≥30 readable fragments in the half files are 0.501–0.512 of the full files.

| O2 quantity (mean over 36 splits) | Archived (half) | Auditor full | Verifier full |
|---|---:|---:|---:|
| Canonical, P12 H2AK119ub | +0.4571 | +0.4504 | +0.4504 |
| Canonical, P12 H3K27ac | −0.4264 | −0.4343 | −0.4343 |
| Canonical P12/adult fraction, ub / ac | 45.7% / 32.9% | 45% / 33% | 45.0% / 33.5% |
| Canonical P12 ub, range over splits (report: 0.42–0.48) | 0.423–0.481 | not given | 0.419–0.471 |
| Canonical P12 ac, range over splits (report: −0.38 to −0.45) | −0.385 to −0.451 | not given | −0.392 to −0.458 |
| Control developmental change ub, canonical | +0.4207 | +0.4485 | +0.4485 |
| Control developmental change ub, "neither" (unchanged) | +0.1322 | +0.1606 | +0.1606 |
| Canonical − neither, control developmental change ub | +0.2885 | +0.288 | +0.2879 |
| Control developmental change ac, canonical / neither | +1.438 / +0.825 | +1.449 / +0.839 | +1.449 / +0.839 |
| Adult held-out effects | unchanged | unchanged | unchanged (identical) |

The control developmental change for H2AK119ub rises by +0.028 to +0.037 in every element group, and for H3K27ac by +0.010 to +0.028.

**The offset mechanism, tested** ([table](results/o2/o2_offset_mechanism.tsv), [log](logs/anchors_and_mechanism.log)). The auditor's explanation is that adult controls are counted from full pairs and P12 controls from half pairs. With a 0.5-count offset, a half-pair count c then inflates the P12 control share by about log2((c+0.5)/(c+0.25)) relative to a full-pair count of about 2c, which lowers adult minus P12. If that is right, giving the half-pair P12 counts a 0.25 offset should recover most of the full-pair shift. It does:

| Control developmental change ub | Canonical | Neither |
|---|---:|---:|
| Half pairs, 0.5 offset | 0.421 | 0.132 |
| Half pairs, 0.25 offset | 0.462 | 0.165 |
| Full pairs, 0.5 offset | 0.449 | 0.161 |

The remaining difference reflects the sampling of the other half of each library.

**V5. O3 RING1B matched contrast** ([code](code/ring1b_matched.py), [units](results/ring1b_matched_units.tsv), [log](logs/ring1b_matched.log)). I extracted full pairs from the 8 RING1B BAMs the same way and reimplemented the matched contrast. The matching uses PC1 quintile × distance-stratum cells, weighted by me3_only territory.

| | Archived half | Verifier half | Auditor full | Verifier full |
|---|---:|---:|---:|---:|
| me3_only − quiet, all | −0.4241 | −0.4241 | −0.4152 | −0.4152 |
| Units negative | 3/4 | 3/4 | 3/4 | 3/4 |
| active − quiet, all | −0.5012 | −0.5012 | −0.4984 | −0.4984 |

**Severity: minor.** I confirm the defect and every number I recomputed. The facts behind the call:
- **Report headlines.** The P12 canonical effects move by ≤0.008 and the fractions by about 1 point. The quoted split ranges shift by ≤0.01. The O3 RING1B contrast moves by 0.009.
- **One register value moves past the line.** The register says "more ub (+0.42 vs +0.13)" (hypotheses.md, O2 outcome). Both values should read **+0.45 vs +0.16**. The +0.132 → +0.161 change is 21.5% relative, just past the rubric's ~20% line.
- **Why I still call it minor.**
  - That value appears only in the register, not in `OPUS_REPORT.md`.
  - It is a 0.03 log2 absolute shift on a small denominator.
  - The comparison it supports is unchanged: canonical − unchanged is +0.2885 with half pairs and +0.2879 with full pairs.
- **Bias is in absolute values only.** Every control developmental change computed from these files is biased low by about 0.03 log2 (H2AK119ub) and 0.01–0.03 (H3K27ac). Contrasts between groups are not.
- **Unreported values.** Some group values move proportionally more but appear in neither the report nor the register. For example, ubUp_acUp control developmental change ub goes +0.003 → +0.040.
- **Action.** Restate the register line.

**Consumers of the half-pair files.** I grepped `research/investigations` and `research/code` for `retained/opus/fragments` ([command and log](logs/consumers.log)).
- **Direct readers:** only `ub_composition/code/compartment_axis.py` and `temporal_order/code/temporal.py`.
- **Indirect readers through temporal.py outputs:** `p12_by_date.py` and `level_strata.py`, which read `peak_counts.tsv.gz`, `libraries.tsv` and `element_effects.tsv.gz`.
- **Not affected:**
  - `summit_profiles.py` reads `libraries.tsv` but keeps only adult libraries (`L = L[L.age == "adult"]`). The auditor's proposal to rerun it is unnecessary.
  - `figure_main.py` reads `matched_contrasts.tsv` for adult H2AK119ub rows only, which are public full-pair files. UP2 applies to it, not UP1.
- **Conclusion.** The auditor's list of research consumers is complete. Audit-unit consumers were not reviewed here.

**Sub-claims of UP1 not recomputed:**
- the class-level unit effects (≤0.012), apart from the RING1B matched contrast above;
- P12 H3K27me3 me3_only − quiet (−0.543 → −0.536);
- the element-level r = 0.84;
- the "≤0.002 from MAPQ/span" decomposition;
- the RING1B no-dedup values and the r = −1.00 complexity association (UP7).

One indirect note: my full extraction uses the leftmost mate's MAPQ, and it matches the auditor's full-pair values to ≤1e-4. That is consistent with the auditor's claim that the MAPQ rule is inconsequential here.

## UP2. Math1-Cre regions are labelled "quiet"

**Code.** No Cre, blacklist or `clean` filter appears in `composition.py`, `crosstab.py` or `temporal.py`. `compartment_axis.py` reads the PC1 `clean` column (line 56) but never uses it. The case-insensitive grep returns only that line in all four files ([script](code/up2_static_checks.sh), [log](logs/up2_static_checks.log)).

**Peaks** ([static checks log](logs/up2_static_checks.log); [union log](logs/ub_union_check.log)). All five Epi control consensus BEDs (K27me3, K27ac, K4me3, ATAC, K119ub) have 0 intervals in each of chr8:30–43 Mb, chr8:49.66–49.835 Mb and chr6:64.725–64.735 Mb. The per-library H2AK119ub and H3K27me3 calls in the same folder have 37–186 intervals each in the chr8 block. The file times fit Cre subtraction: `chr6_chr8_artifacts.bed` was written at 19:55:57 and the consensus files at 20:03 on 2026-07-11. Of the 167 intervals in the two-library union that are absent from `K119ub_ctrl.bed`, 136 lie in the Cre regions.

**V2. Territory and effects** ([code](code/cre_recompute.py), [territory](results/cre_territory.tsv), [date effects](results/cre_date_effects.tsv), [means](results/cre_mean_effects.tsv), [anchor](logs/cre_anchor.log), [log](logs/cre_recompute.log)). The "with Cre" pass reproduced the archived O1 date effects for all 8 classes × 4 dates (max diff 3 × 10⁻¹⁶). It also reproduced the archived O3 quiet >500 kb mean (−0.243178).

| Quantity | Auditor | Verifier |
|---|---:|---:|
| Quiet territory in all Cre regions | 7.45 Mb | 7,453,050 bp |
| of which chr8 block (quiet_inter / quiet_genic) | 7.32 Mb (4.21 / 3.11) | 7,319,400 bp (4,213,200 / 3,106,200) |
| Insertion site / Atoh1 quiet | 0.125 Mb / 8.5 kb | 125,200 / 8,450 bp |
| O1 me3_only − quiet, with → without Cre | −0.0006 → +0.0023 | −0.00061 → +0.0023 |
| O1 largest class shift (7 readable classes plus pooled quiet; overlays not computed) | ≤0.0035 | 0.0033 (quiet_inter) |
| O3 quiet >500 kb, with → without Cre | −0.243 → −0.264 | −0.2432 → −0.2644 |
| Cre share of quiet >500 kb territory | 7.4 of 233.6 Mb | 7,444,600 of 233,588,200 bp |
| Readable fragments in Cre regions, ctrl / mut | 0.49% / 0.52% (block only) | 0.50% / 0.54% (all three regions) |

**Verdict.** Confirmed. The severity of "minor" is right: the largest reported-number change is quiet >500 kb, −0.243 → −0.264 (about 9% relative, same sign, 4/4 dates negative either way).

**Not recomputed:**
- the DiffBind overlay classes (ov_up +0.7111 → +0.7117);
- the O3 matched A/B contrasts (−0.148 → −0.144, +0.212 → +0.214);
- the PC1-quintile quiet rows;
- RING1B cells under Cre exclusion;
- the blacklist rerun;
- the DiffBind-overlay counts in the block (146/5/51).

## Spot checks of key numbers from the notes

- **UP3, K119ub_ctrl is the union of two control calls** ([script](code/ub_union_check.sh), [log](logs/ub_union_check.log)).
  - Method: a `bedtools merge` of `240103_index_1_…ctrl_1_H2AK119ub…` and `240725-index-1-…ctrl-1-H2AK119ub…`.
  - Result: it matches **all 33,265** intervals of `K119ub_ctrl.bed` exactly, at bp Jaccard 0.9954.
  - The auditor's 33,258 counts chr1–19 plus chrX; the file also has 1 chrM and 6 chrY intervals ([tally](logs/up2_static_checks.log)).
  - For contrast, the union of all six control calls has Jaccard 0.728.
- **UP4, DiffBind overlay row counts** (rows only; the FDR rule was not checked against the workbook). The up, down and invariant files have 16,710, 5,086 and 19,558 rows, as claimed. Autosomal rows are 16,560, 5,008 and 19,284. Starts that are multiples of 50, where the 1 bp offset could change a bin, number 346, 110 and 366.
- **UP5, PC1 orientation** ([code](code/pc1_orientation.py), [table](results/pc1_orientation_spot.tsv), [log](logs/pc1_orientation.log)).
  - Spearman rho is positive on **19/19 chromosomes** for each of the 16 PC1 columns: 2 ages × (ctrl M1–3, mut M1–3, ctrl mean, mut mean), which is 304/304 checks.
  - The minimum rho is 0.247 (P13_mut_M2), matching the auditor's "min 0.25".
  - The correlation is with control H3K27ac consensus bp per 25 kb bin.

## Inputs (absolute paths)

- Lab BAMs: the 32 paths in `/data2/codex/work/retained/opus/fragments/jobs.txt` and `jobs2.txt`.
- Opus half-pair parquets: `/data2/codex/work/retained/opus/fragments/*.parquet`.
- Adult public parquets: `/data2/codex/work/retained/fragments/SRR*.parquet`.
- Metadata: `/data2/codex/research/investigations/fragments/results/public_metadata.tsv`.
- Labels: `/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz`.
- PC1: `/data2/codex/work/retained/contacts/pc1_bins.parquet`.
- Peaks: `/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/*.bed`, plus the per-library calls one level up.
- Cre regions: `/data2/codex/repos/mariner_hi-c/tads/cre_artifact_blacklist.bed`.
- DiffBind overlays: `/data2/codex/repos/early-modality/data/PI/adult/K119ub_fullpeak_{up,down,invariant}.bed`.
- Archived anchors:
  - `/data2/codex/research/investigations/temporal_order/results/heldout_summary.tsv`;
  - `/data2/codex/research/investigations/ub_composition/results/date_effects.tsv`;
  - `/data2/codex/research/investigations/ub_composition/compartment/{summary,matched_contrasts}.tsv`.
- Code inspected (read only):
  - `/data2/codex/research/code/opus/bam_fragments.py`;
  - `/data2/codex/research/investigations/ub_composition/code/{composition,summarize,compartment_axis,compartment_summary,compartment_matched}.py`;
  - `/data2/codex/research/investigations/temporal_order/code/temporal.py`.

**Code grep for UP2.** The exact commands and output are in [code/up2_static_checks.sh](code/up2_static_checks.sh) and [logs/up2_static_checks.log](logs/up2_static_checks.log). The grep has no filter. In all four scripts it returns only `compartment_axis.py:56`, which reads the `clean` column.

## Rerun

From this folder, with `OMP_NUM_THREADS=1` and `PYTHONPYCACHEPREFIX=/data2/codex/work/scratch/opus_audit/upstream_verify/pycache`, using `/data2/codex/work/environments/astra/bin/python -B`:

1. `code/retention_chr19.py results/retention_chr19.tsv`
2. `xargs -P 4 -L 1 python -B code/fullpair_extract.py < code/fullpair_jobs.txt`, and the same with `code/fullpair_jobs_ring1b.txt`. These write to `/data2/codex/work/scratch/opus_audit/upstream_verify/frag/`.
3. `code/o2_recompute.py results/o2`, then `code/o2_ranges.py`. The count cache is `/data2/codex/work/scratch/opus_audit/upstream_verify/o2_counts.parquet`; move it aside to recount.
4. `code/ring1b_matched.py results/ring1b_matched_`
5. `code/cre_recompute.py results/cre_`, then `code/cre_anchor.py`
6. `bash code/ub_union_check.sh`
7. `code/pc1_orientation.py`

Also run `bash code/up2_static_checks.sh`, `bash code/consumers.sh` and `code/anchors_and_mechanism.py`.

Each log records its UTC start, the command and the exit status.

Two earlier outputs are kept:
- `logs/o2_ranges_attempt1_failed.log`, which used the wrong result path. It was fixed and rerun.
- `logs/ub_union_check_run1.log`, the first run of `ub_union_check.sh`. I later added the intersect at the end of the script and reran it. `logs/ub_union_check.log` is the run of the current script.

## Proposed register entries (for primary Opus)

- **UP1-V (verified).** `bam_fragments.py` keeps only pairs whose read 1 is the leftmost mate. This was reproduced on chr19 in 32/32 BAMs (A/C 0.4965–0.5027; parquet = A exactly).
  - An independent full-pair re-extraction reproduces the auditor's full-pair O2 and O3 RING1B values to ≤1e-4.
  - Correct the register's O2 line to "more ub (+0.45 vs +0.16)" and "more ac (+1.45 vs +0.84)". The P12 canonical fractions become about 45% and 33%. In OPUS_REPORT the split ranges become 0.42–0.47 and −0.39 to −0.46.
  - Group contrasts are unchanged.
- **UP2-V (verified).** The Cre regions sit in the O1, O2 and O3 quiet classes (7,453,050 bp), because the lab consensus sets were Cre-subtracted.
  - Excluding them gives: O1 me3_only − quiet −0.0006 → +0.0023, O1 classes shift ≤0.0033, O3 quiet >500 kb −0.243 → −0.264.
  - Relabel those bins as unreadable.
