# Review - Opus Audit - Seacr Adult - Overview

# W3-01 · Adult SEACR fragment class (unit `seacr_adult`)

Opus closing audit, delegate unit. Written 2026-12-19, 19:40–20:00 UTC. Read only on lab data. Nothing outside this folder was changed.

## Answer

**All 30 adult peak files were called on all fragments, with duplicates kept.** This covers 12 H2AK119ub, 10 H3K27ac and 8 H3K27me3 files from the DiffBind sheets. In MACS2/SEACR terms that is `seacr.aug12.all.frag`: `-f BAMPE --keep-dup all`, no size selection, no MAPQ filter, then SEACR 1.1 `0.01 non stringent`. It is not the <120 bp or deduplicated variant.

The result matches what coverage_matrix found for RING1B, P12 H2AK119ub and the developmental peaks (CM2). The manuscript Methods ("Duplicate reads were not removed. Peak calling was performed using SEACR") is consistent with it. **Severity: note.** No claim or number changes.

## The claim and why it mattered

- Every histone peak universe (Figs 1–4, S1–S7, Hi-C 1C/2E, Astra's full-peak sets) starts from these SEACR stringent calls.
- The lab script `aligned.aug10/integrated.step2.sh` makes four SEACR variants: <120 bp or all fragments, each with duplicates kept or deduplicated.
- The adult lab BAMs are not on EC2, so coverage_matrix left the adult files untested (W3-01).

## Inputs

- **Peak files.** Every row of `/data2/rs_256/workdir/DPA/samplesheets/{K119ub,K27ac,K27me3}samples_instance.csv`, column `Peaks`. These are 6-column `*_treat.stringent.sort_subtracted.bed` files under `Func_annotation_v2/subtracted_bedfiles/`. They were read with `csv.DictReader`, because a shell loop drops each sheet's last row, which has no trailing newline.
- **Fragments.** These are realigned from the public FASTQs: fastp, then Bowtie 2.5.4 on the lab mm10 index with `--dovetail`. Each file holds every primary proper autosomal pair, with outer endpoints and the pair-minimum MAPQ. Duplicates are kept and there is no MAPQ filter.
  - H2AK119ub and H3K27ac: `/data2/codex/work/retained/fragments/SRR*.parquet` (Astra, `investigations/fragments/pairs.cpp`).
  - H3K27me3: `/data2/codex/work/retained/polycomb/fragments/SRR*.parquet`. These are byte-identical to `retained/opus/fragments_me3_adult/` (MD5 checked for SRR37101548), plus the eighth library SRR37101551, which is only here.
  - [library_checks.tsv](results/library_checks.tsv) confirms the files are sorted by (chrom, left) and contain MAPQ<30 (206k–1.9M) and MAPQ 0 (26k–377k) pairs. Duplicate fractions are 6–41%. There are 0.37–0.60 fragments per public spot, as expected with the lab's masked reference.
- **Library metadata.** `/data2/codex/research/investigations/fragments/results/public_metadata.tsv`.

## What I did

[seacr_adult_class.py](seacr_adult_class.py) sets out the decision rule in its header, written before the run.

1. **Peak sampling.** For each peak file, the script drops non-autosomal peaks and collapses subtraction-split pieces (identical columns 4–6). It then draws 500 random peaks with a fixed seed per file.
   - SEACR 1.1 sometimes writes the column-6 max region with no end (`chr1:15288018-`). 14–176 such rows per adult file; 0–7 among the 500 sampled. For these the script uses the region's first base.
   - None of the sampled peaks were split by the blacklist subtraction.
2. **Pileups.** At the column-6 max region (primary) and over the whole peak (secondary), it recomputes the maximum integer fragment pileup five ways:
   - `all_dup`: all fragments, duplicates kept.
   - `all_dedup`: one fragment per (chrom, left, span), the MACS2 default on the dup-marked BAM.
   - `lt120_dup`: fragments shorter than 120 bp, duplicates kept (filter_below.awk, TLEN² < 120²).
   - `lt120_dedup`: the same, deduplicated.
   - `all_dup_q30`: all fragments with MAPQ ≥30. This is a sensitivity check only, since no lab script filters on MAPQ.
3. **Library identity.** Same-date, same-genotype replicates cannot be told apart from metadata. Each peak file was therefore scored against every realigned library of its mark (12 + 10 + 8 libraries) and assigned to the library with the smallest SD of log2(col5/pileup) across peaks.
4. **Decision rule.** A variant is assigned only if all three hold at the column-6 region:
   - it has the most exact matches;
   - its median col5/pileup ratio lies in [0.9, 1.1];
   - its SD of log2 ratio is the smallest among the four lab variants.
5. **Calibration of the code.** The same `max_cov` function was run on fragments read directly from the two P12 H2AK119ub lab BAMs that coverage_matrix had tested. It gave 297/300 (ctrl1) and 296/300 (mut3) exact matches for all fragments, and 0/300 for <120 bp. This reproduces the earlier 297/297 ([calibration.tsv](results/calibration.tsv)).

## Results

[class_summary.tsv](results/class_summary.tsv) · [identity.tsv](results/identity.tsv) (30 files × all same-mark libraries × 5 variants × 2 windows) · [peak_level.tsv.gz](results/peak_level.tsv.gz) · [log](logs/seacr_adult_class.log)

**Verdict.** All 30 of 30 files are `all_dup`. Each assigned library has the expected collection date (30/30) and genotype (30/30).
- Identity SD for the assigned library is 0.020–0.060 (log2). The runner-up library is worse by 0.34–0.72.
- The H3K27me3 assignments agree 8/8 with the independent mapping from Bowtie 2 log counts in `ub_composition/other_assays/results/me3_identity.tsv` ([log](logs/crosscheck_identity.log)).

Ranges across the 30 files are per 500 sampled peaks, at the column-6 region.

| Variant | Exact matches | Median col5/pileup | SD log2 ratio |
|---|---:|---:|---:|
| all fragments, duplicates kept | **284–453** | **1.000 (all 30)** | **0.020–0.060** |
| all fragments, deduplicated | 0–116 | 1.077–2.089 | 0.098–0.259 |
| <120 bp, duplicates kept | 0 | 2.67–38.0 | 0.83–1.30 |
| <120 bp, deduplicated | 0 | 3.57–42.0 | 0.69–1.23 |
| all fragments, MAPQ ≥30 (not a lab variant) | 284–441 | 1.000 | — |

Within ±10% of column 5 for all fragments with duplicates: 492–500 of 500 in every file.

**Per file.** Exact matches are out of 500, for all fragments with duplicates kept. The assigned public library also gives the within-date mapping between lab file names and public numbering, which was not previously established for H2AK119ub and H3K27ac ([lab_public_map.tsv](results/lab_public_map.tsv)).

| Mark | Sheet ID | Lab file prefix | Public library | Exact |
|---|---|---|---|---:|
| H2AK119ub | P56ctrl | 230927_i_3 | H2AK119ubLateCtrl1 | 421 |
| H2AK119ub | P56mut | 230927_i_4 | H2AK119ubLateMut1 | 441 |
| H2AK119ub | P68ctrl | 240103_index_1 | H2AK119ubLateCtrl2 | 443 |
| H2AK119ub | P68mut | 240103_index_2 | H2AK119ubLateMut2 | 448 |
| H2AK119ub | P51ctrl1 | 240725-index-1 | **H2AK119ubLateCtrl3** | 443 |
| H2AK119ub | P51mut1 | 240725-index-2 | H2AK119ubLateMut3 | 424 |
| H2AK119ub | P51ctrl2 | 240725-index-3 | H2AK119ubLateCtrl4 | 443 |
| H2AK119ub | P51mut2 | 240725-index-4 | H2AK119ubLateMut4 | 441 |
| H2AK119ub | P60ctrl1 | 250514_index_33 | H2AK119ubLateCtrl5 | 453 |
| H2AK119ub | P60mut1 | 250514_index_34 | H2AK119ubLateMut5 | 439 |
| H2AK119ub | P60ctrl2 | 250514_index_35 | H2AK119ubLateCtrl6 | 434 |
| H2AK119ub | P60mut2 | 250514_index_36 | H2AK119ubLateMut6 | 443 |
| H3K27ac | P68ctrl | 240103_index_9 | H3K27acLateCtrl1 | 423 |
| H3K27ac | P68mut | 240103_index_10 | H3K27acLateMut1 | 396 |
| H3K27ac | P63ctrl1 | 240812-index-31 | H3K27acLateCtrl2 | 405 |
| H3K27ac | P63ctrl2 | 240812-index-33 | H3K27acLateCtrl3 | 389 |
| H3K27ac | P63mut1 | 240812-index-32 | H3K27acLateMut2 | 408 |
| H3K27ac | P63mut2 | 240812-index-34 | H3K27acLateMut3 | 420 |
| H3K27ac | P60ctrl1 | 250401_index_1 (lab "ctrl3") | H3K27acLateCtrl4 | 284 |
| H3K27ac | P60mut1 | 250401_index_2 (lab "mut3") | H3K27acLateMut4 | 286 |
| H3K27ac | P60ctrl2 | 250401_index_3 (lab "ctrl4") | H3K27acLateCtrl5 | 290 |
| H3K27ac | P60mut2 | 250401_index_4 (lab "mut4") | H3K27acLateMut5 | 296 |
| H3K27me3 | P68ctrl | 240103_index_5 | H3K27me3LateCtrl1 | 453 |
| H3K27me3 | P68mut | 240103_index_6 | H3K27me3LateMut1 | 446 |
| H3K27me3 | P51ctrl | 240725-index-9 | H3K27me3LateCtrl2 | 422 |
| H3K27me3 | P51mut | 240725-index-10 | H3K27me3LateMut2 | 399 |
| H3K27me3 | P60ctrl1 | 250401_index_5 | H3K27me3LateCtrl3 | 325 |
| H3K27me3 | P60mut1 | 250401_index_6 | H3K27me3LateMut3 | 344 |
| H3K27me3 | P60ctrl2 | 250401_index_7 | H3K27me3LateCtrl4 | 381 |
| H3K27me3 | P60mut2 | 250401_index_8 | H3K27me3LateMut4 | 410 |

**The 2025-04-01 run matches less exactly, and this has a technical explanation.** See [mismatch_direction.tsv](results/mismatch_direction.tsv) and its [log](logs/mismatch_direction.log).
- In the eight H3K27ac and H3K27me3 libraries of the 2025-04-01 collection, the realigned pileup exceeds column 5 more often than it falls below it: 71–192 higher against 7–29 lower, of 500. The mean relative difference is +0.62% to +1.05%.
- For the four H3K27me3 libraries of this run, the Bowtie 2 log comparison already showed the realignment receiving 0.86–0.91% more input pairs than the lab's (`me3_identity.tsv`, e.g. 16,593,458 against 16,443,522), so trimming differences explain it there. No lab Bowtie 2 logs were compared for the four H3K27ac libraries of the same date; they show the same direction and size of excess, so the same explanation is likely but unverified. In the other runs the mean relative difference lies between −0.35% and +0.43%.
- One consequence: in this run alone, the column-5 test cannot separate "no MAPQ filter" from "MAPQ ≥30". For example, H3K27ac P60ctrl1 gives 284 against 287 exact matches. Two things favour "no filter":
  - no lab script applies a MAPQ filter, neither `integrated.sh` line 62 (Bowtie 2 with `--dovetail --phred33` piped straight to BAM) nor `integrated.step2.sh` line 58 (`samtools view -f 3 -F 4 -F 8`);
  - in the other 22 files, MAPQ ≥30 gives fewer exact matches than the unfiltered pileup and pulls the pileup below column 5.

**Where the duplicate-kept call is decisive and where it is weaker.** The <120 bp variants never match (0/500 in every file). Deduplication is clearly excluded in high-duplicate libraries: at 18–41% duplicates, deduplicated pileups give 0–2 exact matches. In the low-duplicate 2025-04-01 H3K27me3 libraries (6–7% duplicates), the deduplicated pileup comes closer: median ratio 1.077–1.111, exact 30–116. It still loses on exact matches (325–410 against 30–116) and on SD (0.03–0.04 against 0.10–0.12), and it lies below column 5 in 368–467 of 500 peaks.

## Limitations

- The fragments are realigned, not the lab BAMs: fastp against Trimmomatic plus kseq trimming, and Bowtie 2.5.4 against 2.4.2. The test is therefore a near-identity test, except in the P12 calibration, which used lab BAMs.
- Only autosomes were tested, because the parquets are autosomal. chrX peaks are untested.
- The test uses 500 random peaks per file, not all peaks.
- The test establishes which pileup produced the per-library SEACR files that the sheets name. It does not re-derive the consensus or DiffBind sets built from them (W3-02).
- The within-date identity is a library fingerprint. It identifies which lab file corresponds to which public run. It does not establish which mouse each is.

## Proposed register entries and corrections

- **Coverage matrix CM2 and UP2, and W3-01: close.** Suggested wording: "Adult H2AK119ub (12), H3K27ac (10) and H3K27me3 (8) SEACR files are all-fragment, duplicate-kept calls (`seacr.aug12.all.frag`). Column 5 matches the realigned all-fragment pileup in 284–453/500 sampled peaks per file and within ±10% in 492–500/500. It matches the <120 bp pileup in 0/500. Severity: note."
- **Methods wording (optional, minor).** The Methods could state that SEACR 1.1 was run in `non stringent` mode at threshold 0.01, without IgG. Its input was the MACS2 BAMPE fragment pileup of all properly paired fragments, with duplicates kept, no fragment-size selection and no MAPQ filter. The present text gives Bowtie 2 v2.3.4.1; the BAM headers record 2.4.2, which Astra noted elsewhere.
- **New identity record.** [lab_public_map.tsv](results/lab_public_map.tsv) maps every adult H2AK119ub and H3K27ac lab file to its public run. One consequence for the PI note: **H2AK119ubLateCtrl3**, the Cre-positive, Bap1-intact control, is the lab file `240725-index-1-BAP1-P51-ctrl-1-H2AK119ub_S1_L007`, sheet ID `P51ctrl1`. The same date's other control, `P51ctrl2` / index-3, is LateCtrl4.
- **Incidental, already reported.** `research/code/opus/bam_fragments.py` keeps only read-1 records with TLEN > 0. That is half of each library's proper pairs: chr19 of the P12 ctrl1 BAM gives 173,365 of 346,185. code_main F1 and rederive_offsets_background F1 already report this, with ≤0.015 log2 impact, so it is not repeated as a finding here.

## Rerun

From this folder:

```
OMP_NUM_THREADS=3 /data2/codex/work/environments/astra/bin/python -I seacr_adult_class.py > logs/seacr_adult_class.log 2>&1   # about 6 min, under 4 GB
/data2/codex/work/environments/astra/bin/python -I mismatch_direction.py > logs/mismatch_direction.log 2>&1
/data2/codex/work/environments/astra/bin/python -I crosscheck_identity.py > logs/crosscheck_identity.log 2>&1
```

Failed attempts are kept:
- [attempt 1](logs/seacr_adult_class_attempt1_failed.log) stopped on SEACR column-6 regions with no end;
- [attempt 2](logs/seacr_adult_class_attempt2_empty_summary.log) computed every pileup, but the summary filtered on the pandas `DataFrame.where` method instead of the `where` column, so it came out empty.

Commands and start times are in [seacr_adult_class.cmd](logs/seacr_adult_class.cmd).
