# Review - Opus Audit - Offset Marks - Verify - Overview

# Verification of audit unit `offset_marks`

This is an adversarial check of the auditor's report in [`../README.md`](../README.md), written by a delegate of primary Opus on 2026-12-19 (UTC). Every number below comes from my own code, in [`code/`](code/). I did not import the auditor's code or run Opus's scripts.

## Verdicts in brief

| Finding | Verdict | Corrected effect |
|---|---|---|
| F1: float32 summation inflated the adult H3K27ac date-paired offset | **Confirmed** | +0.1553 → **+0.1516**. Per date: −0.0416 → −0.0465 (rounds to −0.046), +0.3455 → +0.3406, +0.1619 → +0.1607. Report line 14 should read "+0.15 (−0.05 to +0.34)" and line 110 "+0.152". Line 15 also changes, which the auditor did not flag: H3K27me3 range +0.16 to **+0.38**. |
| F2: plotted adult H3K27me3 tracks 1 and 2 are public libraries 2 and 1 | **Confirmed** | 2024-01-03 is +0.159 and 2024-07-25 is +0.379. The mean, +0.236, is unchanged. |
| F3: OPUS_REPORT line 132 attaches the offsets in reverse order | **Confirmed** (wording) | H3K27me3 is +0.24 date-paired (+0.215 pooled). H3K27ac is +0.15 date-paired (+0.204 pooled). |

Opus's outputs have changed since the audit. `investigations/ub_composition/results/p99_other_marks{,_offsets}.tsv` were regenerated at 20:22:33 UTC (commit `7e47aaf`), with float64 totals and the corrected H3K27me3 mapping. My float64 totals equal the regenerated values to the ratio 1.0000 for all 30 tracks. **As of 20:43:42 UTC, OPUS_REPORT.md (last commit `2041468`, 14:32 UTC) lines 14, 15, 109, 110 and 132, and `memory/hypotheses.md` line 577, still carry the old numbers.**

GST run membership is not settled here. I reproduced the joint p99 of 9.58 for all 16 adult GST tracks and the −0.211 / −0.127 offsets. However, the 10 tracks of batch 250917 alone also share 9.58, so the p99 test cannot separate a 16-track run from other memberships that contain the 250917 reference. The auditor's membership claim (N3) rests on its base-ratio (implied z_ref) and proxy-mean evidence, which I did not verify.

## Inputs (read-only)

- Plotted tracks:
  - `/data/rs_256/genomewide_plots/{H2AK119ub{Ctrl,Mut}1-6, H3K27ac{Ctrl,Mut}1-5, H3K27me3{ctrl,mut}1-4}.bw`;
  - the paths of `adult_zub`, `adult_gst` (16), `P12_ub` and `P12_me3` in `/data2/codex/research/manifests/chromatin_tracks.tsv`.
- Lab rule: `/data2/codex/repos/mariner_hi-c/lab/pipeline-scripts/media_normalization/backup_backupnormalization.r`. I read all of it, including the export step `round(score/nf, 2)`. Mask: `/media/rs_256/normalization/master_files/manual.mask.ultimate.bed`.
- Readable bases: lab hard-masked FASTA `/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa` (N or n = unreadable). Opus's bin labels: `/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz` (`lab<7`).
- Dates: `/data2/codex/research/investigations/fragments/results/public_metadata.tsv`. H2A.Zub flowcell runs: `/data2/codex/research/investigations/variant/results/bam_metadata.tsv`.
- Fragments for identity tests:
  - `/data2/codex/work/retained/opus/fragments_me3_adult/SRR3710154{3,4,5,6,7,8}.parquet`, `SRR37101550.parquet`;
  - `/data2/codex/work/retained/polycomb/fragments/SRR37101551.parquet`;
  - `/data2/codex/work/retained/fragments/SRR371015{52..75}.parquet` (H3K27ac, H2AK119ub).
- Opus's original outputs: `investigations/ub_composition/results/superseded/p99_other_marks.float32_swapped.tsv`. It is byte-identical to `git show 4892769:investigations/ub_composition/results/p99_other_marks.tsv`. The original code is `git show 4892769:investigations/ub_composition/code/p99_other_marks.py`, line 51: `tots += M[:, :rd.size][:, rd].sum(axis=1) * BIN` on a float32 matrix.

## Method

1. [`code/nruns.py`](code/nruns.py) extracts every N run on chr1–19 and chrX from the lab FASTA. ([log](logs/nruns.log))
2. [`code/totals.py`](code/totals.py) runs once per set. Logs are in [`logs/totals_*.log`](logs/) and tables in [`results/totals_*.tsv`](results/).
   - `T_nonN`: Σ value × non-N bases of each bigWig interval, chr1–19, float64, by interval arithmetic. This readable definition differs from Opus's (bins with `lab<7`) and from the auditor's (≥25 of 50 bases non-N).
   - `T_opusbins64`: Σ value × 50 × (number of Opus-readable bins inside the interval), float64.
   - `T_opus_f32`: a re-implementation of Opus's *original* line 51 for adult ub, ac and me3. It builds the same float32 bin matrix from all tracks of the mark, takes `.sum(axis=1) * 50` per chromosome, and accumulates in float64.
   - p99 by the lab rule:
     - 50 bp bins on chr1–19 and chrX;
     - drop bins that are zero in every track of the run;
     - drop mask bins with the R conversion `s%/%50+1 … e%/%50+1`, i.e. 0-based `s//50 … e//50` inclusive;
     - `quantile(x, .99)` (type 7) in float64;
     - for GST, also computed per batch (separate unions).
   - Every bigWig interval start was asserted to be 50 bp aligned.
3. [`code/offsets.py`](code/offsets.py) computes log2(mean mutant / mean control) pooled, per batch, as the mean over batches, and per library relative to the control mean. It also compares `T_opus_f32` with Opus's stored original totals for exact equality. Outputs: [`results/offsets_verify.tsv`](results/offsets_verify.tsv), [`results/per_library.tsv`](results/per_library.tsv), [`results/float32_reproduction.tsv`](results/float32_reproduction.tsv). [log](logs/offsets.log)
   - The first run ([`logs/offsets_partial1.log`](logs/offsets_partial1.log)) compared against `results/p99_other_marks.tsv`, which Opus had regenerated in float64 at 20:22, so it showed 0/30 exact matches with float64 totals in that file.
   - I re-pointed the comparison at the original output in `superseded/` (identical to commit `4892769`). [`logs/offsets.log`](logs/offsets.log) supersedes that run.
4. [`code/me3_identity.py`](code/me3_identity.py) and [`code/identity_ub_ac.py`](code/identity_ub_ac.py) test library identity with **containment**, not correlation as the auditor did.
   - Statistic: the fraction of a track's nonzero 50 bp bins covered by each candidate library's fragments (all MAPQ, no deduplication).
   - Computed on all bins and on "sparse" bins, which are nonzero in at most half of that genotype's tracks. A track derived from library L can only be nonzero where L has reads.
   - Chromosomes: chr19 and chr2 for H3K27me3 (the auditor used chr17–19); chr19 for H2AK119ub and H3K27ac.

Threads were limited to 1 per process, with at most 3 processes at a time.

## Results

### F1: float32 summation, confirmed

- My re-implementation of Opus's original float32 path reproduces **all 30 stored original totals exactly** (bit-for-bit equality, 30/30; [float32_reproduction.tsv](results/float32_reproduction.tsv)). The stored values are therefore float32 row sums.
- Against float64 sums over the same bins, the per-track error ranges from −0.34% (H3K27acCtrl2, ratio 0.99664) to +0.34% (H3K27acMut3, 1.00335).
- The H3K27ac errors happen to inflate the mutant side.

| H3K27ac, date | original (float32) | float64, Opus bins | float64, non-N bases (mine) |
|---|---:|---:|---:|
| 2024-01-03 (1v1) | −0.0416 | −0.0465 | −0.0460 |
| 2024-08-12 (2v2) | +0.3455 | +0.3406 | +0.3404 |
| 2025-04-01 (2v2) | +0.1619 | +0.1607 | +0.1606 |
| **mean** | **+0.1553** | **+0.1516** | **+0.1517** |
| pooled | +0.2074 | +0.2039 | +0.2039 |

- The auditor's "≤0.0053 for ub and me3" holds. The largest shift, +0.1641 → +0.1588 (−0.0053), is H3K27me3 on the plotted track-2 pair. That pair is 2024-01-03 after F2; the original labelled it 2024-07-25. H2AK119ub moves by at most 0.0018 on any date.
- One rounding consequence the auditor missed: the H3K27me3 maximum moves from +0.3741 to +0.3788, so report line 15 should read "+0.24 (+0.16 to +0.38)".
- The auditor gives the corrected 2024-01-03 value as −0.047 in its JSON and −0.046 in its README table. Both round from −0.0465 (Opus bins) or −0.0460 (its own readable definition). This is immaterial.
- Severity minor is appropriate: the mean changes by 2.4%.
- Scope check: `lab_scale_other_marks.py` and `verify_lab_scale.py` do not sum in float32. Their pooled offsets (+0.204, +0.215) agree with my float64 values (+0.2039, +0.2150).

### F2: H3K27me3 numbering, confirmed by a different method

[results/me3_identity_chr19.tsv](results/me3_identity_chr19.tsv) and [results/me3_identity_chr2.tsv](results/me3_identity_chr2.tsv) give the sparse-bin containment of the best library against the second best:

| plotted track | best public library | chr19 | chr2 |
|---|---|---|---|
| ctrl1 | **LateCtrl2** | 0.754 vs 0.295 | 0.758 vs 0.282 |
| ctrl2 | **LateCtrl1** | 0.761 vs 0.285 | 0.774 vs 0.283 |
| ctrl3 | LateCtrl3 | 0.849 vs 0.206 | 0.853 vs 0.198 |
| ctrl4 | LateCtrl4 | 0.848 vs 0.311 | 0.847 vs 0.301 |
| mut1 | **LateMut2** | 0.676 vs 0.216 | 0.680 vs 0.213 |
| mut2 | **LateMut1** | 0.775 vs 0.197 | 0.785 vs 0.198 |
| mut3 | LateMut3 | 0.839 vs 0.238 | 0.842 vs 0.222 |
| mut4 | LateMut4 | 0.853 vs 0.232 | 0.853 vs 0.223 |

Further evidence:
- **Depth fingerprint.** Public library 2 is about twice as deep as library 1 (Ctrl 24.7M vs 12.7M spots; Mut 28.5M vs 13.2M). Plotted track 1 has more genome-wide nonzero bins than track 2: ctrl 11.77M vs 10.34M, mut 12.72M vs 10.93M. Its bigWig is also larger: 62.1 vs 51.4 MB, and 67.9 vs 55.4 MB.
- **Pairs.** Public 1 pairs are both 2024-01-03 and public 2 pairs both 2024-07-25, so date pairing is preserved.
- **Corrected per-date offsets.** 2024-01-03 +0.1588 (non-N +0.1584), 2024-07-25 +0.3788, 2025-04-01 +0.1715; mean +0.2364. The auditor's values are reproduced.
- **Containment caveat.** Even for the correct library, containment on all bins is only 0.80–0.91, and every track has more nonzero bins than its library's fragments cover. The lab's input BAMs evidently held more reads than the public FASTQ-derived parquets, or the binning differed. The test therefore ranks candidates and does not prove the BAM is byte-identical.
- **Provenance.** No filename or script on the read-only trees records this mapping (searched: the auditor's `bw_inventory.tsv` and `md5_copies.tsv`, and `/media/rs_256/normalization/master_files/`).
- **Identity numbering holds for H2AK119ub (6v6) and H3K27ac (5v5)** ([identity_H2AK119ub_chr19.tsv](results/identity_H2AK119ub_chr19.tsv), [identity_H3K27ac_chr19.tsv](results/identity_H3K27ac_chr19.tsv)). Best sparse containment is 0.72–0.86 against a second best of ≤0.39, with every best match the same-numbered library. The date pairing behind the headline −0.276 is sound.

### F3: confirmed

OPUS_REPORT.md line 132 reads "**H3K27me3 and H3K27ac (Figures 2–3).** These tracks carry offsets of about +0.16 and +0.24". Read respectively, that gives H3K27me3 +0.16 and H3K27ac +0.24. My values are H3K27me3 +0.236 date-paired (+0.215 pooled) and H3K27ac +0.152 date-paired (+0.204 pooled). The table that follows uses pooled numbers, for which the two marks are nearly equal (+0.20 / +0.22).

### Key numbers recomputed independently

Offsets are log2 mean mutant / mean control over readable autosomes. Each cell gives non-N / Opus-bin values; "same" means the two agree to 4 decimals.

| Set | p99 (lab rule) | auditor offset | mine, pooled | mine, per batch | mine, batch mean |
|---|---|---|---:|---|---:|
| adult H2AK119ub 6v6 | 8.49 (all 12) | −0.276 (−0.299, −0.435, −0.172, −0.200) | −0.2488 | −0.2985/−0.2987, −0.4350/−0.4348, −0.1721/−0.1722, −0.2002 | **−0.2764/−0.2765** |
| adult H3K27ac 5v5 | 33.71 (all 10) | +0.152 | +0.2039 | see F1 | **+0.1517/+0.1516** |
| adult H3K27me3 4v4 | 25.08 (all 8) | +0.236 | +0.2150/+0.2152 | see F2 | **+0.2362/+0.2364** |
| adult H2A.Zub 6v6 | 10.07 (all 12) | −0.285; runs −0.323, −0.267 | **−0.2853/−0.2854** | run 354: −0.3226; run 375: −0.2669 | −0.2947 |
| adult GST, 16-track run | 9.58 (all 16, joint union) | −0.211; without 260404 −0.127 | **−0.2110** | 250724 −0.0651; 250917 −0.1452; 260404 −0.7587 | −0.3230; without 260404 **−0.1273** |
| P12 H2AK119ub 4v4 | 10.37 (all 8) | −0.175 | −0.1700/−0.1703 | 230815 −0.0703; 241206 −0.2796 | **−0.1750/−0.1752** |
| P12 H3K27me3 4v4 | 31.49 (all 8) | +0.304 | +0.2824 | 230815 +0.1556; 241206 +0.4522 | **+0.3039** |

Further checks on these sets:
- **H2A.Zub.** All 6 mutants (−0.361 to −0.211 vs the control mean) lie below all 6 controls (−0.058 to +0.065), as the auditor states.
- **GST run membership (N3).**
  - With the union taken over each batch alone, p99 is 10.45, 10.86, 11.06 and 10.32 for 250724 and 10.18 and 10.29 for 260404, matching the auditor's 10.32–11.06 and 10.18/10.29.
  - The 10 tracks of batch 250917 alone already share 9.58. This is consistent with one 16-track run whose reference is a 250917 track.
- **H2AK119ub ordering.** Five of six mutants lie below every control (Mut1 −0.146, Ctrl4 −0.165), as the auditor states.

### Additional observation (note, not in the audit): line 109 uses a different per-date estimator

OPUS_REPORT.md line 109 lists the H2AK119ub dates as "−0.299, −0.435, **−0.170**, −0.200". The value comes from `investigations/ub_composition/lab_trace/results/offset_summary.tsv`, which gives −0.16951 for 2024-07-25, quoted on `lab_trace/README.md` line 87. That table uses the **mean over replicate-numbered pairs of log2(mut_i/ctrl_i)**. `p99_other_marks.py`, line 110 and this verification use **log2(mean mut / mean ctrl)**.

On my totals ([estimator_check.py](code/estimator_check.py), [log](logs/estimator_check.log)), 2024-07-25 gives −0.1695 paired against −0.1722 for the log of means. Both estimators give a mean over dates of −0.276. This is not an error, but lines 109 and 110 mix estimators. On 2v2 dates the difference can reach 0.011 (H3K27me3 2025-04-01: +0.160 against +0.172). If one estimator is used throughout, say which.

A related rounding point: line 14 gives the H2AK119ub range as "−0.17 to −0.44". The float64 extreme is −0.4348, which rounds to −0.43; only the float32 value, −0.4351, rounds to −0.44.

## What I could not check

- I did not verify the auditor's RPKM-base claim (N2), the H2A.Z/H2A.Zac, H3K36, RING1B, CTCF, early H2A.Z-family, extra-260430/260522 or proxy-file results (N4, N5), or the md5 copy table. They are not verdicts here.
- I did not recompute the ATAC offset (+0.010) or the P12 H3K27ac offset (+0.075).
- Of the auditor's numbering logs I opened only chr19 (within genotype) and its first all-8 attempt. The quoted r range of 0.43–0.61 from chr17 and chr18 was not re-read. My F2 verdict rests on my own containment test on chr19 and chr2.
- GST run membership (N3): see the caveat above.
- Whether the published figures used these exact files is outside what EC2 files can show.

## Proposed corrections

1. `OPUS_REPORT.md` line 14: "**H3K27ac +0.16** (−0.04 to +0.35)" → "**H3K27ac +0.15** (−0.05 to +0.34)". Optionally, the H2AK119ub range "(−0.17 to −0.44)" → "(−0.17 to −0.43)".
2. `OPUS_REPORT.md` line 15: "(+0.16 to +0.37)" → "(+0.16 to +0.38)".
3. `OPUS_REPORT.md` line 109: either state that the dates are means of replicate-paired log ratios, or use the log-of-means values (−0.299, −0.435, −0.172, −0.200) to match line 110. The mean, −0.276, is unchanged either way.
4. `OPUS_REPORT.md` line 110: "+0.155 / +0.236 / +0.010" → "+0.152 / +0.236 / +0.010".
5. `OPUS_REPORT.md` line 132: "offsets of about +0.16 and +0.24" → "offsets of about +0.24 (H3K27me3) and +0.15 (H3K27ac); pooled over libraries, as in the table, +0.22 and +0.20".
6. `memory/hypotheses.md` line 577: "H3K27ac +0.155 (−0.042, +0.345, +0.162), H3K27me3 +0.236 (+0.374, +0.164, +0.171)" → "H3K27ac +0.152 (−0.046, +0.341, +0.161), H3K27me3 +0.236 (+0.159, +0.379, +0.172)", with a note on the float32 sum and the plotted 1↔2 mapping.
7. `manifests/chromatin_tracks.tsv`: record that adult_me3 plotted replicates 1 and 2 are public H3K27me3Late{Ctrl,Mut}2 and 1.

## Proposed register entry (for primary Opus)

> *Verification of offset_marks (20:2x–20:4x UTC).* [Report](../reviews/opus_audit/offset_marks/verify/README.md).
> - Re-implementing Opus's original float32 sum reproduced all 30 stored totals exactly. In float64 the date-paired H3K27ac offset is +0.152 (−0.046, +0.341, +0.161), not +0.155.
> - A containment test (track nonzero bins covered by library fragments, chr19 and chr2) confirms that plotted H3K27me3 tracks 1 and 2 are public libraries 2 and 1. Corrected per-date offsets: 2024-01-03 +0.159, 2024-07-25 +0.379; mean +0.236 unchanged.
> - H2AK119ub and H3K27ac numbering is the identity.
> - Independent interval-arithmetic totals (non-N bases) reproduce H2AK119ub −0.276, H2A.Zub −0.285, the GST 16-track run −0.211 (−0.127 without 260404; joint p99 9.58, though 250917 alone also gives 9.58, so membership is not tested), P12 H2AK119ub −0.175 and P12 H3K27me3 +0.304.
> - OPUS_REPORT lines 14, 15, 110 and 132 still need the corrections. Line 109 uses a replicate-paired estimator (2024-07-25 −0.170, against −0.172 for the log of means).
