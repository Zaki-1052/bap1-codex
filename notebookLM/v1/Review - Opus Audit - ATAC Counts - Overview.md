# Review - Opus Audit - ATAC Counts - Overview

# ATAC counts and processing (unit atac_counts)

Status: complete, 21:00 UTC December 19, 2026. Delegate of primary Opus, closing audit (coverage rows BS6B and B4K, wave item W3-07). Everything here is read-only on lab files. Code in [code/](code/), logs with UTC timestamps in [logs/](logs/), tables in [results/](results/).

## Claims audited

- **S6A–C, manuscript line 156:** "DiffBind identified >13,000 differentially accessible regions out of more than 75,000 consensus peak regions (as detected by MACS2 narrow), 12% of which became more accessible and 6% less so."
- **S6D, line 156:** "regions with increased accessibility were more likely to fall within promoters, whereas regions with decreased accessibility were more likely to reside within intronic and intergenic regions".
- **4K/4L:** which ATAC-up and ATAC-down regions the aggregate heatmaps used. The H2Aub scale question in 4K/4L belongs to `offset_consumers`.

## Summary

1. **The text counts reproduce, but from a different DiffBind run than the plots and the 4K/4L regions** (major; conditional on the submitted artwork, which I could not see).
   - The text matches the full-peak run: 13,422 of 75,867 regions at FDR < 0.05, with 9,263 up (12.21%) and 4,159 down (5.48%, which rounds to 5%, not 6%).
   - The `fin_forfigures/ATAC_adult_Bap1_all` volcano and MA plots are titled "11364 FDR<=0.050". That is a 401-bp summit-window run: 80,061 windows, 7,620 up (9.52%) and 3,744 down (4.68%).
   - The 4K/4L deepTools matrices have exactly 7,620 and 3,744 rows, identical to that run's significant windows.
2. **The excess of gains over losses depends on the normalization scale** (major).
   - Gains as a share of significant regions:
     - library-size scales (DiffBind default): 66–71%;
     - peak-composition scales (RLE, TMM on peak counts): 45–48%;
     - reads in peaks: 58%;
     - TMM on 10-kb background bins: 72%, but with 5,449 calls.
   - Per-library offsets on the library-size scale range from −0.29 to +0.36 log2. Two date-250310 controls (−0.28, −0.29) and two date-250310 mutants (+0.34, +0.36) carry most of the pooled offset: mutant minus control is +0.27 at 250310 and +0.06 at 250731.
   - The offsets track FRiP and the chrM share. Neither scale is per nucleus.
   - **Individual changes replicate across independent animals.** Calls made within one collection date (3 v 3) keep their sign at the other date in 85–99.5% of cases, against 51–53% for non-significant peaks. The thousands of bidirectional changes are robust. The gain-to-loss ratio is not.
3. **Vector and transgene DNA do not create the reported peaks; strain-linked effects remain untested** (note, with an open item).
   - pUC19 junction pairs number 2–13 per mutant library and lie outside the mm10 index.
   - The 100 strongest gains show no excess of reads with unmapped mates (mutant 1.10%, control 1.32%).
   - 62 of the 13,422 text calls (0.5%) lie in the lab Cre windows or in background-shifted windows.
   - Same-direction calls cluster: 262 of 1,126 2-Mb bins, holding 3,862 calls. Strain-haplotype effects there are untested and are passed to `snp_blocks`.
4. **The full-peak table counted each mate as a read** (minor by the severity rule: −10% of calls).
   - Its concentrations are exactly 2× my fragment counts once DiffBind's arithmetic-mean library scaling is accounted for: offset 1.15 = 1 + 0.13 + 0.02 log2. The summit run has 0.14 ≈ 0.13 alone.
   - Fragment counting gives 11,778 calls (7,933 up, 3,845 down) of 74,435 autosomal regions, against 13,083 with doubled counts. The doubled counts recover 12,350 of 13,161 lab calls.
   - This probably explains most of the gap between the two runs.
5. **Processing and Methods discrepancies** (minor).
   - At date 250310, MACS2 ran on all fragment sizes. The 250731 MACS2 outputs are not on EC2.
   - No Tn5 shift and no chrM removal.
   - The full-peak consensus regions all lie within ≥2-of-12-file peak coverage. They are not the Methods ≥150 bp rule (17,675 regions are < 150 bp); the exact rule is unrecovered.
   - The summit run is DiffBind's own union consensus (`minOverlap=2`) recentred to 401 bp: all 80,061 window midpoints fall inside those regions, one window per region.
   - The Methods-style `Epi/ATAC_ctrl.bed` used 5 of 6 control peak files and a ≥200 bp filter.
6. **S6D holds only against the down class** (minor).
   - Up regions are at promoters more often than down regions (24.1% against 10.0%).
   - Against unchanged regions they are *depleted* at promoters (24.1% against 28.9%, OR 0.78, p = 3 × 10⁻²²).

## 1. Which run supports which artifact

[results/runs.tsv](results/runs.tsv) · [results/artifact_crosswalk.tsv](results/artifact_crosswalk.tsv) · [code/provenance.py](code/provenance.py) · [log](logs/provenance_v2.log). The [first run](logs/provenance.log) used shifted keys for the BED crosswalk. I corrected them after confirming that the lab BEDs write the DiffBind GRanges start unchanged, which gives 400-bp BED widths.

| Run | File | Rows | FDR<0.05 | Up | Down | % up / % down of all rows | Median Fold, all rows |
|---|---|---:|---:|---:|---:|---|---:|
| Full peaks with an appended summit-window column (writer unidentified; three `ap_ml_diffbind*.R` scripts write `_diffbind_results_ap.txt`) | `mariner_hi-c/peaks/diffbind/ATAC_allATAC_diffbind_results_summit_appended_ap.txt` (= `emseq-repo/data/diffbind/ATAC_diffbind.txt`, same md5) | 75,867 | 13,422 | 9,263 | 4,159 | 12.21 / 5.48 | +0.086 |
| Same run, annotated workbook (rows without a summit dropped) | `paper/reference/diffbind/fullpeak_diffbind/adult_ATAC_annotated.xlsx` | 75,658 | 13,421 | 9,262 | 4,159 | 12.24 / 5.50 | +0.087 |
| 401-bp summit windows | `cooltools/mark_saddle/diffbind_rep/summit_diffbind/ATAC_all_annotated.xlsx` | 80,061 | 11,364 | 7,620 | 3,744 | 9.52 / 4.68 | +0.064 |
| Older runs (`DPA/original/`) | `ATAC_adult_2_BAP1`, `ATAC_summits_adult_BAP1` | 75,634 / 39,555 | 3,286 / 1,360 | 2,423 / 982 | 863 / 378 | — | — |

| Artifact | Rows | Matches |
|---|---:|---|
| Manuscript text, line 156 | — | Full-peak run (13,422; 75,867; 12% up). "6%" should be 5% (5.48%). |
| `fin_forfigures/ATAC_adult_Bap1_all` volcano and MA plots (Aug 30, 2025) | — | Titles read 11,364 at FDR ≤ 0.05, the summit run. |
| `genomewide_plots/ATAC_up.bed`, `ATAC_down.bed`, and all four `heatmap_outputs/matrix_bullardaddis_*h2ak119ub_atac_{up,down}` matrices (4K/4L) | 7,620 / 3,744 | 100% identical to the summit run's up and down windows; 2,151 and 1,388 identical to full-peak summit windows. |
| `consensus/adult_DPA/default_summits/ATAC_{up,down}.bed` | 7,585 / 3,724 | Summit run minus 35 and 20 windows, of which 33 and 20 lie in Cre windows ([log](logs/small_checks.log)). |
| `consensus/adult_DPA/fullpeak_summits/adult_ATAC_{fullpeak,summit}_{up,down}.bed` | 9,262 / 4,159 | Full-peak run. |

If the submitted S6B/C are the `fin_forfigures` plots:
- text and figure disagree by 2,058 calls (15%);
- the percentages differ (12.2/5.5 against 9.5/4.7);
- 4K/4L show regions from the summit run, not from the run quoted in the text.

## 2. Recount and normalization

**Inputs.**
- Fragments: Astra's autosomal proper-pair parquets from the 251126 lab BAMs ([investigations/fragments](../../../investigations/fragments/README.md)). Fragments are `[left, left+span)`, duplicates kept as in the lab analysis.
- Library sizes: counted directly from the BAMs ([code/libsizes.sh](code/libsizes.sh), [results/libsizes.tsv](results/libsizes.tsv)).

**Identity checks.**
- For 5 of the 6 date-250310 libraries, MACS2 "total fragments in treatment" equals the 251126 properly paired read-1 count exactly: ctrl1 29,984,590, ctrl2 34,101,887, ctrl3 14,737,984, mut2 20,584,996, mut3 13,940,235.
- mut1 differs: 40,321,731 against 41,963,758 (+4.1%) ([results/identity_counts.tsv](results/identity_counts.tsv), [code/identity_counts.sh](code/identity_counts.sh)).
- The 250731 MACS2 headers and the DiffBind input BAMs (`/data2/rs_256/workdir/aligned.aug10/sorted/`) are not on EC2; only macOS AppleDouble stubs remain.
- What `ATAC_instance.csv` points at:
  - date 250310: `sorted_*` BAMs from `sort_and_index.sh`, which is `samtools sort` only, so unmapped and non-proper reads are kept;
  - date 250731: step2's `sorted/<base>.bam`, filtered with `-f 3 -F 4 -F 8`.

  This provenance is inferred from the file names; the BAMs themselves are absent. If it holds, the library-size denominators differ in kind between dates: non-proper reads are 2.1–6.7% of MAPQ≥15 reads per library (mut1 5.4%) ([log](logs/final_checks.log)).

**Counting.** [code/recount.py](code/recount.py) and its [log](logs/recount.log).
- Any-overlap fragment counts, MAPQ ≥ 15. That is DiffBind 3.16's default `mapQCth`, confirmed in the installed namespace.
- DESeq2 Wald test with `fitType="local"`, as DiffBind calls it. Only the size factors change between variants ([code/de.R](code/de.R), [code/de_extra.R](code/de_extra.R)).

**Calibration.** [Full-peak log](logs/de_fullpeak.log), [summit log](logs/de_summit.log), [extra log](logs/de_extra.log).
- Log2 concentrations correlate with the lab's at r = 0.9988 (full peak) and 0.9999 (summit). Their differences correlate at r = 0.987 and 0.9994.
- The full-peak lab concentrations sit 1.15 log2 above mine; the summit run sits 0.14 above. Doubling my counts, which mimics counting each mate as a read, moves the full-peak result to the lab's:

| Variant, full-peak universe, 74,435 autosomal regions, `~genotype` | Sig | Up | Down | Up share | Lab calls recovered, same sign |
|---|---:|---:|---:|---:|---:|
| Lab table (autosomal rows) | 13,161 | 9,075 | 4,086 | 0.690 | — |
| Library size as the lab ran it, fragment counts | 11,778 | 7,933 | 3,845 | 0.674 | 11,495 |
| Same, counts doubled (each mate counted) | 13,083 | 8,992 | 4,091 | 0.687 | 12,350 |

The calibration offsets confirm this ([log](logs/final_checks.log)). DiffBind scales normalized counts to the arithmetic-mean library size and I scaled to the geometric mean; log2(AM/GM) = 0.130.
- Summit run: offset 0.14, so it counted fragments (10,534 of 11,153 lab autosomal calls recovered).
- Full-peak run: offset 1.15 = 1 + 0.13 + 0.02, so its counts are 2× fragments; each mate was counted as a read.

Paired mates are not independent, so this inflates the evidence and the number of calls by about 11%. The installed DiffBind is 3.16; the Methods name 3.14. I did not trace which `dba.count` path produces mate counts.

**Effect of the scale.** [results/de_summary_fullpeak.tsv](results/de_summary_fullpeak.tsv) and [summit](results/de_summary_summit.tsv). Fragment counts; the design is `~genotype` unless marked.

| Size factors | Sig | Up | Down | % up / % down | Up share | Median log2FC |
|---|---:|---:|---:|---|---:|---:|
| DiffBind full library (all MAPQ≥15 reads / 2) | 11,391 | 7,572 | 3,819 | 10.17 / 5.13 | 0.665 | +0.154 |
| Full library without chrM | 11,941 | 8,026 | 3,915 | 10.78 / 5.26 | 0.672 | +0.155 |
| Autosomal fragments + date | 13,537 | 9,376 | 4,161 | 12.60 / 5.59 | 0.693 | +0.170 |
| Reads in peaks | 16,742 | 9,644 | 7,098 | 12.96 / 9.54 | 0.576 | +0.077 |
| RLE on peak counts | 16,810 | 7,715 | 9,095 | 10.36 / 12.22 | 0.459 | +0.005 |
| RLE on peak counts + date | 19,602 | 8,880 | 10,722 | 11.93 / 14.40 | 0.453 | +0.007 |
| TMM on peak counts | 16,841 | 8,058 | 8,783 | 10.83 / 11.80 | 0.478 | +0.017 |
| TMM on 10-kb background bins | 5,449 | 3,924 | 1,525 | 5.27 / 2.05 | 0.720 | +0.188 |

**Per-library offsets.** Median over peaks of log2(count / library size) minus the peak's mean across the 12 libraries ([results/per_library_offsets.tsv](results/per_library_offsets.tsv)).

| Date | Libraries and offsets | Mutant mean minus control mean |
|---|---|---:|
| 250310 | ctrl1 −0.28, ctrl2 +0.36, ctrl3 −0.29; mut1 −0.08, mut2 +0.34, mut3 +0.36 | +0.27 |
| 250731 | ctrl4 −0.09, ctrl5 −0.17, ctrl6 +0.08; mut4 +0.03, mut5 −0.01, mut6 −0.02 | +0.06 |

- On the RLE scale every offset is within ±0.03.
- The offsets follow FRiP ([results/frip.tsv](results/frip.tsv)): ctrl1 0.40, ctrl3 0.39, mutants at 250310 0.46–0.62, all 250731 libraries 0.55–0.61.
- They also follow the chrM share, because DiffBind's full library size counts chrM reads. ctrl5 has the highest share (14.7%) and a −0.17 offset.

**By date and without flagged libraries.** [code/de_dates.R](code/de_dates.R), [results/de_by_date.tsv](results/de_by_date.tsv), [code/de_drop_ctrl6.R](code/de_drop_ctrl6.R), [results/de_drop_ctrl6.tsv](results/de_drop_ctrl6.tsv). `genotype_sweep_chromatin` flags ctrl6 (Bap1 core at mutant level) and mut1 (between levels; Atoh1 ratio 5.4 against 12.7–15.6 in the other mutants).

| Subset | Library-size scale: up / down (up share), median log2FC | RLE scale: up / down (up share) |
|---|---|---|
| Date 250310, 3 v 3 | 2,183 / 805 (0.731), +0.243 | 3,808 / 5,718 (0.400) |
| Date 250731, 3 v 3 | 3,752 / 3,833 (0.495), +0.059 | 3,696 / 5,465 (0.403) |
| Date 250731 without ctrl6, 2 v 3 | 3,252 / 2,124 (0.605), +0.135 | 2,310 / 3,809 (0.378) |
| All without ctrl6, with a date term | 8,045 / 3,222 (0.714), +0.192 | 7,878 / 9,874 (0.444) |

**Held-out replication across dates.** [results/de_heldout_dates.tsv](results/de_heldout_dates.tsv), [log](logs/de_dates.log); the [earlier version](logs/de_dates_v1.log) reported a selection-dependent agreement, now superseded.
- Calls were made within one date (3 v 3, FDR < 0.05) and their log2FC sign scored at the other date, which uses different animals.

  | Scale | Calls at 250310 keeping their sign at 250731 | Calls at 250731 keeping their sign at 250310 |
  |---|---|---|
  | Library size | up 99.5% (2,171 of 2,183); down 99.3% (799 of 805) | up 99.5%; down 85.2% (3,264 of 3,833) |
  | RLE | 97.9% and 97.4% | 98.1% and 94.0% |

- Reference: among peaks with 250310 padj ≥ 0.5, the fraction with a positive log2FC at 250731 is 51.3% (library size) and 53.5% (RLE). This is a fraction positive, not a sign agreement.
- The lowest value (85.2%) is the down class scored at the date with the positive offset.

## 3. Processing checks

- **Peak files.** The five date-250310 subtracted narrowPeak files on EC2 are exactly the MACS2 all-fragment peaks with the 254-interval `250123blacklist.bed` subtracted. Each row is identical in coordinates and name: 69,228; 78,432; 70,757; 53,198; 64,993 ([results/peak_files.tsv](results/peak_files.tsv)).
  - The `peaks.xls` headers record: `callpeak -t aligned.aug10/dup.marked/<lib>.bam -g mm -f BAMPE -q 0.01 -B --SPMR --keep-dup all`, MACS 2.2.7.1, d = 88–107.
  - The fragment class is therefore **all sizes**, not the sub-120 bp set the same script also produced.
  - The `250310 Ctr2` (N702_N503) subtracted file named in `ATAC_instance.csv` is absent on EC2, and from the AppleDouble listing of the Mac copy. I rebuilt it from its `peaks.xls`: 87,621 peaks after subtraction.
- **Full-peak consensus.** [results/consensus_rules.tsv](results/consensus_rules.tsv), [code/consensus_rules.py](code/consensus_rules.py), [log](logs/consensus_rules.log), [Ctr2 check](logs/consensus_ctr2_check.log), [failed first attempt](logs/consensus_rules_attempt1_failed.log), which counted AppleDouble stubs.
  - All 75,867 regions lie entirely inside regions covered by peaks from at least 2 of the 12 files, but only when the rebuilt Ctr2 peaks are included. Without them, 61,606 of 75,867 do. So Ctr2's peaks were present when the consensus was made.
  - 17,087 regions coincide exactly with those ≥2-file regions.
  - A union-extent consensus (DiffBind `minOverlap=2` style) matches only 405. Such a union cannot be narrower than its members, yet 17,675 table regions are < 150 bp and the minimum is 2 bp. The 16-bp region chr1:9,874,472–9,874,487 is the intersection of two replicate peaks.
  - The exact rule and the script that wrote the file are unrecovered. No DPA script contains the literal `summit_appended`; three scripts write `_diffbind_results_ap.txt`.
  - Either way, the Methods rule (per-condition ≥2 replicates, ≥150 bp) is not what was run.
- **Summit-run consensus** ([log](logs/final_checks.log)).
  - All 80,061 window midpoints fall inside DiffBind-style union-extent regions (peaks from ≥2 of 12 files merged).
  - Of the 84,534 such regions, 80,059 hold exactly one window, 1 holds two, and 4,474 hold none (presumably blacklisted or filtered).
  - This run is therefore DiffBind's own `minOverlap=2` consensus recentred to 401 bp (`summits=200`).
- **Methods-style consensus `Epi/ATAC_{ctrl,mut}.bed`.**
  - `ATAC_ctrl.bed` (37,179) is an exact subset of the regions in ≥2 of the **five** available control files with width ≥ 200 bp (37,179 of 37,320 identical). With six files, 5,635 are identical.
  - `ATAC_mut.bed` (46,077) is an exact subset of the six-file rebuild (46,077 of 46,257).
  - The width filter is 200 bp, not the 150 bp in the Methods.
  - Any analysis using `Epi/ATAC_consensus.bed` as a background therefore has fewer control-only regions. I did not check whether 4M uses this file.
- **Tn5 offset.** No +4/−5 shift is applied. With BAMPE fragment spans and any-overlap counting, a 4–5 bp shift changes counts only at region edges. Not material.
- **chrM.** Not removed before MACS2 or DiffBind. Share of MAPQ≥15 reads ([results/libsizes.tsv](results/libsizes.tsv), [logs/idxstats.log](logs/idxstats.log)):
  - date 250310: controls 0.7–1.2%, mutants 2.0–2.6% (an absolute gap of about 1 point);
  - date 250731: controls 6–15%, mutants 8–11%.
  - Removing chrM from the library sizes gives 11,941 calls against 11,391.
- **Trimming.**
  - Trimmomatic uses a TruSeq3 adapter file, but FastQC shows Nextera read-through falling from 59.9% at the last position bin to 0.0065% after trimming (ctrl1 R1).
  - Fragment-length histograms show no cliff at the 42 bp `length` used by `kseq_test`, which trims only reads of exactly that length. Instead there is a mode at 40 bp (250310) or 43–44 bp (250731) ([log](logs/final_checks.log)).
  - Median fragment span is 68–89 bp ([results/library_stats.tsv](results/library_stats.tsv)).
  - About 40% of pairs do not align concordantly (ctrl1 40.8%), consistent with the hard-masked lab mm10 index already in Astra's masking record.

## 4. Vector, transgene and regional checks

- **pUC19 junction reads.** In Astra's [counts](../../../investigations/noncg/results/puc19_summary.tsv), these are 2–13 pairs per mutant library and 0 in controls. pUC19 is not in the lab mm10 index. The smallest MACS2 peak pileup in the six 250310 all-fragment peak files is 6–10 fragments ([log](logs/final_checks.log)), and a consensus region needs peaks in at least two libraries. These reads cannot form a consensus region.
- **Mate signatures.** [code/mate_check.py](code/mate_check.py), [results/mate_check_summary.tsv](results/mate_check_summary.tsv), [log](logs/mate_check.log).

  | Region set | Unmapped-mate fraction, mut / ctrl | Reads, mut / ctrl |
  |---|---|---|
  | 100 largest-Fold gains | 1.10% / 1.32% | — |
  | 100 gains with lowest control signal | 1.50% / 1.33% | — |
  | 100 random non-significant peaks | 1.56% / 1.25% | — |
  | Atoh1 enhancer window | 1.92% / 0.61% | 3,758 / 1,313 |
  | Insertion site (chr8:49.66–49.835 Mb) | 6.2% / 3.6% | — |
  | chr8 30–43 Mb haplotype block | 4.6% / 3.1% | equal |

  - The Atoh1 window shows transgene DNA, but the lab blacklist covers chr6:64.72–64.75 Mb and no consensus peak lies there.
  - The insertion-site and haplotype-block fractions are the pattern expected from transgene DNA or a non-B6 haplotype.
  - Bowtie 2 ran end-to-end, so soft-clip checks are uninformative.
- **Cre windows.** [results/cre_windows.tsv](results/cre_windows.tsv).
  - Full-peak run: 283 regions and 53 calls (37 up, 16 down), the set the lab's `_crefiltered` table removes.
  - Summit run (4K/4L): 297 windows and 53 calls (33 up, 20 down), not removed from the 4K/4L sets.
- **Regional clusters.** [code/regional_scan.py](code/regional_scan.py), [results/regional_bins_2Mb.tsv](results/regional_bins_2Mb.tsv), [log](logs/regional_scan_v2.log), [failed first attempt](logs/regional_scan_attempt1_failed.log).
  - 262 of 1,126 2-Mb bins differ from randomly drawn peak sets at BH q < 0.05, and they hold 2,583 up and 1,279 down calls.
  - Examples: chr5:84–86 Mb (14 up, 0 down); chr8:28–30 Mb (12 up, 0 down, including the top call chr8:28,503,379 at FDR 3 × 10⁻⁸¹, next to the lab's 30–43 Mb block); chr4:20–21 Mb.
  - The null ignores spatial correlation, so regulatory domains alone can produce clustering.
- **Background test.** Non-peak 10-kb background moves much less than the peaks in these bins ([results/regional_bins_2Mb_with_background.tsv](results/regional_bins_2Mb_with_background.tsv), [log](logs/region_background.log)).
  - Background log2 mut/ctrl is 0.04–0.32 (z ≤ 2.4) against peak medians of 0.55–1.48. That argues against copy-number or transgene DNA spanning whole regions.
  - It cannot exclude cis effects of a segregating strain haplotype on accessibility at specific peaks.
  - Background outliers (|z| > 4) are chr14:2–4 and 6–8 Mb (+0.35 to +0.65 at both dates) and chr7:32–34 Mb (−0.77 at 250310 only). They hold 27 peaks and 9 calls, all in chr14:6–8 Mb ([log](logs/final_checks.log)). The wider span chr14:2–8 Mb holds 34 peaks and 14 calls.
- **Calls in known or background-shifted windows:** 53 + 9 = 62 of 13,422 (0.5%). This is not an upper bound on genotype-linked effects.
- **For `snp_blocks`:** test the clustered bins in [results/regional_bins_2Mb.tsv](results/regional_bins_2Mb.tsv) for non-B6 sequence. Start with chr8:16–18, 28–30 and 48–50 Mb, chr14:2–8 Mb, chr7:32–34 Mb, chr5:84–86 Mb and chr4:20–22 Mb, and compare call density. I did not diagnose strain.

## 5. S6D annotation

[code/annotation_s6d.py](code/annotation_s6d.py), [results/s6d_tests.tsv](results/s6d_tests.tsv), [results/s6d_annotation_shares.tsv](results/s6d_annotation_shares.tsv), [log](logs/annotation_s6d.log). Lab ChIPseeker annotation column, full-peak run. The summit run is the same within 2 points.

| Group | n | Promoter | Intron | Distal intergenic | Exon | UTR |
|---|---:|---:|---:|---:|---:|---:|
| Up | 9,262 | 24.1% | 37.4% | 28.5% | 7.0% | 2.9% |
| Down | 4,159 | 10.0% | 45.7% | 32.7% | 7.7% | 3.8% |
| Not significant | 62,237 | 28.9% | 38.8% | 22.6% | 6.3% | 3.2% |

- Down regions are enriched for intron plus intergenic (78.4% against 61.4%, OR 2.29).
- Up regions are more promoter-rich than down regions, but **less** promoter-rich than unchanged regions (OR 0.78, p = 2.6 × 10⁻²²).

## Limitations

- **Inputs.** The DiffBind input BAMs and the 250731 MACS2 outputs are not on EC2. The recount uses the 251126 realignments, which match 5 of 6 checked libraries exactly in fragment number.
- **Coverage.** The parquets are autosomal; 1,432 chrX and chrY regions are not recounted.
- **Consensus.** DiffBind's exact consensus rule and counting are not reproduced. The comparisons hold the region set fixed.
- **Sample size and flagged libraries.** Per-date analyses are 3 v 3. ctrl6 and mut1 are flagged by the genotype sweep. Removing ctrl6 leaves the RLE result unchanged in direction (0.378–0.444 up share).
- **What the scales mean.** None of the scales is per nucleus. FRiP and chrM differences can be technical or biological.

## Proposed corrections and register entries

1. **S6B/C consistency.** Either:
   - **(a)** cite the summit run that the `fin_forfigures` plots show: "11,364 differentially accessible regions (FDR < 0.05) among 80,061; 9.5% more and 4.7% less accessible"; or
   - **(b)** regenerate S6B/C from the full-peak run and write "13,422 of 75,867; 12.2% more and 5.5% less".

   If the full-peak table counted each mate, counting fragments gives 11,778 (7,933 up, 3,845 down; 10.7% and 5.2% of 74,435 autosomal regions). State that 4K/4L use the summit run (7,620 up and 3,744 down, 401-bp windows, including 53 windows in Cre regions).
2. **Direction balance.** Report it with the scale. Suggested text: "On a library-size scale more regions gained than lost accessibility (66–71% of significant regions). That balance follows per-library differences in the fraction of reads in peaks and in mitochondrial reads. With composition normalization (RLE/TMM), gains were 45–48% of significant regions. Regions called within one collection date kept their direction in independent animals from the other date (85–99%)." Add a collection-date term and report FRiP and chrM share per library.
   - Flag for W3-06 (S6G/S6I): "an overall increase within H3K27me3 peaks" may carry the same library-size offset.
3. **Methods, ATAC.** Describe:
   - MACS2 2.2.7.1 BAMPE on all fragment sizes (verified for the six 250310 libraries), duplicates kept, q < 0.01, no control, minus a 254-interval lab blacklist;
   - no Tn5 offset correction and no chrM removal;
   - the consensus rule actually used. The full-peak regions all lie within ≥2-of-12-file peak coverage and include 17,675 regions < 150 bp; the lab should supply the rule. The summit run uses DiffBind's default union consensus.
   - that the full-peak table counted reads (each mate), not fragments; or recount fragments.

   For `Epi/`, state the 200 bp filter, and rebuild it with the sixth control file (N702_N503) or note its absence.
4. **S6D wording.** "Compared with regions that lost accessibility, regions that gained it were more often at promoters (24% vs 10%); regions that lost accessibility were enriched in introns and distal intergenic regions (78% vs 61% of unchanged regions)."
5. **Proposed `hypotheses.md` entries (Opus to integrate).**
   - **AC1.** The text and plots cite different DiffBind runs. Confirmed by exact crosswalk; artwork unseen.
   - **AC2.** The gain-to-loss ratio depends on scale (45–72%), while per-peak signs replicate across dates (85–99.5% held out). Completed; a negative result for a robust direction balance.
   - **AC3.** Vector and transgene DNA do not account for the gained peaks (no mate signature; 62 calls in known or background-shifted windows). Strain-haplotype cis effects in 262 clustered bins holding 3,862 calls are open (`snp_blocks`).
   - **AC4.** The Methods-style ATAC control consensus omits one control file and uses 200 bp. The full-peak DiffBind consensus included that file. Confirmed by exact rebuild and containment.
   - **AC5.** The full-peak table counted reads, not fragments: the concentration offset is exactly 1 log2 after mean scaling, and doubling recovers 12,350 of 13,161 lab calls. Supported; the code path is untraced.

## Resource note

Between about 20:23 and 20:31 UTC, my R fits (3 threads) overlapped with samtools jobs (2 threads each), which briefly exceeded the 3-thread cap.
