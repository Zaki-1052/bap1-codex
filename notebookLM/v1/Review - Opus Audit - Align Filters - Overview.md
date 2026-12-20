# Review - Opus Audit - Align Filters - Overview

Source file: research/reviews/opus_audit/align_filters/README.md
# W3-09 · Lab alignment filters: MAPQ, duplicates and the 500 bp cap

Delegate of primary Opus. Closing-audit unit `align_filters`. Started 19:32 UTC on December 19, 2026; last update 21:47 UTC.
I wrote only inside this folder and `work/scratch/opus_audit/align_filters/`.

## Claim under audit

Coverage-matrix row UP1 and note CM5 (`reviews/opus_audit/coverage_matrix/README.md`):

> No MAPQ filter before peak calling (MAPQ<10 in 5.5%, 5.8%, 10.8% of sampled reads); no fragments over 500 bp (bowtie2 default `-X 500` with `-f 3`); duplicates kept.

The task asked how much each filter changes:
- genotype effects per chromatin class;
- the poorly mappable losses in Opus's 1 Mb map;
- DiffBind and peak calls, especially for MeCP2-GST.

## Answer in brief

1. **The premise holds for peaks and tracks but not for DiffBind.**
   - SEACR and MACS2 peak calls and bigWig tracks use every proper pair, with duplicates kept and no MAPQ filter.
   - DiffBind counts are filtered. DiffBind 3 sets `mapQCth = 15` per read by default.
   - For the adult MeCP2-GST run, DiffBind's own counting at MAPQ≥15 reproduces the lab column at all 36,804/36,804 sites. My emulation then reproduces the run's 8,248 calls at every site, including sign.
   - For the P12 H2AK119ub and RING1B runs, MAPQ≥15 is also the best match (point 2). It is not exact.
   - Rows UP1/CM5 should be scoped accordingly. Severity **major** (interpretation).
2. **New finding: two lab DiffBind runs counted each mate as a read.** These are P12 H2AK119ub (`250823_Bap1_early_K119ub`, 2,838 calls) and RING1B 3-pair (`260929_adult_Ring1B_3rep`, 1,850 calls). Three pieces of evidence:
   - The lab's raw counts are about twice the fragment counts. The implied size factors sit exactly 2.000× below library size in all 14 libraries.
   - DiffBind's `summarizeOverlaps` with `singleEnd=TRUE` at minQC 15 reproduces 93.4% (P12 mut4) and 91.8% (RING1B mut3) of sites exactly, against 84.3% for pairs.
   - Doubling fragment counts reproduces the call totals: 2,828 against 2,838 (Jaccard 0.974) and 1,840 against 1,850 (Jaccard 0.977).

   **Cause (verified exactly).** In DiffBind 3.16, `dba.count(summits=TRUE)` takes DiffBind's internal per-read counter instead of `summarizeOverlaps`: `pv.counts` sets `bLowMem <- bRecentered`, which is FALSE on that pass. The lab's `diffbind.R`, `ap_ml_diffbind.R` and `ap_ml_diffbind_peaklist.R` use `summits=TRUE`.
   - A real `dba.count(summits=TRUE)` on two P12 BAMs reproduces the lab columns at 39,338/39,338 sites in each library. `summits=FALSE` gives pair counts, which match at 83–84% of sites ([log](logs/diffbind_summits_mode.log)).
   - The MeCP2 run counted pairs, consistent with `diffbind_summits_false.R`.

   Counting two mates of one fragment as independent observations halves the Poisson term in DESeq2's variance. In my emulation, counting fragments gives 2,042 P12 calls (−28%; Jaccard 0.72 against the lab) and 1,787 RING1B calls (−3%).

   A count-parity scan of all 31 lab DiffBind count tables, which needs no BAMs, classifies them ([scan](results/diffbind_parity_scan_by_run.tsv)):
   - read-counted: 4 (P12 `250823`, both RING1B `260929` runs, `260221_H3K36me2_nosummits`);
   - pair-counted: 20;
   - unclear: 7 (H2A.Z Milo runs and `261012_Milo_K119ub_ctrl_dev`).

   The adult H2AK119ub, H3K27ac and H3K27me3 paper runs have no count tables on EC2, so their mode is unknown. Severity **major** for the P12 number.
3. **MAPQ filtering hardly matters for class-level genotype effects or the 1 Mb map.**
   - Between Opus's composition primary (MAPQ≥30, duplicates collapsed: Q30D) and the lab setting (all MAPQ, duplicates kept: F0), the largest class change is 0.026 log2: H2AK119ub (adult and P12), H3K27ac, H3K27me1, H3K27me3 and MeCP2-GST. Duplicates move H3K4me3 by up to 0.063 and RING1B by up to 0.070 (0.22 in single pairs).
   - The adult H2AK119ub 1 Mb map at F0 correlates with Opus's map at r = 0.998.
   - The MAPQ filter deepens the low-mappability loss tail by about 0.05 log2: the 20 strongest loss megabases average −0.698 at F0 against −0.747 at Q30D. Duplicate collapsing adds nothing.
   - Low-MAPQ fragments alone reproduce the map's shape at r = 0.72.
4. **Duplicates matter for RING1B.**
   - RING1B libraries are 42–81% coordinate duplicates.
   - In the lab-like read-level emulation, collapsing them cuts calls from 1,840 to 1,121–1,297 (Jaccard 0.52–0.58) and down calls from 1,056 to 564–663.
   - In the fragment emulation, calls fall from 1,787 to 849–1,017.
   - Duplicate fractions differ by up to 0.35 within a pair, which moves library-size ratios by −1.37 to +1.18 log2 per pair.
5. **Filters move P12 H2AK119ub calls through the library-size denominator, not through reads at the sites.**
   - Read-level emulation: MAPQ≥0 gives 3,102 calls (+10%) and MAPQ≥30 gives 2,813.
   - Duplicate collapsing changes about 30% of the call set (Jaccard 0.69–0.72) in both emulations. The direction of the count depends on the counting mode: 2,828 to 3,191–3,441 with reads, 2,042 to 1,699–1,899 with fragments.
   - The 278 calls gained without a MAPQ filter in the fragment emulation have a median of 0% low-MAPQ reads.
   - Controls lose more reads to the filter (6.8% against 5.7% of reads at MAPQ<15, all chromosomes). That shifts the mutant/control library-size ratio by −0.018 log2.
6. **MeCP2-GST DiffBind calls are robust to MAPQ, on the lab's fixed consensus.**
   - Calls at MAPQ 0, 10, 15 and 30 agree with Jaccard ≥0.990.
   - Duplicate collapsing gives Jaccard 0.913–0.915 and 7–9% fewer down calls.
   - No shared call changes sign in any run or setting.
   - The consensus itself is built from MeCP2-GST broad peaks, which are not robust (point 8).
7. **One adult MeCP2-GST BAM is unfiltered.**
   - `S48mut1` (run 250724) is raw sorted Bowtie2 output, with 21.2 M unmapped records. The lab's DiffBind counted its non-proper pairs as well, and its library size is 14% larger than a proper-pair version.
   - Restricting it to proper pairs changes the run from 8,248 to 8,193 calls (Jaccard 0.970).
   - The other 45 lab BAMs checked contain no unmapped records.
   - Severity **minor**.
8. **Peak re-calls.**
   - SEACR re-calls of four RING1B and P12 libraries reproduce the lab peak files (bp Jaccard 0.992–1.000). A MAPQ≥10 filter keeps 96–98% of peaks, and duplicate collapsing keeps 88–97%.
   - The lab's MeCP2-GST peaks are MACS2 broadPeak calls. A BEDPE `--broad --broad-cutoff 0.1` re-call reproduces them (bp Jaccard 0.972–0.975).
   - In that validated configuration, MAPQ≥10 nearly doubles the peak count (+88% and +94%). 49–51% of the Q10 peaks overlap no F0 peak, so this is new territory, not fragmentation of existing peaks.
   - Removing the same number of fragments at random raises the count by 60% (one library, one seed), so the peak count is unstable to sequencing depth.
   - Duplicate collapsing removes 61–66% of MeCP2-GST peaks.
9. **The 500 bp cap cannot be tested from existing alignments.** Lab and Astra alignments both used the default `-X 500`. Discordant pairs are 0.08–2.97% of input pairs. A fitted fragment-length tail suggests 0.7–3.5% of fragments lie beyond 500 bp. Untested, not "no effect".
10. **Note on Opus's lab-BAM parquets.** The half-pair problem in `work/retained/opus/fragments/` was already reported (`code_main` F1) and fixed (`fix_rerun`, 20:48 UTC). The files still carry read-1 MAPQ only, so pair-level MAPQ rules cannot be applied from them.

## Inputs

| Input | Path | Use |
|---|---|---|
| Lab pipeline | `/data2/rs_256/workdir/integrated.sh` (Trimmomatic, `kseq_test`, `bowtie2 --dovetail --phred33`, default `-I 0 -X 500`); `aligned.aug10/integrated.step2.sh` line 58 (`samtools view -f 3 -F 4 -F 8`), Picard MarkDuplicates to `dup.marked/` and `dedup/`, MACS2 `--keep-dup all` and SEACR on `dup.marked` | Settings |
| DiffBind | `/data2/rs_256/workdir/DPA/{diffbind.R, ap_ml_diffbind*.R}`: `dba.count(summits=TRUE)` with no counting options set. DiffBind 3.16.0 and DESeq2 1.46.0 in `envs/diffbind` (also 3.16.0 in `R_env` and `R_pg`) | Counting defaults |
| MeCP2-GST adult | sheet `DPA/samplesheets/MeCP2_adult_Fall2025.csv` (7 v 7); run `DPA/MeCP2/260806_MeCP2_adult_filtered_final` (36,804 sites, 8,248 calls) | Replay, classes, peaks |
| RING1B | sheet `Ring1B_instance_3rep.csv` (260810, 3 v 3); run `DPA/fin_forfigures/260929_adult_Ring1B_3rep` (17,176 sites, 1,850 calls); 260430 pair for classes only | Replay, classes, peaks |
| P12 H2AK119ub | sheet `P12_K119ubsamples_instance.csv` (4 v 4); run `DPA/early/250823_Bap1_early_K119ub` (39,338 sites, 2,838 calls) | Replay, classes, peaks |
| Lab BAMs | `/data2/rs_256/workdir/aligned.aug10/sorted/{*GST-MeCP2*, *RING1B*, P12/*H2AK119ub*}.bam`. `sorted/` precedes MarkDuplicates, so there are no duplicate flags | Fragments with both mates' MAPQ |
| Realigned public fragments | `work/retained/fragments/*.parquet` (adult H2AK119ub 12, H3K27ac 10, H3K27me1 8, H3K4me3 7; lab index; pair-minimum MAPQ; duplicates kept; autosomes only) and `work/retained/opus/fragments_me3_adult/` (H3K27me3 8) | Classes, map, adult ub replay |
| Classes | `work/retained/opus/ub_composition/labels_50bp.npz` (control-defined adult classes, applied unchanged to P12) | Classes |
| Adult ub full peaks | `repos/early-modality/data/PI/adult/K119ub_fullpeak_{up,down,invariant}.bed` (41,354) | Replay labels |
| Opus 1 Mb map | `investigations/ub_composition/specific/results/regional_maps_1mb_by_date.tsv.gz` | Map baseline |

## Method

**Tables.**
- [build_tables.py](code/build_tables.py) writes every job, library and label table.
- `--check` rebuilt all 11 tables byte-identical to the ones used ([log](logs/build_tables_check.log)).
- Pairing units:
  - public libraries: collection date;
  - MeCP2-GST: the sheet's replicate;
  - RING1B: 1/2, 3/4, 5/6 and 9/10;
  - P12: replicate number.

**Fragments.**
- [extract_pairs.py](code/extract_pairs.py) pairs mates by name in one pass over each coordinate-sorted lab BAM (`-f 2 -F 2308`). It keeps both MAPQs and every contig.
- Validated: 6,907,595 pairs equal `samtools view -c -f 66 -F 2308` ([log](logs/extract_test.log)).
- All 30 extractions left 0 unpaired mates ([log](logs/extract_all.log)).

**Filter grid** ([count_filters.py](code/count_filters.py)):

| Setting | Rule |
|---|---|
| F0 | All proper pairs, duplicates kept: lab peaks and tracks |
| Q10, Q15, Q30 | Pair MAPQ (minimum of the two mates) at or above the threshold. This equals DiffBind's per-read rule for counted pairs |
| D | Duplicates collapsed on (chrom, left, span) |
| Q10D, Q15D, Q30D | MAPQ filter, then collapse. Q30D is Opus's composition primary |
| L30, L10 | Only pairs below the threshold |

**Class effects** ([summarize_classes.py](code/summarize_classes.py)):
- Share = class fragments / readable autosomal fragments.
- Per pair: log2(pooled mutant share / pooled control share).
- Delta = setting minus F0 within the pair.
- The Q30D counts equal Opus's `counts_H2AK119ubLate.tsv` for H2AK119ubLateCtrl1 in every class ([log](logs/count_test.log)).

**1 Mb map** ([summarize_megabase.py](code/summarize_megabase.py)): definition from `specific/code/regional_maps.py`. Q30D reproduces Opus's map with maximum |diff| 2.2 × 10⁻¹⁶ over 9,372 values ([log](logs/summarize_megabase.log)).

**DiffBind replay.**
- [diffbind_counts.py](code/diffbind_counts.py) counts fragments overlapping each lab consensus site. A fragment touching two sites is dropped, as with `inter.feature=TRUE`.
- Library size = reads passing the threshold / 2, as `countBam` does in `pv.getCountsLowMem`.
- [deseq_emulate.R](code/deseq_emulate.R) copies DiffBind's `pv.DEinitDESeq2`/`pv.DESeq2`:
  - size factors lib/mean(lib);
  - `estimateDispersions(fitType="local")`;
  - `nbinomWaldTest`;
  - `results()` with default independent filtering, padj NA → 1.
- [diffbind_mapq_default.R](code/diffbind_mapq_default.R) and [diffbind_count_mode.R](code/diffbind_count_mode.R) run DiffBind's own `summarizeOverlaps` call on single BAMs to find the counting mode.
- [double_counts.py](code/double_counts.py) builds the read-level approximation (pair counts × 2).
- [compare_calls.py](code/compare_calls.py), [compare_labels.py](code/compare_labels.py), [call_diagnostics.py](code/call_diagnostics.py), [libsize_shift.py](code/libsize_shift.py) and [site_filter_fractions.py](code/site_filter_fractions.py) produce the summaries.

**Peaks.**
- [peak_recall.sh](code/peak_recall.sh) re-calls peaks:
  - SEACR: `bedtools genomecov` integer fragment pileup, then `SEACR_1.1.sh 0.01 non stringent`;
  - MACS2: `-f BEDPE --keep-dup all`, at q 0.01, q 0.1 or `--broad --broad-cutoff 0.1`.
- [compare_recall.py](code/compare_recall.py) compares the peak sets.
- [macs2_random_control.sh](code/macs2_random_control.sh) is the random-removal control.

## Results

### 1. What the lab actually applies

**MeCP2-GST run.** DiffBind's own counting call on `S47ctrl1` over the 36,804 sites ([log](logs/diffbind_mapq_default.log)):

| minQC | Library size (pairs) | Sites with lab/count within 10⁻⁶ of one constant | r |
|---|---:|---:|---:|
| 0 | 7,412,129 | 95.99% | 0.990 |
| **15** | 6,619,185 | **100.00%** | **1.000000** |
| 30 | 6,557,691 | 95.31% | 0.9994 |

- **Mechanism.** DiffBind 3.16 `pv.check` sets `config$mapQCth <- 15`. `dba.count` passes it to `ScanBamParam(mapqFilter=)` in the default `bUseSummarizeOverlaps=TRUE` path, with `bRemoveDuplicates=FALSE`.
- **Full reproduction.** I counted S48 as the lab did and emulated the run. The result reproduces the lab's FDR<0.05 calls and their signs at **36,804/36,804 sites**: 8,248 calls, 6,483 up and 1,765 down. Spearman(lab Fold, emulated log2FC) = 0.9987. The size factors equal the lab's implied ones (0.7641, 0.8250, …) ([log](logs/call_diagnostics.log), [summary](results/mecp2s48lab_deseq_summary.tsv)).

**P12 H2AK119ub and RING1B runs: reads, not fragments.**
- In all 14 libraries, the lab's implied size factor (raw/normalized) is exactly half my library-size factor ([P12](results/p12ub_250823_count_validation.tsv), [RING1B](results/ring1b_3rep_count_validation.tsv)).
- Both BAMs report `testPairedEndBam` = TRUE ([P12 log](logs/countmode_p12.log), [RING1B log](logs/countmode_ring1b.log)).
- DiffBind's own counting call, fraction of sites exact:

| Mode | P12 mut4 | RING1B mut3 |
|---|---:|---:|
| Single-end, minQC 15 | **93.4%** | **91.8%** |
| Single-end, minQC 0 | 89.9% | |
| Single-end, minQC 30 | 87.6% | |
| Pairs, minQC 15 | 84.3% | |

- No setting tested was exact. The remaining 7–8% may come from a different DiffBind version's overlap rules, or from BAM versions; the P12 sheet's peak names point to differently named copies of these libraries.
- **Doubling the fragment counts reproduces the call totals and sites** ([P12](results/p12ub_250823_x2_calls_by_setting.tsv), [RING1B](results/ring1b_3rep_x2_calls_by_setting.tsv), [log](logs/compare_all.log)):

| Run | Lab calls (up/down) | Reads ≈ 2 × fragments, MAPQ≥15 | Fragments, MAPQ≥15 |
|---|---|---|---|
| P12 H2AK119ub | 2,838 (2,568 / 270) | 2,828 (2,563 / 265), Jaccard 0.974 | 2,042 (1,883 / 159), Jaccard 0.720 |
| RING1B 3-pair | 1,850 (789 / 1,061) | 1,840 (784 / 1,056), Jaccard 0.977 | 1,787 (781 / 1,006), Jaccard 0.948 |

- **Cause, verified.** `dba.count(summits=TRUE)` uses DiffBind's internal read counter. In `pv.counts`, `if (summits != -1) { if (bLowMem == TRUE) { bLowMem <- bRecentered ...` disables `summarizeOverlaps` on the first pass. With `summits=TRUE` (0) there is no recentring pass, so those read counts are final.
- [diffbind_summits_mode.R](code/diffbind_summits_mode.R) ran a real `dba.count` on P12 ctrl3 and mut4 over the 250823 consensus ([log](logs/diffbind_summits_mode.log)):

  | Call | Sites exact (both libraries) | Library sizes |
  |---|---|---|
  | `summits=TRUE` | **39,338/39,338** | 17,898,684 and 13,064,488 reads at MAPQ≥15 |
  | `summits=FALSE` | 82.9–84.3% | pair counts |

  The single-end `summarizeOverlaps` test above (93%) differs because the internal counter's overlap rule is not the same as `summarizeOverlaps`.
- **Which scripts read-count.** `diffbind.R`, `ap_ml_diffbind.R` and `ap_ml_diffbind_peaklist.R` use `summits=TRUE`, so they read-count. `*_summits_false.R` count pairs. `diffbind_html.R` (default `summits=200`) counts pairs on recentred windows.
- **Parity scan.** With read counting, most raw counts are even, because both mates fall in the site. [parity_scan.py](code/parity_scan.py) recovers each library's raw-count unit from the normalized table. Every one of the 31 scanned tables recovered a unit for every library, and the scan agrees with the three verified runs:

  | Run | Mean fraction of even raw counts | Verified mode |
  |---|---:|---|
  | MeCP2 adult | 0.499 | pairs |
  | P12 H2AK119ub 250823 | 0.852 | reads |
  | RING1B 3-pair | 0.881 | reads |

  Over all 31 tables: 4 read-counted, 20 pair-counted and 7 unclear (0.60–0.74). The `260221_H3K36me2_nosummits` run is read-counted (0.753) and `..._summits` is pair-counted (0.513), as the `summits=TRUE` / `summits=200` logic predicts ([table](results/diffbind_parity_scan_by_run.tsv), [log](logs/parity_scan.log)). The scan is predictive for runs without BAMs, and the table is offered to `diffbind_runs`.

**Unfiltered S48mut1.**
- `samtools idxstats` finds 21,217,205 unmapped records in `250724_index_42_..._S48_L007_aligned_reads.bam`. Each of the other 45 MeCP2-GST, RING1B and P12 H2AK119ub BAMs has 0.
- Its header shows `bowtie2 → samtools view -bS → samtools sort`, where S47's shows `samtools view -bh -f 3 -F 4 -F 8` ([log](logs/bam_idxstats.log)).
- The lab column equals DiffBind's count of the file as it is (all sites).
- Library size is 7,146,834, against 6,255,877 for proper pairs.
- With proper pairs only, the run gives 8,193 calls (6,534 up, 1,659 down): 8,095 shared with the lab, Jaccard 0.970, no sign disagreements ([table](results/mecp2_adult_calls_by_setting.tsv)).

### 2. Per-library MAPQ and duplicates

[Per library](results/library_qc.tsv) · [by genotype](results/library_qc_by_genotype.tsv) · [mutant − control by pair](results/library_qc_mut_minus_ctrl_by_pair.tsv). Proper autosomal pairs, pair-minimum MAPQ.

| Mark | Genotype | MAPQ<10 | MAPQ<30 | Duplicates | Median span |
|---|---|---:|---:|---:|---:|
| Adult H2AK119ub (public) | ctrl / mut | 4.43% / 3.76% | 5.15% / 4.45% | 15.8% / 14.5% | 142 / 150 |
| P12 H2AK119ub (lab) | ctrl / mut | 5.67% / 4.74% | 6.25% / 5.29% | 16.4% / 16.0% | 152 / 159 |
| MeCP2-GST adult (lab) | ctrl / mut | 8.36% / 8.17% | 9.22% / 9.01% | 11.7% / 12.5% | 138 / 140 |
| RING1B adult (lab) | 8 libraries | 3.7–7.9% | 4.3–8.9% | **42–81%** | 144–174 |
| Adult H3K27ac / me1 / me3 / H3K4me3 (public) | controls | 2.7 / 8.9 / 3.0 / 1.9% | | 15 / 22 / 13 / 23% | |

- **Genotype difference.** In adult H2AK119ub, mutants have 0.62–0.70 points fewer MAPQ<10 pairs on all 4 dates.
- **DiffBind denominator.** The library-size quantity (reads failing MAPQ≥15, all chromosomes) differs by genotype too: in P12, 6.8% of control reads against 5.7% of mutant reads ([shifts](results/libsize_genotype_shift.tsv)).
- **Where removed reads land.** Mostly quiet intergenic chromatin: 39–66% of MAPQ<10 fragments (H3K4me3 39%, the rest 55–66%), against 4–32% of all fragments. MeCP2-GST also puts 15% in active sites, against 9% overall ([composition](results/lowmapq_class_composition.tsv)).
- **Inside the lab's DiffBind sites** the median low-MAPQ fraction is 0. Differential sites with more than 50% MAPQ<10 reads in either genotype ([log](logs/site_fractions_lab_runs.log), [adult ub](logs/site_fractions_adultub.log)):

| Run | Calls with >50% MAPQ<10 |
|---|---:|
| MeCP2-GST | 7/8,248 |
| RING1B | 0/1,849 |
| P12 H2AK119ub | 2/2,837 |
| Adult H2AK119ub full peaks | 15/21,568 |

- **RING1B duplicates.** Every RING1B site is more than 50% duplicates.

### 3. Genotype effects per chromatin class

[Compact table](results/class_effects_compact.tsv) · [all deltas with per-pair ranges](results/class_filter_deltas.tsv) · [by pair](results/class_effects_by_pair.tsv).

Values are mean log2 mutant/control share over pairs.

| Mark (pairs) | Class | F0 (lab) | Q15 | Q30D (Opus) | Q30D − F0 |
|---|---|---:|---:|---:|---:|
| Adult H2AK119ub (4) | quiet | −0.163 | −0.165 | −0.165 | −0.002 |
| | me3_only | −0.154 | −0.164 | −0.164 | −0.010 |
| | me3 − quiet | +0.008 | +0.000 | +0.001 | −0.007 |
| | DiffBind up / down | +0.724 / −0.506 | +0.713 / −0.517 | +0.711 / −0.511 | −0.013 / −0.005 |
| P12 H2AK119ub (4) | me3 − quiet | +0.003 | −0.017 | −0.019 | −0.021 |
| | DiffBind up | +0.355 | +0.340 | +0.340 | −0.015 |
| Adult H3K27me3 (3) | me3 − quiet | −0.303 | −0.314 | −0.307 | −0.004 |
| | active | +0.673 | +0.679 | +0.687 | +0.014 |
| MeCP2-GST adult (7) | DiffBind up / down | +0.572 / −0.304 | +0.571 / −0.308 | +0.557 / −0.296 | −0.015 / +0.008 |
| H3K4me3 (2) | me3_only | +0.158 | +0.151 | +0.095 | **−0.063** (duplicates) |
| RING1B (4, see note) | me3 − quiet | −0.559 | −0.554 | −0.497 | **+0.062** |

Maximum |mean delta| over classes, relative to F0:

| Mark | Q10 | Q30 | D | Q30D |
|---|---:|---:|---:|---:|
| Adult H2AK119ub | 0.013 | 0.016 | 0.005 | 0.013 |
| P12 H2AK119ub | 0.019 | 0.020 | 0.006 | 0.021 |
| H3K27ac | 0.011 | 0.012 | 0.011 | 0.015 |
| H3K27me1 | 0.013 | 0.014 | 0.012 | 0.026 |
| H3K27me3 | 0.011 | 0.012 | 0.010 | 0.014 |
| H3K4me3 | 0.008 | 0.007 | 0.056 | 0.063 |
| MeCP2-GST | 0.004 | 0.004 | 0.014 | 0.015 |
| RING1B | 0.020 | 0.022 | 0.049 | 0.070 |

- **Largest single-pair deltas:**
  - MeCP2-GST active class at Q10: −0.048 to +0.123 across pairs, mean about 0.
  - RING1B me3 − quiet at D: 0.22 in 260810_p3.
- **Sign.** No class effect with |F0| > 0.03 changes sign.
- **RING1B is reported per pair, not pooled.** The pooled rows include the 260430 pair (the lab says to ignore it) and the two 260810 mutants that keep floxed Bap1 DNA (index_2, index_4; [settle_ctrl3](../settle_ctrl3/README.md)).

  | Pair | me3_only | DiffBind-down class |
  |---|---:|---:|
  | 260810_p1 (index_1/2) | +0.124 | −0.027 |
  | 260810_p2 (index_3/4) | −0.278 | −0.451 |
  | 260810_p3 (index_5/6) | −0.939 | −1.157 |

  This pattern is consistent with settle_ctrl3. Any RING1B summary belongs to `ring1b_propagation`.

### 4. The 1 Mb map and its low-mappability losses

[Filters](results/megabase_ub_filters.tsv) · [maps](results/megabase_ub_maps.tsv.gz) · [chr8 block](results/megabase_chr8_block.tsv) · [all marks](results/megabase_all_marks_filters.tsv) · [log](logs/summarize_megabase.log).

| Adult H2AK119ub map | r with Q30D | 20 strongest loss Mb | 100 loss Mb | 20 gain Mb | Max single-Mb change |
|---|---:|---:|---:|---:|---:|
| F0 (lab) | 0.998 | −0.698 | −0.627 | +1.034 | 0.40 (chr7:22) |
| Q10 / Q15 / Q30 | 1.000 | −0.754 / −0.756 / −0.753 | −0.643 | +1.031 | ≤0.11 |
| D | 0.998 | −0.701 | −0.628 | +1.032 | 0.41 |
| Q30D (Opus; reproduced) | 1 | −0.747 | −0.642 | +1.030 | 0 |
| Low-MAPQ (<30) fragments only | 0.723 | −0.456 | −0.346 | +1.044 | — |

- **What is new here.** The red team compared whole-bin maps on unique fragments. This table adds the quiet-chromatin map itself, the duplicate-kept setting and the low-MAPQ-only map.
- **The lab setting makes the loss tail about 0.05 log2 shallower.** Duplicate collapsing has no effect.
- **Low-MAPQ fragments alone show the same megabase pattern** (r 0.72), so the filter does not create the tail.
- **Low-MAPQ fraction by genotype.** The mutant/control log2 ratio of the low-MAPQ fraction is +0.057 at the 20 loss Mb and +0.097 at the 100 loss Mb. It does not replicate between dates (r −0.05 to +0.18).
- **Other marks.** MAPQ settings move their maps little: r(F0, Q30D) is 0.993 for H3K27me3, 0.992 for MeCP2-GST, 0.961 for H3K4me3 and 0.932 for RING1B.
- **chr8 30–43 Mb**, the Math1-Cre haplotype block, is excluded from the map by the Cre blacklist.
  - In adult H2AK119ub, mutant/control log2 of MAPQ<30 fragments there is +0.83, +1.10, +0.14 and +3.25 on the four dates (mean +1.33). The 2025-05-14 pair drives the mean, but 3 of 4 dates exceed +0.8.
  - The whole-bin readable ratio falls from +0.136 at F0 to +0.081 at Q30.
  - This fits mismatch-lowered MAPQ on a non-B6 haplotype carried by all mutants and some controls (red-team incidental). Here MAPQ filtering removes mutant reads selectively.
  - The MeCP2-GST run has 44 of its 8,248 calls (43 up) among the block's 133 sites, against 22% genome-wide. Filters leave this at 43–45 ([log](logs/call_diagnostics.log)).

### 5. DiffBind calls by filter

FDR < 0.05. J = Jaccard with the same run's reference emulation (Q15, or Q15x2 for the read-level rows). No setting produces a sign disagreement among shared calls in any run.

| Run (lab calls) | Emulation | Q0 (no MAPQ) | Q10 | Q15 (lab) | Q30 | Q0D | Q15D | Q30D |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| **MeCP2-GST adult (8,248)** | fragments; exact with lab S48 | 8,128 (J 0.990) | 8,191 | 8,193 | 8,212 (J 0.993) | 8,024 (J 0.915) | 8,084 (J 0.915) | 8,086 (J 0.913) |
| up / down | | 6,520 / 1,608 | 6,533 / 1,658 | 6,534 / 1,659 | 6,544 / 1,668 | 6,511 / 1,513 | 6,536 / 1,548 | 6,542 / 1,544 |
| **RING1B 3-pair (1,850)** | reads (×2), lab-like | 1,612 (J 0.872) | — | 1,840 | 1,874 (J 0.978) | **1,121 (J 0.520)** | **1,280 (J 0.574)** | **1,297 (J 0.576)** |
| up / down | | 703 / 909 | | 784 / 1,056 | 796 / 1,078 | 557 / 564 | 631 / 649 | 634 / 663 |
| | fragments | 1,570 (J 0.874) | 1,776 | 1,787 | 1,813 | 849 (J 0.448) | 1,017 (J 0.518) | 1,009 (J 0.514) |
| **P12 H2AK119ub (2,838)** | reads (×2), lab-like | 3,102 (J 0.893) | — | 2,828 | 2,813 (J 0.977) | 3,441 (J 0.704) | 3,233 (J 0.718) | 3,191 (J 0.718) |
| up / down | | 2,860 / 242 | | 2,563 / 265 | 2,546 / 267 | 3,181 / 260 | 2,930 / 303 | 2,889 / 302 |
| | fragments | 2,297 (J 0.870) | 2,058 | 2,042 | 2,025 (J 0.974) | 1,899 (J 0.718) | 1,699 (J 0.694) | 1,718 (J 0.695) |
| **Adult H2AK119ub full peaks (21,568 autosomal labels)** | fragments, realigned public data (J 0.942 against lab labels at Q15) | 20,953 (J 0.975) | 21,012 | 21,006 | 20,993 (J 0.990) | 21,437 (J 0.927) | 21,388 (J 0.930) | 21,438 (J 0.928) |
| up / down | | 16,426 / 4,527 | 16,224 / 4,788 | 16,215 / 4,791 | 16,185 / 4,808 | 16,649 / 4,788 | 16,423 / 4,965 | 16,430 / 5,008 |

Tables: [MeCP2](results/mecp2_adult_calls_by_setting.tsv) · [RING1B](results/ring1b_3rep_calls_by_setting.tsv) · [RING1B ×2](results/ring1b_3rep_x2_calls_by_setting.tsv) · [P12](results/p12ub_250823_calls_by_setting.tsv) · [P12 ×2](results/p12ub_250823_x2_calls_by_setting.tsv) · [adult ub](results/adultub_fullpeak_calls_by_setting.tsv) · [library-size shifts](results/libsize_genotype_shift.tsv) · [match by setting](results/p12ub_250823_count_match_by_setting.tsv).

**Mechanism.** The calls move mainly through the library-size denominator:
- The sites themselves hold almost no low-MAPQ reads (section 2).
- P12: Q0 against Q15 shifts the mutant/control library-size ratio by −0.018 log2. The 278 calls gained at Q0 (fragment emulation; 277 up) have a median of 0% MAPQ<10 reads.
- RING1B: collapsing duplicates moves per-pair library-size ratios by −1.37 to +1.18 log2 and removes 64–74% of reads.
- The log2FC rank correlation with the reference stays ≥0.946 everywhere.

**Emulation limits.**
- The read-level (×2) rows approximate per-mate counting by doubling pair counts. Fragments with one mate outside a site, or spanning a site without either mate in it, are mis-weighted. Call totals still match the lab within 0.5%.
- Public adult parquets are autosomal only: 502 chrX full-peak sites were not counted, and their library sizes are autosomal.
- Unplaced-contig sites were dropped: 23 in each of the RING1B and P12 runs (1 lab call each).

### 6. Peak re-calls

[Overlap table](results/peak_recall_overlap.tsv) · [logs](logs/compare_recall.log) ([SEACR and q 0.01](logs/peak_recall.log), [q 0.1](logs/peak_recall_q01.log), [broad](logs/peak_recall_broad.log), [random control](logs/macs2_random_control.log), [under-120 bp probe](logs/mecp2_lt120_probe.log)).

**SEACR** (RING1B 260810 pair 3; P12 H2AK119ub pair 1). The F0 re-call reproduces the lab's blacklist-subtracted files, which validates the route.

| Library | F0 against lab: peaks (lab), bp Jaccard | Q10 against F0: peaks, bp J, F0 peaks kept | D against F0: peaks, bp J, F0 peaks kept |
|---|---|---|---|
| RING1B 260810_5 ctrl | 15,223 (15,220), 1.000 | 14,888, 0.966, 96.5% | 15,433, 0.906, 92.0% |
| RING1B 260810_6 mut | 19,710 (19,646), 0.998 | 19,331, 0.957, 96.4% | 19,872, 0.858, 88.4% |
| P12 H2AK119ub ctrl1 | 36,479 (36,493), 0.992 | 36,007, 0.971, 97.6% | 36,618, 0.927, 94.5% |
| P12 H2AK119ub mut1 | 29,044 (29,070), 0.995 | 28,673, 0.976, 97.8% | 29,233, 0.949, 96.5% |

SEACR's `0.01` mode keeps the top 1% of signal blocks, so counts barely move. The filters change which blocks qualify.

**MACS2 (MeCP2-GST S1ctrl1 and S2mut1).** The lab files have 9 columns (broadPeak) and a minimum −log10 q of 1.01.

| Configuration | F0 against lab: peaks (lab), bp J |
|---|---|
| BEDPE narrow, q 0.01 | 15,113 / 24,002 (56,493 / 62,281), 0.18–0.26 |
| BEDPE narrow, q 0.1 | 47,774 / 56,629, 0.56–0.60 |
| BEDPE under-120 bp, q 0.01 / 0.1 (S1 only) | 1,763 / 10,911 |
| **BEDPE `--broad --broad-cutoff 0.1`** | **55,200 / 60,961, 0.975 / 0.972** (97.6–97.7% of lab peaks recovered) |

In the validated broad configuration:

| Library | F0 | Q10 | D | Random removal of the same number of fragments as Q10 (S1; seed 1) |
|---|---:|---:|---:|---:|
| S1ctrl1 | 55,408 | 107,316 (+94%; 95.6% of F0 peaks kept) | 18,649 (−66%; 33% kept) | 88,385 (+60%) |
| S2mut1 | 61,167 | 114,787 (+88%; 96.6% kept) | 23,995 (−61%; 38% kept) | — |

- **New peaks, not fragments.** 49–51% of Q10 peaks overlap no F0 peak, so the MAPQ response adds new territory rather than splitting existing peaks.
- **Peak count follows depth.** Random removal of the same 830,225 fragments reproduces about two-thirds of the response (one library, one seed). The MeCP2-GST broad-peak count therefore depends on depth at these cutoffs.
- **Mechanism, a hypothesis.** Integer pileups near the threshold cross it as the background changes. Only part of the response is specific to the low-MAPQ reads.
- **Duplicates.** Collapsing them removes two-thirds of peaks.
- **Consequence.** The MeCP2-GST peak universe is unstable to read handling and depth. The DiffBind calls tested on the lab's fixed consensus are not (section 5).
- **Process note.** I edited `peak_recall.sh` while the two q 0.01 Q10 MeCP2 jobs were running. Both stopped on an unbound variable at the final `echo`, after MACS2 had finished. Their logs end in "Done!", and those outputs are used as they are.

### 7. Fragments over 500 bp

- Not testable from existing alignments: the lab BAMs and Astra's realignments both use the default `-X 500`.
- In the lab Bowtie2 logs, discordant-once pairs are 0.08–2.97% of input pairs (RING1B 260810, P12 H2AK119ub, H3K27ac and H3K27me3). This is an upper bound that also includes other discordance.
- Fitting an exponential to each library's 350–500 bp histogram suggests 0.7–3.5% of retained pairs lie beyond 500 bp ([table](results/span_tail_extrapolation.tsv), [log](logs/span_tail.log)).
- The mutant − control difference is mostly within ±0.02 per pair. The exceptions are H3K27me3 2024-07-25 (+0.036) and H3K4me3 2024-07-25 (−0.059).
- The effect on class shares is untested. A realignment of one pair with `-X 1000` would answer it.

## Limitations

- **Pairing units.** Public collection dates are not same-animal pairs, and P12 lab pairs follow the sheet's replicate numbers. Pair ranges are descriptive.
- **Class labels** are adult control classes, applied unchanged to P12.
- **Coordinate collapsing** is not Picard: it ignores orientation and soft clips, and can merge true MNase fragments that share endpoints. For RING1B, most collapsed pairs are probably PCR copies; this is not proven.
- **Emulations.** The MeCP2 emulation is exact. For RING1B and P12, the counting mode is verified exactly (`summits=TRUE` read counts), but my filter deltas use the ×2 approximation. That approximation matches call totals within 0.5% and the lab calls at Jaccard 0.97–0.98, so the filtered rows are approximate. An exact version would rerun `dba.count(summits=TRUE)` on filtered BAMs.
- **Parity scan.** The scan is a statistical classifier, checked against three runs. It is not a check of each run's script.
- **Not re-extracted:** P12 H3K27ac/H3K27me3 lab BAMs, P13/P12 MeCP2-GST and H2A.Z sheets. Adult H2AK119ub, H3K27ac, H3K27me3 and H3K4me3 lab BAMs are absent on EC2, so those marks rely on the realigned public FASTQs. Their MAPQ comes from Bowtie2 2.5.4, not the lab's 2.4.2.
- **Peak re-calls** cover two libraries per mark. MeCP2-GST covers one pair, in one configuration validated at bp Jaccard 0.97.
- **Shared inputs.** I reused Opus's class labels and map definition and reproduced both exactly. The DiffBind emulation is my own, validated against lab outputs.

## Proposed corrections and register entries

These are for primary Opus. I edited no shared file.

1. **UP1 / CM5 (coverage matrix)** — **major** (interpretation). Replace "No MAPQ filter before peak calling" with:

   > Peak calls and bigWig tracks use all proper pairs (no MAPQ filter, duplicates kept). DiffBind counts apply MAPQ≥15 per read (DiffBind 3 default `mapQCth`; exact on the MeCP2 adult run, best fit for the P12 H2AK119ub and RING1B runs), duplicates kept.
2. **P12 H2AK119ub run `250823_Bap1_early_K119ub` (2,838 calls)** — **major** (−28%).
   - It counted each mate as a read: `dba.count(summits=TRUE)` uses DiffBind's internal read counter (verified exactly).
   - My fragment-count emulation of the same model gives 2,042 calls (1,883 up, 159 down; Jaccard 0.72).
   - The real replacement is a lab recount with `summits=FALSE`, or with `summits=200` if 401 bp windows are wanted.
   - "Few P12 differential peaks" survives.
   - The same applies to any run made with `diffbind.R` or `ap_ml_diffbind*.R` with `summits=TRUE`. The parity scan flags four, and the paper runs without count tables are unknown.
3. **RING1B run `260929_adult_Ring1B_3rep` (1,850 calls)** — **major** for any RING1B call count.
   - Counting fragments: 1,787 calls.
   - Collapsing duplicates (42–81% of pairs): 1,121–1,297 calls, down calls 564–663 instead of 1,061.
   - Combine with settle_ctrl3 (2 of 3 mutants undeleted) before quoting any number.
4. **MeCP2 adult run** — **minor**. S48mut1 entered unfiltered. With proper pairs only: 8,193 calls (6,534 up, 1,659 down) against 8,248, 6,483 and 1,765; Jaccard 0.970.
5. **MeCP2-GST peak universe** — **minor/open**. The lab's peaks are MACS2 broadPeak (`--broad-cutoff 0.1`, all fragments). Their number nearly doubles with MAPQ≥10 or with 10% fewer reads, and falls by two-thirds with duplicate collapsing. Peak counts or overlaps that depend on this universe should be treated as threshold-dependent.
6. **Opus composition and map** — **note**. No headline changes: class effects move ≤0.026 between Q30D and F0, except H3K4me3 and RING1B. Add to the map caveat: "the MAPQ≥30 filter deepens the 20-megabase loss tail by ~0.05 log2 (−0.747 vs −0.698 with all reads); low-MAPQ fragments alone reproduce the map at r 0.72".
7. **chr8 30–43 Mb** — **minor**. Mutant H2AK119ub reads there carry many more MAPQ<30 pairs (+1.33 log2, one date +3.25). The MeCP2 run keeps 44 calls (43 up) in this Cre-haplotype block. Mask it in genotype contrasts.
8. **Register entries** (post hoc checks):
   - *AF1.* "Lab DiffBind counts are unfiltered by MAPQ." Rejected: MAPQ≥15 (exact for MeCP2).
   - *AF2.* "All lab DiffBind runs count fragments." Rejected: `dba.count(summits=TRUE)` counts reads (exact on P12 data). 4 of 31 count tables are read-counted and 7 are unclear.
   - *AF3.* "Lab-setting reads change Opus's class conclusions." Not supported: |Δ| ≤0.026, except duplicate effects in H3K4me3 and RING1B.
   - *AF4.* "The 1 Mb low-mappability loss tail is made by the MAPQ filter." Not supported.
   - *AF5.* "RING1B differential calls are robust to duplicates." Rejected.
   - *AF6.* "Lab peak sets are robust to read filters." Supported for SEACR (96–98% of peaks kept at MAPQ≥10, 88–97% after duplicate collapsing). Rejected for MeCP2-GST MACS2 broad peaks.
   - *AF7.* "The 500 bp cap biases genotype effects." Untested; an extrapolated ≤3.5% of fragments is at stake.

## Reproduce

```bash
cd /data2/codex/research/reviews/opus_audit/align_filters
PY=/data2/codex/work/environments/astra/bin/python; RS=/home/ubuntu/miniconda3/envs/diffbind/bin/Rscript
S=/data2/codex/work/scratch/opus_audit/align_filters
$PY code/build_tables.py                         # job, library and label tables (--check: rebuild elsewhere and compare)
bash code/run_extract.sh                         # 29 lab BAMs -> $S/frags/*.parquet (two at a time)
bash code/run_public_counts.sh                   # 45 public parquets -> $S/counts
for m in MeCP2adult_ RING1B_ P12ub_; do bash code/run_lab_counts.sh $m; done
$PY code/summarize_classes.py; $PY code/summarize_megabase.py; $PY code/span_tail.py
$RS code/diffbind_mapq_default.R <S47 BAM> S47ctrl1 $S/mapq_default_S47.tsv          # and <S48 BAM> S48mut1 ... 15
$RS code/diffbind_count_mode.R <BAM> <lab normalized_counts.csv> <column> TRUE 15 <out.tsv>
$RS code/diffbind_summits_mode.R $S/summitsmode_p12                                     # real dba.count summits TRUE vs FALSE (P12 ctrl3, mut4)
$PY code/parity_scan.py results/diffbind_parity_scan.tsv                               # counting mode of every DPA count table
for run in mecp2_adult ring1b_3rep p12ub_250823; do                                   # sites = lab *_normalized_counts.csv
  $PY code/diffbind_counts.py <run normalized_counts.csv> $S/dbrep/$run code/runs/$run.tsv
  $RS code/deseq_emulate.R $S/dbrep/$run code/runs/$run.tsv Q0,Q10,Q15,Q30,Q0D,Q15D,Q30D $S/dbrep/$run; done
$PY code/diffbind_counts.py $S/adultub_fullpeak_union.bed $S/dbrep/adultub_fullpeak code/runs/adultub_fullpeak.tsv
$PY code/call_diagnostics.py && $RS code/deseq_emulate.R $S/dbrep/mecp2s48lab code/runs/mecp2_adult.tsv Q15LAB $S/dbrep/mecp2s48lab && $PY code/call_diagnostics.py --after-deseq
for run in p12ub_250823 ring1b_3rep; do $PY code/double_counts.py $S/dbrep/$run; $RS code/deseq_emulate.R $S/dbrep/$run code/runs/$run.tsv Q0x2,Q15x2,Q30x2,Q0Dx2,Q15Dx2,Q30Dx2 $S/dbrep/${run}x2; done
$PY code/compare_calls.py ... ; $PY code/compare_labels.py ... ; $PY code/libsize_shift.py ; $PY code/site_filter_fractions.py ...
xargs -P 2 -L 1 bash code/peak_recall.sh < code/recall_jobs.txt   # also recall_jobs_q01.txt, recall_jobs_broad.txt
bash code/macs2_random_control.sh; MPLCONFIGDIR=$S/mpl $PY code/compare_recall.py results/peak_recall_overlap.tsv
```

**Tools.** samtools 1.22 and bedtools from `mariner_env`; MACS2 from `envs/cleave`; SEACR 1.1 from `/home/ubuntu/cutruntools`, using R from `envs/diffbind`.

**Data.** Large intermediates are in `$S` (fragment parquets, count matrices, peak files). Every log carries UTC timestamps.
