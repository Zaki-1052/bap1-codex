<!-- research/reviews/opus_audit/align_filters/README.md -->
# W3-09 · Lab alignment filters: MAPQ, duplicates and the 500 bp cap

Delegate of primary Opus. Closing-audit unit `align_filters`. Started 19:32 UTC, December 19, 2026.
I wrote only inside this folder and `work/scratch/opus_audit/align_filters/`.

## Claim under audit

Coverage matrix row UP1 and note CM5 (`reviews/opus_audit/coverage_matrix/README.md`):

> No MAPQ filter before peak calling (MAPQ<10 in 5.5%, 5.8%, 10.8% of sampled reads); no fragments over 500 bp (bowtie2 default `-X 500` with `-f 3`); duplicates kept.

The task asked how much each filter changes:
- genotype effects per chromatin class;
- the poorly mappable losses in Opus's 1 Mb map;
- DiffBind and peak calls, especially for MeCP2-GST.

## Answer in brief

1. **The premise needs one correction.** Peak calls (SEACR and MACS2) and bigWig tracks use every proper pair, with duplicates kept and no MAPQ filter. The **DiffBind counts do not**: DiffBind 3 applies `mapQCth = 15` per read by default. I verified this exactly on the lab's own MeCP2 run (36,804/36,804 sites at one constant ratio). My emulation then reproduces the run's 8,248 calls (6,483 up, 1,765 down) exactly. Every lab differential call is therefore MAPQ≥15 with duplicates kept. Coverage rows UP1/CM5 should say so.
2. **MAPQ filtering hardly matters for class-level genotype effects or the 1 Mb map.**
   - Opus's composition primary is MAPQ≥30 with duplicates collapsed (Q30D). Moving to the lab setting (all MAPQ, duplicates kept; F0) changes every class's mean log2 mutant/control share by at most 0.021 for H2AK119ub (adult and P12), H3K27ac, H3K27me1, H3K27me3 and MeCP2-GST.
   - H3K4me3 changes by up to 0.063, and RING1B by up to 0.070 (0.22 in single pairs). Both effects come from duplicates.
   - The adult H2AK119ub 1 Mb map at F0 correlates with Opus's map at r = 0.998.
   - **The MAPQ filter deepens the low-mappability loss tail by about 0.05 log2.** The 20 strongest loss megabases average −0.698 at F0 against −0.747 at Q30D; duplicate collapsing adds nothing.
   - Low-MAPQ fragments alone reproduce the map's shape at r = 0.72, so the tail is not made by the filter.
3. **Duplicates matter for RING1B.**
   - RING1B libraries are 42–81% coordinate duplicates.
   - Collapsing them halves the emulated 3-pair DiffBind calls, from 1,787 to 849–1,017 (Jaccard 0.45–0.52). Down calls fall from 1,006 to 387–459.
   - Duplicate fractions differ by up to 0.35 within a pair, which moves library sizes by up to ±1.3 log2 per pair.
4. **Filters move P12 H2AK119ub calls through the library-size denominator, not through the reads at the sites.**
   - Without any MAPQ filter, the emulation gains 278 calls (277 up), +12% over the MAPQ≥15 setting.
   - Those 278 sites contain essentially no low-MAPQ reads (median 0%).
   - Controls carry more low-MAPQ reads (6.8% against 5.7% of pairs). Including those reads shifts the mutant/control library-size ratio by −0.018 log2, enough to push borderline gains over FDR 0.05.
   - Duplicate collapsing changes 28–31% of P12 calls (Jaccard 0.69–0.72).
5. **MeCP2-GST calls are robust to MAPQ.** Calls at MAPQ 0, 10, 15 and 30 agree with Jaccard ≥0.990. Duplicate collapsing gives Jaccard 0.913–0.915 and 7–9% fewer down calls. No shared call changes sign.
6. **New finding: one adult MeCP2-GST BAM is unfiltered.**
   - `S48mut1` (run 250724, P90 mut1) in the `MeCP2_adult_Fall2025` sheet is raw sorted Bowtie2 output: 21.2 M unmapped records, and 23.1 M records without the proper-pair flag.
   - The lab's DiffBind counted it as it is, including non-proper pairs (exact match).
   - Its library size is therefore 14% larger than a proper-pair version (7,146,834 against 6,255,877).
   - Restricting S48 to proper pairs changes the run from 8,248 to 8,193 calls (Jaccard 0.970).
   - The other 45 lab BAMs checked (MeCP2, RING1B, P12 H2AK119ub) contain no unmapped records.
7. **The 500 bp cap cannot be tested from existing alignments.** Both the lab BAMs and Astra's realignments use Bowtie2's default `-X 500`. Discordant pairs are 0.08–2.97% of input pairs. A fitted tail suggests 0.7–3.5% of fragments lie beyond 500 bp. Untested, not "no effect".
8. **Peak re-calls.**
   - SEACR re-calls of four lab libraries reproduce the lab peak files (bp Jaccard 0.992–1.000).
   - A MAPQ≥10 filter keeps 96–98% of peaks.
   - Duplicate collapsing replaces 3.5–12% of peaks (RING1B mutant 11.6%).
   - MeCP2-GST MACS2 peak counts swing from −66% to +90% with the filters near permissive thresholds. I could not reproduce the lab's MACS2 configuration, so this is indicative only ([section 6](#6-peak-re-calls-seacr-and-macs2)).

**Severity:** no critical finding. Major findings, by item:
- 1: a fact correction that changes how UP1/CM5 should be read.
- 3: RING1B calls depend on duplicates.
- 6: the unfiltered S48 BAM.

The rest are minor or notes.

## Inputs

| Input | Path | Use |
|---|---|---|
| Lab pipeline | `/data2/rs_256/workdir/integrated.sh` (Trimmomatic, `kseq_test`, `bowtie2 --dovetail --phred33`, default `-I 0 -X 500`); `aligned.aug10/integrated.step2.sh` line 58 (`samtools view -f 3 -F 4 -F 8`), Picard MarkDuplicates to `dup.marked/` and `dedup/`, MACS2 `--keep-dup all` and SEACR on `dup.marked` | Settings |
| DiffBind | `/data2/rs_256/workdir/DPA/diffbind.R` (`dba.count(summits=TRUE)`, defaults otherwise); DiffBind 3.16.0 and DESeq2 1.46.0 in `/home/ubuntu/miniconda3/envs/diffbind` | Counting defaults |
| MeCP2-GST adult | sheet `DPA/samplesheets/MeCP2_adult_Fall2025.csv` (7 v 7); run `DPA/MeCP2/260806_MeCP2_adult_filtered_final/*{_diffbind_results.txt,_normalized_counts.csv}` (36,804 sites, 8,248 FDR<0.05) | DiffBind replay, classes |
| RING1B | sheet `Ring1B_instance_3rep.csv` (260810, 3 v 3); run `DPA/fin_forfigures/260929_adult_Ring1B_3rep` (17,176 sites, 1,850 calls); 260430 pair for classes only | DiffBind replay, classes |
| P12 H2AK119ub | sheet `P12_K119ubsamples_instance.csv` (4 v 4); run `DPA/early/250823_Bap1_early_K119ub` (39,338 sites, 2,838 calls) | DiffBind replay, classes |
| Lab BAMs | `/data2/rs_256/workdir/aligned.aug10/sorted/{*GST-MeCP2*, *RING1B*, P12/*H2AK119ub*}.bam` (29 BAMs; `sorted/` precedes MarkDuplicates, so no duplicate flags) | Fragments with both mates' MAPQ |
| Realigned public fragments | `/data2/codex/work/retained/fragments/*.parquet` (adult H2AK119ub 12, H3K27ac 10, H3K27me1 8, H3K4me3 7; lab index, Bowtie2 2.5.4, pair-minimum MAPQ, duplicates kept) and `work/retained/opus/fragments_me3_adult/` (H3K27me3 8) | Classes, map, adult ub replay |
| Classes | `work/retained/opus/ub_composition/labels_50bp.npz` (control-defined adult classes; applied unchanged to P12) | Classes |
| Adult ub full peaks | `repos/early-modality/data/PI/adult/K119ub_fullpeak_{up,down,invariant}.bed` (41,354) | Replay labels |
| Opus 1 Mb map | `research/investigations/ub_composition/specific/results/regional_maps_1mb_by_date.tsv.gz` | Map baseline |

## Method

**Fragments.**
- [extract_pairs.py](code/extract_pairs.py) pairs mates by name in one pass over each coordinate-sorted lab BAM (`-f 2 -F 2308`) and stores both mates' MAPQ.
- Validated: 6,907,595 pairs equal `samtools view -c -f 66 -F 2308` for RING1B 260430_9 ([log](logs/extract_test.log)).
- No unpaired mates were left in any of the 30 BAMs ([log](logs/extract_all.log)).
- I did not reuse the MAPQ column of `work/retained/opus/fragments/*.parquet`. It holds read-1 MAPQ only, and those files keep only pairs with read 1 leftmost (TLEN>0): 6,848,296 of 14,222,856 pairs (48%) for P12 ctrl1. That is a strand-random half and harmless for shares, but it does not allow pair-level MAPQ rules.

**Filter grid** ([count_filters.py](code/count_filters.py)):

| Setting | Rule |
|---|---|
| F0 | All proper pairs, duplicates kept: lab peaks and tracks |
| Q10, Q15, Q30 | Pair MAPQ (minimum of the two mates) at or above the threshold. Q15 is DiffBind's per-read rule |
| D | Duplicates collapsed on (chrom, left, span) |
| Q10D, Q15D, Q30D | MAPQ filter, then collapse. Q30D is Opus's composition primary |
| L30, L10 | Only pairs below the threshold, to show where removed reads land |

**Class effects** ([summarize_classes.py](code/summarize_classes.py)):
- Share = class fragments / readable autosomal fragments.
- Per pair: log2(pooled mutant share / pooled control share).
- Pairs are collection dates for public data and same-run replicate pairs for lab BAMs.
- Delta = setting minus F0 within the pair.
- Validation: the Q30D counts reproduce Opus's `counts_H2AK119ubLate.tsv` for H2AK119ubLateCtrl1 in every class ([log](logs/count_test.log)).

**1 Mb map** ([summarize_megabase.py](code/summarize_megabase.py)): definition copied from `specific/code/regional_maps.py`. The Q30D map reproduces Opus's file with maximum |diff| 2.2 × 10⁻¹⁶ over 9,372 date-megabase values ([log](logs/summarize_megabase.log)).

**DiffBind replay.**
- [diffbind_counts.py](code/diffbind_counts.py) counts fragments overlapping each lab consensus site. A fragment touching two sites is dropped, as with `inter.feature=TRUE`.
- Library size = reads passing the MAPQ threshold / 2, as in `countBam` in `pv.getCountsLowMem`.
- [deseq_emulate.R](code/deseq_emulate.R) copies `pv.DEinitDESeq2`/`pv.DESeq2`:
  - size factors lib/mean(lib) (`pv.normfacsLIB`);
  - `estimateDispersions(fitType="local")`;
  - `nbinomWaldTest`;
  - `results()` with default independent filtering, padj NA → 1.
- [compare_calls.py](code/compare_calls.py) validates counts and calls.
- [libsize_shift.py](code/libsize_shift.py) reports the genotype shift in library size per setting.
- [site_filter_fractions.py](code/site_filter_fractions.py) gives the per-site removed fractions.

## Results

### 1. What the lab actually applies

[diffbind_mapq_default.R](code/diffbind_mapq_default.R) runs DiffBind's own `summarizeOverlaps` call on `S47ctrl1` over the 36,804 sites ([log](logs/diffbind_mapq_default.log)):

| minQC | Library size (pairs) | Sites with lab/count ratio within 10⁻⁶ of one constant | r |
|---|---:|---:|---:|
| 0 | 7,412,129 | 95.99% | 0.990 |
| **15** | 6,619,185 | **100.00%** | **1.000000** |
| 30 | 6,557,691 | 95.31% | 0.9994 |

- **Source.** DiffBind 3.16 `pv.check` sets `config$mapQCth <- 15` when it is unset. `dba.count` passes it to `ScanBamParam(mapqFilter=)` in the default `bUseSummarizeOverlaps=TRUE` path. `bRemoveDuplicates=FALSE`.
- **No duplicate flags.** The sheets point to `sorted/` BAMs, written before MarkDuplicates, so they carry no duplicate flags.
- **Full MeCP2 reproduction.** My emulation with S48 counted as the lab did reproduces 8,248 calls, 6,483 up and 1,765 down, identical to the lab table ([log](logs/deseq_ring1b_s48.log)).
- **Lab version.** The lab's diffbind environment is 3.16.0. The run itself confirms the same behaviour.

**Unfiltered S48mut1.** `samtools idxstats` finds 21,217,205 unmapped records in `250724_index_42_..._S48_L007_aligned_reads.bam`, and 0 in each of the other 45 MeCP2-GST, RING1B and P12 H2AK119ub BAMs ([idxstats and headers](logs/bam_idxstats.log)). Its header shows `bowtie2 → samtools view -bS → samtools sort` with no `-f 3` step, whereas S47's shows `samtools view -bh -f 3 -F 4 -F 8`.

The lab's S48 column equals `summarizeOverlaps` on this file at minQC 15, at 36,804/36,804 sites. Non-proper pairs were therefore counted ([log](logs/diffbind_mapq_default.log)).

Effect on the run:
- Proper-pair library size is 6,255,877 against the lab's 7,146,834.
- With S48 restricted to proper pairs, the emulation gives 8,193 calls (6,534 up, 1,659 down).
- 8,095 calls are shared with the lab, Jaccard 0.970, with no sign disagreements ([table](results/mecp2_adult_calls_by_setting.tsv)).

### 2. Per-library MAPQ and duplicates

[Per library](results/library_qc.tsv) · [by genotype](results/library_qc_by_genotype.tsv) · [mutant − control by pair](results/library_qc_mut_minus_ctrl_by_pair.tsv). Proper pairs, pair-minimum MAPQ.

| Mark | Genotype | MAPQ<10 | MAPQ<30 | Duplicates | Median span |
|---|---|---:|---:|---:|---:|
| Adult H2AK119ub (public) | ctrl / mut | 4.43% / 3.76% | 5.15% / 4.45% | 15.8% / 14.5% | 142 / 150 |
| P12 H2AK119ub (lab) | ctrl / mut | 5.67% / 4.74% | 6.25% / 5.29% | 16.4% / 16.0% | 152 / 159 |
| MeCP2-GST adult (lab) | ctrl / mut | 8.36% / 8.17% | 9.22% / 9.01% | 11.7% / 12.5% | 138 / 140 |
| RING1B adult (lab) | 8 libraries | 3.7–7.9% | 4.3–8.9% | **42–81%** | 144–174 |
| Adult H3K27ac / me1 / me3 / H3K4me3 (public) | ctrl | 2.7 / 8.9 / 3.0 / 1.9% | | 15 / 22 / 13 / 23% | |

- In adult H2AK119ub, mutants have 0.62–0.70 points fewer MAPQ<10 pairs on all 4 dates.
- Removed low-MAPQ fragments land mostly in quiet intergenic chromatin ([composition](results/lowmapq_class_composition.tsv)): 39–66% of MAPQ<10 fragments (H3K4me3 39%, the rest 55–66%) against 4–32% of all fragments. The exception is MeCP2-GST, which also puts 15% in active sites against 9% overall.
- Within the lab DiffBind sites, the median low-MAPQ fraction is 0 in every run. The only exception is RING1B, where every site is more than 50% duplicates.
- Differential sites with more than 50% MAPQ<10 fragments in either genotype ([log](logs/site_fractions_lab_runs.log), [adult ub](logs/site_fractions_adultub.log)):

| Run | Calls dominated by MAPQ<10 |
|---|---:|
| MeCP2 | 7/8,248 |
| RING1B | 0/1,849 |
| P12 H2AK119ub | 2/2,837 |
| Adult H2AK119ub full peaks | 15/21,568 |

### 3. Genotype effects per chromatin class

[Compact table](results/class_effects_compact.tsv) · [all deltas with per-pair ranges](results/class_filter_deltas.tsv) · [by pair](results/class_effects_by_pair.tsv).

Values are mean log2 mutant/control share across pairs. Selected classes:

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
| RING1B (4; see note) | me3 − quiet | −0.559 | −0.554 | −0.497 | **+0.062** |
| | DiffBind up | +0.094 | +0.102 | +0.061 | −0.033 |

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
  - MeCP2-GST active class at Q10: 0.123 in pair 250724_rep2. The pair spread is −0.048 to +0.123 and the mean is about 0.
  - RING1B me3 − quiet at D: 0.22 in pair 260810_p3.
- **Sign.** No class effect of |F0| > 0.03 changes sign. The P12 me3 − quiet contrast crosses zero (+0.003 to −0.019), but it is null under either setting.
- **RING1B note.** The pooled RING1B rows include the 260430 pair and the two 260810 mutants that keep floxed Bap1 DNA (index_2, index_4; [settle_ctrl3](../settle_ctrl3/README.md)).
  - Pair 260810_p1 (index_1/index_2) shows no Polycomb-domain loss: me3_only +0.124, DiffBind-down −0.027.
  - Pair p2 is intermediate: −0.278 / −0.451.
  - Pair p3 (index_5/index_6, deleted) is strong: −0.939 / −1.157.
  - This is consistent with settle_ctrl3. The RING1B summary belongs to `ring1b_propagation`.

### 4. The 1 Mb map and its low-mappability losses

[Filters](results/megabase_ub_filters.tsv) · [maps](results/megabase_ub_maps.tsv.gz) · [chr8 block](results/megabase_chr8_block.tsv) · [all marks](results/megabase_all_marks_filters.tsv) · [log](logs/summarize_megabase.log).

| Adult H2AK119ub map | r with Q30D | 20 strongest loss Mb | 100 loss Mb | 20 gain Mb | Max single-Mb change |
|---|---:|---:|---:|---:|---:|
| F0 (lab) | 0.998 | −0.698 | −0.627 | +1.034 | 0.40 (chr7:22) |
| Q10 / Q15 / Q30 | 1.000 | −0.754 / −0.756 / −0.753 | −0.643 | +1.031 | ≤0.11 |
| D | 0.998 | −0.701 | −0.628 | +1.032 | 0.41 |
| Q30D (Opus; reproduced) | 1 | −0.747 | −0.642 | +1.030 | 0 |
| Low-MAPQ (<30) fragments only | 0.723 | −0.456 | −0.346 | +1.044 | — |

- **What is new here.** The red team already compared MAPQ≥30 with any-MAPQ whole-bin maps, both on unique fragments: −0.861 against −0.786 at the loss tail. This table adds:
  - the quiet-chromatin map itself;
  - duplicates kept;
  - the low-MAPQ-only map.
- **The lab setting makes the loss tail about 0.05 log2 shallower.** Duplicate collapsing has no effect.
- **Low-MAPQ fragments carry the same megabase pattern on their own** (r 0.72, loss tail −0.46). The tail is not created by the filter.
- **Low-MAPQ fraction by genotype.** The mutant/control log2 ratio of the low-MAPQ fraction per quiet megabase is +0.057 at the 20 loss Mb and +0.097 at the 100 loss Mb. It does not replicate between dates (r −0.05 to +0.18).
- **Other marks.** MAPQ settings move their maps little: r(F0, Q30D) 0.993 for H3K27me3, 0.992 for MeCP2-GST, 0.961 for H3K4me3 and 0.932 for RING1B.
- **chr8 30–43 Mb, the Math1-Cre haplotype block.** It is excluded from the map by the Cre blacklist.
  - Mutants carry 2.5 times as many MAPQ<30 fragments there: +1.33 log2, range +0.14 to +3.25 across dates.
  - The whole-bin mutant/control ratio falls from +0.136 at F0 to +0.081 at Q30.
  - This fits mismatch-lowered MAPQ on a non-B6 haplotype that is present in all mutants (red-team incidental). MAPQ filtering removes mutant reads there selectively.
  - Lab tracks (F0) and DiffBind (Q15) include this block.
  - The adult MeCP2-GST run has 44 of its 8,248 calls (43 up) among the 133 sites in this block, against a 22% genome-wide call rate. Filters do not change that count (43–45).

### 5. DiffBind calls by filter

All emulated, FDR < 0.05. Tables: [MeCP2](results/mecp2_adult_calls_by_setting.tsv), [RING1B](results/ring1b_3rep_calls_by_setting.tsv), [P12 ub](results/p12ub_250823_calls_by_setting.tsv) and [adult ub](results/adultub_fullpeak_calls_by_setting.tsv). Count validation: [MeCP2](results/mecp2_adult_count_validation.tsv), [RING1B](results/ring1b_3rep_count_validation.tsv), [P12](results/p12ub_250823_count_validation.tsv) and [match by setting](results/p12ub_250823_count_match_by_setting.tsv). [Library-size shifts](results/libsize_genotype_shift.tsv).

| Run (lab calls) | Emulation at Q15 against lab | Q0 (no MAPQ) | Q10 | Q30 | Q0D | Q15D | Q30D |
|---|---|---:|---:|---:|---:|---:|---:|
| MeCP2 adult 7 v 7 (8,248) | **exact** with lab S48; 8,193 with proper-pair S48 (J 0.970) | 8,128 (J 0.990) | 8,191 | 8,212 (J 0.993) | 8,024 (J 0.915) | 8,084 (J 0.915) | 8,086 (J 0.913) |
| up / down | 6,534 / 1,659 | 6,520 / 1,608 | 6,533 / 1,658 | 6,544 / 1,668 | 6,511 / 1,513 | 6,536 / 1,548 | 6,542 / 1,544 |
| RING1B 260810 3 v 3 (1,850) | 1,787 (J 0.948; counts 86% exact (74–89% per library), ≥98% within 5%) | 1,570 (J 0.874) | 1,776 | 1,813 (J 0.980) | **849 (J 0.448)** | **1,017 (J 0.518)** | **1,009 (J 0.514)** |
| up / down | 781 / 1,006 | 703 / 867 | 778 / 998 | 796 / 1,017 | 462 / 387 | 558 / 459 | 556 / 453 |
| P12 H2AK119ub 4 v 4 (2,838) | 2,042 (J 0.720; counts 82% exact, 97–100% within 5%) | **2,297 (J 0.870)** | 2,058 | 2,025 (J 0.974) | 1,899 (J 0.718) | 1,699 (J 0.694) | 1,718 (J 0.695) |
| up / down | 1,883 / 159 | 2,157 / 140 | 1,899 / 159 | 1,866 / 159 | 1,793 / 106 | 1,581 / 118 | 1,595 / 123 |
| Adult H2AK119ub full peaks, realigned public data (21,568 autosomal labels) | 21,006 (J 0.942 against the lab labels) | 20,953 (J 0.975) | 21,012 | 20,993 (J 0.990) | 21,437 (J 0.927) | 21,388 (J 0.930) | 21,438 (J 0.928) |
| up / down | 16,215 / 4,791 | 16,426 / 4,527 | 16,224 / 4,788 | 16,185 / 4,808 | 16,649 / 4,788 | 16,423 / 4,965 | 16,430 / 5,008 |

J = Jaccard of calls with the emulated Q15 calls of the same run. No setting produces a sign disagreement with Q15 or with the lab among shared calls, in any run.

**Mechanism.** Calls move mainly through the library-size denominator:
- The sites themselves hold almost no low-MAPQ reads (section 2).
- P12: Q0 against Q15 shifts the pooled mutant/control library-size ratio by −0.018 log2 (−0.034 to −0.007 by pair). That adds 278 calls, 277 of them up, whose sites have a median of 0% MAPQ<10 reads.
- RING1B: collapsing duplicates moves per-pair library-size ratios by −1.37 to +1.18 log2. It also removes 64–74% of the reads, which lowers power.
- The log2FC rank correlation with Q15 stays at ≥0.946 in every run.

**Emulation limits.**
- MeCP2 counts match the lab exactly in 13/14 libraries (all 14 once S48 is counted as the lab did).
- Validation of RING1B and P12 counts is approximate (see below); filter deltas there are comparisons within the emulation.
- RING1B and P12 counts match exactly at 74–89% of sites and within 5% at ≥97%. The lab counted fewer fragments than I did at 9–14% of sites. A mate-based rather than fragment-based overlap rule, or a different DiffBind version, would explain this. I did not resolve which ([count_match_by_setting](results/ring1b_3rep_count_match_by_setting.tsv)). Filter deltas are internal to the emulation.
- The P12 lab run has more calls (2,838) than any emulated setting. The closest is Q0, at Jaccard 0.80 against the lab.
- Public adult parquets are autosomal: 502 full-peak sites on chrX were not counted.
- Unplaced-contig sites were dropped: 23 in each of the RING1B and P12 runs (1 lab call each).

### 6. Peak re-calls (SEACR and MACS2)

[peak_recall.sh](code/peak_recall.sh) · [comparison](code/compare_recall.py) · [table](results/peak_recall_overlap.tsv) · [log](logs/peak_recall.log) · [q 0.1 log](logs/peak_recall_q01.log) · [compare log](logs/compare_recall.log).

**SEACR.** Integer all-fragment pileup from `bedtools genomecov`, then `SEACR_1.1.sh 0.01 non stringent`, as in `integrated.step2.sh`. The F0 re-call reproduces the lab's blacklist-subtracted peak files almost exactly, which validates the route.

| Library | F0 against lab file: peaks (lab), bp Jaccard | Q10 against F0: peaks, bp Jaccard, F0 peaks kept | D against F0: peaks, bp Jaccard, F0 peaks kept |
|---|---|---|---|
| RING1B 260810_5 ctrl | 15,223 (15,220), 1.000 | 14,888, 0.966, 96.5% | 15,433, 0.906, 92.0% |
| RING1B 260810_6 mut | 19,710 (19,646), 0.998 | 19,331, 0.957, 96.4% | 19,872, 0.858, 88.4% |
| P12 H2AK119ub ctrl1 | 36,479 (36,493), 0.992 | 36,007, 0.971, 97.6% | 36,618, 0.927, 94.5% |
| P12 H2AK119ub mut1 | 29,044 (29,070), 0.995 | 28,673, 0.976, 97.8% | 29,233, 0.949, 96.5% |

- SEACR's `0.01` threshold keeps the top 1% of signal blocks, so peak numbers barely move and the filters act on which blocks qualify.
- A MAPQ≥10 filter drops 2–3.5% of peaks.
- Duplicate collapsing replaces 3.5–12% of peaks; the most affected library is the RING1B mutant.

**MACS2 (MeCP2-GST).** I could not reproduce the lab's MeCP2-GST peak configuration. The lab files have 56,493 and 62,281 peaks with a minimum −log10 q of 1.01.
- All-fragment BEDPE at q 0.01 gives 15,113 and 24,002 peaks (bp Jaccard 0.18–0.26).
- At q 0.1 it gives 47,774 and 56,629 (bp Jaccard 0.56–0.60).
- Under-120 bp fragments give 1,763 and 10,911 peaks for S1 ([probe](logs/mecp2_lt120_probe.log)).
- My peaks lie inside the lab peaks (100%), but the lab peaks are more numerous and wider.

Within my configuration, MACS2 peak numbers are very sensitive to the filters. Results are indicative only:

| Library | q | F0 | Q10 | D |
|---|---|---:|---:|---:|
| S1ctrl1 | 0.01 | 15,438 | 13,704 (−11%) | 5,772 (−63%) |
| S2mut1 | 0.01 | 24,310 | 22,696 (−7%) | 12,174 (−50%) |
| S1ctrl1 | 0.1 | 48,108 | 91,534 (+90%) | 16,385 (−66%) |
| S2mut1 | 0.1 | 56,939 | 102,390 (+80%) | 23,453 (−59%) |

- MACS2 compares each region with a lambda derived from all fragments. Removing the 8% of MAPQ<10 background fragments, which are spread through quiet chromatin, lowers that lambda, so many marginal regions pass at q 0.1.
- Collapsing duplicates removes stacked fragments at enriched sites.
- The MeCP2-GST peak universe therefore depends strongly on read handling. The DiffBind calls tested on the lab's fixed consensus do not (section 5).
- **Process note.** I edited `peak_recall.sh` while two MeCP2 Q10 jobs (q 0.01) were running. Both stopped on an unbound variable at the final `echo`, after MACS2 had finished. Their logs end in "Done!", and the outputs are used as they are.

### 7. Fragments over 500 bp

- Not testable from existing alignments: the lab BAMs and Astra's realignments both use the default `-X 500`.
- Lab Bowtie2 logs give discordant-once pairs of 0.08–2.97% of input pairs, across RING1B 260810, P12 H2AK119ub, P12 H3K27ac and P12 H3K27me3. This is an upper bound that also includes other discordance.
- Fitting an exponential to each library's 350–500 bp histogram suggests 0.7–3.5% of retained pairs would lie beyond 500 bp ([table](results/span_tail_extrapolation.tsv), [log](logs/span_tail.log)).
- The mutant − control difference is mostly within ±0.02 per pair. The exceptions are H3K27me3 2024-07-25 (+0.036) and H3K4me3 2024-07-25 (−0.059).
- At that size, the cap can shift class shares by at most about 0.03 log2. I did not test this.
- A realignment of one pair with `-X 1000` would answer it.

## Limitations

- **Pairing units.** Public collection dates are not same-animal pairs, and P12 lab pairs follow the sheet's replicate numbers. Effects are pooled within pair. Pair ranges are descriptive, not biological intervals.
- **Class labels** are adult control classes, applied unchanged to P12.
- **Coordinate collapsing** is not Picard: it ignores orientation and soft clips, and can merge true MNase fragments that share endpoints. For RING1B, with 42–81% duplicates, most collapsed pairs are probably PCR copies. That is not proven.
- **Pair-minimum MAPQ** reproduces DiffBind's per-read `mapqFilter` for counted pairs. For library size I used reads ≥ threshold / 2, as DiffBind does. Opus's earlier lab-BAM parquets store read-1 MAPQ and are not comparable.
- **Excluded data.** I did not re-extract the P12 H3K27ac/H3K27me3 lab BAMs, the P13/P12 MeCP2-GST runs or the H2A.Z sheets. The adult H2AK119ub, H3K27ac, H3K27me3 and H3K4me3 lab BAMs are absent on EC2, so those marks rely on the realigned public FASTQs.
- **Computation was only partly independent.** I reused Opus's class labels and map definition, and reproduced both exactly. The DiffBind emulation is my own, validated against lab outputs.

## Proposed corrections and register entries

These are for primary Opus. I did not edit any shared file.

1. **UP1 / CM5 (coverage matrix).** Replace "No MAPQ filter before peak calling" with:

   > Peak calls and bigWig tracks use all proper pairs (no MAPQ filter, duplicates kept); DiffBind counts apply MAPQ≥15 per read (DiffBind 3 default `mapQCth`, verified exactly on the MeCP2 adult run) with duplicates kept.

   Severity **major** (interpretation), not a numeric error.
2. **MeCP2 adult DiffBind run (`260806_MeCP2_adult_filtered_final`).** Note that S48mut1 entered as an unfiltered BAM: non-proper pairs counted, library size +14%. Replacement with S48 restricted to proper pairs: 8,193 calls, 6,534 up and 1,659 down, against 8,248, 6,483 and 1,765 (Jaccard 0.970). Severity **minor** (−0.7% of calls, −6% of down calls).
3. **RING1B 3-pair calls (1,850).**
   - Add: "with coordinate duplicates collapsed (42–81% of pairs), the same model gives 849–1,017 calls (Jaccard 0.45–0.52 with the duplicate-kept calls; down calls 387–459 instead of 1,006)".
   - Severity **major** for any count of RING1B calls quoted, such as the 1,850 or 1,061 down. Combine with the settle_ctrl3 finding for the same three pairs.
4. **P12 H2AK119ub calls.** "Few P12 differential peaks" survives. The exact count depends on the read filter through the library-size denominator, by −17% to +12% in the emulation. Severity **minor**.
5. **Opus composition and map.**
   - No change to any headline. Class effects move ≤0.021 for H2AK119ub, H3K27me3 and MeCP2-GST between Opus's Q30D and the lab's F0.
   - Add one clause to the map's low-mappability caveat: "the MAPQ≥30 filter deepens the 20-megabase loss tail by ~0.05 log2 (−0.747 vs −0.698 with all reads); low-MAPQ fragments alone reproduce the map at r 0.72".
   - Severity **note**.
6. **chr8 30–43 Mb.** Mutant reads there carry 2.5 times as many MAPQ<30 pairs. The MeCP2 adult run keeps 44 calls (43 up) in this Cre-haplotype block, which the lab's own Cre blacklist names. Severity **minor**. Suggest masking it in genotype contrasts.
7. **Register entries** (proposed, all post hoc checks):
   - *AF1.* "DiffBind counts in the lab runs are unfiltered by MAPQ." Rejected: MAPQ≥15, exact.
   - *AF2.* "Lab-setting reads change Opus's class conclusions." Not supported: |Δ| ≤ 0.021 except H3K4me3 and RING1B, where duplicates drive the change.
   - *AF3.* "The 1 Mb low-mappability loss tail is made by the MAPQ filter." Not supported: the filter deepens it by 0.05, and low-MAPQ reads alone show it.
   - *AF4.* "RING1B differential calls are robust to duplicates." Rejected: calls halve.
   - *AF5.* "The 500 bp cap biases genotype effects." Untested; an extrapolated ≤3.5% of fragments is at stake.
   - *AF6.* "Lab peak sets are robust to read filters."
     - Supported for SEACR, where a MAPQ≥10 filter keeps 96–98% of peaks and duplicate collapsing keeps 88–97%.
     - Not supported for MACS2 peaks of MeCP2-GST near permissive thresholds: −66% to +90%, from an unvalidated configuration.
8. **MeCP2-GST peak universe.** Before relying on the lab's MeCP2-GST peak counts, identify the MACS2 settings that produced the `*_peaks_subtracted.bed` files. Re-call them with the lab's read handling and with MAPQ/duplicate filters. Severity **minor** (open).

## Reproduce

```bash
cd /data2/codex/research/reviews/opus_audit/align_filters
bash code/run_extract.sh                         # 29 lab BAMs -> work/scratch/.../frags/*.parquet (two at a time)
bash code/run_public_counts.sh                   # 45 public parquets -> classes_/mb_/qc_ tables
bash code/run_lab_counts.sh MeCP2adult_; bash code/run_lab_counts.sh RING1B_; bash code/run_lab_counts.sh P12ub_
python code/summarize_classes.py; python code/summarize_megabase.py; python code/span_tail.py
Rscript code/diffbind_mapq_default.R <S47 BAM> S47ctrl1 <out.tsv>        # MAPQ default test (and S48 with 15)
python code/diffbind_counts.py <lab normalized_counts.csv | BED> <prefix> code/runs/<run>.tsv
Rscript code/deseq_emulate.R <prefix> code/runs/<run>.tsv Q0,Q10,Q15,Q30,Q0D,Q15D,Q30D <prefix>
python code/compare_calls.py <prefix> code/runs/<run>.tsv <lab results.txt> <lab normalized_counts.csv> results/<run>
python code/libsize_shift.py
xargs -P 2 -L 1 bash code/peak_recall.sh < code/recall_jobs.txt
```

Python is `/data2/codex/work/environments/astra/bin/python`. R is `/home/ubuntu/miniconda3/envs/diffbind/bin/Rscript` (DiffBind 3.16.0, DESeq2 1.46.0). samtools 1.22 and bedtools come from `mariner_env`. MACS2 comes from `envs/cleave`, and SEACR 1.1 from `/home/ubuntu/cutruntools`. All logs are under [logs/](logs/), with UTC timestamps.
