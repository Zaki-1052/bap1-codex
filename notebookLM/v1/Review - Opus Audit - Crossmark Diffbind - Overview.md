# Review - Opus Audit - Crossmark Diffbind - Overview

Source file: research/reviews/opus_audit/crossmark_diffbind/README.md
# Cross-mark DiffBind panels (BAP1 manuscript 4C/S7A–B, 4H/S7C–D, S6G, S6I)

Unit `crossmark_diffbind` of the Opus closing audit (coverage matrix item W3-06). Written 20:30–20:45 UTC, December 19, 2026, by a delegate of primary Opus. No lab, Astra or Opus file outside this folder was edited. Every check below came after the lab's outcomes had been seen. Eight factorial arms were planned before the recount. The following were added after the first recount results (post hoc), several on advisor review: the quiet-chromatin arms, class shares, co-location table, DESeq2 bulk-reference arms, normalized-score filter test, lab-table bulk statistics and the reading of the lab PCA images.

## Claims under audit

From `repos/astra-sources/research/bap1-paper.md`:

- **4C / S7B:** in control H3K27ac peaks, "many more sites experienced a significant increase in H3K27me3 than experienced a decrease" (line 164).
- **S7A:** "PCA separated samples by genotype".
- **4H / S7D:** in control H3K27me3 peaks, "differential peak analysis showed an overall increase in H3K27ac". **S7C:** the PCA separated samples by genotype. The paper concludes "heterochromatic loci became euchromatinized" (line 169).
- **S6G:** ATAC in control H3K27ac peaks "showed a predominant decrease". **S6I:** ATAC in control H3K27me3 peaks "showed an overall increase" (line 160).

## Answer in brief

1. **The lab tables reproduce from the raw reads** (public FASTQs realigned for H3K27ac and H3K27me3; fragments from the lab BAMs for ATAC). Emulating DiffBind's defaults on the 2022 control peaks recovers the lab's up/down calls within about 10%. The emulation uses DESeq2, full library size, no MAPQ filter and duplicates kept. 1,585 of the lab's 1,599 autosomal 4C increases are recovered, and no lab-significant peak changes sign. None of the four directions is a processing artifact of the lab's runs.
2. **4C (H3K27me3 gains in H3K27ac peaks) survives every normalization tested.** Calls are ≥5 up per down in every fit tested, including TMM centring. The fits span 5 normalizations, 2 designs, DESeq2 and edgeR, and both MAPQ variants where run; the lowest ratio is 959 / 191 with q15 TMM and date. With TMM centring on the H3K27ac peaks themselves the calls are 814 up / 148 down. The gains concentrate at H3K27ac peaks that lose H3K27ac: 18.9% of those peaks, against 4.5% of unchanged peaks and 0.4% of peaks that gain H3K27ac. This holds on the centred scales too. Between about 10% and 35% of the depth-scale shift is shared with bulk chromatin, depending on the reference. Genome-wide 15 kb bin TMM gives +0.07 and Opus's quiet class gave +0.06, against +0.20 for my quiet mask. The mask comes from two single-library peak sets and probably contains some gaining regions.
3. **4H (H3K27ac "overall increase" in H3K27me3 peaks) is mostly a depth-scale transfer and is scale-dependent (major).** On DiffBind's full-library scale, 78% of H3K27me3 peaks rise (median +0.27 log2). In the same mutant libraries, H3K27ac share falls at active peaks (−0.20) and rises in quiet chromatin (+0.19) by almost as much as in H3K27me3 peaks (+0.28). For H3K27ac the two bulk references agree: the quiet-mask offset is +0.235 and the genome-wide bin-TMM offset +0.211. Even without any mask, closure alone predicts +0.165: share outside H3K27ac peaks rises from 0.547 to 0.614 when share inside falls from 0.453 to 0.387. Referenced to bulk chromatin, or centred on the H3K27me3 peaks, the median shift is between −0.004 and +0.08.
   Like-for-like call counts:
   - DESeq2 (the lab's method): 786 / 40 on the depth scale becomes 117 / 30 (quiet) or 73 / 18 (bin TMM), and 1,102 / 47 with collection date becomes 384 / 77 or 400 / 66.
   - edgeR: 295 / 20 becomes 27 / 14 (quiet) or 30 / 15 (in-peak TMM), and 1,176 / 51 with date becomes 385 / 78, 380 / 64 or 285 / 93.

   Increases still outnumber decreases (2–6 : 1), but only a few hundred specific peaks. A genome-wide "euchromatinization" of heterochromatin beyond what quiet chromatin also shows is not established.
4. **S6G and S6I keep their call directions under every scale, but "predominant" and "overall" describe the significant tail, not the distribution.** In H3K27ac peaks, 59% of peaks have a positive ATAC fold, although decreases outnumber increases among calls (0.26–0.82 up per down). In H3K27me3 peaks, increases outnumber decreases at least 8.5:1 among calls, yet the median fold is −0.05 and 45% of peaks are positive (minor). The lab's own tables show the same: Fold > 0 in 58.4% and 43.5% of rows, median `Conc_mut − Conc_ctrl` +0.057 and −0.070.
5. **The S7A/S7C PCA panels separate genotypes by construction (minor).** `dba.plotPCA(dbAnalyze, contrast = 1)` uses only FDR ≤ 0.05 sites. The lab PNGs report PC1 81% (S7A) and 73% (S7C). That matches my significant-sites-only PCA (79%, 73%), not the all-sites PCA (31%, 50%). On all tested sites, genotype is PC1 for 4C. For 4H it is only PC2 (11% of variance); PC1 (50%) tracks collection date (R² 0.79).
6. **Provenance and Methods mismatches (notes).**
   - The runs used full-width peaks (`summits = FALSE`), not the Methods' 401 bp summit windows.
   - The peaks come from a single 2022 control library per mark, not a ≥2-replicate consensus.
   - DiffBind's default blacklist was applied, together with a low-count filter consistent with the default.
   - No script on disk exactly matches the outputs.
   - The lab `Fold` column is shrunk by DESeq2 `lfcShrink`; which branch (apeglm or ashr) ran is not established. Use `Conc_mut − Conc_ctrl` for effect sizes.

## Inputs

| Item | Path | Notes |
|---|---|---|
| Lab result tables | `/data2/rs_256/workdir/DPA/in_K27ac/{K27me3_inK27ac_Bap1_adult, ATAC_inK27ac_Bap1, K27ac_inK27ac_Bap1_adult}/*_diffbind_results.txt`; `/data2/rs_256/workdir/DPA/in_K27me3/{K27ac_inK27me3_Bap1_adult, ATAC_inK27me3_Bap1, K27me3_inK27me3_Bap1_adult}/*_diffbind_results.txt` | Dated Aug 20 and Aug 30 2025. |
| Control peak sets | `/data2/rs_256/workdir/DPA/consensus_peaksets/220310index25H3K27acLatePeakRegions_subtracted.bed` (18,660 rows); `220310index29H3K27me3LatePeakRegions_subtracted.bed` (15,788 rows) | Every row of every lab table equals a BED row exactly (`lab_tables_summary.tsv`). Lab Bowtie 2 logs name these libraries `220310_index_25_ctrl_1_H3K27ac` and `220310_index_29_ctrl_1_H3K27me3` (`/data/rs_256/workdir/logs/`). Each is one control library from a 2022 ctrl/mut run that is not in the DiffBind design. |
| Sample sheets | `/data2/rs_256/workdir/DPA/samplesheets/{K27me3samples_instance_peaksonly, K27acsamples_instance_peaksonly, ATAC_instance_peakonly}.csv` | 4 v 4, 5 v 5 and 6 v 6. The collection dates match the public metadata: H3K27me3 3 dates, H3K27ac 3, ATAC 2. |
| Adult H3K27me3 fragments | `/data2/codex/work/retained/polycomb/fragments/SRR3710154[3-8].parquet, SRR3710155[01].parquet` | Realigned from public FASTQs. `opus/fragments_me3_adult/` lacks SRR37101551 (LateCtrl1), so the polycomb copies were used; Opus reported them byte-identical. |
| Adult H3K27ac fragments | `/data2/codex/work/retained/fragments/SRR37101552–562.parquet` | Realigned from public FASTQs (Astra `investigations/fragments/align.py`). The lab BAMs are absent from EC2. |
| ATAC fragments | `/data2/codex/work/retained/fragments/original/ATAC{ctrl,mut}{1-6}.parquet` | Converted from the lab BAMs (`/data/rs_256/atac_workdir/aligned.aug10`). |
| Metadata | `/data2/codex/research/investigations/fragments/results/public_metadata.tsv`, `ATAC_bam.tsv`, `investigations/polycomb/results/SRR*_aligned.json`, `investigations/fragments/results/SRR*_complete.json` | |
| DiffBind default blacklist | GreyListChIP `mm10.blacklist.RData` (3,435 regions), exported to `results/mm10_blacklist_greylistchip.bed` | |

**Software.** DiffBind 3.16.0 (lab Methods say 3.14), DESeq2 1.46.0, edgeR 4.4.0 and R 4.4.2 in `/home/ubuntu/miniconda3/envs/R_env`. Python 3.12 in `work/environments/astra` (numpy, pandas, pyarrow, bioframe). No environment was modified.

## What I checked

### 1. Script variant, peak geometry and normalization

[logs/lab_tables.log](logs/lab_tables.log) · [logs/dropped_vs_blacklist.log](logs/dropped_vs_blacklist.log) · [logs/diffbind_internals.log](logs/diffbind_internals.log) · [logs/diffbind_defaults.log](logs/diffbind_defaults.log) · [logs/pca_and_filter.log](logs/pca_and_filter.log)

- **Geometry.** All rows are full-width BED intervals. DiffBind reads the BED start as 1-based, so width = end − start + 1. Widths reach 45 kb and 105 kb, so `summits = FALSE`. The Methods say `summits = TRUE` (401 bp).
- **Rows removed.**
  - The DiffBind default blacklist (`dba.analyze` with `bBlacklist = TRUE`, GreyListChIP mm10) removes 363 H3K27ac-set and 244 H3K27me3-set peaks. Non-canonical contigs account for a few more.
  - `K27me3_inK27ac` loses another 152 canonical, non-blacklisted peaks (145 autosomal). In the recount these are the lowest-count H3K27me3 peaks.
    - With no MAPQ filter, a maximum raw count ≤ 1 across the eight libraries flags 134 of the 145 dropped peaks and 3 of 17,817 kept peaks ([logs/filter_and_labstats.log](logs/filter_and_labstats.log)).
    - A maximum depth-normalized count < 1 flags only 21 of 145.
    - With MAPQ ≥ 15, 612 kept peaks also have maximum ≤ 2, so that cut separates them poorly.
    - This is **consistent with** a low-count filter such as DiffBind's default `filter = 1`. The exact score and threshold used are not established.
  - `diffbind_peaklist_summits_false.R` (Apr 2026, `filter = 0`) would have kept them. `ap_ml_diffbind_peaklist_summits_false.R` (Aug 2026, default filter, `summits = FALSE`, `minMembers = 3`) is consistent with the outputs, but it postdates them by a year.
  - **The exact script that produced the Aug 2025 tables is not on disk.** Its settings are inferred from the outputs.
- **Normalization.** DiffBind 3.16 with DESeq2 and no background or spike-in defaults to `DBA_NORM_LIB` with `DBA_LIBSIZE_FULL` (full library size). The calibration below confirms this empirically. The lab's percentile track normalization therefore does **not** enter these calls; it enters only the aggregate heatmaps (4D–F, 4I–J), which this unit did not test.
- **Fitting.** DESeq2 `estimateDispersions(fitType = "local")`, then `nbinomWaldTest`, then `results()`. `padj` NA is set to 1. The reported `Fold` comes from `lfcShrink` and the FDR from the unshrunk Wald test. The code has apeglm and ashr branches; I did not establish which ran.
  - Lab `Fold` differs from `Conc_mut − Conc_ctrl`; the median difference is −0.27 in `K27me3_inK27ac` and −0.15 in `K27ac_inK27me3`.
  - No significant row has a sign disagreement between the two.
- **PCA.** `dba.plotPCA(dbAnalyze, contrast = 1)` uses only sites with FDR ≤ `th` (0.05) (`logs/plotPCA_help.log`), so S7A and S7C separate genotypes by construction. The lab PNGs (`*_PCA_plot.png`, read directly) show PC1 81% and 73%. Those values match a significant-sites-only PCA (78.6%, 73.4%), not an all-sites PCA (30.8%, 49.7%).

### 2. Recount from fragments

Code: [code/count_fragments.py](code/count_fragments.py). Log: [logs/count_fragments.log](logs/count_fragments.log).

- **Inputs.** 30 libraries; autosomal proper pairs only, so chrX rows were dropped from every comparison.
- **Overlap rule.** A fragment counts when its outer span overlaps the DiffBind interval [start − 1, end) by at least 1 bp. Duplicates are kept.
- **Variants.** Variant `q0` keeps every fragment; DiffBind's `summarizeOverlaps` route applies no MAPQ filter, because `mapQCth` acts only when `bUseSummarizeOverlaps = FALSE`. Variant `q15` requires the minimum mate MAPQ ≥ 15.
- **Library size.** Autosomal fragments.
- **Calibration.**
  - Against lab `Conc_mut − Conc_ctrl`, the Pearson r is 0.989–0.9999 for every table ([results/calibration_q0.tsv](results/calibration_q0.tsv)).
  - The median offset is ≤ 0.02 log2 for five of six tables and −0.08 for low-count `K27me3_inK27ac`. In that table the median per-peak maximum count is about 9, and my +1 guard compresses low counts.
  - This confirms full-library-size normalization. `all_pairs`, which includes non-proper pairs, fits worse in five of six tables.

### 3. Factorial re-test

Code: [code/factorial.R](code/factorial.R) (8 planned arms), [code/quiet_arm.R](code/quiet_arm.R) and [code/deseq_alt.R](code/deseq_alt.R) (post hoc). Logs: [logs/factorial_q0.log](logs/factorial_q0.log), [logs/factorial_q15.log](logs/factorial_q15.log), [logs/quiet_arm.log](logs/quiet_arm.log), [logs/deseq_alt.log](logs/deseq_alt.log). The first q15 run was killed for slowness at nice 10 and rerun ([logs/factorial_q15_attempt1_killed_niced.log](logs/factorial_q15_attempt1_killed_niced.log)).

Arms:

| Arm | Method | Normalization |
|---|---|---|
| `D_full_*` | DESeq2 (DiffBind emulation) | Full library |
| `E_full_*` | edgeR QL, robust | Full library |
| `E_tmm_*` | edgeR QL | TMM on the counts in the tested peaks |
| `E_bg_dg` | edgeR QL | TMM on genome-wide 15 kb bins (DiffBind "background") |
| `E_quiet_*` | edgeR QL (post hoc) | Library size = fragments in 15 kb bins ≥ 15 kb from any peak of either set |
| `E_anchor_dg` | edgeR QL | Library size = the same mark's reads in its own control peak set (peak-anchored, percentile-like) |
| `D_quiet_*`, `D_bg_*` | DESeq2 (post hoc) | Size factors from the quiet bins or genome-wide bin TMM; MAPQ ≥ 15 counts ([results/deseq_alt_summary.tsv](results/deseq_alt_summary.tsv)) |

Suffix `_g` uses design ~genotype; `_dg` uses ~collection date + genotype. All results are at FDR < 0.05. Full table: [results/claims_table.tsv](results/claims_table.tsv); per-arm detail in `factorial_summary_{q0,q15}.tsv` and `quiet_arm_summary.tsv`; per-peak results in `per_peak_*.tsv.gz`.

Up / down calls at FDR < 0.05, autosomes:

| | 4C me3 in ac peaks | 4H ac in me3 peaks | S6G ATAC in ac peaks | S6I ATAC in me3 peaks | ctrl: ac in ac | ctrl: me3 in me3 |
|---|---|---|---|---|---|---|
| Lab table, all chromosomes | 1,617 / 71 | 790 / 45 | 634 / 1,376 | 1,065 / 43 | 1,728 / 6,160 | 434 / 4,157 |
| Lab table, autosomes | 1,599 / 70 | 763 / 40 | 619 / 1,358 | 1,036 / 37 | 1,709 / 6,086 | 414 / 4,110 |
| DiffBind emulation (q0, D_full_g) | 1,659 / 69 | 713 / 40 | 667 / 1,323 | 1,134 / 38 | 1,599 / 5,983 | 414 / 3,957 |
| Same, MAPQ ≥ 15 | 1,627 / 69 | 786 / 40 | 769 / 1,432 | 1,136 / 38 | 1,741 / 6,095 | 415 / 4,073 |
| Lab calls recovered (up, down) | 1,585, 69 | 701, 40 | 608, 1,310 | 1,028, 34 | 1,597, 5,973 | 406, 3,932 |
| DESeq2 full + date | 1,691 / 77 | 1,088 / 48 | 788 / 1,398 | 1,157 / 36 | 2,469 / 7,168 | 715 / 5,815 |
| edgeR full + date | 2,103 / 78 | 1,176 / 51 | 718 / 1,313 | 806 / 17 | 2,337 / 6,990 | 757 / 5,830 |
| edgeR TMM in-peak | 814 / 148 | **30 / 15** | 1,527 / 2,347 | 576 / 57 | 4,284 / 5,489 | 804 / 1,073 |
| edgeR TMM in-peak + date | 951 / 185 | 285 / 93 | 2,555 / 3,106 | 590 / 67 | 5,836 / 6,160 | 2,796 / 3,063 |
| edgeR background TMM + date | 2,080 / 79 | 380 / 64 | 69 / 267 | 643 / 33 | 409 / 6,875 | 237 / 3,697 |
| edgeR quiet-referenced | 1,219 / 68 | **27 / 14** | 113 / 399 | 626 / 22 | 136 / 4,958 | 107 / 4,573 |
| edgeR quiet-referenced + date | 1,636 / 112 | 385 / 78 | 103 / 349 | 621 / 30 | 581 / 8,082 | 240 / 7,433 |
| edgeR own-mark anchor + date | 2,603 / 56 | 3,095 / 29 | n/a | n/a | 7,223 / 5,551 | 2,481 / 3,368 |
| DESeq2 quiet-referenced (q15) | 1,207 / 82 | **117 / 30** | 123 / 441 | 839 / 31 | | |
| DESeq2 quiet-referenced + date (q15) | 1,306 / 102 | 384 / 77 | 121 / 424 | 830 / 35 | | |
| DESeq2 bin TMM (q15) | 1,424 / 59 | **73 / 18** | 94 / 358 | 831 / 33 | | |
| DESeq2 bin TMM + date (q15) | 1,603 / 76 | 400 / 66 | 83 / 331 | 847 / 35 | | |
| Depth-scale median log2FC (fraction > 0) | +0.62 (0.79) | +0.27 (0.78) | +0.06 (0.59) | −0.05 (0.45) | −0.13 (0.40) | −0.27 (0.22) |
| Quiet-referenced median log2FC | +0.39 | +0.06 | +0.08 | −0.01 | −0.36 | −0.46 |

Notes on the table:
- In every 4C, 4H, S6G and S6I arm, the up/down direction matches the lab's. No arm reverses it.
- **4H is the one claim whose breadth collapses under a bulk or centred reference.** Within DESeq2, increases fall from 786 to 73–117 without date (−85% to −91%) and from 1,102 to 384–400 with date (−64%). Increases still outnumber decreases 2–6 : 1. That is an interpretation change, not a reversal.
- The edgeR full-library arm without date (295 / 20) is much less powered than DESeq2 (713 / 40) on the same counts. Compare call numbers only within a method.

### 4. Is the depth-scale shift just background? (class shares, post hoc)

[code/class_shares.py](code/class_shares.py) · [results/class_shares.tsv](results/class_shares.tsv)

Each value is log2(mutant share / control share), averaged over collection dates (per-date values in brackets).

| Library mark | Own control peaks | Other mark's control peaks | Quiet 15 kb bins |
|---|---|---|---|
| H3K27me3 | −0.25 (−0.29, −0.27, −0.20) | +0.69 (+0.57, +0.94, +0.56) | +0.22 (+0.18, +0.33, +0.15) |
| H3K27ac | −0.20 (+0.02, −0.40, −0.21) | +0.28 (−0.02, +0.33, +0.52) | +0.19 (−0.03, +0.35, +0.26) |
| ATAC | +0.05 in ac peaks | +0.14 in me3 peaks | −0.03 |

- **H3K27me3** gains in H3K27ac peaks (+0.69) are about three times its gain in quiet chromatin (+0.22).
- **H3K27ac** gains in H3K27me3 peaks (+0.28) barely exceed its gain in quiet chromatin (+0.19); the excess is +0.09. On the 2024-01-03 date the H3K27ac pair shows essentially no shift in any class (+0.02, −0.02, −0.03).
- Mask-free closure for H3K27ac: own-peak share falls from 0.453 to 0.387, so the rest of the genome must rise by log2(0.614 / 0.547) = +0.165 with no class definition at all. The H3K27me3-peak gain (+0.28) is close to that.
- Genome-wide 15 kb bin TMM, a second bulk reference, gives offsets of +0.21 (H3K27ac), +0.06 to +0.07 (H3K27me3) and −0.05 (ATAC) relative to depth.
  - For H3K27ac the two bulk references agree.
  - For H3K27me3 they disagree (+0.20 to +0.22 by my quiet mask vs +0.07 by bin TMM; Opus's quiet class gave +0.06). My mask is built from two single-library peak sets and probably still contains some H3K27me3-gaining territory.
- Neither reference is per nucleus.

### 5. Do the gains co-locate with the expected companion change? (post hoc)

[code/colocalization.py](code/colocalization.py) · [results/colocalization.tsv](results/colocalization.tsv)

Within the same H3K27ac peaks, the share of peaks with an H3K27me3 increase (4C) by H3K27ac class:

| Scale | H3K27ac down | H3K27ac unchanged | H3K27ac up |
|---|---|---|---|
| Lab calls | 1,143 / 6,043 (18.9%) | 449 / 10,075 (4.5%) | 7 / 1,699 (0.4%) |
| TMM + date | 12.6% | 2.7% | 0.3% |
| Background TMM | 22.7% | 5.0% | 0.25% |

ATAC decreases (S6G) concentrate at H3K27ac losses on every scale: 1,292 / 6,086 (21.2%) against 65 / 10,161 (0.6%) at unchanged peaks.

The two marks come from different animals and libraries, so this association cannot come from shared normalization. It does depend on each mark's scale through the class boundaries.

### 6. PCA on all tested sites

[results/pca_check.tsv](results/pca_check.tsv)

| Analysis | Genotype component | Variance | Notes |
|---|---|---|---|
| 4C / S7A | PC1, perfect split | 31% | \|r\| 0.89 |
| 4H / S7C | PC2, perfect split | 11% | PC1 (50%) has collection-date R² 0.79 |
| ATAC (both peak sets) | PC2 | 24% (ac peaks), 12% (me3 peaks) | |

Using only the lab's FDR < 0.05 sites gives PC1 with \|r\| 0.968–0.995 in all four analyses: the by-construction picture.

## Limitations

- The H3K27ac and H3K27me3 lab BAMs are absent. The recount uses public FASTQs realigned with fastp and Bowtie 2.5.4 on the lab mm10 index, not the lab's Trimmomatic and Bowtie 2.4.2. ATAC uses the lab BAMs.
- Counting uses whole-fragment overlap, not `summarizeOverlaps` read-level overlap. The library size is autosomal fragments rather than every BAM read; calibration offsets are ≤ 0.02 log2 except as noted.
- chrX is excluded from all recounts.
- I could not verify that the published panels (volcano and MA plots) were drawn from these exact tables; the tables were dated Aug 2025. Panel counts in the submitted artwork were not inspected.
- No normalization tested here measures per-nucleus abundance:
  - depth (full library) assumes equal total signal per library;
  - TMM in-peak assumes the typical tested peak is unchanged, which for a cross-mark design assumes the answer;
  - background and quiet assume bulk chromatin is unchanged;
  - anchor assumes the mark's own peaks are unchanged, which contradicts the lab's own 2A/3A findings.

  The absolute direction of a broad shift is therefore not identifiable. What can be stated is how much of each claim survives each assumption.
- Eight factorial arms were planned before the recount. The quiet arms, DESeq2 bulk-reference arms, class shares, co-location table, filter test and lab-table bulk statistics were added after the first results (post hoc).
- Collection date is confounded with sex and age in places (public metadata). With 2–3 dates, the date term costs 1–2 df.
- The same-mark control tables (2A/2B-like, 3A-like) are also strongly scale-dependent (TMM + date: 5,836 / 6,160 and 2,796 / 3,063). Those claims belong to other units; they are reported here only as context.

## Proposed corrections and register entries

| ID | Severity | Claim | Proposed change |
|---|---|---|---|
| CM1 | **major** | 4H/S7D, "overall increase in H3K27ac within H3K27me3 peaks… heterochromatic loci became euchromatinized" | Keep the depth-scale numbers, 790 up / 45 down (reproduced 713 / 40 autosomal). State that they are relative to total library reads. Add that H3K27ac share rises almost as much in quiet chromatin (+0.19 vs +0.28 log2; closure alone predicts +0.165), and that against bulk chromatin (quiet bins or genome-wide bin TMM) the median change is +0.04 to +0.08. With the lab's DESeq2 the calls then fall to 117 / 30 or 73 / 18, or 384 / 77 or 400 / 66 with a collection-date term. Suggested wording: "a subset of H3K27me3 peaks (several hundred) gained H3K27ac relative to unmarked chromatin". Drop "overall". |
| CM2 | minor | 4C/S7B | Stands in every arm (≥ 5 up per down; 814 / 148 even after TMM centring). Report the depth-scale call count (1,617 / 71) as dependent on scale (814–2,603 increases across arms; 1,207–1,424 with DESeq2 against bulk references). Add the supporting co-location: the increases concentrate at H3K27ac-losing peaks (18.9% vs 4.5% unchanged vs 0.4% gaining). |
| CM3 | minor | S6G, "predominant decrease" | The calls stand (634 / 1,376; down > up on every scale). Add that 58% of H3K27ac peaks have positive ATAC fold in the lab's own table (median `Conc_mut − Conc_ctrl` +0.057 log2; recount 59%, +0.06). The decreases are a subset concentrated at H3K27ac-loss peaks (21% vs 0.6%). Call numbers vary tenfold with scale (69 / 267 to 2,555 / 3,106). |
| CM4 | minor | S6I, "overall increase" | The calls stand (1,065 / 43; at least 8.5:1 on every scale). But in the lab's own table the median `Conc_mut − Conc_ctrl` in H3K27me3 peaks is −0.070, with 43.5% of Fold > 0 (recount −0.05, 45%). Replace "overall increase" with "significant increases far outnumbered decreases (1,065 vs 43)". |
| CM5 | minor | S7A/S7C PCA "separated samples by genotype" | The plots use only FDR ≤ 0.05 sites, so the separation is by construction. The lab PNG PC1 values of 81% and 73% match a significant-sites PCA. Replot on all sites, or state the selection. On all sites S7C genotype is PC2 (11%) and PC1 (50%) is collection date. |
| CM6 | note | Methods, DiffBind paragraph | For the cross-mark analyses, state: full-width peaks (`summits = FALSE`); peaks called by SEACR on a single 2022 control library per mark (220310 index 25 H3K27ac, index 29 H3K27me3), not a ≥ 2-replicate consensus; default blacklist (363 / 244 peaks removed) and a low-count filter (145 more autosomal peaks in the H3K27me3 table); full-library-size normalization; no covariates. Archive the exact script; the on-disk candidates postdate the outputs. |
| CM7 | note | Use of lab `Fold` columns downstream | `Fold` is shrunk by `lfcShrink`. Use `Conc_mut − Conc_ctrl` or refit for effect sizes. |
| CM8 | note | Design | Adding collection date changes counts materially, e.g. 4H 713 → 1,088 (DESeq2) and 295 → 1,176 (edgeR); no direction changes. |

Register entry (proposed for `research/memory/hypotheses.md`):

> **O-audit W3-06, cross-mark DiffBind.** Recount of 30 adult libraries in the 2022 single-library control peaks. DiffBind emulation reproduces all six lab tables, for example 4C 1,659/69 vs lab 1,599/70 autosomal.
> - Under every normalization × design arm tested, 4C, S6G and S6I keep their direction.
> - 4H keeps its direction, but its breadth is mostly a transfer of H3K27ac share from active peaks to all other chromatin. Against bulk chromatin, with the lab's DESeq2, the median is +0.04 to +0.08 and increases are 73–400 (vs 786–1,102).
> - Increases still outnumber decreases 2–6 : 1.
> - S7A/C PCA separation is by construction.
>
> Post hoc parts: the quiet and DESeq2 bulk arms, class shares, co-location and the filter test. Evidence: `reviews/opus_audit/crossmark_diffbind/`.

## Open questions

- Were the submitted 4C/4H/S6G/S6I/S7 panels drawn from these Aug 2025 tables? The PCA PNGs match the script logic, but the artwork was not compared.
- The generating script is not on disk. The settings are inferred from outputs (`summits = FALSE`, default blacklist, low-count filter, full library size).
- DiffBind 3.16 was used here, while the Methods say 3.14. Defaults were read from 3.16.
- Why does the 2024-01-03 H3K27ac pair show no shift in any class (own peaks +0.02, H3K27me3 peaks −0.02, quiet −0.03), unlike the other two dates? That is one of three dates; the 4H depth-scale breadth rests on the 2024-08-12 and 2025-04-01 pairs.
- Which per-nucleus reference is right for each mark remains unidentified (see the Opus O1/O5 records). Cole's proposed DNA-quantified spike-in or an IgG control processed beside each library could address it.

## Files

- `code/`: `lab_tables.py`, `blacklist_export.R`, `dropped_vs_blacklist.py`, `diffbind_internals.R`, `count_fragments.py`, `factorial.R`, `pca_and_filter.py`, `class_shares.py`, `quiet_arm.R`, `deseq_alt.R`, `filter_and_labstats.py`, `colocalization.py`, `claims_table.py`. Order: [run.sh](run.sh), written from the commands actually run. It has not been executed end to end as one script.
- `results/`:
  - `claims_table.tsv`
  - `factorial_summary_{q0,q15}.tsv`
  - `quiet_arm_summary.tsv`
  - `deseq_alt_summary.tsv`
  - `lab_table_bulk.tsv`
  - `calibration_{q0,q15}.tsv`
  - `class_shares{,_libraries}.tsv`
  - `colocalization.tsv`
  - `pca_check.tsv`
  - `per_peak_<analysis>_<variant>.tsv.gz`
  - `counts_{inK27ac,inK27me3}.tsv.gz` (MAPQ ≥ 15)
  - `library_sizes.tsv`
  - `lab_tables_summary.tsv`
  - `K27me3_inK27ac_filter_check.tsv.gz`
  - `mm10_blacklist_greylistchip.bed`
- `logs/`: one log per step with UTC start/end. Exceptions:
  - `dropped_rows.log` came from an inline first pass, superseded by `dropped_vs_blacklist.py`.
  - `diffbind_defaults.log`, `plotPCA_help.log` and `dbacount_help.log` came from unsaved inline `Rscript -e` commands, without timestamps. They record DiffBind 3.16 `formals()`, config defaults and help text.
  - `blacklist_export.R` was first run inline, then rerun as a script; the BED is byte-identical (`logs/blacklist_export.log`).
- Scratch (reproducible): `/data2/codex/work/scratch/opus_audit/crossmark_diffbind/` holds `counts_*_mapq0.tsv.gz` (needed for the q0 variant) and `bins_15kb.tsv.gz`.
