# What the lab's percentile normalization does to adult H2AK119ub

> **Read first (added by primary Opus, December 19, 2026, 23:25 UTC).** This delegated report is kept as written. Several of its statements were later revised or withdrawn; the replacements, with sources, are listed in [Superseded statements in delegated reports](../README.md#superseded-statements-in-delegated-reports) (4 rows for this folder). The current reading is in [../README.md](../README.md) and [OPUS_REPORT.md](../../../OPUS_REPORT.md).

Delegated trace for primary Opus (question O1 in `research/memory/hypotheses.md`), written December 19, 2026, about 10:10–11:15 UTC. All lab files were read in place. Writes went only to this folder and to `work/scratch/opus/lab_trace/`.

## Bottom line

1. **The lab's scale lowers mutant libraries as a whole.** Summed over every readable autosomal 50 bp bin, the plotted mutant tracks are lower than their same-date controls by log2 −0.276 on average. The per-date values are −0.299, −0.435, −0.170 and −0.200, so the mutant total sits about 17% below the control total.
   - A single factor per library can only add this kind of common offset to every class. The lab scale therefore equals the depth (share) scale plus −0.276.
   - Within-library contrasts are unchanged by it. The class contrast me3_only minus quiet is ≈0 on the depth scale, as an empirical result. It is identical on the lab scale because the two scales differ only by the common offset.
2. **The mechanism is where each library's 99th percentile falls.** The lab code takes the 99th percentile of all non-zero 50 bp bins and equalizes it across libraries.
   - Among the bins at or above that percentile, the control-defined me3_only class makes up 15–21% in mutants against 28–39% in controls.
   - DiffBind-gained peaks make up 42–54% in mutants against 17–25% in controls. Those peaks were called from these same libraries, so this second comparison is partly circular.
   - Applying the lab rule from scratch to depth-normalized fragment coverage predicts a mutant scale-down of log2 0.273. The tracks show 0.276.
3. **The class-level null hides an offset at matched H2AK119ub density.** These are three facts, reported separately.
   - **Class level (primary's result, reproduced).** me3_only and quiet fall equally: −0.160 vs −0.159 on the depth scale, −0.435 vs −0.435 on the lab scale.
   - **Most quiet territory falls at least as much as domains.** Change depends strongly on signal density in both sets. Strict quiet windows (no control or mutant peak of any mark, and no tested H2AK119ub peak, within 5 kb) occupy the four lowest held-out density deciles, about 80% of windows. They fall by −0.53, −0.39, −0.30 and −0.19 (depth scale, ratio of sums). H3K27me3 late peaks fall −0.15 overall.
   - **At matched density, H3K27me3 regions fall more than quiet windows.**
     - The held-out estimate takes density from the controls of two dates and measures the change in the other two dates; all 6 splits were run ([heldout_density_summary.tsv](results/heldout_density_summary.tsv)).
     - Where the two sets overlap (deciles 4–6), H3K27me3 regions fall 0.33–0.38 log2 more than strict quiet windows. The range across splits is −0.24 to −0.43. Quiet windows there are roughly flat (−0.19 to +0.04).
     - H3K27me3 regions that touch no tested H2AK119ub peak give the same difference: −0.33 to −0.40.
     - The A-matched estimate (−0.45 to −0.74, all dates) is an upper bound, because it sorts on the outcome. The same-library control-matched estimate (ratio of sums −0.29 to −0.39) is biased against the result.
   - **Interpretation.** Shares cannot tell a loss at domains from a smaller loss or gain in the comparator. The result is a divergence between H3K27me3 regions and quiet chromatin of similar H2AK119ub level. It is not proof that the lab's absolute "loss" is right.
   - The comparator at matched density is the upper tail of quiet chromatin, not the typical non-gaining bin.
4. **The code does not do what the Methods describe.**
   - There is no local-maxima step: the script takes the percentile over all non-zero bins.
   - The mask has 158 intervals totaling 1.0 Mb. The Methods mention 271 peaks, which may have been merged into fewer intervals.
   - Normalization runs were chained, with Ctrl1 as the reference.
   - The "<10%" statement fits only the libraries that earlier runs had already equalized. For the one date that entered the last run as RPKM, mutants were divided by 1.16–1.20 more than their same-date controls.
5. **The actual Figure 1J/1M/1N notebooks are not on EC2.**
   - Slack shows "Fisch_Differential_Regions_Limma_20241105_Me3.ipynb" (F07VDT0K23T) and "_AC.ipynb" (F07V148HQSX), posted 2024-11-05. My permission to read Slack files was denied.
   - These notebooks predate the 2025-05-14 libraries, so the 6 v 6 figure came from a later run that I did not find.
   - Every 1J/1M number below is my reimplementation.

## 1. Per-library scaling factors

### The lab script

`/data2/codex/repos/mariner_hi-c/lab/pipeline-scripts/media_normalization/backup_backupnormalization.r` is byte-identical to `/media/rs_256/normalization/master_files/backup_backupnormalization.r` (modified 2026-01-10 00:20, the same day as the `*_rnorm.bw` outputs). It is the only script that lists the 12 adult libraries (line 8).

- Line 9: chr1–19 plus chrX. Line 12: 50 bp bins.
- Line 66: drops bins that are zero in all 12 samples.
- Lines 72–90: masks `manual.mask.ultimate.bed`. This file has 158 intervals and 1,001,500 bp. Every copy found on the instance has md5 `f4b52be209…`.
- Line 122: `quantile(x, .99)` over all remaining bins.
- Line 126: `nf <- z/z[1]`.
- Line 160: `round(score / nf, 2)`, with the comment "two-step normalization!".

The inputs are bamCoverage RPKM tracks. `create_bams.sh` line 36 (both `pipeline-scripts/data_workdir/aligned.aug10/` and `/data2/rs_256/workdir/aligned.aug10/`) runs `--effectiveGenomeSize 2467481108 --normalizeUsing RPKM`, with default 50 bp bins, no read extension and no duplicate or MAPQ filter.

### Tracks behind the figures

- The plotted tracks `/data/rs_256/genomewide_plots/H2AK119ub{Ctrl,Mut}{1-6}.bw` are byte-identical to `/media/rs_256/normalization/*_rnorm.bw` ([md5](results/track_md5.txt)).
- The March `-ab` copies are identical too, except `Ctrl5-ab.bw`, which is truncated and cannot be opened. `Ctrl5ab.bw` is identical to the January track.
- The December `*-badagreementwithpriordata.bw` versions of the 2025-05-14 libraries change the lab-scale results by ≤0.04 log2 ([sensitivity](results/date_effects_dec_sensitivity.tsv)). Which version fed the published panels is not documented.
- Each track correlates best with its own public fragment file on chr19 (r 0.964–0.988, against 0.79–0.90 for the others; [table](results/chr19_mapping.tsv)). Lab numbering therefore equals the public `H2AK119ubLate{Ctrl,Mut}N` numbering.

### Factors of the last run

I read rnorm/input directly ([code/ratio.py](code/ratio.py)) and recomputed it with the lab rule on the 12 input tracks ([code/trace_rnorm.py](code/trace_rnorm.py); numpy linear quantile = R type 7). The two agree within 2-decimal rounding for all 12. After the run, all 12 tracks have the identical 99th percentile, 8.49 ([quantiles.tsv](results/quantiles.tsv)).

| lib | date | rnorm/input (observed) | 1/nf (lab rule) | input state | **total signal relative to Ctrl1** |
|---|---|---:|---:|---|---:|
| Ctrl1 | 2023-09-27 | 1.000 | 1.000 | already normalized (reference) | 1.000 |
| Mut1 | 2023-09-27 | 1.000 | 1.000 | already normalized | 0.813 |
| Ctrl2 | 2024-01-03 | 1.040 | 1.040 | already normalized | 0.976 |
| Mut2 | 2024-01-03 | 1.000 | 1.000 | already normalized | 0.722 |
| Ctrl3 | 2024-07-25 | 1.000 | 1.000 | already normalized | 0.907 |
| Ctrl4 | 2024-07-25 | 1.000 | 1.000 | already normalized | 0.803 |
| Mut3 | 2024-07-25 | 1.020 | 1.020 | already normalized | 0.759 |
| Mut4 | 2024-07-25 | 1.000 | 1.000 | already normalized | 0.758 |
| Ctrl5 | 2025-05-14 | 0.646 | 0.645 | RPKM | 0.879 |
| Ctrl6 | 2025-05-14 | 0.572 | 0.571 | RPKM | 0.833 |
| Mut5 | 2025-05-14 | 0.540 | 0.539 | RPKM | 0.763 |
| Mut6 | 2025-05-14 | 0.494 | 0.493 | RPKM | 0.727 |

The last column is the cumulative effective scale. It is each track's total signal over readable autosomal bins divided by Ctrl1's. Equal values would mean the lab scale coincides with the equal-total (depth/share) scale. Within each date every control sits above every mutant. Across dates the ranges overlap: Ctrl4 0.803 and Mut1 0.813.

Eight of the 12 inputs were outputs of earlier runs. For example, `/media/rs_256/pearson_corr/H2AK119ub230927ctrlRnormTogether.bw` (April 2024) has the same size as the Ctrl1 input. The cumulative factor from RPKM for those eight cannot be recovered on EC2. The 0.49–0.65 values for 2025-05-14 are relative to an arbitrarily scaled reference. The defensible genotype figure is the same-date ratio: mutants divided by 1.196 (Mut5/Ctrl5) and 1.158 (Mut6/Ctrl6) more than controls.

### The offset and its prediction

[offset_summary.tsv](results/offset_summary.tsv) reports, per date, the mean log2 mutant/control of total plotted signal, alongside the lab rule applied to depth-scaled fragment coverage.

| date | lab offset | lab rule on fragments: log2 z99 mut/ctrl (all; unique MAPQ≥30) |
|---|---:|---:|
| 2023-09-27 | −0.299 | +0.480; +0.446 |
| 2024-01-03 | −0.435 | +0.312; +0.291 |
| 2024-07-25 | −0.170 | +0.162; +0.209 |
| 2025-05-14 | −0.200 | +0.137; +0.153 |
| mean | **−0.276** | **+0.273; +0.275** |

The scaling is systematic by genotype on every date. Per-date agreement with the prediction is loose. RPKM divides by total mapped reads, including duplicates and non-autosomal reads, and the tracks come from chained runs.

## 2. Where the 99th-percentile bins sit

Sources: [threshold_fractions.tsv](results/threshold_fractions.tsv) and [threshold_location.tsv](results/threshold_location.tsv). For each plotted track I took the bins at or above its own 99th percentile, about 307–343k bins; ties at 8.49 make the count vary. Classes come from the control-only label array; chrX is unlabeled.

| fraction of top-1% bins | ctrl (6) | mut (6) |
|---|---:|---:|
| control me3_only class | 0.276–0.388 (mean 0.328) | 0.152–0.213 (0.183) |
| control active | 0.255 | 0.337 |
| control ub_other / flank | 0.217 / 0.099 | 0.234 / 0.147 |
| quiet (inter + genic) | 0.037 | 0.057 |
| bivalent | 0.055 | 0.036 |
| chrX | 0.009 | 0.006 |
| *DiffBind ub-up (same libraries; circular)* | 0.172–0.246 (0.201) | 0.417–0.535 (0.460) |
| *DiffBind ub-down* | 0.154–0.202 (0.185) | 0.042–0.087 (0.063) |

The quantile is set by the band between the 98.5th and 99.5th percentiles. That band shows the same pattern: me3_only 0.264 in controls vs 0.172 in mutants, ub-up 0.218 vs 0.404. Depth-scaled fragment coverage gives the same picture.

## 3. Class-level effects on each scale

[date_effects.tsv](results/date_effects.tsv) gives the mean over dates of the within-date mean log2 mutant/control. The track-based shares reproduce the primary's fragment-midpoint shares.

| scale | quiet_inter | quiet_genic | quiet | me3_only | bivalent | flank | ub_other | active | ub_up | ub_down | readable total |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| share, fragments q30u | −0.124 | −0.210 | −0.163 | −0.168 | −0.155 | +0.154 | +0.182 | +0.334 | +0.706 | −0.507 | 0 |
| share, all fragments | −0.128 | −0.202 | −0.160 | −0.159 | −0.146 | +0.158 | +0.187 | +0.336 | +0.719 | −0.503 | 0 |
| share, plotted tracks | −0.127 | −0.202 | −0.159 | −0.160 | −0.152 | +0.164 | +0.195 | +0.335 | +0.721 | −0.507 | 0 |
| **lab scale (plotted tracks)** | **−0.402** | **−0.477** | **−0.435** | **−0.435** | −0.428 | −0.112 | −0.080 | +0.060 | +0.445 | −0.783 | −0.276 |

## 4. Adult H2AK119ub DiffBind

### Scripts

- `/data2/rs_256/workdir/DPA/diffbind.R` (modified 2026-10-08):
  - line 33: `dba.count(dbObj, summits=TRUE)`;
  - line 36: `dba.contrast(categories=DBA_CONDITION, minMembers=2)`;
  - line 37: `dba.analyze(dbObj)`;
  - line 40: `dba.report(th=1)`.
- The repo copy `pipeline-scripts/DPA/diffbind.R` (2026-03-24) has `dba.count(dbObj)` at line 33, i.e. the default `summits=200`.
- Full-peak runs use `diffbind_summits_false.R`: `summits=FALSE` (line 34) and `minMembers=3` (line 37).
- None of these calls `dba.normalize`.

### Version and defaults

The version is **inferred** to be DiffBind 3.16.0, from the `diffbind` env installed 2025-04-01. 3.20.0 exists only in `cleave` (2026-03). Probes are in [code/diffbind_probe/](code/diffbind_probe/).

From the printed 3.16 formals and source:

- `normalize = DBA_NORM_DEFAULT` becomes `DBA_NORM_LIB` when the method is DESeq2 and the library size is full.
- `library = full` means total reads in each BAM.
- `background = FALSE`, with no spike-in and no offsets.
- The default method is DESeq2 (`tamoxifen$config$AnalysisMethod`).
- `bRemoveDuplicates = FALSE`; `filter = 1`.
- `dba.analyze` attempts the ENCODE blacklist when the BAMs carry reads and the genome is detected. It applies no greylist, because the sheets have no controls. Whether the blacklist step succeeded was not logged.

The calls are therefore on a library-size scale, the same frame as the shares.

### Outputs

- No adult H2AK119ub DBA object, `.rds` or log exists under `DPA/`.
- All rows are 401 bp in each of these outputs:
  - `original/H2AK119ub_adult_BAP1`: 37,228 rows; FDR<0.05 6,726 up / 477 down.
  - `fin_forfigures/…_v2`: 40,659 rows; 10,068 / 1,632.
  - `fin_forfigures/…_v3`: 33,093 rows; 6,164 / 1,250.
- That width implies summit recentering at ±200. In 3.16, `summits=TRUE` computes summits without recentering, so these April–July 2025 outputs were probably made with the default-`summits` version of the script. This is inferred.
- The sample sheet behind each run is not recorded. Candidates are `K119ubsamples_instance.csv` (6+6) and `…_v3.csv` (4+4, reps 3–6).
- `Fold` is mutant − control. Its sign matches sign(Conc_mut − Conc_ctrl) in 98% of rows (shrunken).

### The lab's own library-size analog of Figure 1J

Two runs count H2AK119ub inside H3K27me3 regions (DiffBind, 401 bp):

- `in_K27me3/H2AK119ub_K27me3only` (May 2025): 13,706 windows; 47 up / 114 down.
- `…/H2AK119ub_v3_BAP1_K27me3` (June 2025): 13,692 windows; 203 up / 554 down.

Median Fold is −0.105 in both. The median Conc_mut − Conc_ctrl is −0.247 and −0.202, with 72% and 68% of windows negative.

### Unused edgeR variant

`pipeline-scripts/DPA/diffbind_peaklist_edgeR.R` (2026-03-24):

- line 34: `dba.count(peaks=peakset, summits=200, filter=0)`;
- lines 37–40: `dba.normalize(method = DBA_NORM_TMM, library = DBA_LIBSIZE_FULL, normalize = DBA_NORM_NATIVE)`;
- `dba.analyze(method = DBA_EDGER)`.

In 3.16, NATIVE with edgeR becomes TMM, and TMM replaces the full library size with reads in peaks. Passing `DBA_NORM_TMM` as `method`, which expects an analysis method, is a misuse, and its effect is untested. I could tie no output to this script.

## 5. Figures 1J, 1M and 1N

### Sources

The legends are `bap1-paper.md` line 248 (1J) and lines 681–683 (1M); results text is line 128. Each says "edgeR and limma … n=6 v 6" on percentile-normalized data.

Lab limma code appears only in Slack, #genomics-cut-run:

- 2024-10-31, Cole: "We can use limmaVoom for performing differential analysis of normalized CUT&RUN data".
- 2024-11-05, Cole: "KAtie Fischs's code for differential analysis of normalized CUT&RUN analysis", attaching F07VDT0K23T (Me3) and F07V148HQSX (AC).

I found no copy on disk. Searched locations: `/data2/rs_256`, `/data/rs_256`, `/media/rs_256`, `/home/ubuntu` and `repos/`, for `*Fisch*`, `*.ipynb` and limma/edgeR/volcano names.

**Not established:** the exact regions, the input (bigwig, or BAM counts × factor), the filters and the results. Plausible region files are `/data2/rs_256/workdir/DPA/consensus_peaksets/220310index29H3K27me3LatePeakRegions_subtracted.bed`, whose name matches "late cerebellum", and `/data/rs_256/genomewide_plots/UCSC-protein_coding_genes.bed`.

### Reimplementation

Sources: [region_stats.tsv](results/region_stats.tsv) and [region_limma.tsv](results/region_limma.tsv).

- **Region signal:** the sum of 50 bp bin values, from the plotted tracks (lab scale) or from fragment coverage divided by depth.
- **Per region:** log2 of the mutant mean over the control mean, 6 v 6, with no pseudocount.
- **Ratio of sums:** taken within date, then averaged over dates.
- **limma-trend:** log2(x + 5th-percentile offset), `~genotype`. Adding date to the design increases the number of calls without changing the logFC.

| regions (n analyzed) | scale | median per-region log2FC (frac <0) | ratio of sums, mean of dates (per date) | limma up / down |
|---|---|---:|---:|---:|
| H3K27me3 late peaks (15,369 of 15,788 rows) | lab | −0.472 (0.88) | −0.445 (−0.455, −0.643, −0.321, −0.362) | 498 / 9,854 |
| | depth q30u | −0.221 (0.71) | −0.146 (+0.043, −0.318, −0.140, −0.170) | 868 / 3,517 |
| control H3K27me3 consensus (15,091) | lab | −0.467 (0.87) | −0.435 | 558 / 9,277 |
| | depth q30u | −0.216 (0.70) | −0.137 | 962 / 3,439 |
| UCSC protein-coding genes (19,992 unique) | lab | −0.483 (0.87) | −0.312 | 705 / 11,609 |
| | depth q30u | −0.216 (0.69) | −0.013 | 1,657 / 4,437 |
| quiet 2.75 kb windows (15,000) | lab | −0.656 (0.89) | −0.456 | 467 / 7,828 |
| | depth q30u | −0.383 (0.78) | −0.151 | 784 / 2,714 |

The quiet windows ([code/quiet_windows.py](code/quiet_windows.py)) are non-overlapping 2,750 bp windows; the median width of the late H3K27me3 peaks is 2,744 bp. Every bin is quiet_inter, quiet_genic or unreadable, and at least half are readable quiet. That means no control peak of any mark within 5 kb. Of 364,265 candidates, 15,000 were sampled (seed 20261219). Only 0.7% touch a DiffBind ub-up peak ([quiet_overlay_check](results/quiet_overlay_check.tsv)).

### Why per-region medians and ratios of sums differ

Both sets show strong intensity dependence ([tail_check.tsv](results/tail_check.tsv), [tail_check_deciles.tsv](results/tail_check_deciles.tsv)). The pooled median of per-region log2FC mixes those densities. Low-signal regions fall more in both sets.

Among quiet windows on the depth scale, log2FC by control-density decile runs from −0.54 in the lowest decile to −0.07 in the highest (median). The ratio of sums runs from −0.45 to +0.03. The top 5% of quiet windows hold 16% of the depth-scale control signal (32% on the lab scale). Dropping the top 5% by A moves the quiet ratio of sums from −0.159 to −0.252 on the depth scale; the H3K27me3 set moves from −0.159 to −0.126.

## 6. Matched-density comparison: H3K27me3 regions vs quiet windows

This analysis is post hoc. The advisor flagged the gap between per-region medians and ratios of sums, and the analysis followed from that.

### Primary estimate: held-out density

Source: [code/heldout_density.py](code/heldout_density.py); [heldout_density.tsv](results/heldout_density.tsv) and [heldout_density_summary.tsv](results/heldout_density_summary.tsv).

- Density for matching comes from the control libraries of two collection dates. The mutant/control change (depth scale, ratio of sums within date) is measured only in the other two dates, so the outcome libraries never enter the matching variable.
- All 6 choices of selection dates were run. Deciles of density are pooled over both sets.
- Strict quiet windows (13,813 of 15,000) have no bin within 5 kb of any control, mutant or consensus peak of H2AK119ub (both versions), H3K27me3, H3K27ac, H3K4me3, ATAC or RING1B. They also have none within 5 kb of any DiffBind-tested adult H2AK119ub full peak.

The table shows the mean over splits, for deciles where both sets have ≥100 regions; the range across splits is in brackets.

| comparison | decile | n me3 | me3 | n quiet | quiet | me3 − quiet [range] |
|---|---:|---:|---:|---:|---:|---:|
| all late H3K27me3 peaks vs all quiet windows | 4 | 150 | −0.562 | 2,874 | −0.178 | −0.384 [−0.459, −0.268] |
| | 5 | 902 | −0.449 | 2,122 | −0.031 | −0.418 [−0.481, −0.363] |
| | 6 | 2,281 | −0.342 | 743 | +0.101 | −0.442 [−0.493, −0.383] |
| | 7 | 2,866 | −0.189 | 158 | +0.184 | −0.374 [−0.389, −0.355] |
| all H3K27me3 vs strict quiet | 4 | 161 | −0.520 | 2,745 | −0.187 | −0.333 [−0.425, −0.236] |
| | 5 | 1,082 | −0.444 | 1,823 | −0.069 | −0.375 [−0.426, −0.320] |
| | 6 | 2,441 | −0.323 | 464 | +0.035 | −0.358 [−0.402, −0.300] |
| H3K27me3 touching no tested ub peak (6,648) vs strict quiet | 6–9 | 214–1,895 | −0.53 to −0.29 | 1,819–131 | −0.16 to +0.07 | −0.33 to −0.40 |

**What the strict filter changes.** In the matched range, strict quiet windows are roughly flat. The apparent quiet gains of +0.10 to +0.18 (and up to +0.56 under A matching) come largely from windows near mutant-called or tested peaks or their shoulders. **Treat "quiet chromatin with signal gains" as not established.** The domain-vs-quiet offset (−0.33 to −0.40) survives the strict filter.

**Most quiet territory falls about as much as domains or more.** Strict quiet windows in held-out deciles 1–4 change by −0.53, −0.39, −0.30 and −0.19.

### Sensitivity estimates (not primary)

Sources: [density_match.tsv](results/density_match.tsv), [density_match_A.tsv](results/density_match_A.tsv), [density_match_A_dates.tsv](results/density_match_A_dates.tsv), [density_readable.tsv](results/density_readable.tsv) and [quiet_overlay_check.tsv](results/quiet_overlay_check.tsv).

The A-density table below is an **upper bound**. A = mean of control and mutant, so it sorts on the outcome: at a fixed control level, a gain raises A. Quiet windows that gain are therefore pushed into the upper deciles.

Ratio of sums on the depth scale, A density:

| decile | n me3 | me3 | n quiet | quiet | me3 − quiet |
|---:|---:|---:|---:|---:|---:|
| 4 | 229 | −0.682 | 2,794 | −0.235 | −0.446 |
| 5 | 1,117 | −0.569 | 1,905 | −0.054 | −0.515 |
| 6 | 2,174 | −0.442 | 849 | +0.169 | −0.611 |
| 7 | 2,722 | −0.284 | 300 | +0.388 | −0.672 |
| 8 | 2,955 | −0.148 | 68 | +0.556 | −0.704 |

**Per date**, deciles 4–7 pooled with equal weight, late H3K27me3 peaks minus quiet:

| date | depth scale | lab scale |
|---|---:|---:|
| 2023-09-27 | −0.633 | −0.648 |
| 2024-01-03 | −0.737 | −0.765 |
| 2024-07-25 | −0.465 | −0.472 |
| 2025-05-14 | −0.513 | −0.514 |

The control H3K27me3 consensus regions give −0.46 to −0.75.

**Other sensitivity checks:**

- *Same-library control-mean matching.* Regression to the mean works against the result here: high-control quiet windows look artificially negative. H3K27me3 regions still fall more in deciles 4–8, by −0.27 to −0.36 as a difference of per-region medians and −0.29 to −0.39 as a difference of ratios of sums.
- *Readable regions only.* Regions with ≥80% readable bins, using density per readable bin (A-based), give a difference of −0.24 to −0.60 in deciles 2–6.
- *H3K27me3 regions without tested H2AK119ub peaks.* Under A matching, dropping H3K27me3 regions that touch any tested H2AK119ub peak leaves the overlap deciles similar. But the highest-density H3K27me3 regions without such a peak barely change: −0.05 in A decile 8 (n = 986) and +0.04 in decile 9 (n = 332). The loss among the strongest domains therefore sits mostly where DiffBind already called H2AK119ub peaks.

**What it shows.**

- Both sets change less negatively, or turn positive, as density rises. A genotype difference in the CUT&RUN background fraction would produce that shared trend. The trend itself is not the finding.
- The finding is the offset between the sets at the same density: −0.33 to −0.44 held out.
- Under shares, this offset cannot say whether domains lose or the matched quiet windows lose less.

**Alternatives not yet excluded:**

- Local GC, mappability, accessibility or nucleosome-density differences between the two sets. None of these was tested.
- The matched quiet windows are the dense tail of quiet chromatin, not typical quiet bins.

All 12 libraries enter every estimate. Collection dates are the pairing units, with 1–2 pairs per date.

## Interpretation for the primary question

**Is the lab's "heterochromatic loss" relative to the non-gaining genome or only to library total?** Three statements hold together.

1. **Class level.** H3K27me3-only domains change as much as the quiet class: −0.16 on the depth scale, −0.435 on the lab scale. Most quiet territory (the low-density 80%) falls as much as domains or more.
2. **Matched density.** Against quiet windows of similar H2AK119ub density, including strict windows with no peak of any mark within 5 kb, H3K27me3 regions fall 0.33–0.44 log2 more. This holds in held-out estimates on all six date splits.
3. **Where the loss sits.** The strongest H3K27me3 regions that touch no DiffBind-tested H2AK119ub peak barely change.

**How to read this.**

- The domain result is a **divergence from quiet chromatin of matching H2AK119ub level**, not an established absolute loss.
- The "non-gaining genome moves as a block" summary holds for class averages. It does not hold at matched density.
- The primary's recorded "pervasive prediction failed" still stands. With strict windows, the matched quiet windows are about flat rather than gaining.
- The lab scale adds a uniform −0.276 to everything. It neither creates nor removes the matched-density offset.

**What remains uncertain**

- **Absolute direction.** On the depth scale, H3K27me3 regions fall 0.15 overall. On the lab scale they fall 0.44, together with an 11–26% lower mutant total per date. An immunoblot of total H2AK119ub is unlikely to resolve differences of that size, so it neither confirms nor refutes either scale.

## Caveats

- **Absolute level.** Neither scale is absolute.
- **Coverage definition.** The tracks count read alignments; my fragment coverage counts fragments. The class shares agree across both definitions and across filters.
- **Provenance of Figures 1J/1M.** Their real procedure is unknown. If the lab multiplied raw BAM counts by the last-run factors only, eight libraries would carry no depth normalization.
- **Units.** Collection dates are the pairing units, with only 1–2 pairs per date.
- **Labels.** Labels cover autosomes only, from control-only peaks. chrX enters only the quantile, as in the lab script. Dropping chrX changes nf by ≤0.04 (`nf_z99_autosomes`).
- **Analysis history.** I ran the density analysis after the advisor flagged the gap between medians and ratios of sums. It is a post hoc test of the primary's class-level reading, not a pre-registered one.

## Failed attempts and corrections

- `frag_coverage.py` with `multiprocessing.Pool` failed with `OSError: Read-only file system`. I reran it per library with `xargs -P 6`.
- `H2AK119ubCtrl5-ab.bw` fails to open (`bwg->idx is NULL`), so I dropped it from the sensitivity set.
- The first quiet-window rule (all bins readable quiet) gave fewer than 15,000 windows. The lab reference hard-masks about 42% of autosomal bases, so I relaxed the rule. A check of `pyBigWig.stats(sum)/50` against bin sums agreed to 1e-6.
- `quiet_overlay_check.py` first reloaded npz arrays inside the loop, which was too slow. I stopped it and cached the arrays.
- `mcp__slack__slack_read_file` was denied.
- A broad `grep -rln diffbind.R` over the lab workdirs was reading BAMs, so I stopped it.
- An earlier version of this README stated that the Figure 1J pattern in quiet windows equals that in H3K27me3 regions. A later version led with A-matched differences of 0.45–0.74 and a quiet gain. Both are superseded by the held-out, strict-window estimate (−0.33 to −0.44; quiet about flat).

## Reproduce

From this folder, with `PY=/data2/codex/work/environments/astra/bin/python`:

```bash
xargs -P 6 -I{} $PY -I code/frag_coverage.py --srr {} --out /data2/codex/work/scratch/opus/lab_trace/cov --procs 1 < code/srr_list.txt
$PY -I code/trace_rnorm.py --out results           # about 20 min; about 17 GB RAM observed
$PY -I code/analyze_trace.py --res results
$PY -I code/quiet_windows.py --out results
$PY -I code/region_stats.py --res results
env -u R_LIBS R_LIBS_USER=/data2/codex/work/environments/mariner_env/astra-R R_LIBS_SITE=/data2/codex/work/environments/mariner_env/lib/R/library \
  /data2/codex/work/environments/mariner_env/bin/Rscript code/region_limma.R results    # limma 3.62.1
$PY -I code/tail_check.py results
$PY -I code/density_match.py results
$PY -I code/density_match_A.py results
$PY -I code/density_readable.py results
$PY -I code/quiet_overlay_check.py results
$PY -I code/heldout_density.py results            # primary matched-density estimate
$PY code/ratio.py
```

Software: pyBigWig 0.3.30, numpy 2.3.5, limma 3.62.1. Fragment coverage arrays (about 4.7 GB) are in `work/scratch/opus/lab_trace/cov/` and can be regenerated. Logs are in [logs/](logs/).

## Proposed hypotheses.md entry (for primary Opus)

> **O1-trace** (delegate, about 10:10–11:15 UTC).
>
> **Not a prospective test.** Any single per-library factor leaves domain-minus-quiet unchanged.
>
> **Findings.**
> - The lab rule takes the 99th percentile of all non-zero bins with a 158-interval mask; it has no local-maxima step. It scales mutants down by log2 0.276 relative to depth, because H3K27me3-domain bins make up less of the mutant top percentile (0.18 vs 0.33).
> - Class level: me3_only = quiet on both scales (−0.16 depth, −0.435 lab).
> - Post hoc, held-out density matching (density from the controls of two dates, outcome measured in the other two, all 6 splits): H3K27me3 regions fall 0.33–0.44 log2 more than quiet windows of similar density, including strict windows with no peak of any mark within 5 kb.
> - At matched density, strict quiet windows are about flat, so no pervasive gain is shown. The low-density 80% of quiet windows fall as much as domains or more.
>
> **Conclusion.** The class-level null holds for averages. A domain-vs-quiet divergence appears at matched H2AK119ub level. Shares cannot assign it to a domain loss versus a comparator effect. The absolute scale is unresolved. The 1J/1M notebooks (Slack F07VDT0K23T) were unreadable.
>
> [README](../investigations/ub_composition/lab_trace/README.md)
