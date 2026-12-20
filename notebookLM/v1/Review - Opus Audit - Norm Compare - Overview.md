# Review - Opus Audit - Norm Compare - Overview

Source file: research/reviews/opus_audit/norm_compare/README.md
# Retrospective normalization of the adult CUT&RUN data, tested against a calibrated benchmark

Unit `norm_compare` of the Opus audit (wave 3, normalization stretch goal). Written by an Opus 5.5 delegate on 2026-12-19, 19:30–21:00 UTC. I report to primary Opus and wrote only in this folder and in `/data2/codex/work/scratch/opus_audit/norm_compare/`. Predictions were recorded before any method's outcome was computed: [predictions.md](predictions.md), 19:52 UTC. Figure: [PDF](figures/norm_compare.pdf) · [PNG](figures/norm_compare.png) · [code](code/figure.py). Every number in the tables comes from [results/report_tables.md](results/report_tables.md) or the files linked beside it.

![Normalization comparison](figures/norm_compare.png)

## Question

Opus O1–O5 showed that the lab's percentile scale lowers every mutant H2AK119ub library by log2 0.28 relative to read depth, and that neither scale measures the amount of mark per nucleus. Two questions follow. Can a data-driven normalization recover the per-nucleus genotype change from these libraries? How much do the class-level and peak-level conclusions depend on which scale is used?

## Short answer

1. **No retrospective method recovers the calibrated change in the benchmark, so none is justified as a per-nucleus scale for H2AK119ub.**
   - In Bap1-KO mouse ESCs, fly ChIP-Rx gives H2AK119ub +1.43 and +1.72 log2 (two submission pairs).
   - Every other method returns at most +0.41 (pair 1) and +0.65 (pair 2).
   - ChIPseqSpikeInFree comes closest, at +0.92/+0.66 with 1 kb bins and +1.06/+0.93 with 10 kb bins. It overshoots H3K27me3 instead: +1.13/+0.48 to +1.41/+0.92 against a calibrated +0.46/+0.58.
   - Only the "unmarked chromatin > 100 kb from peaks" anchor recovers H3K27me3 (+0.59/+0.57). It fails for H2AK119ub (+0.26/+0.11) and gives −0.26 on the H3K36me2 null control (calibrated +0.09/−0.08).
   - **Why every anchor fails for H2AK119ub.** Each method assumes some part of the library is constant per nucleus. A pervasive H2AK119ub rise, the very ESC result in question, breaks exactly that assumption.
2. **The scale choice moves the adult H2AK119ub genotype offset from −0.28 to +0.65 log2 (a 1.9-fold range).**
   - Within that range, the class effects of Polycomb domains, quiet chromatin, flanks and other control H2AK119ub peaks change sign.
   - **These ranges are sensitivities, not bounds.** The ESC benchmark shows the true scale can lie outside the whole range the methods span: there the calibrated change (+1.43/+1.72) lay above every method.
   - Within the range these methods span:
     - control active sites keep gaining (+0.05 to +0.98);
     - DiffBind-up peaks keep gaining (+0.44 to +1.36);
     - Hox clusters lose under 21 of 22 scales (−0.90 to −0.04; +0.03 under the uniform bound at the 1st percentile);
     - DiffBind-down peaks lose under 16 of 22 scales (−0.79 to −0.05; +0.05 to +0.14 under six background-bound variants).
   - Flip thresholds, from the depth row (an offset S beyond these values reverses the sign):
     - active sites turn negative below S = −0.33;
     - DiffBind up turns negative below −0.71;
     - domains turn positive above +0.17;
     - DiffBind down turns positive above +0.51;
     - Hox turns positive above +0.62.
   - Within-library contrasts are unchanged by construction.
3. **Peak-level calls depend on the scale even more than the class effects do.**
   - The setup is edgeR on the lab's fixed consensus set of 40,768 tested autosomal H2AK119ub full peaks, design ~genotype.
   - **Down calls** range from 104 (background bound) through 4,609 (depth) to 12,082 (lab percentile).
   - **Up calls** range from 8,640 to 31,009.
   - **Dominant direction.** On the lab scale, H3K27me3 has more up (2,772) than down (1,469) calls; on depth it is the reverse (1,993 up, 3,366 down).
   - **Sanity check, peak by peak.** Depth-scale calls agree with the lab's DiffBind full-peak labels ([cross-tabulation](results/depth_vs_diffbind_labels.tsv)):
     - **H2AK119ub:** 15,733 of 16,553 lab-up peaks are called up here and 4,325 of 5,002 lab-down peaks are called down; no peak reverses sign.
     - **H3K27ac:** 4,325/4,998 up and 6,336/6,616 down.
     - **H3K27me3:** 1,965/2,285 up and 3,337/4,772 down.
     - The lab's DiffBind calls therefore behave like a depth-scale analysis.
4. **The available evidence cannot validate background-based methods.**
   - The IgG files Cole supplied (`repos/new/igv/IgGnegCtrl{1,2}.bw`) are byte-identical (sha256) to the 2023 `IgG_aligned_reads_{ctrl,mut}.bw` tracks that O5 already used. No new background evidence arrived.
   - The IgG shape is nearly uniform over territory. The IgG-shaped and uniform-shaped bounds agree within 0.08 log2 at the 1st and 5th percentiles; at the 0.5th they differ (+0.25 against +0.46).
   - The windows that set the background bound are the ones losing the most H2AK119ub share: −0.46 against −0.12 for all windows. They are 15 times enriched for chemosensory and secretory gene clusters (10.5% against 0.7%).
   - Background-anchored factors disagree between the marks measured on the same collection date. For H3K27ac they change sign between dates (+0.45 on 2024-01-03, −0.37 on the other two dates).

**Recommendation.** Do not adopt any of these nine retrospective scales as a per-nucleus normalization. Report within-library contrasts as the primary evidence. Where absolute class or peak statements are needed, show them as a sensitivity analysis across stated scales, for example lab percentile (−0.28) to far-unmarked (+0.32). Say which signs change within that range, and that the true scale may lie outside it. The per-nucleus scale needs a per-reaction measurement. The lab's planned approach does this: quantify the DNA remaining at the end of the reaction and calibrate the spike-in to it. An IgG from the same nuclei for each sample, and a quantitative immunoblot or mass spectrometry of H2AK119ub/H2A, would complement it (see the last section).

## Inputs

| Item | Source |
|---|---|
| Adult fragments | H2AK119ub (12 libraries, 4 collection dates), H3K27ac (10, 3 dates): `/data2/codex/work/retained/fragments/`; H3K27me3 (8, 3 dates): `/data2/codex/work/retained/opus/fragments_me3_adult/`. Metadata `investigations/fragments/results/public_metadata.tsv`. Unique MAPQ ≥ 30 autosomal fragments, midpoint `left + span // 2` (the Opus O1 rules). |
| Class labels | `/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz` (control-defined classes; readable = not class 7). |
| Consensus peaks | `repos/early-modality/data/PI/adult/K119ub_fullpeak_{up,down,invariant}.bed` (41,354; 40,852 autosomal), `repos/early-modality/data/fullpeak/K27ac_*` (25,647), `K27me3_*` (18,320). No overlaps within a set. |
| Plotted lab tracks | `/data/rs_256/genomewide_plots/{H2AK119ub,H3K27ac}{Ctrl,Mut}N.bw`, `H3K27me3{ctrl,mut}N.bw`. |
| Lab mask | `repos/mariner_hi-c/lab/pipeline-scripts/media_normalization/manual.mask.ultimate.bed`. |
| IgG | `repos/new/igv/IgGnegCtrl1.bw` (sha256 6d7992f2…) and `IgGnegCtrl2.bw` (8a6206c7…). These are identical to `/media/rs_256/{,anjali_tests/}pearson_corr/IgG_aligned_reads_ctrl.bw` and `/media/rs_256/anjali_tests/pearson_corr/IgG_aligned_reads_mut.bw` (February 2023). [Log](logs/igg_identity.log). |
| E. coli carry-over | `investigations/ub_composition/spike/results/expansion/per_library_log2.tsv` (reference row only). |
| ESC benchmark | Conway et al. 2021, E14 empty-vector WT and Bap1-KO ChIP-Rx. Two submission pairs each of H2AK119ub, H3K27me3 and H3K36me2, plus one input per genotype. These are Astra's sampled alignments in `/data2/codex/work/retained/polycomb/conway/full/aligned/`, about 1.4–1.6 M fragments per library, all fragments, midpoint `left + (span − 1) // 2`. Classes come from the ESC labels of `esc_control` (non-vector WT peaks); readable = 'esc' mask. Calibrated scale: a = log2(N × rx_factor), with rx_factor = 10⁶ × fly(input) / (fly(IP) × mouse(input)) from `investigations/polycomb/results/conway_ev_scales.tsv`. This reproduces the published values of +1.434 and +1.716 for H2AK119ub. ESC consensus peaks for TMM are the union of the non-vector WT and KO clone-1 calls (68,820 merged H2AK119ub; 25,509 H3K27me3). |
| ChIPseqSpikeInFree | v1.2.6 source from GitHub (`stjude/ChIPseqSpikeInFree`, tarball sha256 17027e23…aa973). The functions were sourced, not installed; no package was installed anywhere. |
| Software | Python 3.12 (`work/environments/astra`): numpy, pandas, pyBigWig, scipy, matplotlib. R 4.4.2 with edgeR 4.4.0 (`mariner_env`, unmodified). DESeq2 and csaw are not installed. Median-of-ratios uses the DESeq2 `estimateSizeFactors` formula in Python. Bin TMM uses `edgeR::calcNormFactors`, which `csaw::normFactors` wraps. |

## Method

**Convention.** Each method gives library l a log2 scale aₗ. Normalized count = count / Nₗ × 2^aₗ, where Nₗ is the readable depth; depth itself is a = 0. The genotype offset on a collection date (or ESC pair) is S = mean over mutants of a − mean over controls of a. Every method rescales whole libraries, so **every class effect under a method equals the depth-scale share effect plus S**. This is checked in [class_effects_by_unit.tsv](results/class_effects_by_unit.tsv). S > 0 means the method gives mutant libraries more total mark than depth does.

**Reproduction gate.** The depth-scale class effects for adult H2AK119ub reproduce Opus O1 exactly: active +0.330, H3K27me3-only −0.165 ([log](logs/aggregate.log)). The lab rule applied to fragments gives a mean of −0.275, as lab_trace predicted (0.275), against −0.276 from the plotted tracks.

| # | Method | How aₗ is computed | Per-nucleus assumption |
|---|---|---|---|
| M1 | Depth | 0 | Total mark per recovered genome is equal between genotypes. |
| M2a | Lab percentile, plotted tracks | log2 (track total over readable 50 bp bins) | The 99th percentile of 50 bp bins holds the same amount per nucleus. |
| M2b | Lab percentile rule on fragments | log2 N − log2 p99 (fragment coverage, 50 bp bins nonzero in any library of the set, lab mask removed, R type-7 quantile) | Same as M2a. |
| M3 | TMM on consensus peaks | edgeR TMM with lib.size = N (DiffBind DBA_NORM_TMM with full library); M3r uses reads in peaks | Most tested peaks are unchanged. |
| M4a / M4b | TMM on 10 kb bins | All readable bins / bins free of any control or DiffBind-tested peak (csaw style) | Most bins, or most peak-free bins, are unchanged. |
| M5 | Median of ratios | DESeq2 formula on readable 10 kb bins with no zero | The median bin is unchanged. |
| M6a / M6b | Unmarked chromatin | Equal reads in quiet bins > 100 kb from any control peak (245.6 Mb); M6b also > 10 kb from DiffBind-tested peaks (241.9 Mb) | Remote unmarked chromatin is unchanged per nucleus (pure background or constant signal). |
| M7 | ChIPseqSpikeInFree | Slope of the cumulative read-fraction curve between the package's turning points on readable 1 kb bins; a = log2(slope / max slope), i.e. −log2 SF before 2-decimal rounding | The low-density part of the curve is background in a fixed amount per nucleus; the slope is inversely proportional to total mark. |
| M8 | Background bound | b = q-quantile over 100 kb windows (≥ 50% readable) of library share / shape share; equal background reads b·N, so a = −log2 b. Shapes: IgG1, IgG2, uniform territory; ESC per-genotype input. q = 0.005, 0.01, 0.05 | The least-enriched windows contain only background, and background per nucleus is constant. |
| M9a | Invariant set, control-stable | 10 kb bins in the top quarter of control signal and lowest quarter of between-control SD on two selection dates; > 20 kb from the mark's DiffBind up/down peaks; evaluated on the held-out dates (6 splits for 4 dates, 3 for 3) | Bins stable among controls are stable between genotypes. In ESC (one control per pair) stability uses both controls, **so it is not held out there**. The DiffBind labels were called on these libraries. |
| M9b | Invariant set, genotype-stable | Among the upper half of 10 kb bins by signal, the quarter whose selection-date mutant/control log ratio lies nearest that half's median; evaluated on held-out dates | The typical signal-bearing bin is unchanged. A median anchor like M5, but restricted to the upper half by signal: it gives 0.00 against M5's +0.22. |

Peak-level calls: edgeR quasi-likelihood on the fixed consensus set, filtered once with depth library sizes. They were run for 11 representative scales (one per method family), not all 22 variants. Only lib.size = N × 2^(−a) changes between methods. Designs ~genotype (DiffBind-like) and ~date + genotype. This is not a reproduction of the lab's DiffBind/DESeq2 run, because it counts fragment midpoints. [Code](code/r_calls.R).

## Results

### 1. Adult genotype offsets (S, log2 mutant minus control, relative to depth)

Full tables with every variant: [report_tables.md](results/report_tables.md), [adult_offsets_by_date.tsv](results/adult_offsets_by_date.tsv). Intervals are t intervals over collection dates (df 3 for H2AK119ub, df 2 for the others).

| Method | H2AK119ub mean (dates) | H3K27ac mean (dates) | H3K27me3 mean (dates) |
|---|---|---|---|
| M2a lab, plotted tracks | −0.276 (−0.30, −0.44, −0.17, −0.20) | +0.149 (−0.05, +0.33, +0.16) | +0.233 (+0.38, +0.16, +0.16) |
| M2b lab rule, fragments | −0.275 (−0.45, −0.29, −0.21, −0.15) | +0.177 | +0.156 |
| M3 TMM peaks | −0.181 (−0.16, −0.20, −0.19, −0.17) | +0.040 | +0.167 |
| M1 depth | 0 | 0 | 0 |
| M9b invariant, genotype-stable | −0.000 | −0.144 | +0.049 |
| M9a invariant, control-stable | +0.035 | −0.071 | +0.075 |
| M7 ChIPseqSpikeInFree (1 kb) | −0.084 (−0.45, −0.41, +0.17, +0.35) | +0.097 (−0.37, +0.59, +0.08) | +0.119 |
| M5 median of ratios | +0.217 | −0.126 | −0.136 |
| M4a TMM all 10 kb bins | +0.221 | −0.185 | −0.124 |
| E. coli carry-over (reference) | +0.225 (−0.02, +0.32, +0.42, +0.18) | n/a | n/a |
| M6a unmarked > 100 kb | +0.322 (+0.29, +0.42, +0.33, +0.26) | −0.093 (+0.45, −0.37, −0.36) | +0.020 |
| M4b TMM peak-free bins | +0.365 | −0.173 | −0.022 |
| M6b unmarked, also no DiffBind | +0.376 | −0.117 | +0.054 |
| M8 IgG1 shape, 0.5th / 1st / 5th pct | +0.251 / +0.579 / +0.578 | −0.137 / −0.047 / −0.080 | −0.293 / −0.359 / −0.405 |
| M8 uniform shape, 1st pct | +0.653 | −0.061 | −0.388 |

Date order: H2AK119ub 2023-09-27, 2024-01-03, 2024-07-25, 2025-05-14; H3K27ac 2024-01-03, 2024-08-12, 2025-04-01; H3K27me3 2024-01-03, 2024-07-25, 2025-04-01.

### 2. What changes at class level (adult H2AK119ub, mean of 4 dates)

[class_effects_summary.tsv](results/class_effects_summary.tsv). Each row is the depth row shifted by S.

| Scale | active | DiffBind up | other ub peaks | flank | quiet inter | quiet genic | H3K27me3 domains | DiffBind down | Hox |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Lab percentile (M2a) | +0.05 | +0.44 | −0.08 | −0.11 | −0.40 | −0.49 | −0.44 | −0.79 | −0.90 |
| TMM peaks (M3) | +0.15 | +0.53 | +0.02 | −0.02 | −0.31 | −0.39 | −0.35 | −0.69 | −0.80 |
| Depth (M1) | +0.33 | +0.71 | +0.20 | +0.16 | −0.13 | −0.21 | −0.17 | −0.51 | −0.62 |
| Median of ratios (M5) | +0.55 | +0.93 | +0.42 | +0.38 | +0.09 | +0.01 | +0.05 | −0.30 | −0.41 |
| Unmarked > 100 kb (M6a) | +0.65 | +1.03 | +0.52 | +0.48 | +0.20 | +0.11 | +0.16 | −0.19 | −0.30 |
| Background bound, IgG 1st pct (M8) | +0.91 | +1.29 | +0.78 | +0.74 | +0.45 | +0.37 | +0.41 | +0.07 | −0.04 |

Within the range these 22 scales span (not a bound on the true scale), active sites (+0.05 to +0.98) and DiffBind-up peaks (+0.44 to +1.36) keep gaining. Hox loses under 21 of 22 (the exception is the uniform bound at the 1st percentile, +0.03). DiffBind down loses under 16 of 22 (the exceptions are the IgG1, IgG2 and uniform bounds at the 1st and 5th percentiles, +0.05 to +0.14). Domains, quiet chromatin, flanks and other control H2AK119ub peaks change sign within the range. Domains, quiet chromatin, flanks and other control H2AK119ub peaks change sign within the range. For H3K27ac and H3K27me3 see [class_effects_summary.tsv](results/class_effects_summary.tsv).

### 3. Peak-level calls (edgeR, FDR < 0.05, ~genotype; [per-mark files](results/))

| Scale | H2AK119ub up / down (of 40,768) | H3K27ac up / down (of 25,110) | H3K27me3 up / down (of 18,171) |
|---|---|---|---|
| Lab DiffBind full-peak labels (reference, includes chrX) | 16,710 / 5,086 | 5,076 / 6,706 | 2,293 / 4,810 |
| M1 depth | 15,940 / 4,609 | 4,438 / 6,474 | 1,993 / 3,366 |
| M2a lab, tracks | 10,086 / 12,082 | 9,452 / 5,973 | 2,772 / 1,469 |
| M2b lab rule, fragments | 8,640 / 11,125 | 9,862 / 5,275 | 2,068 / 1,449 |
| M3 TMM peaks | 11,684 / 10,801 | 7,238 / 6,739 | 2,696 / 2,277 |
| M5 median of ratios | 21,142 / 1,453 | 569 / 3,855 | 1,343 / 2,683 |
| M6a unmarked > 100 kb | 21,284 / 312 | 23 / 871 | 1,611 / 1,479 |
| M7 ChIPseqSpikeInFree | 11,650 / 2,418 | 3,256 / 3,647 | 1,660 / 1,231 |
| M8 IgG bound, 1st pct | 31,009 / 104 | 0 / 0 (per-library factors scatter widely) | 564 / 667 |
| M9a invariant | 17,092 / 4,694 | 4,898 / 7,719 | 2,222 / 2,890 |

The uniform-offset sweep (panel D; [sweep files](results/peak_calls_offset_sweep_H2AK119ub.tsv)) shows how steep the dependence is. H2AK119ub down calls fall from 33,147 at S = −1 to 4,609 at 0 and 101 at +0.6. Up calls rise from 1,425 to 15,940 and 32,819 over the same steps. Over the observed method range alone (S −0.28 to +0.65) down calls move from about 12,000 to about 100. The date-blocked design gives more calls but the same ordering ([per-mark files](results/peak_calls_H2AK119ub.tsv)).

### 4. Assumption checks

**(a) Consistency across dates, and the duplicate noise floor** ([duplicate_spread.tsv](results/duplicate_spread.tsv), [adult_offset_consistency.tsv](results/adult_offset_consistency.tsv)).

- **H2AK119ub.**
  - Between-date SD of S: TMM peaks 0.02, invariant sets 0.015, TMM bins 0.03, median of ratios 0.05, far-unmarked 0.07, M8 0.06–0.11, lab 0.12, ChIPseqSpikeInFree 0.41.
  - SD between same-date, same-genotype duplicate libraries (4 pairs): 0.03–0.08 for most methods, 0.09–0.14 for M8, 0.25 for ChIPseqSpikeInFree. Ctrl3 and Ctrl4 differ by 0.62 log2.
  - Consistency shows that a method's anchor composition is reproducible. It does not show that the anchor is constant per nucleus. TMM on peaks is the most consistent method and still fails the ESC benchmark.
- **H3K27ac.** Every background-type method gives the 2024-01-03 pair (Ctrl1/Mut1) the opposite sign to the other two dates: M6a +0.45 against −0.37 and −0.36; M8 +0.84 against −0.42 and −0.57. Duplicate SD for these methods is 0.14–0.33.
- **H3K27me3.** M8 duplicate SD is 0.54–0.61. That is larger than any genotype offset in question, so the per-library background share is dominated by library-specific enrichment.

**(b) Cross-mark agreement on shared dates** ([cross_mark_shared_dates.tsv](results/cross_mark_shared_dates.tsv)).

Only 2024-01-03 carries all three marks. 2024-07-25 carries H2AK119ub and H3K27me3; 2025-04-01 carries H3K27ac and H3K27me3.

What agreement would mean. If a method measured a mark-independent quantity per sample, such as the number of nuclei surviving the reaction, it should agree across marks from the same preparation. That holds only if the marks do not themselves change globally. If agreement were seen, it would point to a technical factor, not to "no change" in either mark. Disagreement is expected when marks change globally by different amounts.

What was seen. On 2024-01-03:

| Method | H2AK119ub | H3K27ac | H3K27me3 |
|---|---:|---:|---:|
| Far-unmarked | +0.42 | +0.45 | +0.03 |
| IgG bound, 1st pct | +0.55 | +0.84 | −0.51 |
| Lab percentile | −0.44 | −0.05 | +0.38 |

On 2024-07-25 the far-unmarked offsets are +0.33 (H2AK119ub) and −0.07 (H3K27me3). On 2025-04-01 they are −0.36 (H3K27ac) and +0.10 (H3K27me3).

No method yields a common per-date factor. Same collection date has not been shown to mean the same nuclei preparation, so this test is weak in both directions.

**(c) Background constancy.**

- **IgG.** The two IgG files are byte-identical to the 2023 O5 tracks ([log](logs/igg_identity.log)). Their genotype and age are not recorded, so no genotype-specific background test is possible. Their shape is close to uniform, and the M8 IgG and uniform bounds agree within 0.07.
- **The M8 bound is an upper bound on the background fraction, and its tail is unstable.** With the IgG1 shape, S moves from +0.25 to +0.58 between the 0.5th and 1st percentile ([profile](results/m8_quantile_profile.tsv)).
- **Which windows set the bound** ([m8_bound_windows.tsv](results/m8_bound_windows.tsv), [list](results/m8_bound_windows_list.tsv)). The 220 windows at or below the 1st percentile in at least one library have a mean date-paired H2AK119ub share change of −0.46, against −0.12 for all 15,903 eligible windows. Of these windows, 10.5% contain Olfr/Vmn/Mup/Skint/Esp/Scgb/Klk1b/Defb/Obp/Tas2r genes, against 0.7% of all windows. The bound therefore anchors on the megabase regions that lose most share, which O1 flagged as mappability-sensitive. It reads "they lost the most" as "mutants have more signal elsewhere".
- **E. coli.** +0.225 (date range −0.02 to +0.42) lies inside the method range. Cole notes that the E. coli is probably not a deliberate spike, that any spike is added at the end, and that it cannot correct for nuclei lost during the reaction. It is shown as a reference only.

**(d) ESC benchmark** ([esc_benchmark.tsv](results/esc_benchmark.tsv), [null control](results/esc_null_control_k36.tsv), [bin size](results/csif_binsize_offsets.tsv)).

| Method | H2AK119ub pair 1 / 2 | H3K27me3 pair 1 / 2 | H3K36me2 (null) pair 1 / 2 |
|---|---|---|---|
| **Fly ChIP-Rx (truth)** | **+1.43 / +1.72** | **+0.46 / +0.58** | **+0.09 / −0.08** |
| Depth | 0 / 0 | 0 / 0 | 0 / 0 |
| Lab rule on fragments | not computable (p99 = 3 fragments in every library) | not computable (p99 = 3–4) | not computable |
| TMM peaks | +0.13 / +0.10 | +0.23 / +0.11 | +0.11 / +0.06 |
| TMM all bins / median of ratios | +0.01 / −0.01; −0.00 / −0.02 | −0.01 / +0.05; +0.02 / +0.05 | −0.03 / −0.03; −0.01 / −0.01 |
| TMM peak-free bins | +0.06 / −0.00 | +0.15 / +0.16 | −0.08 / −0.08 |
| Unmarked > 100 kb | +0.26 / +0.11 | **+0.59 / +0.57** | −0.26 / −0.26 |
| ChIPseqSpikeInFree, 1 kb / 5 kb / 10 kb | +0.92 / +0.66; +1.02 / +0.85; +1.06 / +0.93 | +1.13 / +0.48; +1.41 / +0.92; +1.32 / +0.75 | −0.18 / −0.03; −0.30 / −0.17; +0.33 / +0.09 (10 kb: QC fail) |
| Background bound, own input shape, 1st pct | +0.30 / +0.23 | +0.06 / −0.42 | −0.25 / −0.24 |
| Background bound, uniform, 1st pct | +0.38 / +0.36 | +0.50 / −0.20 | −0.21 / −0.10 |
| Invariant, control-stable (**not held out in ESC**) | +0.20 / +0.21 | +0.24 / +0.24 | +0.33 / +0.32 |
| Invariant, genotype-stable (held out by pair) | −0.02 / −0.01 | +0.10 / +0.07 | +0.07 / +0.07 |

**Depth stability** ([depth_stability_summary.tsv](results/depth_stability_summary.tsv)). Adult H2AK119ub was thinned to the ESC depth of 1.45 M kept fragments, with 3 seeds.

- **Stable:** far-unmarked (shift 0.000) and the M8 5th percentile (≤ 0.01).
- **Pulled toward their high-count anchors:** median of ratios −0.16 and TMM on all bins −0.12.
- **ChIPseqSpikeInFree:** shift +0.12, with a 0.15 range between seeds.
- **The lab rule degenerates:** p99 is 2–3 fragments, giving per-date S of −0.59 or 0.
- **Effect on the ESC reading.** Part of the near-zero ESC values of M4a and M5 is a depth effect. Correcting it would add at most about 0.16, far short of +1.4.

The M2b per-library p99 values had already been printed when I wrote the predictions; that file says so. Predictions ([predictions.md](predictions.md)) held in their main point for every anchor method: none exceeded +0.5 for ESC H2AK119ub. Individual values differed: far-unmarked gave +0.26 for pair 1 against a predicted ≤ +0.16, and the control-stable invariant set gave +0.20 against a predicted +0.3 to +0.45. ChIPseqSpikeInFree did better than I predicted: it gets the right sign for the two marks that change (H2AK119ub, H3K27me3) and recovers 39–74% of the H2AK119ub change, depending on pair and bin size. On the H3K36me2 null its error reaches −0.39. Its error in magnitude still runs from −1.06 to +0.95 log2, in both directions, so it does not calibrate. The input-shape bound gave +0.2 to +0.3 for H2AK119ub, not the "near 0" I predicted; it still fails. My adult prediction that the IgG bound would behave like the far-unmarked anchor also failed: +0.58 against +0.32 (1st percentile).

## Interpretation

- **A rule of thumb.** Every retrospective method reads the absolute scale off the library's internal composition. The only question is which part of the composition it holds fixed. Each choice is a biological hypothesis:
  - "domains/top bins constant" (lab percentile, TMM peaks);
  - "the median bin constant" (median of ratios, TMM bins);
  - "deserts constant" (far-unmarked);
  - "the least-enriched windows are pure background" (bound).
- **In Bap1-KO ESCs** the calibrated data violate the desert assumption for H2AK119ub (pervasive rise) but not for H3K27me3. No anchor generalizes across marks, even within one system.
- **For the cerebellum**, the H2AK119ub methods spread over 0.93 log2. The question under study, whether Bap1 loss causes a pervasive or local change, is the very assumption each method must make. The data cannot pick a scale without an external per-reaction quantity.
- **Most robust content of the adult data:**
  1. Within-library contrasts, such as active minus quiet and domains minus matched quiet. These hold on any scale.
  2. Relative to most of the genome, DiffBind-up peaks gain and DiffBind-down peaks and Hox lose. These signs hold within the range the methods span, but the true scale could lie outside it.
  3. H3K27ac-high elements gain H2AK119ub share.
- **Not robust:** the statements "domains lose H2AK119ub" and "quiet chromatin loses H2AK119ub", and the number of "lost" peaks.

## Limitations

- **The benchmark.** It is ChIP-seq with sonication and a high, input-like background, at about 1.5 M sampled fragments. It is not CUT&RUN at 15–30 M. Methods built for ChIP (ChIPseqSpikeInFree) may behave differently on CUT&RUN, and in the adult data they are inconsistent between dates. There are two pairs per mark from one study.
- **Units.** Collection dates are the experimental units: 4, 3 and 3 per mark, all with t intervals. Same date does not establish the same nuclei preparation across marks.
- **Bound quantiles.** The M8 quantiles and the 100 kb window are my choices. The profile across quantiles is reported because the tail is unstable.
- **Invariant sets.** M9a uses DiffBind labels called on the same libraries for "far from changes". In ESC it cannot be held out.
- **Peak calls.** These are edgeR on fragment midpoints. The lab's DiffBind used DESeq2 with all reads, so absolute counts differ. Only the dependence on the scale is the point.
- **DESeq2/csaw.** Not installed. Their formulas were reimplemented (median of ratios) or called through edgeR (TMM). Their defaults, such as csaw filters, were not run.
- **ChIPseqSpikeInFree.** The 2-decimal SF was replaced by the exact slope ratio. QC passed for every library except H3K36me2 at 10 kb.
- **ESC null-control peaks.** The H3K36me2 "TMM peaks" row uses the H2AK119ub consensus peak set as a fixed region set, because H3K36me2 has no useful peak calls.
- **Process.** For about 15 minutes (20:33–20:48 UTC), the three parallel edgeR jobs plus the H3K36me2 pipeline and the ChIPseqSpikeInFree bin-size run used about 5–6 threads, above the 4-thread limit.
  - `r_calls.R` originally cleared its own output files with `file.remove` before writing. No file existed then, so nothing was deleted. It now overwrites each file on its first write instead. The results were produced by the earlier version; the fitting code is unchanged.

## Findings (severity as defined by primary)

| ID | Severity | Finding |
|---|---|---|
| N1 | major | No retrospective normalization recovers the fly-calibrated ESC Bap1-KO H2AK119ub change (+1.43/+1.72). Anchor methods give ≤ +0.41/+0.65; ChIPseqSpikeInFree +0.66 to +1.06 but overshoots H3K27me3 by up to +0.95. Neither the lab percentile scale nor any data-driven replacement is validated as a per-nucleus scale. Confirms and extends O1/O5 ("absolute scale unresolved"), and answers the stretch-goal question in the negative. |
| N2 | major | The adult H2AK119ub genotype offset ranges −0.28 to +0.65 log2 across methods. Class effects for domains, quiet chromatin, flanks and other control ub peaks change sign within this range. Active sites and DiffBind-up peaks keep gaining. Hox and DiffBind-down peaks keep losing except under some background-bound variants (+0.03 to +0.14). |
| N3 | major | Peak-level calls on the fixed consensus set are scale-dominated, which bears on any use of the lab's "lost peak" counts outside the library-size frame. H2AK119ub down calls range 104–12,082 and up calls 8,640–31,009. H3K27me3 reverses its dominant direction between depth (1,993 up / 3,366 down) and the lab scale (2,772 / 1,469). |
| N4 | minor (confirms O4/O5) | Background-based scales (far-unmarked, IgG or uniform bound) are not supported by the data. The bound anchors on windows that lose most H2AK119ub share (−0.46 against −0.12), enriched 15-fold for chemosensory clusters. Its tail jumps from +0.25 to +0.58 between neighbouring quantiles. For H3K27ac and H3K27me3 the background factors flip sign between dates, and duplicate libraries differ by up to 1.1 log2. |
| N5 | minor (affects unit igg_new) | Cole's "new" IgG bigwigs are byte-identical to the 2023 `IgG_aligned_reads_ctrl.bw` and `_mut.bw` already used in O5. They add no new background evidence, and their genotype and age remain unknown. |
| N6 | minor | The lab percentile rule is quantized: p99 is 12–34 fragments at adult depth, so one count shifts the factor by 0.04–0.12 log2. Per-date factors from the rule on fragments differ from the plotted tracks by up to 0.15 (2023-09-27: −0.45 against −0.30). At ESC depth (p99 = 2–4) the rule is undefined. |
| N7 | minor | ChIPseqSpikeInFree is the only method with the right sign for both marks that change in ESC (H2AK119ub, H3K27me3). It cannot calibrate magnitude: errors run from −1.06 to +0.95, and up to −0.39 on the H3K36me2 null. In the adult data it varies between dates (SD 0.41) and between duplicate libraries (SD 0.25). |
| N8 | note | Median of ratios and TMM on all 10 kb bins are depth-sensitive, dropping 0.16 and 0.12 at 1.45 M fragments. Far-unmarked and the 5th-percentile bound are depth-stable. |
| N9 | note | Peak by peak, the depth-scale edgeR calls agree with the lab's DiffBind full-peak labels, with no sign reversals: H2AK119ub 15,733/16,553 up and 4,325/5,002 down; H3K27ac 4,325/4,998 and 6,336/6,616; H3K27me3 1,965/2,285 and 3,337/4,772. This confirms lab_trace's inference that the lab's DiffBind calls are on the library-size scale. [Cross-tabulation](results/depth_vs_diffbind_labels.tsv). |

## Proposed entries for research/memory/hypotheses.md (primary to integrate)

**O6. Can a retrospective normalization recover the per-nucleus genotype change?** *Before outcomes* ([predictions.md](../reviews/opus_audit/norm_compare/predictions.md), 19:52 UTC):
- **Prediction.** No method anchored on a region set can exceed the range of ESC class-share changes (about +0.48). ChIPseqSpikeInFree and the background bound were uncertain.
- **Test.** Nine methods (22 variants) on adult H2AK119ub, H3K27ac and H3K27me3, compared with the fly ChIP-Rx scale in Conway Bap1-KO ESCs: H2AK119ub, H3K27me3, and H3K36me2 as a null.
- **Outcome.** No method recovered H2AK119ub (best ChIPseqSpikeInFree, 39–74% depending on pair and bin size). Far-unmarked recovered H3K27me3 but not H2AK119ub, and gave −0.26 on the null. Adult offsets span −0.28 to +0.65.
- **Conclusion.** Rejected as a route to a per-nucleus scale; the scale stays unresolved and needs a per-reaction measurement.
- **Evidence.** [norm_compare README](../reviews/opus_audit/norm_compare/README.md).

**O6b. Peak-level dependence.** On the fixed consensus set, H2AK119ub down calls range 104–12,082 across scales. Treat counts of "lost" peaks as scale-dependent. Report within-library contrasts as primary.

## What would decide the scale (prospective)

1. **Per-reaction DNA.** Cole's planned approach: quantify the DNA remaining at the end of each reaction, then add a spike-in in proportion to it, or record it as a per-library covariate. Combined with the nuclei count at input, this estimates mouse DNA recovered per input nucleus. Uneven loss of nuclei still needs a measured denominator. Counting nuclei or measuring DNA in the supernatant after binding would provide it.
2. **IgG for each sample.** An IgG or no-antibody reaction from the same nuclei preparation for every sample. It gives the background shape and, with (1), the background amount per genotype. This directly tests the M6/M8 assumption.
3. **An exogenous chromatin spike-in added before antibody binding**, so that it experiences the same reaction losses. Examples are a fixed amount of fly or other-species nuclei, or a defined nucleosome panel carrying the target modification where one exists.
4. **Quantitative immunoblot or mass spectrometry of H2AK119ub/H2A**, with enough replicates to detect a 10–15% change. It constrains the global term independently of sequencing.

## Files and rerun

- Code: [depth_concordance.R](code/depth_concordance.R) · [config.py](code/config.py) · [build_masks.py](code/build_masks.py) · [count_pass.py](code/count_pass.py) · [aggregate.py](code/aggregate.py) · [export_r.py](code/export_r.py) · [lab_percentile.py](code/lab_percentile.py) · [r_factors.R](code/r_factors.R) · [methods.py](code/methods.py) · [summaries.py](code/summaries.py) · [r_calls.R](code/r_calls.R) · [depth_stability.py](code/depth_stability.py) · [csif_bins.R](code/csif_bins.R) · [assumptions.py](code/assumptions.py) · [report_tables.py](code/report_tables.py) · [figure.py](code/figure.py) · [run_all.sh](code/run_all.sh) (full sequence).
- Logs: [logs/](logs/). Failed or stopped attempts are kept:
  - [r_factors_attempt1_failed.log](logs/r_factors_attempt1_failed.log): a pandas True/False column read as strings in R.
  - [r_calls_attempt1_stopped.log](logs/r_calls_attempt1_stopped.log): too slow; I stopped my own process and split the run by mark.
  - [csif_bins_attempt1_failed.log](logs/csif_bins_attempt1_failed.log): a lazy argument not visible on the cluster workers; fixed with `do.call`.
- Results: [results/](results/). Per-library scales: [library_scales.tsv](results/library_scales.tsv) (plus `_ds1p45M_s{1,2,3}` and `_k36`). Per-unit offsets: [genotype_offsets_by_unit.tsv](results/genotype_offsets_by_unit.tsv). Class effects: [class_effects_by_unit.tsv](results/class_effects_by_unit.tsv). Counts: [library_counts.tsv](results/library_counts.tsv).
- Scratch (regenerable with `run_all.sh`, about 8 GB): `/data2/codex/work/scratch/opus_audit/norm_compare/{masks,counts,matrices,csif,csif_bins,ext}`.
