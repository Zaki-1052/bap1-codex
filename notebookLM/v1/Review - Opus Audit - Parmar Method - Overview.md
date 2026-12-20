# Review - Opus Audit - Parmar Method - Overview

# Parmar et al. 2025 quantitation method and Figures 1J/1M (audit unit parmar_method)

Delegate report for primary Opus, written December 19, 2026, 19:29–20:50 UTC.

- **Write scope.** I wrote only in this folder and in `work/scratch/opus_audit/parmar_method/`.
- **Lab files.** I read them in place and changed nothing.
- **Messages.** None sent.
- **Downloads.** The paper and its supplement came from PLOS by DOI-based URLs ([downloads.tsv](logs/downloads.tsv) records the URLs and md5s).
- **Not fetched.** The paper's Data Availability statement cites a GitHub code repository. I did not fetch it, because the URL contains the lab name. A local copy of that repository is on disk (section 2).

## Question

Cole says manuscript Figures 1J and 1M "are derived from all the same 6 replicates of H2AK119ub CUT&RUN data using the method outlined in parmar et al. 2025". Three things follow from that:

1. What exactly is that method?
2. Does lab code implement it, and does that code read the percentile-normalized tracks?
3. Do 1J and 1M therefore inherit the genotype-dependent percentile offset, which puts mutant H2AK119ub about 0.28 log2 below control relative to read depth? If they do, what do 1J- and 1M-style comparisons give on each scale?

## Bottom line

1. **The method.** Parmar et al. quantify signal from the percentile-normalized bigWigs:
   - *Signal.* deepTools `computeMatrix scale-regions` bins are summed per region ("length-scaled abundance").
   - *P-values.* limma `lmFit` + `eBayes` on log2 of those sums, with no edgeR or limma normalization (no TMM, no cpm, no voom).
   - *Plotted fold change.* log2 of the ratio of group means.

   I reverse-engineered this from the paper's own S3 Table. The plain log2 limma model reproduces all 9,024 published adj.P<0.05 calls in Fig 3D (max |Δ adj.P| 4.5×10⁻⁴). The plotted log2 FC equals log2(mean late / mean early) to 10⁻¹⁵. Every variant that renormalizes per library fails: cpm, TMM and voom agree on only 77–81% of calls.
2. **Lab code.** The lab's own copy of the published "CUT-RUN-pipeline" (`mariner_hi-c/lab/cut-run-repo`), the 2026 quantitation scripts (`apQuantGenotype.sh`) and the tally scripts implement exactly this signal step on the `*_rnorm` percentile-normalized tracks. Nothing in the chain removes a per-library factor. The limma step itself exists only as the Fisch notebooks posted to Slack, which are not on disk.
3. **Inference.** 1J and 1M inherit the percentile offset. This rests on four pieces of evidence: Cole's statement; the Bap1 Methods sentence, "Percentile normalization was applied … to the quantitation of signal within predefined regions using edgeR and limma"; the Fig 3D reverse-engineering; and the lab code. The 1J/1M notebook itself was not available.
   - The 6 v 6 comparison is unpaired, so the shift it sees is −0.2455 log2 (the per-date mean is −0.276). On the log2 scale every region's limma logFC moves by exactly that amount (+0.2455, SD 7×10⁻⁵ across regions).
4. **Recomputed 1J and 1M** (Parmar statistic, adult H2AK119ub, 6 v 6):

   | regions (n tested) | scale | down / up, adj.P<0.05 | down / up, adj.P<0.05 and ≥1.5× | median log2 FC (frac <0) | log2 ratio of summed signal |
   |---|---|---:|---:|---:|---:|
   | late H3K27me3 peak regions, Parmar set (15,809) | percentile (lab tracks) | **9,916 / 456** | 6,096 / 96 | −0.474 (0.88) | −0.378 |
   | | depth (equal track total) | **4,888 / 1,238** | 2,591 / 419 | −0.229 (0.72) | −0.133 |
   | | depth, fragment q30u (15,337) | 4,991 / 1,136 | 2,587 / 388 | −0.240 (0.72) | −0.176 |
   | UCSC protein-coding genes (20,989) | percentile (lab tracks) | **11,421 / 707** | 7,604 / 268 | −0.491 (0.87) | −0.361 |
   | | depth (equal track total) | **5,758 / 1,921** | 2,873 / 731 | −0.245 (0.72) | −0.118 |
   | | depth, fragment q30u (19,793) | 5,705 / 1,849 | 2,703 / 680 | −0.243 (0.71) | −0.045 |

   On the depth scale the majority direction (more regions down than up) survives. The down calls roughly halve, the 1.5× down calls fall by 57–62%, and the up calls rise 2.7-fold. The typical decrease halves, from about −0.48 to −0.23 log2.
5. **Neither scale measures per-nucleus amount.** A sweep over an assumed genome-wide mutant/control total ([me3late](results/me3late_global_ratio_sweep.tsv), [genes](results/pcgenes_global_ratio_sweep.tsv)) gives the conditions for each outcome:
   - Down calls outnumber up calls only while the mutant total, relative to the equal-total scale, is below a crossover. On the 0.05 log2 grid it lies between c = 0.10 and 0.15 for genes (1.07–1.11×) and between 0.15 and 0.20 for H3K27me3 regions (1.11–1.15×).
   - The median region turns positive between c = 0.20 and 0.25 (1.15–1.19×).
   - The percentile scale corresponds to assuming a mutant total about 16% below the equal-total scale (2^−0.2455). The equal-total scale is also an assumption: it requires equal per-nucleus totals and equal background fractions. The single unquantified immunoblot cannot separate the two (O1 red-team).

**Severity: major.** The percentile scale roughly doubles the reported magnitude and the number of significant decreases in 1J and 1M. The majority direction holds on the equal-total scale, so this does not reach critical. The direction is still conditional on an unidentified absolute scale.

---

## 1. What Parmar et al. 2025 did (PLOS Genet 21: e1011843, doi 10.1371/journal.pgen.1011843)

Quotes come from the JATS XML (extracted text in [results/parmar_fulltext_extracted.txt](results/parmar_fulltext_extracted.txt)).

- **Methods, "Normalization of CUT&RUN data":** "After parsing the genome into 50 bp bins, we identified local maxima and generated a blacklist of 271 intergenic peaks representing spurious alignment artifacts. We quantified the height of the leftover authentic peaks and recorded the value of the height for the 99 th percentile peak recorded. The ratio of the values of the 99 th percentile peaks between samples served as a scaling factor…"
- **Results (first section):** "To account for slight differences in sequencing depth, we developed a percentile-based normalization method … After excluding a blacklist of 272 putative alignment artifacts, the algorithm identified local maxima in .bigwig files … The data … typically required scaling by <10%."
  - No spike-in normalization is used for quantitation. Spike-ins appear only as the SNAP K-MetStat nucleosome panel used to check antibody specificity (S1A Fig).
  - The paper reports no CPM or RPKM step. bamCoverage RPKM tracks are the lab's input to the percentile script (lab_trace).
- **Methods, "Length-scaled signal abundance of CUT&RUN data":** "we employed the computeMatrix tool and the scale-regions flag to scale all regions defined by the .bed file to a standardized length. To generate quantitative length-scaled data for scatter plots, the signal for each locus was summed across rows, representing the total scaled signal."
- **Methods, "Differential analysis of CUT&RUN data":** "Log2-normalized consensus peak counts were analyzed … using … edgeR and limma. The experimental design was modeled upon time point (~0 + time). The lmFit function in limma followed by the eBayes function was used … adjusted p-value cut-off of 0.05 … moderated t-statistic."
- **Results (Fig 3):** "we compared the length-scaled abundance of H2Aub in four biological replicates using edgeR and limma, tools that permit the input of normalized data … Setting a threshold of 1.5x fold-change … and an adjusted p-value <0.05".
- **Heatmaps and metaplots** ("Genome-wide aggregate heatmaps"): computeMatrix reference-point or `--metagene` on the same bigWigs, then plotHeatmap.
- **Region definitions.** SEACR peak regions, for example late H3K27me3 peak regions ([coordinate check](logs/provenance_checks.log), section 1). Fig 3D's S3 coordinates are exactly `220310index29H3K27me3LatePeakRegions.bed` (15,809 regions; S3 writes start+1). Of these, 15,790 are in 3D and all 15,809 in S5B.

### Reverse-engineering the statistic from S3

Code: [reverse_engineer_parmar_limma.R](code/reverse_engineer_parmar_limma.R). Logs: [v1](logs/reverse_engineer_3D.log), [v2](logs/reverse_engineer_3D_v2.log), [v3](logs/reverse_engineer_3D_v3.log). Table: [results/parmar_fig3D_reverse_engineering.tsv](results/parmar_fig3D_reverse_engineering.tsv).

The input is the S3 "3B late peak regions" sheet, which holds 4 early + 4 late per-sample length-scaled values in the same row order as "3D".

| candidate | calls agree with published (adj.P<0.05) | max abs Δ adj.P |
|---|---:|---:|
| **limma on log2(x), non-finite → NA, ~0+time, contrast, eBayes (no trend), BH** | **1.0000 (9,024 = 9,024)** | **4.5×10⁻⁴** |
| same with trend=TRUE | 0.967 | 0.23 |
| log2(x+1) | 0.998 | 0.90 |
| edgeR cpm(log), library size | 0.806 | 0.90 |
| edgeR TMM + cpm(log) | 0.778 | 0.90 |
| voom (library size or TMM) | 0.775–0.804 | 0.91–0.94 |

The 4.5×10⁻⁴ residual is spread across rows (median 3×10⁻⁵) and is not tied to the two rows containing zeros. It is consistent with the published fit and BH having run over all 15,809 S5B rows. 3D's adj.P values equal S5B's exactly on all 15,790 shared rows, and the values of the 19 extra rows are not in S3. Bracketing their raw p-values by their published adj.P reduces the maximum difference to 2.4×10⁻⁴ ([v3 log](logs/reverse_engineer_3D_v3.log)). Any remainder, for example from eBayes priors that included those rows, is unexplained. The published "log2 FC" equals log2(mean late / mean early) to within 1.1×10⁻¹⁵.

The paper uses two different fold-change definitions for the same test. S5B, whose legend says late regions, has the same p-values (log10 adj.P correlation 1.000) but a "logFC" equal to limma's coefficient (mean of log2 differences). The two differ by a median of 0.07 and by up to 2.9 log2 for single regions. Separately, the Fig 3D legend says early H3K27me3 regions, but the S3 3D coordinates are the late set. Both are note-level.

## 2. Lab code implementing the method

Searches covered `repos/`, `/data2/rs_256`, `/media/rs_256`, `/data/rs_256` and `/home/ubuntu` (excluding credentials and conda trees). The terms were lmFit, eBayes, scale-regions, computeMatrix, tally, volcano and limma. Logs: [search_code_lmFit_scaleregions.log](logs/search_code_lmFit_scaleregions.log), [search_code_tally.log](logs/search_code_tally.log), [search_files_limma_volcano_matrix.log](logs/search_files_limma_volcano_matrix.log), [search_tracks_regions.log](logs/search_tracks_regions.log).

- **`mariner_hi-c/lab/cut-run-repo/`** ([diffs and greps](logs/lab_code_checks.log)) is identical in `repos/` and `/data2/rs_256/hic/cool/`, apart from a `.DS_Store`. Its README title is "CUT-RUN-pipeline", the name of the GitHub repository Parmar cites, and it acknowledges Roman Sasik and Kathleen Fisch.
  - `scripts/bigwig_normalization.r` is the percentile normalization. It is identical to `media_normalization/backup_backupnormalization.r` except for interactive sample entry. A comment says "find local maxima", but the code takes `quantile(x, .99)` over all non-zero, unmasked 50 bp bins, then applies `nf <- z/z[1]` and `score/nf`.
  - `scripts/count_features_{ctrlmut,earlylate}.py` reads the computeMatrix `.tab` and sums 2,001-column chunks per sample. These are 2,000 bins plus an overlap of one column, so each sample's sum also takes the first bin of the next sample. The effect is tiny: median relative change 1×10⁻⁴, max 0.4% (logs/process_notes.log).
  - The repo copy of `count_features_ctrlmut.py` would not run as written: it has a tab-indentation error and undefined `controls`/`mutants`. The working copy is `lab/pipeline-scripts/media_ap_tests/tally_signal_ctrlmut.py`.
  - There is no limma or edgeR step in the repository.
- **`/data2/rs_256/genomewide_plots/apQuantGenotype.sh` (April 2026)** runs `computeMatrix scale-regions --upstream 0 --downstream 0 --regionBodyLength 20000 --missingDataAsZero --skipZeros` (bin size 10, so 2,000 bins).
  - The matching outputs read `*_rnorm` tracks, for example the header of `260417_ap_h2az_genotype_quant_upreg/matrix_*.gz`: `"sample_labels":["sorted_H2AZ_ctrl_1_late_aligned_reads.bam_norm_rnorm",…]`, body 20000, missing as zero, skip zeros.
  - The `*.xlsx` files have the same layout as Parmar's S3 ("Coordinate" + per-sample summed signal).
  - The older `apQuant.sh` lacks the line continuation before `--missingDataAsZero --skipZeros`, so those two flags were not applied in runs made with it.
- **No H2AK119ub 1J/1M matrices or limma notebooks were found.** A further search for quant, tallied, limma, K119 or Fig 1 tables found only DiffBind outputs and the H2A.Z quant workbooks ([search log](logs/search_quant_outputs.log)).
  - All the H2AK119ub heatmap matrices on disk are reference-point mode; none is scale-regions ([headers](logs/provenance_checks.log), section 4). `addison_h2ak119ub_state*` (January 2026) lists Ctrl/Mut 1–4; `Bullarda__h2ak119ub_*` (January 2026) lists 1–6; `abullard_h2ak119ub_{up,down,invariant}` (March 2026) lists the `-ab` copies 1–6.
  - The Fisch limma notebooks are known only from Slack, as in lab_trace.
  - The plotted tracks `/data/rs_256/genomewide_plots/H2AK119ub{Ctrl,Mut}{1-6}.bw` are byte-identical to `/media/rs_256/normalization/*_rnorm.bw` (lab_trace track_md5.txt).
- **Mask versus published blacklist.** The code's `manual.mask.ultimate.bed` has 158 intervals totaling 1.0015 Mb, and every one appears exactly in Parmar's S2 Table (272 rows). The other 113 S2 rows are not in the mask. Of those, 64 lie on chr1–19/X (395 kb, partly overlapping duplicates); the rest are on chrY, chrM or unplaced contigs, which the script ignores. The "local maxima" description and the 271/272 count therefore do not describe the code that produced these tracks. Note-level; it does not change the offset.

## 3. Recomputing 1J and 1M

### Inputs
- **Tracks.** The 12 plotted adult H2AK119ub percentile tracks: `/data/rs_256/genomewide_plots/H2AK119ub{Ctrl,Mut}{1-6}.bw`. Lab numbering equals public `H2AK119ubLate{Ctrl,Mut}N` (lab_trace chr19 mapping).
- **1J regions.** Parmar late H3K27me3 SEACR regions, `/data2/rs_256/hic/cool/mariner_hi-c/peaks/old/other/220310index29H3K27me3LatePeakRegions.bed`: 15,809 rows, md5 8ad533be…, identical to `repos/mariner_hi-c/peaks/old/peaks-v1/`. The Bap1 legend says "H3K27me3 peak regions" from "late cerebellum". The exact BED behind 1J is not recorded.
  - lab_trace's 50 bp implementation gave nearly identical medians on the Bap1 control H3K27me3 consensus (−0.467 lab scale, −0.216 depth) and on its version of the late set (−0.472, −0.221). This run gives −0.474 and −0.229 on the late set.
- **1M regions.** `/data/rs_256/genomewide_plots/UCSC-protein_coding_genes.bed`, a BED12 of 22,597 rows (md5 4a6c5b2a…). I used the full span, as computeMatrix does without `--metagene`. Kept rows (non-zero in some library): 19,994/19,995 autosomal, 900/900 chrX, 76/76 chrY and 23/1,626 alt or unplaced contigs. The tracks carry chrY values although the normalization factor used chr1–19/X only ([tabulation](logs/provenance_checks.log), section 5). Sex is balanced, 3 female and 3 male per genotype, and same-date pairs share sex ([sex_balance.log](logs/sex_balance.log)). The autosome-only (chr1–19) rows of the call summaries differ from the full sets by at most 4% in every count. Analysing unique coordinates only changes the call counts by at most 1 (table rows "unique coords" in [pcgenes_call_summary.tsv](results/pcgenes_call_summary.tsv)).

### Length-scaled abundance
- **Implementation.** I first ran deepTools 3.5.6 computeMatrix with the lab parameters ([run_computematrix.sh](code/run_computematrix.sh)). It is about 1.5 s per region for 12 tracks with `-p 1`, because the sandbox blocks multiprocessing (failed first attempts in [logs/failed_first_attempt/](logs/failed_first_attempt/)).
  - I therefore wrote [fast_tally.py](code/fast_tally.py), a line-by-line numpy port of deepTools' `coverage_from_big_wig` and `coverage_from_array`: per-base values, NaN → 0, `linspace` bin edges, bin means, sum.
- **Validation.** On 120 regions (60 random late H3K27me3 regions; 40 random genes plus the 10 longest at up to 2.27 Mb and the 10 shortest), fast_tally matches computeMatrix in all 1,440 region-by-sample cells. The maximum relative difference is 5.9×10⁻⁸, which is computeMatrix's output rounding. Files: [validation log](logs/validation_computematrix_vs_fast.log), [regions](results/validation_regions.bed).
- **Outputs.** [me3late_parmar_sums.tsv.gz](results/me3late_parmar_sums.tsv.gz) and [pcgenes_parmar_sums.tsv.gz](results/pcgenes_parmar_sums.tsv.gz).

### Statistic
[parmar_limma_scales.R](code/parmar_limma_scales.R) (limma 3.62.1, R 4.4.2) runs the reverse-engineered Parmar statistic with design `~0+genotype`, contrast mut − ctrl, plain `eBayes`, BH, and FC = log2(mean mut / mean ctrl).

### Scales
- **percentile.** The tracks as plotted.
- **depth.** The same region sums, each library divided by its track total over readable autosomal 50 bp bins (`rnorm_total_readable` in lab_trace `factors.tsv`).
  - This reproduces the per-date offsets −0.299, −0.435, −0.170 and −0.200 (mean −0.276).
  - The unpaired 6 v 6 shift that limma sees is −0.2455.
- **fragment q30u (sensitivity).** Unique MAPQ≥30 fragment coverage summed over 50 bp bins per region (lab_trace `region_sums_*_frag_q30u`), divided by each library's readable autosomal coverage. This changes the coverage definition and uses lab_trace's region filtering, so the denominators differ (15,337 and 19,793).

### Results
The results are in the Bottom-line table. Additional files: [me3late_call_summary.tsv](results/me3late_call_summary.tsv), [pcgenes_call_summary.tsv](results/pcgenes_call_summary.tsv), per-region results ([me3late](results/me3late_region_results.tsv.gz), [genes](results/pcgenes_region_results.tsv.gz)) and [scale factors](results/scale_factors.tsv). Logs: [me3late](logs/parmar_limma_me3late.log), [genes](logs/parmar_limma_pcgenes.log).

- **Autosomes only.** chr1–19 rows reproduce every count within 4%. For example, H3K27me3 regions give 9,702 / 456 (percentile) and 4,870 / 1,225 (depth), and genes give 11,131 / 706 and 5,742 / 1,922.
- **Exact shift.** limma logFC on the depth scale minus the percentile scale averages +0.2455 for both sets. The SD is 7×10⁻⁵ for regions and 0.004 for genes; the latter comes from rows with zeros. The plotted ratio-of-means FC shifts by a median of +0.246, range 0.19–0.31.
- **Genes in aggregate.** On the depth scale the typical gene is down (median −0.245, 72% negative) while summed gene signal is nearly flat (−0.118 on tracks, −0.045 on fragments). Gains in a minority of genes offset the rest, as primary Opus already reported from lab_trace.
- **Global-ratio sweep.** The mutant columns of the depth scale were multiplied by 2^c for c from −0.40 to +0.60. Key points (late H3K27me3 regions / genes):

| c (log2 mutant total vs equal-total) | interpretation | down / up adj.P<0.05 | median FC |
|---:|---|---|---:|
| −0.25 | ≈ percentile scale (mutant total 16% lower) | 9,894 / 472 · 11,955 / 838 | −0.48 · −0.50 |
| 0 | equal totals (depth) | 4,888 / 1,238 · 5,758 / 1,921 | −0.23 · −0.25 |
| +0.15 | down ≈ up | 2,361 / 2,079 · 2,851 / 3,081 | −0.08 · −0.10 |
| +0.225 | E. coli point estimate (spike/README: ratio 1.17, 95% CI 0.95–1.44, cannot resolve; Cole: probably not spiked) | up > down (between the +0.20 and +0.25 rows) | ≈ 0 |
| +0.30 | | 1,097 / 3,464 · 1,207 / 4,697 | +0.07 · +0.05 |

The full grid at 0.05 steps is in the sweep TSVs.

## Limitations
- **Notebook not seen.** The 1J/1M notebook (Slack attachments F07VDT0K23T / F07V148HQSX and their later 6 v 6 version) was not available. That 1J/1M used this exact statistic, these regions and these tracks is inferred.
  - If the notebook used the December `*-badagreementwithpriordata` versions of the 2025-05-14 libraries, lab_trace found class effects changed by ≤0.04.
  - If it used raw BAM counts multiplied by the last-run factors only, the result would differ (lab_trace caveat).
- **Parameters not pinned for 1J/1M.** Region body length, metagene versus full span and filters come from the 2026 lab quantitation script and Parmar's description. With no flanks, body length cancels in both FC and t, up to binning.
- **Equal-total scale.** It is a closure that assumes equal per-nucleus total signal and an equal background fraction in both genotypes (O4/O5). It is not a calibrated scale. The sweep shows how conclusions depend on the unidentified constant.
- **Unpaired test.** The statistic is Parmar's unpaired test. I did not add collection-date blocking. Earlier work found that blocking increases calls without changing the logFC.
- **Parmar's own analysis.** The normal-development comparisons (P12 vs 3 months, Figs 3D, S5B and others) use the same percentile tracks and statistic. A stage-dependent composition of the top percentile would bias them the same way. The Parmar "UbHis" tracks are not on EC2, so this was not tested.

## Findings with severity

| id | severity | finding |
|---|---|---|
| PM1 | major | Inferred, since the notebook is unavailable: 1J and 1M inherit the percentile offset of −0.2455 log2 (unpaired) on every region. Down calls fall from 9,916 to 4,888 (H3K27me3 regions) and from 11,421 to 5,758 (genes) on an equal-total scale, and the median FC halves. The majority direction survives, but only while the mutant total is below about 1.07–1.15× the equal-total scale (grid brackets). |
| PM2 | major (interpretation) | The paper describes the scaling as small ("corrections of less than 10%") and "not compensating for a global shift". In these data the factor is genotype-systematic: it lowers every mutant library relative to depth, by 0.17–0.44 log2 per date (unpaired −0.245). That is equivalent to assuming a mutant total about 16% below the equal-total scale. Which scale is right per nucleus is unknown, and the unquantified blot cannot decide it. |
| PM3 | minor | Parmar's statistic is limma on log2 of normalized sums with no edgeR or limma normalization. The plotted x-axis (log2 ratio of means) and the tested quantity (mean of log2) are different estimands; S5B and 3D show the same test with two FC definitions. |
| PM4 | note | The Methods describe "local maxima" and a 271/272-region blacklist. The code uses the 99th percentile of all non-zero 50 bp bins and a 158-interval mask, a subset of S2 that omits 64 chr1–19/X S2 rows. |
| PM5 | note | Lab tally off-by-one (2,001-column chunks): ≤0.4% per value. The repo copy of `count_features_ctrlmut.py` does not run as written. `apQuant.sh` drops `--missingDataAsZero --skipZeros` (missing line continuation). |

## Recommendations
1. **Report 1J and 1M on more than one scale.** Show the percentile and equal-total scales side by side, or state that the count of decreased regions depends on an assumed genome-wide total. Replace "reduced H2Aub within facultative heterochromatin" with a statement relative to a stated reference.
2. **Show matched-density controls for the heterochromatin claim.** The equal-total scale still gives a majority of decreases. lab_trace found quiet chromatin of matched H2AK119ub density changes less (domains −0.33 to −0.44 relative). That comparison, not the volcano, supports a heterochromatin-specific claim.
3. **Fix the Methods text.** Describe the code's normalization (99th percentile of all non-zero bins, the 158-interval mask, chained runs) and the genotype-dependent size of the factors.
4. **Quantify total H2AK119ub per nucleus.** Measure H2AK119ub/H2A in the same nuclei preparations (quantitative blot with standards, or mass spectrometry). Cole's proposed DNA-quantified spike-in would also anchor c in the sweep.
5. **Ask the lab for the 1J/1M notebook** (Fisch limma, 6 v 6) to confirm inputs and regions.

## Proposed hypotheses.md entry (for primary Opus)

> **O1-parmar_method** (delegate, 19:29–20:45 UTC). Question: do Figures 1J/1M inherit the percentile offset, given Cole's statement that they use "the method outlined in Parmar et al. 2025"?
> - *Method.* Reverse-engineered from Parmar S3 (Fig 3D, 15,790 regions). The statistic is limma `lmFit`+`eBayes` on log2 of computeMatrix scale-region sums of percentile-normalized bigWigs, with no TMM, cpm or voom. It reproduces 9,024/9,024 calls. The plotted FC is log2 of the ratio of group means.
> - *Lab code.* `cut-run-repo` and `apQuantGenotype.sh` implement the signal step on `*_rnorm` tracks. The limma notebook was not found.
> - *Result (inferred for 1J/1M).* The percentile scale shifts every region by −0.2455 log2 (unpaired 6 v 6).
>   - H3K27me3 regions: 9,916 down / 456 up (adj.P<0.05) on the lab scale versus 4,888 / 1,238 on equal totals; median −0.47 versus −0.23.
>   - Protein-coding genes: 11,421 / 707 versus 5,758 / 1,921.
>   - Down outnumbers up only if the mutant total is below about 1.07–1.15× the equal-total scale (grid brackets: genes c 0.10–0.15, regions 0.15–0.20).
> - *Conclusion.* Magnitude and count of decreases in 1J/1M roughly halve without the percentile offset. The majority direction is conditional on the unidentified absolute scale.
> - [README](../reviews/opus_audit/parmar_method/README.md) (link relative to `research/memory/`)

## Reproduce

From this folder, with `PY=/data2/codex/work/environments/astra/bin/python` and `RS="env -u R_LIBS R_LIBS_USER=/data2/codex/work/environments/mariner_env/astra-R R_LIBS_SITE=/data2/codex/work/environments/mariner_env/lib/R/library /data2/codex/work/environments/mariner_env/bin/Rscript"`:

```bash
# 1. S3 reverse-engineering (inputs are the public S3 sheets, exported to results/parmar_S3/)
$RS code/reverse_engineer_parmar_limma.R results/parmar_S3/parmar_3B_late_peak_regions.tsv.gz results/parmar_S3/parmar_3D.tsv.gz results/parmar_fig3D_reverse_engineering.tsv
# 2. length-scaled abundance (about 1 min and 9 min with 4 processes)
bash code/run_fast_tally.sh /data2/rs_256/hic/cool/mariner_hi-c/peaks/old/other/220310index29H3K27me3LatePeakRegions.bed me3late <scratch> results/me3late_parmar_sums.tsv.gz
bash code/run_fast_tally.sh /data/rs_256/genomewide_plots/UCSC-protein_coding_genes.bed pcgenes <scratch> results/pcgenes_parmar_sums.tsv.gz
# 3. validation against deepTools computeMatrix 3.5.6 (sample drawn by code/validation_sample.py, seed 20261219)
bash code/run_validation.sh
# 4. provenance checks (S3 vs BEDs, 3D vs S5B, S2 vs mask, lab matrix headers, kept rows) and sex balance
$PY -I code/provenance_checks.py <scratch with download_supp/> .
# 5. statistics on both scales, autosome-only rows and the global-ratio sweep
LT=/data2/codex/research/investigations/ub_composition/lab_trace/results
for L in me3late pcgenes; do $RS code/parmar_limma_scales.R results/${L}_parmar_sums.tsv.gz $LT/factors.tsv $L results $LT/region_sums_${L}_frag_q30u.tsv.gz; done
```

The S3 sheets were exported with pandas from `pgen.1011843.s003` (sheet names "3B late peak regions" and "3D"). In step 1 I ran them uncompressed from scratch; R's `read.delim` reads the `.gz` copies directly.

## Failed attempts and process notes
- **computeMatrix multiprocessing.** `computeMatrix -p 4` failed at `multiprocessing.Pool` (read-only `/dev/shm`): [logs/failed_first_attempt/](logs/failed_first_attempt/).
- **Chunked computeMatrix stopped.** Four `-p 1` chunks were running, but a 50-region timing test projected about 98 CPU-minutes per chunk on the loaded machine. I stopped my own processes, listed by PID in [logs/process_notes.log](logs/process_notes.log), and switched to the validated numpy port.
- **Zero handling in the reverse-engineering.** A first version set zeros to NA. I then checked dropping zero rows and keeping −Inf. The NA version gives the exact call set; dropping rows changes 5 calls.
