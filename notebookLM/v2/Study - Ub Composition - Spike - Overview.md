# Study - Ub Composition - Spike - Overview

<!-- investigations/ub_composition/spike/README.md -->
# Can E. coli DNA in CUT&RUN libraries calibrate total adult H2AK119ub?

Delegated work for primary Opus, December 19, 2026. There are two parts: a six-library pilot (10:13–11:00 UTC, below) and an approved expansion to all 12 adult H2AK119ub libraries plus the 8 adult H3K27me1 libraries (10:53–11:50 UTC, this section). Every library used the first 4,000,000 read pairs and the same competitive E. coli assignment, mask and raw-pair count.

## Expansion: 12 H2AK119ub and 8 H3K27me1 libraries

### Answer

**The replicate spread is not small enough to resolve a 10–15% change in total H2AK119ub.** Each measure of spread is well above ~0.1 log2:

| Measure of spread (H2AK119ub) | SD, log2 |
|---|---:|
| Per-date mutant − control differences, 4 dates | 0.19 |
| Residual after date + genotype | 0.31 |
| Same-date, same-genotype duplicates | 0.38 |

**Date-level contrast.** Mutant minus control of log2(mouse/E. coli) gives +0.225 averaged over the 4 dates (ratio 1.17; 95% CI 0.95–1.44; p = 0.10). The date + genotype OLS fit, which ignores any within-date pairing, gives +0.25 ± 0.18 (ratio 1.19; CI 0.89–1.59; p = 0.20). Both intervals include no change and also include a 10–15% rise. With six date-matched comparisons, 80% power would need a per-comparison SD of about ≤0.10 (for 10%) or ≤0.14 (for 15%). At the observed spread, the detectable change (80% power) is about 0.34–0.58 log2, or 27–49%. Suffix pairs give 27%, date means 31%, and the OLS fit 49%.

**H3K27me1.** The same procedure gives −0.295 on both dates (ratio 0.81). The OLS fit gives −0.30 ± 0.11 (CI 0.66–1.00, p = 0.049). Its same-date replicate SD (0.18) and residual SD (0.16) are also above 0.1. Both dates give the same direction and size, but it is not precise either. Within 2024-10-25, Mut3 sits slightly above Ctrl4.

### (1) Per-library log2(mouse/E. coli) ([per_library_log2.tsv](results/expansion/per_library_log2.tsv))

Mouse pairs are estimated from every 4th trimmed pair aligned to full mm10. E. coli pairs are raw masked pairs with margin ≥12 and MAPQ ≥30. The counting SE is the Poisson error in E. coli only, a lower bound. Route records where each library's reads came from ([table](expansion_libraries.tsv)). Flowcell and lane come from the first read name ([flowcells.tsv](results/expansion/flowcells.tsv)).

| Library | Date | Sex | Route | Flowcell:lane | Mouse pairs | E. coli pairs | log2(mouse/E. coli) | count SE |
|---|---|---|---|---|---:|---:|---:|---:|
| H2AK119ubLateCtrl1 | 2023-09-27 | F | sra_normalized | 22CYK3LT3:2 | 3,833,430 | 10,270 | 8.544 | 0.014 |
| H2AK119ubLateMut1 | 2023-09-27 | F | s3_submitter | 22CYK3LT3:2 | 3,830,359 | 10,376 | 8.528 | 0.014 |
| H2AK119ubLateCtrl2 | 2024-01-03 | M | pilot_reuse | 22GH52LT3:1 | 3,839,023 | 30,079 | 6.996 | 0.008 |
| H2AK119ubLateMut2 | 2024-01-03 | M | pilot_reuse (SRA) | 22GH52LT3:1 | 3,871,291 | 24,350 | 7.313 | 0.009 |
| H2AK119ubLateCtrl3 | 2024-07-25 | M | s3_submitter | 22N537LT3:7 | 3,733,540 | 99,490 | 5.230 | 0.005 |
| H2AK119ubLateCtrl4 | 2024-07-25 | M | s3_submitter | 22N537LT3:7 | 3,746,435 | 63,494 | 5.883 | 0.006 |
| H2AK119ubLateMut3 | 2024-07-25 | M | sra_normalized | 22N537LT3:7 | 3,760,973 | 75,087 | 5.646 | 0.005 |
| H2AK119ubLateMut4 | 2024-07-25 | M | s3_submitter | 22N537LT3:7 | 3,824,362 | 48,149 | 6.312 | 0.007 |
| H2AK119ubLateCtrl5 | 2025-05-14 | F | s3_submitter | 22VNWLLT4:2 | 3,892,756 | 852 | 12.158 | 0.049 |
| H2AK119ubLateCtrl6 | 2025-05-14 | F | s3_submitter | 22VNWLLT4:2 | 3,902,871 | 856 | 12.155 | 0.049 |
| H2AK119ubLateMut5 | 2025-05-14 | F | s3_submitter | 22VNWLLT4:2 | 3,913,446 | 628 | 12.605 | 0.058 |
| H2AK119ubLateMut6 | 2025-05-14 | F | s3_submitter | 22VNWLLT4:2 | 3,922,699 | 918 | 12.061 | 0.048 |
| H3K27me1LateCtrl1 | 2024-08-12 | M | s3_submitter | 22N537LT3:7 | 3,786,241 | 5,249 | 9.495 | 0.020 |
| H3K27me1LateCtrl2 | 2024-08-12 | F | s3_submitter | 22N537LT3:7 | 3,844,892 | 4,726 | 9.668 | 0.021 |
| H3K27me1LateMut1 | 2024-08-12 | M | s3_submitter | 22N537LT3:7 | 3,837,011 | 6,555 | 9.193 | 0.018 |
| H3K27me1LateMut2 | 2024-08-12 | F | s3_submitter | 22N537LT3:7 | 3,840,595 | 5,743 | 9.385 | 0.019 |
| H3K27me1LateCtrl3 | 2024-10-25 | M | s3_submitter | 22TVT7LT3:7 | 3,893,319 | 892 | 12.092 | 0.048 |
| H3K27me1LateCtrl4 | 2024-10-25 | M | s3_submitter | 22TVT7LT3:7 | 3,887,791 | 1,139 | 11.737 | 0.043 |
| H3K27me1LateMut3 | 2024-10-25 | M | s3_submitter | 22TVT7LT3:7 | 3,901,494 | 1,135 | 11.747 | 0.043 |
| H3K27me1LateMut4 | 2024-10-25 | M | sra_normalized | 22TVT7LT3:7 | 3,900,462 | 1,361 | 11.485 | 0.039 |

All 20 libraries had exactly 4,000,000 records per mate and zero read-name mismatches. The three new SRA-route objects matched their NCBI md5s. The 2024-07-25 H2AK119ub and 2024-08-12 H3K27me1 libraries were sequenced on the same flowcell lane.

### (2) Replicate spread of log2(mouse/E. coli) ([replicate_spread.tsv](results/expansion/replicate_spread.tsv), [replicate_duplicates.tsv](results/expansion/replicate_duplicates.tsv), [mark_summary.tsv](results/expansion/mark_summary.tsv))

| Spread | H2AK119ub | H3K27me1 |
|---|---:|---:|
| SD within genotype, ignoring date (ctrl / mut) | 3.05 / 2.95 (n = 6 / 6) | 1.36 / 1.35 (n = 4 / 4) |
| Residual SD after date + genotype | 0.31 (df 7) | 0.16 (df 5) |
| SD from same-date, same-genotype duplicates | 0.38 (4 duplicates: 0.65, 0.67, 0.00, 0.54) | 0.18 (0.17, 0.19, 0.35, 0.26) |
| SD of within-date mut − ctrl pair differences | **0.24** (6 pairs) | **0.04** (4 pairs) |

The between-date spread is huge. E. coli per mouse pair differs up to about 170-fold between sequencing batches, and collection date explains 99% of the variance in log2 E. coli fraction. Only within-date comparisons are usable. Suffix pairs (Ctrl*i* with Mut*i*) look tight for H3K27me1: SD 0.04. In the metadata, though, all libraries on a date share one birth date, and the `number` field is sequential by label. Suffix pairing is therefore not a documented design feature, apart from sex matching for H3K27me1 on 2024-08-12 (pairs 1 = male, 2 = female). I noticed the co-movement after seeing the data, so suffix-pair statistics are secondary. Two cases where the pairing fails:
- On 2024-10-25, H3K27me1 Mut3 sits above Ctrl4.
- The 2025-05-14 H2AK119ub pairs give +0.45 and −0.09, against a counting SE of about 0.07 per pair.

### (3) Date-paired mutant − control ([date_differences.tsv](results/expansion/date_differences.tsv), [suffix_pairs.tsv](results/expansion/suffix_pairs.tsv), [pair_sensitivity.tsv](results/expansion/pair_sensitivity.tsv))

| Date | H2AK119ub: mean(mut) − mean(ctrl), log2 | ratio | H3K27me1: log2 | ratio |
|---|---:|---:|---:|---:|
| 2023-09-27 | −0.016 | 0.99 | | |
| 2024-01-03 | +0.317 | 1.25 | | |
| 2024-07-25 | +0.423 | 1.34 | | |
| 2024-08-12 | | | −0.292 | 0.82 |
| 2024-10-25 | | | −0.298 | 0.81 |
| 2025-05-14 | +0.177 | 1.13 | | |
| **Mean over dates (primary)** | **+0.225** (SD 0.19, 95% CI −0.08 to +0.53; ratio 1.17, 0.95–1.44; p = 0.10) | | **−0.295** (2 dates, SD 0.005; ratio 0.81) | |
| **OLS date + genotype** ([fit](results/expansion/genotype_fit_date_adjusted.tsv)) | **+0.250 ± 0.177** (df 7; ratio 1.19, 0.89–1.59; p = 0.20) | | **−0.295 ± 0.114** (df 5; ratio 0.81, 0.66–1.00; p = 0.049) | |
| *Mean over suffix pairs (post hoc pairing; secondary)* | **+0.250** (6 pairs, SD 0.24, CI −0.004 to +0.50; ratio 1.19, 1.00–1.42; p = 0.052) | | **−0.295** (4 pairs, SD 0.04, CI −0.36 to −0.23; ratio 0.81, 0.78–0.85; p = 0.0006) | |

Suffix pairs are Ctrl*i* with Mut*i*. They always share a date and sex in this design.

H2AK119ub sensitivity:
- Unique fragments instead of raw pairs: +0.215 (p = 0.039).
- Leave-one-pair-out: +0.21 to +0.32, p = 0.02–0.13.
- Dropping pair 3 (see the *cre* note below): +0.217 (p = 0.13).
- Comparing Mut3/Mut4 with Ctrl4 alone gives +0.144, but that comparison is confounded: the "3" libraries carry about 0.65 log2 more E. coli than the "4" libraries in both genotypes. Do not use it.
- Excluding the low-E. coli 2025 batch: +0.287 (p = 0.07).

The sign is positive in most variants. The size and significance depend on single pairs.

### (4) Is the E. coli fraction tied to depth or date? ([fraction_correlations.tsv](results/expansion/fraction_correlations.tsv))

**Date: yes, strongly.** Across the 20 libraries, collection date explains 99% of the variance in log2 E. coli fraction (one-way ANOVA; 0.97 within H3K27me1, 0.99 within H2AK119ub). The fraction is 0.016–0.035% on 2025-05-14 and 2024-10-25, 0.12–0.17% on 2024-08-12, about 0.27% on 2023-09-27, 0.6–0.8% on 2024-01-03, and 1.3–2.7% on 2024-07-25. Date is confounded with sequencing run here. It is also confounded with read length: 2025-05-14 used 151-bp reads, the others 101 bp.

**Depth: only through date.** Across all 20, the fraction correlates with estimated total mouse depth (whole library spots × mouse rate): Spearman ρ = 0.77, p = 1e-4. Within dates the correlation vanishes (ρ = 0.06, p = 0.82; ub 0.07, me1 0.10) ([within-date test](results/expansion/fraction_depth_within_date.tsv)). Adding the four pilot H3K27ac/H3K27me3 libraries gives ρ = 0.40 for depth and an η² for date of 0.93.

### What the E. coli DNA is

- **The same fragments recur across dates.** Exact E. coli fragment coordinates are shared across all libraries and dates, from 2023-09 to 2025-05 ([sharing matrix](results/expansion/sharing/ecoli_share_matrix.tsv)). For example, 82–84% of distinct fragments in each 2025-05-14 library also occur in H2AK119ubLateCtrl3 (2024-07-25). Shared fractions are similar within dates (median 0.24) and between them (0.20). A 7-bp shift control gives ≤0.0002.
- **The pool is small.** Distinct fragments saturate: H2AK119ubLateCtrl3 has 100,720 E. coli pairs but only 26,957 distinct fragments. Lincoln–Petersen estimates put the shared pool at about 9,000–76,000 distinct fragments (median 32,000). Unequal sampling biases those estimates low.
- **What that implies.** The E. coli DNA is a pre-formed, low-complexity fragment population from one reagent source used across the whole 20-month period. Its dose per reaction varies up to about 170-fold between dates, perhaps through lot, volume or handling. It is not generated by MNase in each reaction. The pairs-not-uniques convention therefore stands, and only within-date comparisons are meaningful.
- **Whether a fixed amount is added within a date** remains the untested assumption. The 0.65 log2 gap between same-date controls Ctrl3 and Ctrl4 shows that something varies within a date.

### QC notes

- **H2AK119ubLateCtrl3, labeled control, contains transgene DNA at mutant levels.** It has 105 concordant *cre* pairs and pUC19 237/309 junction reads (8/5); the six H2AK119ub mutants have 41–96 *cre* pairs ([species counts](results/expansion/species_counts_primary.tsv), [junction reads](results/expansion/puc19_junction_reads.tsv)). The other H2AK119ub controls have 0–8 *cre* pairs, consistent with low-level bleed from mutants on the same lanes. Index bleed cannot reach 105 pairs from mutants carrying 64–96 on the same lane. Ctrl3 is therefore either a Cre-positive control, such as Bap1 +/+ or fl/+ with Math1-Cre, or a mislabeled mutant.
  - **Ctrl3's chromatin is control-like.** Primary's own share table ([extract](results/expansion/ctrl3_phenotype_from_primary_shares.tsv)) shows:
    - Share in gained H2AK119ub peaks: 0.086. Controls range 0.083–0.094; mutants 0.135–0.157.
    - Share in lost peaks: 0.045. Controls range 0.037–0.050; mutants 0.026–0.036.
    - So Ctrl3 is most likely a Cre-carrying, Bap1-intact control, perhaps Bap1 +/+ or fl/+ with Math1-Cre. A mislabeled mutant is unlikely, and pair 3 stays.
  - **Primary: confirm with the lab genotype record.** If Cre-positive controls exist in other cohorts, Cre presence alone is not a genotype marker. Sensitivity without pair 3: +0.217.
  - *cre* yield depends on the mark: H3K27me1 mutants have 2–61 pairs, so *cre* cannot confirm H3K27me1 genotypes.
- **One E. coli bin differs by genotype in the pooled test.** At 2.94–2.95 Mb (q = 3.5e-7), H2AK119ubLateCtrl1 alone has 94 fragments against about 16 expected ([genotype bins](results/expansion/ecoli_genotype_bins.tsv)). This is a single-library hotspot worth about 1% of that library's E. coli. Its effect on that pair's ratio is ≤0.015 log2.
- **Coverage in the other libraries is consistent with the pilot.** No hotspots ([hotspots](results/expansion/ecoli_hotspots.tsv)), and the ori/ter ratio is 1.1–1.5 ([uniformity](results/expansion/ecoli_uniformity.tsv)). In the low-E. coli batches (568–1,092 distinct fragments) the Gini coefficient is at the Poisson expectation.
- **The fly single-locus contaminant** (dm6 chrX:16,486,684) appears only on the pilot flowcell 22GH52LT3. That fits the lane-level-bleed interpretation.

### What this means for the question

Under the constant-E. coli-per-reaction assumption, mutant H2AK119ub reactions released about 17–19% more DNA per unit E. coli than same-date controls (date means +0.225; OLS +0.25). The intervals run from about −5% to +44% (date means) or −11% to +59% (OLS). That is compatible with the "total rose ~10–15%" model but does not establish it, and it is equally compatible with no change.

The data cannot resolve a 10–15% difference. With 6 date-matched comparisons (80% power, two-sided α = 0.05), the SD would need to be about ≤0.10 log2 for 10% or ≤0.14 for 15%. Observed SDs are 0.19–0.38, depending on the measure. H3K27me1 shows −19% on both dates under the same assumption (p = 0.049 in the date-adjusted fit). Pairs here are different animals and dates from the H2AK119ub pairs, so the two marks cannot be combined into a double ratio.

What would settle total H2AK119ub is an exogenous spike-in added at a known amount with equal nuclei counts per reaction, or quantitative immunoblots on matched nuclei.

### Expansion reproduction

`S=/data2/codex/work/scratch/opus/spike; O=/data2/codex/research/investigations/ub_composition/spike; P=/data2/codex/work/environments/astra/bin/python`.

| Step | Command |
|---|---|
| Fetch and align | `code/run_expansion.sh $O/expansion_libraries.tsv` (fetches S3 submitter FASTQs at most 4 at a time, aligns sequentially, deletes FASTQs). SRA-route libraries: `code/run_expansion_sra_retry.sh $O/expansion_libraries.tsv <main_pid>`. |
| Summary | `$P -I $O/code/summarize_spike.py $S $O/results/expansion $O/expansion_libraries.tsv` |
| Statistics | `$P -I $O/code/expansion_stats.py $O/results/expansion/library_summary.tsv $O/expansion_libraries.tsv $O/results/library_summary.tsv $O/results/expansion` |
| Sensitivity, date-adjusted fit, within-date depth test | `$P -I $O/code/expansion_sensitivity.py $O/results/expansion` |
| Flowcells | `code/flowcells.sh $O/expansion_libraries.tsv $O/results/expansion/flowcells.tsv` |
| Fragment sharing | `$P -I $O/code/share_matrix.py $S $O/expansion_libraries.tsv,$O/pilot_libraries.tsv $O/results/expansion/sharing` |

Logs are in [logs/expansion/](logs/expansion/), with per-library logs in [logs/per_library/](logs/per_library/).

**Deviations in the expansion:**
- **SRA fetch columns.** The first `run_expansion.sh` invocation read the SRA Normalized URL and md5 from the wrong columns (13/14 instead of 11/12), so the three SRA-route libraries failed to fetch and were skipped. The script is now corrected. `run_expansion_sra_retry.sh` fetched them with the md5 checked, waited for the main run to finish, and aligned them with the identical procedure.
- **Pilot-only ratio block.** `summarize_spike.py` now skips the pilot-only one-pair ratio block when a mark has replicates.
- **Process handling.** No process was killed in the expansion. CPU was shared with other agents' jobs, so timings are approximate (about 2.3–3.5 min per library).

## Pilot (2024-01-03, six libraries)

*The pilot sections below are kept as run. Where they conflict with the expansion above (gate item 5 and "What expansion would require"), the expansion supersedes them.*

### Pilot bottom line

1. **E. coli DNA is present in every library at usable levels.** It makes up 0.12–1.58% of mouse-aligned pairs, that is 1,164–15,013 pairs per million input pairs, or 4,655–60,051 pairs per 4M. Every library is at least 2.4 times above the 0.05% threshold.
2. **The coverage looks like genuine E. coli genomic DNA, without genotype-linked hotspots.** Across all 464 10-kb bins, no bin is empty, max/median ≤ 3.4 and no bin exceeds 5× the median. The overdispersion is about twice the Poisson expectation, but the same profile appears in every library (r = 0.60–0.87), whatever the genotype. A weak oriC>ter gradient of 1.2–1.3 is present. Comparing pooled mutants with pooled controls, no bin differs (minimum BH q = 0.97). Masking the lac operon, rrn operons and IS elements changes counts by only 1.1–1.5%.
3. **Transgene-derived bacterial and viral DNA is genotype-linked, but it falls outside the E. coli chromosome calibration.** In mutants, P1 *cre* reads appear (41, 8 and 188 concordant pairs in ub, ac and me3) along with the previously reported pUC19 237/309 junction reads (4/5, 1/0 and 31/27 clipped reads). Controls have 0–3 *cre* pairs and 0 junction reads. Mutants also show excess SV40. These reads map to the vector contigs. The only overlap with the E. coli chromosome is the lac region, which is masked.
4. **The preliminary ratios do not show a mark-independent genotype effect.** These come from one pair, one date, and are preliminary. Ratio = (mouse/E. coli)_mut ÷ (mouse/E. coli)_ctrl, using raw masked pairs:
   - H2AK119ub: **1.25** (1.16 with unique fragments)
   - H3K27ac: **1.67** (1.48)
   - H3K27me3: **0.33** (0.39)
   - Double ratio of ub relative to H3K27ac: **0.75** (0.79)
   - Double ratio of ub relative to H3K27me3: **3.80** (2.99)

   Counting-only 95% intervals are ±2–4%, which is a lower bound on the true uncertainty. The spread between marks is about 5-fold, which dwarfs the 10–15% difference at issue. Taken alone, the ub ratio of 1.25 says nothing about whether total H2AK119ub rose. Treat this as one pair.

   **Use raw pairs as the convention.** Between 42% and 67% of distinct E. coli fragment coordinates in one library recur, with identical ends, in another library. Shifting the coordinates by 7 bp gives about 0%. The E. coli DNA is therefore a low-complexity pool of fragments shared across reactions, so coordinate deduplication collapses distinct molecules. Mouse duplicates in the same subsample are only 0.7–1.4% ([duplicate_sharing.tsv](results/duplicate_sharing.tsv)). The unique-fragment figures above are a sensitivity check only.
5. **Gate decision: technically feasible, but scientifically decisive only if replicate reactions agree.** Carry-over is abundant and uniform enough. The open question is reaction-to-reaction variance among the 12 adult ub libraries. The expansion must deliver one number: the within-genotype replicate SD of log2(mouse/E. coli).
   - **Unpaired, 6 vs 6** (two-sided α = 0.05, 80% power, df = 10): a 10% difference needs a per-reaction SD ≤ ~0.08 log2, and a 15% difference ≤ ~0.11.
   - **Paired by collection date** (6 within-date pairs, df = 5, date effect cancelling): the SD of the within-date difference must be ≤ ~0.10 (10%) or ≤ ~0.14 (15%), i.e. a per-reaction SD ≤ ~0.07 or ~0.10.
   - The H3K27ac and H3K27me3 pairs here suggest the variance may be much larger.
   - The expansion costs about 70 minutes (see below).

### What was done

| Step | Implementation |
|---|---|
| Inputs | Six adult CUT&RUN libraries collected 2024-01-03 ([table](pilot_libraries.tsv)). Five came from the submitter FASTQs on the SRA source bucket. **H2AK119ubLateMut2 has no submitter FASTQ on S3**, and both ENA HTTPS and range downloads stalled. I used the SRA Normalized file from `sra-pub-run-odp` instead (md5 `ce9fe5d1…`, matching the NCBI record) and ran `fastq-dump -X 4000000 --split-files` (sra-tools 3.4.1, from the read-only `te_analysis` env). Its first read comes from the same flowcell/lane/tile as the controls (`LH00444:62:22GH52LT3:1:1101`). |
| Subsample | Exactly the first 4,000,000 records of each mate (`zcat \| head -n 16000000`). All six libraries have 4,000,000 records in both mates and 0 read-name mismatches ([checks](logs/per_library/)). |
| Trimming | Lab cutruntools settings: Trimmomatic 0.39 PE, `ILLUMINACLIP:Truseq3.PE.fa:2:15:4:4:true LEADING:20 TRAILING:20 SLIDINGWINDOW:4:15 MINLEN:25`, using the lab's own adapter file. 98.7–99.4% of pairs survived. |
| Non-mouse index | One bowtie2 2.5.4 index ([contigs](refs/nonmouse_contigs.tsv), [checksums](refs/checksums.md5), [builder](code/make_combined.py)) containing E. coli K-12 MG1655 NC_000913.3; lambda NC_001416.1; pUC19 L09137.2; P1 *cre* X03453.1; phiX174 NC_001422.1; pBR322 J01749.1; Tn5 *neo* V00618.1; SV40 J02400.1; sacCer3 (UCSC); dm6 main chromosomes (UCSC). |
| Non-mouse alignment | `bowtie2 --dovetail --no-mixed --no-discordant -I 10 -X 700`, end-to-end, concordant pairs only. |
| Mouse re-check | Candidate pairs were re-aligned to full UCSC mm10 (`work/reference_data/mm10_full`) with `--very-sensitive --dovetail -I 10 -X 700`, allowing mixed and discordant alignments. Mouse pair score is the sum of mate AS; an unaligned mate gets the end-to-end floor minus 1. The margin is non-mouse AS minus mouse AS. **Primary filter: margin ≥ 12 and min-mate MAPQ ≥ 30.** E. coli counts barely change across margins 0/6/12/24: ≥99.99% of E. coli candidates have no mouse alignment at all ([all filters](results/species_counts_all_filters.tsv)). |
| Mouse denominator | Every 4th trimmed pair (~990k), aligned to full mm10 with the same settings as the non-mouse step. Concordant rate 0.960–0.979, scaled to the trimmed total. |
| E. coli mask | lac genes ±1 kb (360,248–368,510; shares lacZα with pUC19), 7 rrn operons ±500 bp, and 50 annotated mobile-element features ±200 bp, from the MG1655 RefSeq GFF. 127 kb in 46 merged intervals ([BED](refs/ecoli_mask.bed)). |
| Vector pass | Each mate aligned single-end in `--local` mode to pUC19, pBR322, *cre*, *neo*, SV40, lambda, phiX and the MG1655 lac region. pUC19 reads starting at 237 or ending at 309 with ≥10 nt soft clip were counted to match the [earlier evoC/ATAC finding](../../assay_qc/README.md). |
| Code | [align_library.sh](code/align_library.sh) · [summarize_spike.py](code/summarize_spike.py) · [extra_diagnostics.py](code/extra_diagnostics.py) · [dup_check.py](code/dup_check.py) · [fetch_head.sh](code/fetch_head.sh) · [check_pairs.py](code/check_pairs.py) |
| Rerun | `S=/data2/codex/work/scratch/opus/spike; O=/data2/codex/research/investigations/ub_composition/spike; P=/data2/codex/work/environments/astra/bin/python`. Place the first 4M records as `$S/fastq/<lib>_R{1,2}.fastq` (`code/fetch_head.sh`, or `fastq-dump -X 4000000` for SRR37101567). Then run `code/align_library.sh <lib>` for each library, `$P -I $O/code/summarize_spike.py $S $O/results $O/pilot_libraries.tsv`, `$P -I $O/code/extra_diagnostics.py $S $O/results` and `$P -I $O/code/dup_check.py $S $O/results`. The index is built with `code/make_combined.py` and `bowtie2-build --threads 16 nonmouse.fa nonmouse`. |

### Results

#### Per library ([library_summary.tsv](results/library_summary.tsv))

| Library | Mouse pairs (est.) | E. coli pairs (primary) | after mask | unique frags (masked) | E. coli dup. | per M input | % of mouse | mouse / E. coli (raw) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| H2AK119ubLateCtrl2 | 3,839,023 | 30,535 | 30,079 | 18,554 | 0.38 | 7,634 | 0.80 | 127.6 |
| H2AK119ubLateMut2 | 3,871,291 | 24,689 | 24,350 | 16,101 | 0.34 | 6,172 | 0.64 | 159.0 |
| H3K27acLateCtrl1 | 3,788,943 | 60,051 | 59,263 | 29,998 | 0.49 | 15,013 | 1.58 | 63.9 |
| H3K27acLateMut1 | 3,866,577 | 36,766 | 36,269 | 20,726 | 0.43 | 9,192 | 0.95 | 106.6 |
| H3K27me3LateCtrl1 | 3,883,190 | 4,655 | 4,602 | 3,967 | 0.14 | 1,164 | 0.12 | 843.8 |
| H3K27me3LateMut1 | 3,882,642 | 14,215 | 14,029 | 10,194 | 0.27 | 3,554 | 0.37 | 276.8 |

The E. coli fraction varies 13-fold across six reactions on the same date.

**Fragment sizes.** Within each library, E. coli fragments are shorter than mouse fragments: median 95–130 bp versus 151–186 bp. Their length also tracks the mouse length (me3 is longest in both) ([extra_diagnostics.tsv](results/extra_diagnostics.tsv)). Library-level size selection could produce this tracking.

**A shared fragment pool.** Many E. coli fragments have identical ends across libraries ([duplicate_sharing.tsv](results/duplicate_sharing.tsv)). This points to a pre-existing, limited pool of fragments introduced by a shared reagent. That reagent could be the pAG-MNase stock, or a fragmented E. coli spike-in DNA such as the CUTANA product. Independent MNase digestion of free E. coli DNA in each reaction is less likely, because it should rarely reproduce both ends exactly.

**What the lab records say.**
- The lab has an E. coli CUT&RUN workflow: `/home/ubuntu/cutruntools/ecoli_config.json`, index `/home/ubuntu/cutruntools/assemblies/chrom.ecoli`, and `repos/mariner_hi-c/lab/pipeline-scripts/media_ecoli_workdir/`.
- The 2022 alignment logs in `/media/rs_256/e_coli_workdir/logs/` cover libraries 29–32 and CJF05_13/14 from a different, older experiment. They show 2.6–38.5% overall E. coli alignment.
- The lab pipeline spec (`repos/astra-sources/methods/cf-lab-pipeline-spec.md`) lists E. coli spike-in normalization as "Not used (Roman norm instead)" on line 478, and E. coli K12 MG1655 as "Spike-in only" on line 544.
- I found no record of whether E. coli spike-in DNA was **added** to the adult reactions analyzed here.

**Question for Zara (via primary).** Was CUTANA E. coli spike-in DNA, or any fixed amount of E. coli DNA, added to the adult H2AK119ub, H3K27ac and H3K27me3 CUT&RUN reactions? If so, how much, and was it added at the stop step? Which pAG-MNase lot was used? The assumption of a constant amount per reaction rests on the answers.

#### Coverage uniformity ([ecoli_uniformity.tsv](results/ecoli_uniformity.tsv), [bins](results/ecoli_bins_10kb_unique.tsv))

- Unique fragment midpoints were placed in 10-kb bins: 464 full bins, or 406 after masking. There are no zero bins in any library.
- Only one pooled bin falls below 0.3× the pooled median: 730–740 kb, with 45 fragments against a median of 211 ([low bins](results/ecoli_low_bins.tsv)). That is a weak test for missing strain-specific islands. Smaller islands would need finer bins.
- Max/median is 2.2–3.4. Gini is 0.17–0.27, against a Poisson expectation of 0.07–0.19 at the same totals.
- The excess is shared. Log bin profiles correlate at r = 0.60–0.87 between libraries regardless of genotype ([correlations](results/ecoli_bin_profile_correlation.tsv)). That fits a common source with sequence or MNase bias.
- The fitted oriC/ter copy ratio is 1.21–1.29, a weak replication gradient consistent with chromosomal DNA from a bacterial culture.
- Hotspots, defined as ≥5× the pooled median with Poisson p < 1e-6: none ([file is empty](results/ecoli_hotspots.tsv)).
- Pooled mutants versus pooled controls per bin, binomial conditional on the bin total: minimum p = 0.002 and minimum BH q = 0.97 ([table](results/ecoli_genotype_bins.tsv)). The lac bin (360–370 kb) is not disproportionately mutant.

#### Other sources ([primary counts](results/species_counts_primary.tsv), [local vector pass](results/vector_local_mates.tsv), [junction reads](results/puc19_junction_reads.tsv))

| Source | ub C / M | ac C / M | me3 C / M | Reading |
|---|---|---|---|---|
| P1 *cre*, concordant pairs | 0 / 41 | 3 / 8 | 0 / 188 | Transgene; genotype-linked. Highest in H3K27me3 and ub, consistent with Polycomb-marked transgene chromatin (not tested). |
| *cre*, local mates ≥50 nt | 0 / 105 | 0 / 9 | 1 / 500 | as above |
| pUC19 237/309 junction reads (left/right) | 0,0 / 4,5 | 0,0 / 1,0 | 0,0 / 31,27 | Reproduces the earlier mutant-only junction. |
| SV40, local mates ≥50 nt | 30 / 35 | 22 / 22 | 14 / 129 | Present in all libraries; mutant excess clear in me3. |
| pUC19 / pBR322 (ori, bla), local mates | 164,95 / 51,38 | 113,84 / 90,54 | 91,69 / 99,36 | In every library; plausibly the pAG-MNase expression plasmid. Not genotype-linked. |
| lambda, local mates | 85 / 34 | 110 / 75 | 12 / 20 | Roughly proportional to E. coli and not genotype-linked. Source unresolved. End-to-end concordant lambda pairs number only 0–2 per library, far fewer than a single-copy prophage in the E. coli source would give at these E. coli depths. The local-mode hits also had no E. coli chromosome to compete with. |
| Yeast, pairs | 1 / 0 | 2 / 0 | 0 / 0 | No yeast spike-in. |
| Fly, pairs (primary filter) | 267 / 279 | 341 / 354 | 331 / 335 | ≈95% of these are one identical sequence at dm6 chrX:16,486,684. It recurs at nearly constant counts per 4M pairs (267–354), while E. coli varies 13-fold, so it is not fly genomic DNA. That pattern points to a lane-level source, such as index bleed from another library on the flowcell, rather than a per-reaction reagent. Together with the 3 *cre* pairs in the H3K27ac control, it gives a rough scale for cross-library bleed: tens to hundreds of pairs per 4M. Fly elsewhere is 5–28 pairs over 137.6 Mb, i.e. ≤0.05 pairs/Mb/M input, compared with 250–3,234 for E. coli. That is a >5,000-fold separation. |

#### Preliminary ratios, one pair per mark ([preliminary_ratios.tsv](results/preliminary_ratios.tsv))

Per mark, R = (mouse/E. coli)_mutant ÷ (mouse/E. coli)_control. If the E. coli amount per reaction were constant and input were equal, R would estimate the mutant/control ratio of total immunoprecipitated DNA.

| Contrast | Raw masked pairs | Unique masked fragments |
|---|---|---|
| H2AK119ub mut/ctrl | 1.246 [1.225, 1.267] | 1.162 [1.138, 1.187] |
| H3K27ac mut/ctrl | 1.667 [1.646, 1.689] | 1.477 [1.451, 1.503] |
| H3K27me3 mut/ctrl | 0.328 [0.317, 0.339] | 0.389 [0.375, 0.404] |
| ub ÷ H3K27ac (double ratio) | 0.747 [0.731, 0.763] | 0.787 [0.765, 0.809] |
| ub ÷ H3K27me3 (double ratio) | 3.80 [3.66, 3.94] | 2.99 [2.86, 3.12] |

Intervals include only Poisson counting error in E. coli. They omit reaction-to-reaction variation, which this design cannot estimate. Do not interpret these as absolute changes.

- The three marks disagree strongly. Either per-reaction factors dominate (pAG-MNase amount, bead or nuclei loss, input), or each mark's total changes differently.
- H3K27ac and H3K27me3 are themselves altered in mutants, so neither is a neutral reference for a double ratio.
- The metadata give the same birth date (2023-10-27), age (P68) and sex (male) for all six libraries. The sample numbers differ and the records do not establish whether marks share an animal or nuclei prep. A double ratio cancels input differences only if they do.

### Interpretation and caveats

- **What the pilot supports.** E. coli DNA, from carry-over or an added spike-in (unresolved), is a usable measurement in these libraries. It is abundant, chromosome-wide and not contaminated in a genotype-specific way once the vector contigs and the lac region are excluded. Mouse reads do not leak into it at any appreciable rate.
- **What it does not support.** No conclusion on total H2AK119ub. The calibration depends on the assumption of a constant E. coli amount per reaction. Three marks on one date give genotype ratios ranging from 0.33 to 1.67. Either the assumption fails at this level, or the marks really change by these amounts. Recorded alternatives:
  - **E. coli DNA rides with bound pAG-MNase.** It could co-purify with, or bind to, the enzyme rather than form a constant background. Then the E. coli yield would scale with antibody-bound enzyme and partly cancel a global change. This is a hypothesis; I did not test it.
  - **Unequal nuclei input per reaction.**
  - **Mark-specific global changes.** A 3-fold drop in total H3K27me3 would be a strong claim that needs an immunoblot.
- **Duplicates.** The E. coli coordinate-duplicate fraction (0.14–0.49) rises with E. coli count across libraries, whatever the mark. Identical fragments are also widely shared between libraries (42–67% of distinct coordinates). These are mostly repeated draws from a limited, shared fragment pool, not PCR duplicates. **Raw pairs are the primary convention.** Mouse duplicates in the subsample are 0.7–1.4%, so raw-to-raw is consistent. The unique-fragment ratios are a sensitivity check that undercounts E. coli more as depth increases.
- **First-N records.** All six samples start at tile 1101. A tile-dependent E. coli fraction is unlikely but was not tested. A second chunk (e.g. records 20–24M) on one library would check it.

### What expansion would require (superseded; see the expansion section)

**Targets.** The remaining 10 adult H2AK119ub libraries, plus same-date other marks:

| Date | Libraries |
|---|---|
| 2023-09-27 | ub Ctrl1, ub Mut1 |
| 2024-07-25 | ub Ctrl3, Ctrl4, Mut3, Mut4; H3K27me3 Ctrl2, Mut2; H3K4me3 Ctrl2, Mut1 |
| 2025-05-14 | ub Ctrl5, Ctrl6, Mut5, Mut6; H3K4me3 Ctrl3, Ctrl4, Mut2, Mut3 |
| 2024-01-03 | H3K4me3 Ctrl1 (control only) |

That is 19 libraries in total. Optionally add other-date H3K27ac, H3K27me3 and H3K27me1 pairs (12 + 8 libraries) to measure between-reaction variance of the E. coli ratio for marks not under test.

**Source.** No submitter FASTQ exists on S3 for ub Ctrl1, ub Mut3, H3K27acLateCtrl3, H3K27me1LateMut4 and H3K4me3Ctrl4. For these, download the SRA Normalized object from `sra-pub-run-odp` (~2–2.5 GB, ~1.5 min) and use `fastq-dump -X 4000000` (20 s). Avoid ENA: HTTPS refused connections and HTTP dropped every ~1.8 MB.

**Runtime and disk.**
- At N = 4M pairs and 16 threads: ~2.3 min per library for alignment plus ~1 min to stream. That is ~65–75 min for the 19 libraries, or ~2 h with the optional 20.
- Disk peak is ~4.5 GB per library (raw plus trimmed FASTQ), deleted after each run. Retained BAMs are ~120 MB per library, almost all of it the mouse-denominator BAM. That BAM can be replaced by counts.
- Full depth is unnecessary. Counting error at 4M is already ≤ ±3%. The limiting quantity is replicate variance.

**Analysis.**
- Fit log(mouse/E. coli) per library with genotype, date and mark.
- Report the ub genotype effect with date pairing (6 within-date pairs). Report the within-genotype replicate SD as the key number.
- Use H3K4me3 and H3K27me3 same-date pairs to check whether a date-level shared factor exists.

**Command.** For each library: `code/align_library.sh <name>` after placing `<name>_R1.fastq`/`_R2.fastq` in the scratch `fastq/` directory. Then run `summarize_spike.py` with an extended library table. The ratio block assumes one control and one mutant per mark, so it must be generalized to a model with replicates.

### Failed attempts and deviations

- **First fetch mis-columned.** The first fetch read the wrong metadata columns: size1 and url1 were used as R1 and R2 URLs, and curl interpreted the byte count as an IP address. I stopped it and deleted the files before any analysis. The fixed [library table](pilot_libraries.tsv) uses url1/url2.
- **ENA failures for H2AK119ubLateMut2.** The ENA HTTPS stream for H2AK119ubLateMut2 dropped repeatedly. Resumable HTTP range requests ([fetch_range.sh](code/fetch_range.sh)) ran at ~100 KB/s and were abandoned. The SRA Normalized route above replaced it.
- **Wrong checksums for the UCSC genomes.** The first UCSC downloads saved 302-redirect HTML. I re-downloaded with `-L`. The stored [checksums](refs/checksums.md5) are for the real files.
- **Summary script test.** A trial run on three libraries stopped at the ratio block (missing pairs) as expected. The scratch test outputs were deleted.
- **Shared machine.** Another process (not mine) ran bowtie2 and fastp concurrently. Timings are therefore approximate.
- **Process-kill disclosure.** At about 10:19 UTC, to stop the mis-columned fetch, I ran `pkill -f fetch_head.sh` and `pkill -f 'sra-pub-src-1.s3.amazonaws.com/SRR371015'`. The second pattern would also have matched any other agent's curl stream of an `SRR371015xx` submitter FASTQ running at that moment. **Primary: check whether any of your streams of these accessions failed around 10:19 UTC.** Later stops used recorded PIDs only.

## Proposed entry for `memory/hypotheses.md` (for primary Opus)

> **Expansion update (12 H2AK119ub + 8 H3K27me1 adult libraries, same procedure).** E. coli fraction varies up to ~170-fold across dates (η² ≈ 0.99), so only within-date contrasts are usable; the E. coli fragments are one low-complexity pool reused across 2023–2025. Date-level log2 mut/ctrl of mouse/E. coli: H2AK119ub +0.225 over 4 dates (SD 0.19; ratio 1.17 [0.95, 1.44], p = 0.10; date + genotype OLS +0.25 ± 0.18, p = 0.20); H3K27me1 −0.295 on both dates (OLS −0.30 ± 0.11, ratio 0.81 [0.66, 1.00], p = 0.049). Replicate SDs 0.19–0.38 (ub) and 0.16–0.18 (me1). Outcome: **inconclusive for a 10–15% change in total H2AK119ub** (detectable ≈ 27% at 80% power); consistent with both no change and a modest rise. H2AK119ubLateCtrl3 carries Cre transgene DNA at mutant levels but has control-like H2AK119ub redistribution, so it is probably a Cre-positive Bap1-intact control (confirm with lab records). [README](../investigations/ub_composition/spike/README.md)

> **Can carry-over E. coli DNA calibrate total H2AK119ub?** Prior: relative shares cannot distinguish a ~10–15% total rise from uniform loss elsewhere; the lab argues total is unchanged (immunoblot). Test (pilot, one date, 4M pairs/library, six libraries): E. coli 0.12–1.58% of mouse pairs, chromosome-wide, no genotype-linked bins; transgene-derived *cre*/pUC19-junction/SV40 reads are mutant-linked but map to vector contigs. E. coli fragments form a low-complexity pool shared across reactions (42–67% of distinct coordinates recur between libraries), so raw pairs are the count. Preliminary mut/ctrl (mouse/E. coli) ratios: ub 1.25, H3K27ac 1.67, H3K27me3 0.33 (one pair each; counting CI ±2–4%, a lower bound). Outcome: technically feasible; inconclusive for the question; the between-mark spread shows per-reaction variance must be measured across the 12 ub replicates before any absolute inference. [README](../investigations/ub_composition/spike/README.md)

## Files

- Results: [results/](results/)
- Per-library logs: [logs/per_library/](logs/per_library/)
- Summary stdout: [logs/summary_stdout.txt](logs/summary_stdout.txt)
- References: [refs/](refs/)

Scratch (not downloaded, regenerable; ~3.1 GB after the expansion) is `/data2/codex/work/scratch/opus/spike/`. It holds the index (`refs/nonmouse.*`, `refs/vectors.*`) and BAMs (`bam/*.nonmouse.bam`, `*.cand_mm10.bam`, `*.mouse_sub.bam`, `*.vectors.bam`). Raw and trimmed FASTQs and the SRA object were deleted after the run.

Software: bowtie2 2.5.4 and samtools 1.22 from `work/environments/mariner_env`, Trimmomatic 0.39, sra-tools 3.4.1, and Python 3.12 (`work/environments/astra`) with pysam 0.24.1, pandas 2.3.3, numpy 2.3.5, scipy 1.18.1 and statsmodels 0.15.0. The binomial and Gini simulations used seed 20261219.
