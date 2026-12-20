# Review - Opus Audit - Ring1b Propagation - Verify - Overview

Source file: research/reviews/opus_audit/ring1b_propagation/verify/README.md
# Verification of the `ring1b_propagation` audit unit

I am the adversarial verifier for primary Opus. I worked from 20:24 to 20:45 UTC on December 19, 2026, and read lab, Astra and Opus files only. I wrote to this folder and to `work/scratch/opus_audit/ring1b_propagation_verify/`.

I tried to refute each critical, major and minor finding of the [auditor's report](../README.md) and recomputed its key numbers with my own code. My code reads the lab BAMs directly with pysam; the auditor used DiffBind counts and Astra's fragment parquets.

## Context the auditor did not use

- **The premise was withdrawn before the audit finished.** Primary Opus withdrew the RING1B deletion call at 19:58 UTC. The lab BAMs carry unflagged PCR duplicates, so the earlier binomial intervals were far too narrow ([settle_ctrl3](../../settle_ctrl3/README.md#correction-the-ring1b-result-is-withdrawn-1958-utc)).
- **The PI has answered the genotype question.** Cole: "the ring1b from 260810 are good (3 control-mutant pairs) and can be used, ignore all the other ring1b data" ([pi_notes](../../../../memory/pi_notes.md)). Two consequences follow:
  - the auditor's question to the lab (genotypes of 260810 index 1, 2 and 4) is already answered;
  - the "deleted (p3, p4) versus undeleted (p1, p2)" grouping should be read as two groups that differ in signal fraction, not two genotype groups. The PI's record also puts p4 (260430) outside the primary analysis.
- **Duplicate fractions are large and uneven.** Autosomal proper pairs with MAPQ ≥ 15 ([table](results/library_totals.tsv)) have these duplicate fractions:
  - ctrl1 0.43, ctrl2 0.67, ctrl3 0.82, ctrl4 0.55;
  - mut1 0.78, mut2 0.73, mut3 0.59, mut4 0.61.

  Any duplicate-retaining count therefore overstates precision, and the overstatement differs between libraries.

## Verdicts

| ID | Severity (auditor) | Verdict | One line |
|---|---|---|---|
| RP1 | major | **partly confirmed** | "Do not drop mut1/mut2" stands, and their mutant RING1B response reproduces with independent, non-circular counts. The core-retention numbers (0.64 [0.34–1.16], 0.55 [0.29–0.98], ctrl1 0.46 [0.21–0.95]) use duplicate-retained counts, and after deduplication they place no library. "One allele fits best" and reading (B) are unsupported. The proposed lab question is superseded by the PI's record. |
| RP2 | major | **partly confirmed** | Raw RING1B class losses track signal fraction and are dominated by mut3 and p4 (r with R_quiet: raw Hox 0.86, raw H3K27me3-only 0.94; 4 pairs). The ub-up gain is robust in all 9 mutant–control pairings within 260810 (3 × 3, not independent). But the "deleted/undeleted" framing is moot, and the 260810-only means barely differ from the pooled ones (domains-minus-quiet −0.44 against −0.42). "Scaled Hox inside the control range" rests on null pairings involving the outlier ctrl2. |
| RP3 | major | **confirmed, and stronger** | RLE 1,926 / 1,112 on independent counts (auditor 1,923 / 1,112). With duplicates collapsed, even library-size factors give more gains than losses (542 / 435). "Lost > gained" holds only for library-size factors with duplicates retained. Figure 7B (784 / 1,039) is the autosomal subset of the same 3rep call. |
| RP4 | major | **confirmed** | The matrices on disk use the 260430 p4 bigWigs only (symlinks checked). I recomputed −0.438 directly from those bigWigs. The submitted panel is unknown. New tension: this is the pair the PI says to ignore. |
| RP5 | minor | **confirmed** | I recomputed flag_ring (identical) and the 0.036–0.113 between-pair correlations from the auditor's window counts. The median per library is 1–7 fragments in the 1 kb window. A Poisson simulation around a shared ratio gives an upper bound of 0.14–0.22, so depth explains much of the low agreement but perhaps not all. The DNA separations come from the auditor's log, not a rerun. |
| RP6–RP8 | note | not tested (notes) | RP6 uses the withdrawn "deleted support" split; it is now only a label-sensitivity check. |

## Evidence

### 1. Bap1 floxed core (RP1)

**Method.** [count_peaks_bam.py](code/count_peaks_bam.py), run with [run_counts.sh](code/run_counts.sh) ([log](logs/run_counts.log)), reads each lab BAM directly with pysam. A fragment is the leftmost mate of a proper pair with template length > 0 and MAPQ ≥ 30. Windows are those of settle_ctrl3, with the midpoint rule; duplicates are collapsed on (start, template length).

**Counts.** [Core counts](results/core_counts_verifier.tsv) match the auditor's exactly for all eight libraries, with and without duplicates. For example, ctrl1 has 10/270 fragments with duplicates and 7/155 collapsed; mut1 has 11/229 and 4/51.

**Retention.** Fisher conditional ORs with 95% intervals ([table](results/core_retention_verifier.tsv), [log](logs/phenotype_check.log)):

| Test vs reference | With duplicates (auditor's headline) | Duplicates collapsed |
|---|---|---|
| mut1+mut2 vs ctrl2+3+4 | 0.638 (0.336–1.161), 17/334 vs 44/551 | **0.685 (0.210–1.955)**, 6/86 vs 15/147 |
| ctrl1 vs ctrl2+3+4 | 0.464 (0.205–0.954) | **0.444 (0.149–1.196)** |
| mut1+mut2 vs all four controls | 0.774 (0.414–1.380) | **0.958 (0.308–2.537)** |
| mut3+mut4 vs all four controls | 0.367 (0.127–0.865) | **0.417 (0.078–1.431)** |

After deduplication:
- ctrl1 is not distinguishable from the other controls.
- No mutant library or pool is distinguishable from intact (1.0) or from full recombination (0.2–0.35).

So "Ring1Bctrl1 is the lowest control", "between intact and fully recombined", "one recombined allele (about 0.6) fits best" and the core part of reading (B) rest on duplicate-inflated precision. This is the defect that settle_ctrl3 withdrew at 19:58.

**No junction-read test is possible.** At the Bap1 locus, mut1 has 782 reads, none of them non-proper, supplementary or soft-clipped. chr14 has 0 non-proper reads.

### 2. Phenotype of mut1 and mut2 (RP1, RP2)

Script: [phenotype_check.py](code/phenotype_check.py), with my own counts at the 17,175 lab peaks. Unlike the auditor's version:
- concentration strata come from libraries outside the ratio (p4 for 260810 ratios; the 260810 libraries for the p4 ratio);
- centering uses RING1B peaks with no adult H2AK119ub change, not peaks uncalled by the p1–p3 call;
- the locus set is the 5,190 RING1B peaks containing an adult H2AK119ub DiffBind gain summit (`mariner_hi-c/peaks/diffbind/K119ub_diffbind_results_summit_appended_ap.txt`).

Mean centered log₂ mut/ctrl at these peaks ([table](results/phenotype_ub_sites_verifier.tsv)):

| Contrast | Duplicates kept | Duplicates collapsed |
|---|---:|---:|
| p1 (mut1−ctrl1) | +0.388 | +0.320 |
| p2 (mut2−ctrl2) | +0.418 | +0.355 |
| p3 (mut3−ctrl3) | +0.231 | +0.250 |
| p4 (mut4−ctrl4) | +0.217 | +0.211 |
| ctrl–ctrl nulls (3) | −0.032 to +0.019 | −0.057 to −0.000 |
| mut2−mut1 | +0.008 | +0.009 |
| cross pairs (mut1/mut2 vs other 260810 controls, 4) | +0.388 to +0.410 | +0.309 to +0.374 |

Correlation with the held-out p4 genotype axis ([table](results/projection_p4_axis_verifier.tsv)), duplicates collapsed:
- controls −0.295, −0.328, −0.333;
- mut1 +0.360, mut2 +0.290, mut3 +0.205.

The auditor reported −0.26/−0.26/−0.22 and +0.29/+0.22/+0.11. My values are larger in magnitude, with the same order.

**Conclusion.** mut1 and mut2 carry the mutant RING1B response at least as strongly as mut3. That supports the lab labels and Cole's record.

### 3. Opus class effects by pairing (RP2)

Script: [opus_cross_pairs.py](code/opus_cross_pairs.py) ([table](results/opus_cross_pairs.tsv), [log](logs/opus_cross_pairs.log)). It uses Opus's share tables, as the auditor did; this is an arithmetic and sensitivity check, not an independent recount.

**Reproduced.** The auditor's per-pair values reproduce:
- scaled Hox −0.121, −0.567, −0.588, −0.095;
- ub-up +0.311, +0.527, +0.413, +0.338;
- ctrl–ctrl scaled Hox +0.370, +0.090, −0.280.

**Restricted to 260810 p1–p3, per the PI.**
- raw Hox −0.68 (pooled −0.66);
- scaled Hox −0.43 (pooled −0.34);
- ub-up +0.42 (pooled +0.40);
- ub-down −0.24 (pooled −0.20);
- raw H3K27me3-only −0.30 (pooled −0.31).

The pooled values are not distorted by mixing two genotype groups. The issue is heterogeneity between pairs that tracks R_quiet:
- R_quiet is 1.04, 0.91, 0.59 and 0.70 across p1–p4;
- its correlation across the four pairs is 0.86 with raw Hox, 0.94 with raw H3K27me3-only and −0.07 with scaled ub-up;
- compartment-matched domains-minus-quiet runs +0.23, −0.38, −1.16, −0.39 across p1–p4 (the auditor's table). The 260810-only mean is −0.44, against −0.42 pooled, with a range of 1.4 log₂ units.

**Scaled Hox across the nine mutant–control pairings in 260810.** These are 3 mutants × 3 controls, so the nine values are not independent tests; the same caveat applies to ub-up below.
- all nine are negative, from −0.12 to −0.87;
- mut1 and mut2 against ctrl1 or ctrl3 (leaving out the outlier ctrl2): −0.12, −0.21, −0.20, −0.29;
- the only ctrl–ctrl pairing without ctrl2 (ctrl1 vs ctrl3) is +0.09.

Calling scaled Hox "within the ctrl–ctrl null (±0.37)" uses ctrl2 both to explain away p2 and to widen the null. The accurate statement is: small and consistently negative in mut1/mut2, larger in mut3, with a null of n ≤ 3 that cannot judge it.

**ub-down, scaled.** Mutant pairings run from −0.04 to −0.49; ctrl–ctrl values are +0.19, +0.09 and −0.10. That is borderline, as the auditor said.

**ub-up, scaled.** All nine mutant pairings run from +0.31 to +0.53; ctrl–ctrl values run from −0.19 to +0.10. It is robust, and section 2 supports it independently.

### 4. Lab call and normalization (RP3)

**Lab files.** The 3rep result file has 789 up and 1,061 down at FDR < 0.05; the 4 v 4 file has 112 up and 42 down. Figure 7B's input (`adult_Ring1B_annotated.xlsx`, chrX/Y/M excluded) is the autosomal 3rep call: 16,884 rows, 784 up and 1,039 down. The Figure 7 README says 16,881 rows. Its PCA script uses `DBA_NORM_LIB`.

**Refits.** DESeq2 with `fitType="local"` on my counts ([refit_check.R](code/refit_check.R), [summary](results/refit_summary.tsv), [logs](logs/refit_check_libsizes.log)). Library totals are autosomal proper pairs with MAPQ ≥ 15, with or without duplicates to match the counts.

| Design | Counts | Library size: up / down | RLE: up / down |
|---|---|---:|---:|
| 3 v 3 labelled (lab design) | duplicates kept | 814 / 1,070 | **1,926 / 1,112** |
| 3 v 3 labelled | duplicates collapsed | **542 / 435** | 1,426 / 659 |
| all 8, ~prep + group, mut3+mut4 vs mut1+mut2 | duplicates kept | 22 / 4,631 | 66 / 128 |
| same | duplicates collapsed | 7 / 3,887 | **0 / 2** |
| 260810 only, mut3 vs mut1+mut2 | duplicates kept | 30 / 5,378 | 192 / 739 |
| same | duplicates collapsed | 6 / 2,758 | 4 / 421 |

**Comparison with the auditor.** The auditor reported:
- 3 v 3 with library-size factors: 781 / 1,007 from DiffBind fragment counts;
- 3 v 3 with RLE: 1,923 / 1,112;
- the eight-library mut contrast: 22 / 4,914 with library-size factors and 66 / 128 with RLE.

The library-size result depends on how library size is defined: with total mapped reads I get 699 / 849.

**Reading.**
- **Gain/loss balance.** The lab's "more RING1B lost than gained" requires both library-size factors and retained duplicates.
- **mut3+mut4 versus mut1+mut2.** Under RLE these two groups of mutants differ at:
  - 0 / 2 peaks across all eight libraries with duplicates collapsed;
  - 66 / 128 with duplicates kept;
  - 4 / 421 within 260810 only (mut3 versus mut1+mut2) with duplicates collapsed;
  - 192 / 739 within 260810 only with duplicates kept.

  Under library-size factors they differ at thousands of peaks, almost all losses. Most of the difference is therefore a global scale, though not all of it within 260810.
- **Neither count type is the truth.** Collapsing duplicates lowers power and can saturate strong peaks, while keeping them overstates precision unevenly.

**Verifier's own note, extending RP7.** The duplicate fractions (0.43–0.82, uneven between genotypes and pairs) make the precision problem of the lab call larger than "slightly overstated". Under library-size factors, the 1,850 calls with duplicates kept become 977 with duplicates collapsed and matching library totals.

### 5. Figure S2-type matrices (RP4)

- The symlinks `/data2/rs_256/genomewide_plots/Challana/Ring1B/Ring1B_{ctrl,mut}.bw` point to the 260430 index 9 and 10 rnorm tracks.
- The matrix header labels are `Ring1B_ctrl` and `Ring1B_mut`; the files date from May 27, 2026, before the 260810 libraries.

From those bigWigs at the BED regions, centre ±2 kb ([code](code/challana_bw_check.py), [log](logs/challana_bw_check.log)), log₂ mut/ctrl is:
- −0.438 at 1,632 H2AK119ub-down regions;
- +0.115 at 10,068 up regions;
- −0.118 at K27me3-down regions; +0.567 at K27me3-up regions.

These equal the auditor's matrix values.

**p4 on the share scale.** For comparison, Opus's share tables give p4 at Opus's ub-down class −0.505 raw and −0.086 after signal-fraction scaling ([opus_cross_pairs.tsv](results/opus_cross_pairs.tsv), row `labelled_p4`). The 1,632 matrix regions are not identical to Opus's ub-down class, so the two numbers are close in kind but not a like-for-like match.

**Why it matters.** The manuscript's Methods (line 499) cite S2C as evidence that scaling did not create the bidirectional changes.

### 6. KR windows (RP5)

**Recomputation.** [kr_recompute.py](code/kr_recompute.py) ([log](logs/kr_recompute.log)) starts from the auditor's window counts and Astra's library totals (`acquisition/results/counts_base.tsv`).
- Astra's `ring_d` reproduces (maximum difference 1.2 × 10⁻⁷).
- `flag_ring` is identical, with 21,670 flagged windows.
- Over 101,235 windows the between-pair correlations of per-pair log₂ ratios are 0.036–0.113, as the auditor reported.

**Depth.** [kr_depth.py](code/kr_depth.py) ([log](logs/kr_depth.log)):
- In windows with ≥ 10 pooled fragments, the median per library is 2–7 fragments, and 34% have a zero in at least one 260810 library.
- In flag_ring windows, the median per library is 1–6, and 40% have a zero.

**Simulation.** I simulated Poisson counts around a shared true ratio, taken as the pooled 3 v 3 ratio, at the observed depths (seed 1). It gives between-pair correlations of 0.14–0.22. That is an upper bound, because the pooled ratio contains its own noise. The observed 0.04–0.11 is lower.

**Reading.** Counting noise at this depth explains much of the low agreement. It may not explain all of it, and I cannot attribute the rest to depth or to pair-specific differences. "Noisy RING1B screen" is correct.

**Not rerun.** I did not recompute the DNA arm means: −17.10 original, −16.5 to −17.4 alternatives, −14.8 with H3K4me3 only. They come from the auditor's [log](../logs/windows_ring.log).

## Recomputed key numbers

| Key number (auditor) | Recomputed | Agrees |
|---|---|---|
| Lab 3 v 3: 789 / 1,061 of 17,175 | 789 / 1,061 from the lab file; Figure 7B 784 / 1,039 autosomal | yes |
| 3 v 3 RLE: 1,923 / 1,112 | 1,926 / 1,112 (independent counts) | yes |
| Deleted vs undeleted, all 8: 22 / 4,914 (library size), 66 / 128 (RLE) | 22 / 4,631 and 66 / 128; with duplicates collapsed, 7 / 3,887 and 0 / 2 | yes (direction); library-size count depends on library-size definition |
| Core: mut1+mut2 vs ctrl2+3+4, 0.64 (0.34–1.16), 17/334 vs 44/551 | identical with duplicates; 0.685 (0.21–1.96) collapsed | numbers yes; interpretation no |
| Ctrl1 vs ctrl2+3+4: 0.46 (0.21–0.95) | identical with duplicates; 0.444 (0.149–1.196) collapsed | numbers yes; "lowest control" no |
| Projection on p4 axis: ctrl −0.26/−0.26/−0.22; mut1 +0.29, mut2 +0.22, mut3 +0.11 | dup −0.29/−0.29/−0.25, +0.32/+0.24/+0.15; dedup −0.30/−0.33/−0.33, +0.36/+0.29/+0.21 | yes |
| RING1B at H2AK119ub-gain peaks: p1 +0.24, p2 +0.28, p3 +0.15, p4 +0.14 (nulls ±0.03) | dedup +0.32, +0.36, +0.25, +0.21 (nulls −0.06 to 0.00); different centering | yes |
| Opus scaled Hox: −0.34 / −0.34 by group; null max 0.37 | reproduced; excluding ctrl2, mut1/mut2 −0.12 to −0.29 vs one ctrl–ctrl value +0.09 | arithmetic yes; interpretation partly |
| ub-up scaled per pair: +0.31, +0.53, +0.41, +0.34 | reproduced; nine 260810 pairings +0.31 to +0.53 | yes |
| Challana p4 matrix at ub-down: −0.44 | −0.438 directly from the bigWigs | yes |

## Proposed corrections (for primary Opus)

1. **Auditor README §3 and RP1.** Replace the duplicate-retained core table with the collapsed one. State that the core counts cannot place any RING1B library, which agrees with the settle_ctrl3 withdrawal. Drop "one allele fits best", reading (B) and the request for genotypes, since the PI has answered. Keep the phenotype evidence, now with the independent counts above.
2. **Auditor README §4 and RP2, and any OPUS_REPORT restatement.**
   - Present RING1B class effects per pair, for the 260810 p1–p3 pairs, with p4 as a sensitivity (per the PI), and report R_quiet beside them.
   - Drop the deleted/undeleted group means.
   - Say that raw Hox, domain and compartment losses track signal fraction and are driven by mut3.
   - Say that scaled Hox is consistently small-negative but cannot be judged against an n ≤ 3 null.
   - Keep ub-up as the robust result.
3. **RP3 / lab call.** Report gains and losses under four settings: library-size factors or RLE, each with duplicates kept or collapsed. Note duplicate fractions of 0.43–0.82 by library. The "lost > gained" balance appears only under library-size factors with duplicates kept.
4. **RP4.** Keep the auditor's question about the submitted S2A/S2C. Add that the only matrices found use 260430, which the PI asked to ignore.
5. **RP5.** Add the depth (1–7 fragments per library per window) as the main reason for the noise, without claiming it is the only one.

## Limitations

- I did not rerun Astra's DNA analyses (RP6) or the compartment-matched contrast. The per-pair compartment values come from the auditor's table.
- RLE and library-size factors both assume something about per-nucleus totals; neither is a per-nucleus scale.
- My library-size definition (autosomal proper pairs, MAPQ ≥ 15) differs from DiffBind's, so the library-size call counts differ by a few percent from the lab's.
- Section 3 uses Opus's share tables, not new counts.

## Reproduce

```bash
cd /data2/codex/research/reviews/opus_audit/ring1b_propagation/verify
P=/data2/codex/work/environments/astra/bin/python; S=/data2/codex/work/scratch/opus_audit/ring1b_propagation_verify
bash code/run_counts.sh                       # pysam recount, 8 BAMs (~3 min, 4 jobs)
$P code/phenotype_check.py                    # core retention, phenotype tests, count matrices
$P code/dedup_libsizes.py                     # library totals with and without duplicates
# refits: see logs/refit_check.log and logs/refit_check_libsizes.log for the exact commands (lib_all / lib_dedup dirs)
$P code/assemble_refits.py; $P code/opus_cross_pairs.py; $P code/challana_bw_check.py; $P code/kr_depth.py; $P code/kr_recompute.py
```

The first refit run ([log](logs/refit_check.log)) used total mapped reads as the library size for both count types. That is wrong for the collapsed counts: they gave 11 / 25, an artifact of duplicate fractions that differ between libraries. Only its RLE rows and its duplicates-kept library-size rows (the "lib_mapped_reads" sensitivity) are used above.
