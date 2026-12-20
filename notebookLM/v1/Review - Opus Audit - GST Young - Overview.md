# Review - Opus Audit - GST Young - Overview

Source file: research/reviews/opus_audit/gst_young/README.md
# Audit unit gst_young: is there really no GST-MeCP2 change in young Bap1 mutants?

Delegate of primary Opus. Work 19:32–20:45 UTC, December 19, 2026. Scope: W3-03 in the [coverage matrix](../coverage_matrix/README.md). I wrote only in this folder and in `work/scratch/opus_audit/gst_young/`.

## Bottom line

**Most of the claim survives.** Compare the same regions with identical settings. The dominant adult phenotype is increased GST-MeCP2 signal at about 6,400 sites. At P13 (5 v 5) the effect at those sites is −0.0004 log2 (95% replicate interval −0.155 to +0.154). The adult 250917 run (5 v 5) gives +1.60, so P13 shows at most about 10% of the adult effect, or about 13% after correcting for background.

P13 calls nothing on any region set. Its noise matches the adult 5 v 5 (edgeR common dispersion 0.0585 against 0.0582), yet all 20 sampled adult 5 v 5 subsets (of 441) made at least 5,139 calls.

The primary direct test is adult 250917 against P13, an age-by-genotype interaction with 5 v 5 in each: 4,516 adult regions at FDR < 0.05 (4,341 under TMM). A separate contrast within one sequencing run supports it: the adult pair against P12, both in run 260404, gives 1,745 regions under library size and 242 under TMM. This contrast is 1 v 1 on the adult side and borrows its dispersion from the other groups. All young mutant libraries carry the Bap1 deletion.

**Four qualifications.**
1. **"No changes" should be stated as a bound, not an absence.** P13 is at most about 10–14% of the adult effect at adult-up sites. Separately, pooling all 14 young libraries with a run term finds 38–66 sites with lower GST signal at FDR < 0.05 and one with higher signal. This is exploratory.
   - Each young run shows the decreases on its own: 47 of 48 are negative in P13 and in P12, each fitted separately.
   - Within adult regions they are about 5-fold enriched at adult-decrease calls (7 of 33 against 1,749 of 36,346; OR 5.3, p = 0.0009).
   - They are high-abundance sites (median 94th percentile). Their TSS overlap (11 of 48) is explained by that abundance: 19.5% in abundance-matched regions.
2. **P12 is underpowered and behaves differently.** P12 (2 v 2) calls 45–210 regions on the adult regions, nearly all decreases, and 0–123 on the union, depending on method. P12 mutants have lower enrichment at unchanged peaks (3.4× against 4.0× in controls). Its peak-relative "+20%" at adult-up sites is biased upward by that difference and is not resolved (interval −0.06 to +0.64 log2).
3. **The archived call counts (0 against 8,248) are not like-for-like.** The young runs used 401 bp summit windows over 93–165k regions; the adult run used full peaks over 36k regions. On the P13 windows, the adult 7 v 7 makes only 984 calls.
4. **The adult count rises with a run term.** Adding a sequencing-run term raises it from 8,195 to 10,041 (+23%). The signs are unchanged.

Overall severity: **minor (wording)**. The adult count change is **major by the >20% rule**, but its interpretation is unchanged.

## Claim

[Methylation-Paper.md](../../../../repos/astra-sources/research/Methylation-Paper.md) Result 1: "Bap1 loss results in increased GST-MeCP2 binding in mature neurons, with no changes in binding in young neurons." The supporting notes read "P12 – no DMRs, no apparent clustering in PCA" and "Adult – thousands of DMRs".

## Inputs (read-only)

| Item | Source |
|---|---|
| Sample sheets | `/data2/rs_256/workdir/DPA/samplesheets/MeCP2_{P12_DiffBind_260528, DiffBind_P12and13_260608, adult_Fall2025}.csv`; P13 run sheet `DPA/MeCP2/MeCP2_P13/MeCP2_DiffBind_260323_FILTERED_USED.csv` |
| Lab results | `DPA/MeCP2/{MeCP2_P12_260528, MeCP2_P13, 260806_MeCP2_adult_filtered_final}/*_diffbind_results.txt`; saved DiffBind objects for P12 and P13 |
| Lab scripts | `DPA/diffbind_plotunsig.R` (P12; summits=200), `DPA/diffbind_summits_false.R` (adult; summits=FALSE, minMembers=3) |
| Fragments | `/data2/codex/work/retained/noncg/fragments/<track>.h5`: proper autosomal pairs of all 30 GST BAMs in `/data2/rs_256/workdir/aligned.aug10/sorted/` (Astra's noncg store) |
| Library sizes | `research/reviews/opus_audit/gst_scale/results/lib_table.tsv` (`diffbind_libsize` = MAPQ≥15 records/2, validated by gst_scale against the DiffBind Conc columns) |

There are 30 libraries:
- P12: run 260404, 2 v 2.
- P13: run 260226, 5 v 5.
- Adult: run 250724 (P90), 2 v 2; run 250917, 5 v 5; and run 260404, 1 v 1. The 260404 adult pair (index_21/22) was sequenced with the P12 libraries and is not in the 7 v 7.

[library_table.tsv](results/library_table.tsv) · [library_qc.tsv](results/library_qc.tsv).

## What I checked and found

### 0. Lab run settings (saved objects; [log](logs/inspect_rds.log))

The P12 and P13 runs both use DESeq2 with full-library-size normalization (`norm.method "lib"`, `lib.method "full"`), MAPQ ≥ 15, summits = 200 (401 bp windows), minOverlap 2 and design `~Condition`. P12 has 164,974 sites (minimum FDR 0.99993) and P13 has 93,156 (minimum FDR 0.383).

The adult run comes from `diffbind_summits_false.R`: full peaks (median width 1,547 bp), 36,804 sites, condition-only design, 8,248 calls (6,483 up, 1,765 down).

No GST comparison behind Result 1 uses rnorm tracks. All three runs count BAMs. Young rnorm tracks exist in `/media/rs_256/normalization/`, but the young-versus-adult scripts I found read DiffBind tables, not tracks: §77 in early-modality and biomodal, and §93 in timecourse. §75 track consumers belong to gst_scale.

### 1. Calibration ([de_runs.R](code/de_runs.R), [de_lib.R](code/de_lib.R), [calls table](results/summary_calls.tsv))

DiffBind-equivalent DESeq2 settings: size factors = full library size / mean; `fitType="local"`; Wald test; default `results()`; padj NA set to 1.

These settings were read from the DiffBind source ([diffbind_source_check.R](code/diffbind_source_check.R), [log](logs/diffbind_source_check.log)).

On the lab's adult regions, the 14 adult libraries give 8,195 calls (6,349 up, 1,846 down). The lab archive has 8,175 autosomal calls (6,418 up, 1,757 down). The two sets share 8,094 calls (99.0% of the lab's), and every shared sign agrees ([run_term.tsv](results/run_term.tsv)). P13 and P12 give 0 calls on their own windows, as in the lab runs.

### 2. All designs on all region sets, identical settings

Calls at FDR < 0.05 (up/down), DiffBind-equivalent DESeq2. edgeR QL with library size or TMM gives the same pattern for the adult and P13 designs ([summary log](logs/summary.log)). P12 is the exception:

| P12, 2 v 2 | Adult regions (up/down) | Union (up/down) |
|---|---|---|
| DESeq2 | 45 (0/45) | 0 |
| edgeR QL, library size | 210 (5/205) | 118 (4/114) |
| edgeR QL, TMM | 109 (11/98) | 123 (8/115) |

P12 is 0 on its own windows under all three methods.

| Design | Adult full peaks (36,413) | P13 windows (91,074) | P12 windows (161,428) | Union (237,715) |
|---|---|---|---|---|
| Adult 7 v 7 (lab design) | 8,195 (6,349/1,846) | 984 | 1,929 | 8,413 |
| Adult 7 v 7 + run term | 10,041 (7,569/2,472) | 1,189 | 2,295 | 10,228 |
| Adult 250917 alone, 5 v 5 | 8,314 (7,401/913) | 663 | 1,363 | 7,606 |
| Adult 250724 alone, 2 v 2 | 4,321 (2,902/1,419) | 200 | 518 | 4,264 |
| **P13, 5 v 5** | **0** | **0** | **0** | **0** |
| **P12, 2 v 2** | 45 (0/45) | 0 | 0 | 0 |
| Young 7 v 7 + run term (P13 + P12) | 57 (0/57) | 40 (0/40) | 11 (0/11) | 48 (1/47) |

- **Noise does not explain the P13 null.** On the adult regions, edgeR common dispersion is 0.0585 for P13 against 0.0582 for adult 250917 (5 v 5 each). On its own weak windows P13 is noisier (0.144). A dispersion estimated from 2 v 2 (P12 0.0146) is too imprecise to use as evidence.
- **Region geometry matters about tenfold.** On the young runs' 401 bp windows, the adult 7 v 7 makes 984 calls on P13 windows and 1,929 on P12 windows, against 8,195 on full peaks. The archived comparison of 0 young calls against thousands in adults therefore mixes biology with run design.

### 3. Power at the young designs' sample sizes ([power.R](code/power.R), [power_adult.tsv](results/power_adult.tsv), [log](logs/power_adult.log))

Lab pipeline on adult regions, random genotype-balanced adult subsets (seed 20261219):

| Adult subset | n | Median calls | 10th percentile | Minimum | Fraction with 0 calls |
|---|---:|---:|---:|---:|---:|
| 5 v 5 from the 7 v 7 | 20 of 441 | 6,978 | 5,427 | 5,139 | 0 |
| 2 v 2 within run 250917 | 100 of 100 | 2,995 | 2,134 | 1,393 | 0 |
| 2 v 2 across runs | 20 of 441 | 2,478 | 430 | 111 | 0 |

With adult noise and adult effect sizes:
- a 5 v 5 would give at least 5,000 calls (all 20 sampled subsets), against 0 at P13;
- a 2 v 2 would give at least about 100, against 0 increases at P12 (45 decreases on adult regions).

P13 dispersion equals adult dispersion on these regions, so adult subsets are a fair power reference for P13.

### 4. Young effects at adult-changed sites, without winner's curse ([effects.py](code/effects.py), [effects_aggregate.tsv](results/effects_aggregate.tsv), [log](logs/effects.log))

Each library's aggregate log2 share at a site set is computed on two scales:
- **lib:** fragments in the set divided by autosomal q15 fragments (the DiffBind scale);
- **rel:** fragments in the set divided by fragments in unchanged adult peaks (lab FDR > 0.5; 17,640 regions).

The effect is the mean in mutants minus the mean in controls, within a run. Intervals: Welch across replicates, exact relabelling within run, and a chromosome jackknife (genomic only).

Adult-up sites (lab calls, 6,418 regions):

| Run | Role | lib effect (95% interval) | rel effect (95% interval) |
|---|---|---|---|
| a250917, 5 v 5 | in selection | +1.601 (+1.104, +2.099) | +1.505 (+0.999, +2.011) |
| a250724, 2 v 2 | in selection | +1.539 | +1.763 |
| **a260404, 1 v 1** | **held out, same run as P12** | **+2.023** | **+1.463** |
| **P13, 5 v 5** | young | **−0.0004 (−0.155, +0.154); relabel p = 1.0** | +0.048 (−0.112, +0.207) |
| **P12, 2 v 2** | young | +0.065 (−0.307, +0.438) | +0.291 (−0.060, +0.641) |

- **Held-out selection gives the same picture.** Sites selected on run 250917 alone (7,401 up) give adult held-out effects of +1.17 (250724) and +1.87 (260404). The young effects are P13 −0.008 (−0.174, +0.157) and P12 +0.050 (lib scale).
- **Per-site slopes.** Regressing each run's per-site log2 ratio on the 7 v 7 per-site ratio at the 8,175 lab calls, the regression dilution is shared. The slopes are 0.806 for the held-out adult pair, 0.041 for P13 and 0.111 for P12. Young/adult ratios: P13 0.051 (jackknife 0.033–0.069), P12 0.138 (0.124–0.153). These jackknife intervals reflect site sampling only.
- **Sign agreement at adult-up sites.** P13 is positive at 51.1% of sites, against 46.8% at unchanged peaks matched on adult control abundance. P12 is positive at 59.0%, against 29.5%: P12 mutants are lower at unchanged peaks, consistent with their lower FRiP. The held-out adult pair is positive at 99.97%.
- **The P12 rel scale is biased upward.** In P12 the unchanged peaks are more enriched than the adult-up sites (4.0× against 2.35× in controls). Lower overall enrichment in P12 mutants therefore lowers the denominator more than the numerator and produces a positive rel effect by itself. The P12 rel +0.29 should not be read as about 20% of the adult effect.
- **Background bound** ([enrich.py](code/enrich.py), [background_bound.tsv](results/background_bound.tsv)). Adult-up sites are enriched 2.46× over the genome average in P13 controls and 2.35× in P12 controls, against 3.47× in 250917 controls. So the young libraries do carry GST signal at these sites. Assuming the background is unchanged by genotype, the P13 replicate upper bound corresponds to a specific-signal change of at most +0.25 log2, against +1.95 in adult 250917, about 13%.
- **Adult-down sites (1,757 regions)** show a small young effect in the adult direction. P13 lib is −0.112 (−0.259, +0.036); P13 rel is −0.064 (−0.123, −0.005; relabel p = 0.048). The adult 250917 effect is −0.78 rel, so P13 is about 8% of it.
- **Library-level interaction** ([interaction_aggregate.tsv](results/interaction_aggregate.tsv)). At adult-up sites, adult 250917 minus P13 is +1.60 (+1.10, +2.10). The mean of the two adult runs minus the mean of the two young runs is +1.54 (+0.75, +2.32).

### 5. Direct age-by-genotype test per site ([interaction.R](code/interaction.R), [interaction_adult.tsv](results/interaction_adult.tsv))

Model: all 30 libraries, edgeR QL, `~0 + group + group:genotype`, where group is run × age (5 levels).

| Contrast | lib: n FDR<0.05 (pos/neg) | TMM |
|---|---|---|
| Young mean genotype effect, (P13 + P12)/2 | 0 | 0 |
| Adult mean minus young mean | 6,282 (5,948/334) | 5,662 (4,598/1,064) |
| a250917 minus P13 (5 v 5 each) | 4,516 (4,300/216) | 4,341 |
| **a260404 minus P12 (same sequencing run)** | **1,745 (1,744/1)** | **242 (235/7)** |

**The primary direct test is a250917 minus P13** (5 v 5 each), stable across normalizations. The same-run contrast removes the confound between age and run, but it is less robust: 1,745 sites under library size against 242 under TMM. Its adult side is a single pair that differs in FRiP (0.116 against 0.216 in adult regions) and in enrichment at unchanged peaks (4.4× against 6.5×), and its dispersion is borrowed from the other groups. Use it as support that run does not explain the difference, not as the primary estimate.

### 6. The few young changes ([young_calls.py](code/young_calls.py), [young_pooled_calls.tsv](results/young_pooled_calls.tsv), [overlap](results/young_pooled_overlap.tsv))

On the union, DESeq2 with a run term over P13 + P12 calls 48 sites: 47 down and 1 up.
- **Both young runs agree.** 47 of 48 sites have negative log2 fold changes in P13 and also in P12, each fitted separately. The median change is about −1 log2.
- **Enrichment at adult-down calls** ([young_calls_bg.py](code/young_calls_bg.py), [young_pooled_background.tsv](results/young_pooled_background.tsv), [log](logs/young_calls_bg.log)).
  - Within union regions that overlap an adult region: 7 of 33 against 1,749 of 36,346 (OR 5.3, Fisher p = 0.0009). Against regions matched on young baseMean decile, the background rate is 4.5% and the call rate is 21%.
  - My first figure (7 of 48 against 1,749 of 237,667, OR 23) used all union regions as background. Most of those are weak young windows that cannot be adult calls, so it overstated the enrichment and is withdrawn.
  - The adult direction is also negative at 36 of 48 (250917) and 44 of 48 (250724).
- **These are high-abundance sites.** Median young baseMean is 28, against 8 for all tested regions (94th percentile).
- **TSS overlap is explained by abundance.** 11 of 48 contain a GENCODE TSS (Per1, Capn15, Cnot11, Hdlbp, Crebl2 and others), against 5.3% of all tested regions but 19.5% after matching on abundance.
- **Examples:** two regions near chr5:99.53–99.56 Mb, Hbp1, Tjp1, Kdr and Aldh1b1. None lies in the Cre-artifact windows.

These are exploratory: one pooled test, with modest support at 7 v 7. Under TMM normalization 37 of the 38 calls are decreases, so a global library-scale shift is an unlikely explanation for all of them. Several alternatives remain open:
- open-chromatin background at strong sites;
- tissue state at collection;
- a reduction in recombinant GST-MeCP2 binding.

The assay cannot distinguish these.

### 7. Genotype of the young libraries ([qc.py](code/qc.py), [bap1_retention.tsv](results/bap1_retention.tsv))

Method of [settle_ctrl3](../settle_ctrl3/README.md): MAPQ ≥ 30 fragment midpoints in the floxed Bap1 exon 6–12 core against 2 × 10 kb flanks, relative to pooled GST controls.

| Group | Retention range | Upper 95% bound |
|---|---|---|
| Young mutants | 0.11–0.27 (P13 0.11–0.27; P12 0.17, 0.25) | ≤ 0.55 |
| Young controls | 0.77–1.27 | — |
| Adult mutants | 0.00–0.29 | — |

Every labelled young mutant carries the deletion at adult-like levels, so undeleted mutants do not explain the young null. Two adult 250724 controls sit at 0.59–0.65 (intervals 0.27–1.17); these are not resolved.

### 8. Other observations

- **Adult run term** ([run_term.tsv](results/run_term.tsv)). `~ run + genotype` gives 10,041 calls and retains 8,161 of the 8,175 lab calls (99.8%). Per-site log2 fold changes from 250917 alone and 250724 alone correlate at r = 0.80 over all regions and 0.91 over the lab calls. 94.2% of 250917-only calls keep their sign in 250724.
- **PCA** ([pca.py](code/pca.py), [pca_variance.tsv](results/pca_variance.tsv)). Over all 30 libraries, PC1 (80% of variance on adult regions) separates age. PC2 separates adult genotypes (r = 0.73) but not young ones. Within P13, genotype does not align with any of PC1–PC3 (|r| ≤ 0.57). The three P13 controls with about 200k SEACR peaks do not form a cluster, so there is no evidence of a hidden P13 batch. Within P12, PC1 aligns with genotype (r = 0.96), but with 2 v 2 one in three random splits would do so. The manuscript's "no apparent clustering in PCA" for P12 should not carry weight either way.
- **Lab-down calls (for gst_runs / gst_scale).** On the library-size scale they replicate weakly in the held-out 260404 pair: −0.11, against −0.68 (250917) and −1.48 (250724). On the peak-relative scale the held-out pair gives −0.67. The 250724 controls are unusually enriched at these sites: 20.7× genome average, against 9.3× for 250917 and 8.7× for 260404 controls ([enrichment.tsv](results/enrichment.tsv)).
- **FRiP.** Fraction of fragments in adult regions: young libraries 0.075–0.093; adult controls 0.093–0.240; adult mutants 0.137–0.217 ([library_qc.tsv](results/library_qc.tsv)). Part of the adult "up" signal is a library-wide enrichment difference. Under TMM the adult call counts stay in the thousands, so it is not only that. This is gst_scale's question.

## Limitations

- These are the lab's own region sets; I did no new peak calling. The union is dominated numerically by young 401 bp windows.
- Counts are fragment overlaps at MAPQ ≥ 15 with duplicates kept, as DiffBind does. P13 libraries have 23–30% duplicates. The q30u matrices were written but not analysed.
- P12 is 2 v 2. Its intervals (Welch df ≈ 1.5) are wide and relabelling can give only p ≥ 1/3. The held-out adult 260404 pair is 1 v 1. The chromosome jackknife covers genomic sampling, not biological variation.
- Ages are confounded with sequencing run, except in the 260404 contrast. Young and adult cohorts are different animals.
- The background correction assumes genome-average background, unchanged by genotype.
- The pooled-young decreases (§6) come from one exploratory test.

## Proposed corrections (for primary Opus to register)

1. **Result 1 wording (minor).** Replace "no changes in binding in young neurons" with: "No genotype difference was detected at P12 (2 v 2) or P13 (5 v 5). At the ~6,400 sites where GST-MeCP2 signal rises in adult mutants, the P13 effect is at most ~10% of the adult effect (−0.0004 log2; 95% interval −0.155 to +0.154 vs +1.60 in a 5 v 5 adult run)." Optionally add: "Pooling both young runs, a few dozen sites show reduced signal, about 5-fold enriched at adult-decrease sites (exploratory)." Base the young/adult contrast on a direct interaction, not on 0 against 8,248 calls. The primary test is adult 250917 against P13 (4,516 sites at FDR < 0.05 with library size, 4,341 with TMM). The same-run 260404 contrast (1,745 or 242) is support only.
2. **Comparison of call counts (minor).** State that the young and adult DiffBind runs differ in region geometry (401 bp summit windows against full peaks), number of regions (93–165k against 36k) and sample size. On common regions with identical settings, P13 gives 0 calls and adult 5 v 5 gives 8,314.
3. **Adult call count (major by the >20% rule; interpretation unchanged).** Include a run term (250724 against 250917). The count becomes 10,041 (7,569 up, 2,472 down) instead of 8,248, and 99.8% of the lab calls are retained.
4. **Register entries:**
   - (a) *Young GST null*: tested, survives with bounds (P13 ≤ 10–14% of adult at adult-up sites; P12 ≤ 22% on the lib scale, unresolved; P12 rel is biased upward).
   - (b) *Pooled-young decreases*: exploratory, 48 sites (47 down); within adult regions about 5-fold enriched at adult-down calls (7 of 33 against 1,749 of 36,346); high-abundance sites; TSS overlap explained by abundance.
   - (c) *Genotype of young GST mutants*: confirmed by the floxed-core check.

## Rerun

```bash
cd /data2/codex/research/reviews/opus_audit/gst_young
PY=/data2/codex/work/environments/astra/bin/python; R=/home/ubuntu/miniconda3/envs/R_env
$PY code/count.py            # fragment counts on 4 region sets + Bap1 core (about 4 min)
$PY code/qc.py               # FRiP, duplicates, retention; writes tsv.gz for R
for s in adult union p13 p12; do conda run --prefix $R Rscript code/de_runs.R $s; done   # about 1 h in total
conda run --prefix $R Rscript code/interaction.R adult
conda run --prefix $R Rscript code/power.R adult 20 20 20261219   # about 40 min
$PY code/effects.py; $PY code/enrich.py; $PY code/run_term.py; $PY code/pca.py; $PY code/young_calls.py; $PY code/young_calls_bg.py; $PY code/summary.py
conda run --prefix $R Rscript code/diffbind_source_check.R   # DiffBind's internal DESeq2 calls (settings reference)
conda run --prefix $R Rscript code/inspect_rds.R             # lab P12/P13 saved-object settings
```

Software: R 4.4.2, DESeq2 1.46.0, edgeR 4.4.0, limma 3.62.1, DiffBind 3.16.0 (lab `R_env`, unmodified); Python 3.12 in `work/environments/astra`. Every log under `logs/` begins with `START <UTC> cmd:` and ends with `EXIT <code> <UTC>`. Count matrices and per-site tables (regenerable) are in `/data2/codex/work/scratch/opus_audit/gst_young/`.
