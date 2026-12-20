# Review - Opus Audit - GST Runs - Overview

Source file: research/reviews/opus_audit/gst_runs/README.md
# MeCP2-GST run identity, Feb versus Aug adult tables, and age contrasts (W3-08)

Delegate unit of the Opus closing audit, run 19:38–20:50 UTC, December 19, 2026.

**Summary.** (1) The "February" and "August" adult GST tables are **not two experiments**: both test the same 14 libraries (250724 P90 2 v 2 and 250917 adult 5 v 5) with the same peak files and full-library-size normalization. They differ only in region definition (401-bp summit windows against full merged peaks) and an August count filter (mean normalized count ≥ 16). No call changes sign between them. (2) Astra's corrected §74 numbers (OR 1.79 / 1.96 / 2.36 / 2.13) reproduce exactly and are not in error. On the August region definition the same associations are 1.39 / 1.56 / 1.82 / 1.89: direction robust to region definition and count filter, magnitude about a fifth smaller, mostly because the filter drops low-count genes from the comparison group. (3) In the age contrasts, age is aliased with sequencing run except inside run 260404 (one adult, two P12 libraries per genotype). On samples disjoint from the selection, the adult-higher direction replicates within that run with slope 0.92 (ctrl) and 0.99 (mut), far outside a within-run single-library null. The age effect *size*, the call counts 13,752 and 33,763, and the young-higher calls are not separable from run. The two adult runs differ from each other by 6,958 (ctrl) and 1,033 (mut) calls. (4) Incidental: the S48mut1 BAM (250724_index_42) on disk lacks the proper-pair filter recorded in the headers of the other 29 GST BAMs.

All checks come after the outcomes they check were seen. Lab and Astra files were only read; all code, logs and tables are in this folder, large intermediates in `work/scratch/opus_audit/gst_runs/`.

## Claims checked

- The lab's Biomodal sections 11–86 and Astra's GST review ([reviews/final/gst.md](../../final/gst.md), [audit_methylation](../../audit_methylation/README.md)) use the February adult table `repos/mariner_hi-c/peaks/mecp2/MeCP2_annotated.txt` (202,650 rows, 8,886 calls). A newer August table exists (`/data2/rs_256/workdir/DPA/MeCP2/260806_MeCP2_adult_filtered_final`, 36,804 rows, 8,248 calls). Do the two runs agree, and do the corrected §74 associations (OR 1.79 / 1.96 / 2.36) survive the newer run?
- Methylation-Paper.md Result 1: "P12 vs adult mut – adult is more; P12 vs adult ctrl – adult is more", from `DPA/MeCP2/MeCP2_{ctrl,mut}_adultvsyoung` (13,752 and 33,763 calls). How far is age confounded with sequencing run?

Out of scope (sibling units): the young-neuron "no change" claim and power (`gst_young`), section 75 and the percentile scale (`gst_scale`).

## Part 0. Which libraries and regions each table uses

All checks are from data, not from file names. [identity.py](code/identity.py) · [log](logs/identity.log) · [column assignments](results/identity_columns.tsv) · [Feb candidates](results/feb_candidates.tsv) · [consensus rebuild](code/consensus_check.py), [log](logs/consensus_check.log) · [Aug filter](code/aug_regions_filter.py), [log](logs/aug_regions_filter.log), [count floor](logs/aug_count_floor.log).

Method: read pairs (proper pairs, MAPQ ≥ 15, primary) were counted with pysam in 2,000 random autosomal regions from each of the four tables, in all 30 GST-MeCP2 BAMs on EC2 ([count_regions.py](code/count_regions.py); first attempt failed on a multiprocessing semaphore in the sandbox, [log](logs/count_regions_attempt1_failed.log); rerun as three shards). A table column comes from BAM *b* when log2(normalized / raw) is constant across regions.

| Table | Libraries (verified) | Regions | Normalization |
|---|---|---|---|
| **Feb** `MeCP2_annotated.txt` | the same 14 as Aug: 250724 P90 ctrl1/2, mut1/2 (S47–S50) + 250917 adult ctrl1–5, mut1–5 (S1–S10). No per-sample columns; inferred by rebuilding Conc_mut − Conc_ctrl from raw counts: r = 0.9995, mean abs error 0.024 log2, Conc offset −0.0002 for the 14-library set, against r 0.84–0.98 and mean absolute error 0.089–0.53 log2 for 5v5, 2v2, 6v6 or 8v8 sets (the 8v8 and 6v6 sets also need 260404 libraries sequenced after February 9) | DiffBind default consensus of the current MACS2-broad peak files (union merge, ≥ 2 of 14 samples: 210,147 regions; **all 202,650 Feb window centres fall inside it**), re-centred on summits (`summits=TRUE`, ±200 bp) and re-merged (widths 401–800 bp) | full library size (normalized/raw × mapped reads constant, CV < 1%) |
| **Aug** `260806_..._filtered_final` | same 14 (each count column matches one BAM, SD of log ratio 0.007–0.014; S48mut1 0.136, still unique; see the S48mut1 note below) | **36,750 of 36,804 regions are exact regions of the same default consensus** (DiffBind keeps BED starts unconverted), full width (`summits=FALSE`, median 1,547 bp), **consistent with a filter at mean normalized count ≥ 16 across the 14 libraries** (hard floor in the kept regions: minimum row mean 16.00, minimum row sum 224 = 16 × 14). That keeps 17.5% of the consensus regions: wider, supported by more samples (median 8 of 14 vs 2) | full library size |
| **Age ctrl / mut** `MeCP2_{ctrl,mut}_adultvsyoung` | adult: 250724 P90 ×2, 250917 adult ×5, **adult_ctrl6 = 260404_index_21, adult_mut6 = 260404_index_22**; young: 260226 P13 ×5, 260404 P12 ×2 (index 17/19 ctrl, 18/20 mut). Every column maps uniquely (SD ≤ 0.16) | 401-bp summit windows (`diffbind.R`), 397,170 (ctrl) and 395,715 (mut) | full library size; raw counts recover exactly from the export ([age_raw_counts.py](code/age_raw_counts.py), max deviation from integer 6 × 10⁻¹²; the first attempt with idxstats library sizes was not integral, [log](logs/age_raw_counts_attempt1_failed.log)) |

So the two adult tables test **the same 14 libraries with the same normalization and the same peak files**. They differ in region geometry (401-bp summit windows versus full merged peaks) and in the Aug count filter, which removes 82.5% of the consensus regions. The kept regions all have mean normalized count ≥ 16, which is consistent with a count filter at 16; I did not show that every dropped region falls below it, and no script or log on disk records the rule. In what follows "run" for Feb/Aug means these two DiffBind runs on the same libraries, not two sequencing runs. Fold is mutant minus control in both (sign of Fold equals sign of Conc_mut − Conc_ctrl at every call). The 260404 libraries are about twice as deep (36–47 M mapped reads against 15–26 M), which explains their larger peak files ([libsizes](results/bam_libsizes.tsv)).

**S48mut1 BAM.** Library 250724_index_42 (S48mut1, P90 mutant 1) tracks its BAM more loosely than the others in both tables that use it (SD of log ratio 0.14 and 0.16; all other columns ≤ 0.04 except P13_ctrl2 at 0.11; every second-best match ≥ 0.45). Its BAM header ([log](logs/s48_bam_check.log)) shows bowtie2 → `samtools view -bS` → sort, without the `samtools view -bh -f 3 -F 4 -F 8` proper-pair filter that the headers of the other 29 GST BAMs record ([header check](logs/bam_pairfilter_headers.log)); the file was rewritten June 17, 2026 and is 1.68 GB against about 0.7 GB. It holds 37.0 M records, 15.79 M mapped, of which 13.88 M are properly paired, 1.41 M singletons; index_44 holds only proper pairs. Its DiffBind library size equals the 15.79 M mapped reads, so improperly paired reads enter both the counts and the scale. Refitting the Aug genotype contrast without it ([aug_s48_sensitivity.R](code/aug_s48_sensitivity.R), [log](logs/aug_s48_sensitivity.log); the first attempt failed an integrality check, [log](logs/aug_s48_sensitivity_attempt1_failed.log)) first reproduces all 8,248 calls exactly from the exported counts, then gives 7,366 calls (5,794 up, 1,572 down), retaining 7,201 of 8,248 with the same sign and reversing none; an 11% loss is about what one fewer replicate costs, but I did not drop other libraries for comparison. Open question for the lab: which BAM version entered each table.

## Part 1. Call overlap and sign concordance, Feb versus Aug

[compare_runs.py](code/compare_runs.py) · [log](logs/compare_runs.log) (first attempt failed on a column name, [log](logs/compare_runs_attempt1_failed.log)) · [states](results/run_overlap_states.tsv) · [concordance](results/run_sign_concordance.tsv) · [Feb calls outside Aug](results/feb_calls_by_aug_status.tsv) · [per Aug region](results/aug_regions_feb_status.tsv.gz). Autosomes; the Math1-Cre blacklist changes no figure by more than 1%.

| Calls in one run | n | not tested in the other | tested, not called | called, same sign | called, opposite sign |
|---|---:|---:|---:|---:|---:|
| Feb up (windows) | 7,571 | 2,665 (35.2%) | 97 | 4,809 | 0 |
| Feb down (windows) | 1,195 | 406 (34.0%) | 63 | 726 | 0 |
| Aug up (regions) | 6,418 | 10 | 1,605 (25.0%) | 4,803 | 0 |
| Aug down (regions) | 1,757 | 3 | 1,028 (58.5%) | 726 | 0 |

- **No call changes sign.** Among 36,376 jointly tested Aug regions, the sign of Aug Fold agrees with the Feb window of lowest FDR in 86.6% (Pearson 0.956, Spearman 0.904, slope 0.91); among 8,323 regions called in either run, 99.83%; among 5,529 called in both, 100%. No Aug call overlaps Feb windows called in both directions.
- **The disagreement is about which regions are tested.** 3,071 of 8,766 autosomal Feb calls (35%) lie in consensus regions that the Aug count filter removed. These are lower-signal regions (median Conc 2.9–3.0 against 4.0–4.2 log2) but still strongly called (median FDR 0.004 for up calls); 57% of the untested up calls are distal intergenic. Conversely, Aug calls 2,633 regions (1,605 up, 1,028 down) where no Feb window reaches FDR 0.05. Part of this is multiple testing: re-applying BH to the Feb p-values of only the Feb windows inside Aug regions raises the Aug-up regions with a Feb call from 4,802 to 5,402 of 6,407 and the Aug-down regions from 726 to 1,074 of 1,754 ([feb_bh_in_aug.py](code/feb_bh_in_aug.py), [log](logs/feb_bh_in_aug.log)). The remaining Aug-only calls (about 1,000 up, 680 down) are presumably wider regions with more reads; I did not test that.
- **The direction ratio is run-dependent.** Feb: 7,686 up / 1,200 down (6.4 : 1, the "6.4:1 skew toward gains" in `biomodal/downstream/docs/figures/FIGURE_INDEX.md`). Aug: 6,483 / 1,765 (3.7 : 1). Down calls are 13.5% of Feb calls and 21.4% of Aug calls. The predominance of gains holds in both.

## Part 2. Corrected §74 summaries on the August run

[handoff_param.R](code/handoff_param.R) is a copy of [correct_gene_handoff.R](../../audit_methylation/correct_gene_handoff.R) with only three marked changes (GST table path, nearest-TSS tie rule, optional universe restriction); logs `logs/handoff_H*.log`. [local_gst.py](code/local_gst.py) re-implements Astra's local comparison (`reviews/final/coordinates/finalize.py:gst()`) with the GST table as an argument, using her eligible universe, restored intervals, `new_joint` DNA calls, blacklists and estimator unchanged; logs `logs/local_gst_*.log`, results `results/local_gst_*.tsv`. The August table has no gene annotation, so I annotated it with ChIPseeker 1.42.1, TxDb.Mmusculus.UCSC.mm10.knownGene 3.10.0 and org.Mm.eg.db 3.20.0 ([annotate_aug.R](code/annotate_aug.R), [log](logs/annotate_aug.log)).

**Gates passed before swapping tables.** With the lab Feb table my code returns exactly 48/96 vs 6,014/16,790 (OR 1.79), 790/1,559 vs 5,272/15,327 (1.96), position ties 42/90 vs 6,020/16,796 (1.57), local 298/574 vs 4,397/13,989 (2.36 [1.93, 2.88]), stratified 289/558 vs 3,762/11,197 (2.13 [1.71, 2.67]), and the 5mCG contrast +1.89 [1.47, 2.31]. **Annotation version is not a confound:** re-annotating the Feb windows with the installed ChIPseeker agrees with the lab SYMBOL at 99.79% of a 20,000-row sample (distanceToTSS 100%, transcript 98.9%; [gate](results/annotation_gate.tsv); disagreements are ties at TSS-overlapping windows, and the promoter label format differs) and at 99.96% of all 202,650 rows ([log](logs/annotate_feb_full.log)). The gate that matters: every §74 and local number above is reproduced exactly from the re-annotated Feb table (H3 and `local_gst_feb_reannot`).

DNA side held fixed in every row (archived DMR calls for the first two columns, Astra's `new_joint` for the local columns). Joint DNA call / genes in group; OR with Fisher 95% interval (first two columns) or chromosome-deletion interval (local columns).

| GST table and universe | Nearest-TSS gain | Any assigned gain | Local gain (crude) | Local gain, stratified (peaks, width, CpGs) | 5mCG contrast, local |
|---|---|---|---|---|---|
| Feb, lab (Astra's numbers) | 48/96 vs 6,014/16,790; **1.79** [1.17, 2.73] | 790/1,559 vs 5,272/15,327; **1.96** [1.76, 2.18] | 298/574 vs 4,397/13,989; **2.36** [1.93, 2.88] | 289/558 vs 3,762/11,197; **2.13** [1.71, 2.67] | +1.89 [1.47, 2.31] |
| Feb, restricted to genes GST-tested in Aug | 44/89 vs 3,685/9,188; 1.46 [0.94, 2.27] | 759/1,485 vs 2,970/7,792; 1.70 [1.52, 1.90] | 288/554 vs 2,380/6,852; 2.03 [1.63, 2.53] | 279/537 vs 2,106/5,803; 1.90 [1.50, 2.41] | +1.73 [1.30, 2.15] |
| **Aug** | 240/501 vs 3,528/8,862; **1.39** [1.16, 1.67] | 729/1,474 vs 3,039/7,889; **1.56** [1.39, 1.75] | 290/588 vs 2,408/6,920; **1.82** [1.52, 2.19] | 270/548 vs 2,329/6,523; **1.89** [1.55, 2.31] | +1.58 [1.17, 1.99] |
| Aug, position ties | 229/484 vs 3,539/8,879; 1.35 [1.12, 1.63] | — | — | — | — |

- **Astra's numbers stand.** They reproduce exactly from the inputs she used; nothing here is a correction of them. The rows below are a sensitivity analysis of the same libraries under another region definition.
- **Direction survives; size shrinks by about a fifth.** Every association stays above 1 with intervals excluding 1. The ORs fall 1.79 → 1.39, 1.96 → 1.56, 2.36 → 1.82 and 2.13 → 1.89 (log odds −44%, −34%, −30%, −16%). The 5mCG contrast falls from +1.89 to +1.58 points; the 5hmCG contrast stays near zero (−0.09 → +0.04).
- **Most of the drop is the tested universe, not the region geometry.** The Aug count filter leaves GST assignments for only 9,363 of the 16,886 §74 genes and 7,508 of the 14,563 local genes. Restricting the Feb table to the same genes already gives 1.46, 1.70, 2.03 and 1.90. The genes that drop out contain 2,027 joint DNA calls but only 20 local Feb gains ([log](logs/gene_label_agreement.log)), so they mostly enlarge the comparison group with genes whose joint-call rate (28.3%) is below the retained comparison genes' (34.7%). The Feb association is therefore partly carried by genes whose only GST signal is low-count.
- Gene-level local gain labels agree reasonably where both runs test the gene: 468 gain in both, 86 Feb-only, 115 Aug-only, 6,737 in neither ([crosstab](results/local_gain_label_crosstab.tsv)).
- "Nearest gain" is not comparable across geometries: the Aug run has one wide region where Feb has several 401-bp windows, so 501 genes have a nearest-TSS gain in Aug against 96 in Feb.

## Part 3. Age contrasts and sequencing run

[age_run.R](code/age_run.R) (DESeq2 1.46.0 set up as DiffBind 3.16 does: fixed size factors from DiffBind's own normalization, `fitType = "local"`, Wald test, default independent filtering) · logs [ctrl](logs/age_run_ctrl.log), [mut](logs/age_run_mut.log) · models [ctrl](results/age_run_models_ctrl.tsv), [mut](results/age_run_models_mut.tsv) · [descriptive ratios](code/age_ratios.py), [log](logs/age_ratios.log), [table](results/age_ratios.tsv), [disjoint replication](results/age_within_run_replication.tsv) · [direction summary](results/age_table_summary.tsv).

**Design.** From the column assignments in Part 0, per genotype:

| Run | adult | young |
|---|---:|---:|
| 250724 | 2 (P90) | 0 |
| 250917 | 5 ("adult", age not in file names) | 0 |
| 260226 | 0 | 5 (P13) |
| 260404 | 1 (adult; deeper library) | 2 (P12) |

Age is aliased with run except inside 260404, which holds one adult and two P12 libraries per genotype. The lab model is `~ age` only. Lab Fold in these tables is **young minus adult** (its sign matches Conc_young − Conc_adult in 97–98% of regions); below, all effects are adult minus young.

**Reproduction.** `~ age` returns 13,752 calls for controls, identical to the lab (10,930 adult-higher, 2,822 young-higher; max |padj difference| 0.0006), and 33,767 for mutants against the lab's 33,763 (23,117 adult-higher identical; 10,650 against 10,646 young-higher).

**Calls under each design** (FDR < 0.05; "pos" = first group higher):

| Model | Samples | Ctrl calls (pos / neg) | Mut calls (pos / neg) | What differs |
|---|---|---:|---:|---|
| M0 lab `~ age` | 8 adult v 7 young | 13,752 (10,930 / 2,822) | 33,767 (23,117 / 10,650) | age + run |
| M1 `~ run + age` | same 15 | **3,556 (3,362 / 194)** | **14,203 (14,095 / 108)** | age, within 260404 only |
| A | 250917 adult ×5 v 260404 P12 ×2 | 5,158 (5,042 / 116) | 12,044 (12,020 / 24) | age + run |
| D | 250917 adult ×5 v 260226 P13 ×5 | 6,326 (5,184 / 1,142) | 14,749 (12,972 / 1,777) | age + run |
| B | 260226 P13 ×5 v 260404 P12 ×2 | **0** | **0** | run, ages one day apart |
| C | 250917 adult ×5 v 250724 P90 ×2 | **6,958 (180 / 6,778)** | **1,033 (3 / 1,030)** | run (and any age gap between "adult" and P90) |

- **Young runs agree; adult runs do not.** The two young runs give no calls against each other (B; LFC SD 0.52–0.55). The two main adult runs give 6,958 calls in controls, more than the cross-run age contrasts A or D, and 1,033 in mutants, almost all higher in the P90 run. The P90-versus-250917 difference lies along the age axis (its correlation with the lab age Fold is −0.64 ctrl, −0.54 mut, at regions with mean normalized count ≥ 10): at the lab's adult-higher calls the 250917 adults sit a median 2.2-fold (ctrl) below the P90 adults. Whether that is a run effect or a real age gap between P90 and the unstated "adult" age of 250917 cannot be separated here.
- **The adult-higher direction replicates within one run.** Selecting regions on contrast D (runs 250917 and 260226 only) and measuring the 260404 libraries, which share no sample with D: of regions more than 2-fold higher in adults, 6,223/6,488 (95.9%, ctrl) and 13,018/13,033 (99.9%, mut) are also adult-higher within 260404; of those more than 4-fold higher, 2,116/2,120 and 6,150/6,150, with a similar size (median log2 2.41 within 260404 against 2.49 in D, ctrl; 3.18 against 2.67, mut). Over all regions with mean count ≥ 10 the within-run log ratio has slope 0.92 (ctrl) and 0.99 (mut) on D. A pure run artifact predicts no relationship. Young-higher regions replicate less well (85.5% of 849 in ctrl, 66.7% of 342 in mut, at > 2-fold).
- **M1 is not a run-adjusted age estimate.** Its age term compares one 260404 adult library with two 260404 P12 libraries per genotype, with dispersion borrowed from the other runs; its call counts (3,556 ctrl, 14,203 mut) reflect those three libraries. Single libraries deviate from their run peers: the 260404 adult control sits a median 0.24 log2 below the 250917 adult controls at regions with mean count ≥ 10 and the 260404 adult mutant 0.40 above (`run_adult2` in [age_ratios.tsv](results/age_ratios.tsv); positive = 250917 higher). So M1 neither bounds nor replaces the lab counts. What it does show is that the young-higher calls almost disappear once age is identified only within 260404 (2,822 → 194 ctrl; 10,650 → 108 mut), while 98–99% of the remaining calls agree in sign with the lab.
- **Matched null for the within-run ratio** ([age_null_w.py](code/age_null_w.py), [log](logs/age_null_w.log), [table](results/age_null_w.tsv)). One library against two same-age peers inside 250917 or 260226 (60 choices per genotype), each regressed on a D contrast rebuilt without those three libraries: slope median −0.02 (range −0.19 to 0.24, ctrl; −0.35 to 0.48, mut), r −0.27 to 0.28 (ctrl) and −0.52 to 0.56 (mut). The observed W has slope 0.92 and 0.99, r 0.71 and 0.85, outside every null value. Single-library noise alone can align partly with an age contrast (|r| up to 0.56), so W's agreement is strong but not a precise effect size. Baselines for sign agreement: over all regions with mean count ≥ 10, W is positive at 46.6% (ctrl) and **80.5% (mut)**; the null ratios are positive at a median 47% (ctrl) and 45% (mut) of the D'-selected adult-higher regions (range 7–84% and 10–89%), against 95.9% and 99.9% for W. The mutant 99.9% must be read against its 80.5% baseline.
- **Global shift.** Over all regions the median adult − young LFC is negative (−0.10 ctrl, −0.20 mut), but over regions with mean count ≥ 10 it is +0.09 (ctrl) and +0.81 (mut), and +1.32 within 260404 for mutants. Under full-library-size normalization this mixes binding with differences in how reads concentrate in strong peaks; it may inflate adult-higher calls in mutants in particular (not tested).
- **Genotype contrasts are balanced for run main effects** (both adult tables have 2 v 2 in 250724 and 5 v 5 in 250917), so run does not bias them on average, but the 250724/250917 difference (contrast C) enters as unmodelled variance. A genotype-by-run interaction is untested here: contrast C gives 6,958 calls in controls against 1,033 in mutants, which could be such an interaction or one noisy P90 mutant library (S48mut1 above). The run term belongs to `gst_young`.

**What the evidence supports for Result 1 ("P12 vs adult – adult is more").** The direction is supported: regions selected as adult-higher between runs 250917 and 260226 are also adult-higher within run 260404, on libraries not used for the selection, with a slope near 1. The age effect size is not estimable apart from run with these data: the call counts 13,752 and 33,763 and the young-higher calls are not age-only estimates, and the two adult runs differ from each other by up to 6,958 calls. The mutant excess of age calls (13,752 against 33,763 in the lab model; 6,326 against 14,749 in contrast D) also coincides with a mutant-only global upward shift at strong regions (median +0.81 log2 against +0.09 in controls), which full-library-size normalization cannot separate from changes in signal-to-background.

## Findings and proposed corrections

| # | Severity | Finding | Evidence | Proposed correction |
|---|---|---|---|---|
| G1 | note | The Feb and Aug adult tables use the **same 14 libraries** (250724 P90 2 v 2 + 250917 5 v 5), the same peak files and full-library-size normalization. Feb = default consensus at ±200-bp summits; Aug = the same consensus at full width, filtered to mean normalized count ≥ 16 (rule inferred from the export; not recorded on disk) | Part 0 | Record in the GST provenance (coverage matrix row M1b; reviews/final/gst.md). "8,886 vs 8,248 calls" is a region-definition difference, not a new experiment |
| G2 | minor | Calls never change sign between runs (0 of 8,323 called in either), but 35% of Feb calls (3,071/8,766 autosomal) lie in regions the Aug filter does not test, and the up:down ratio moves from 6.4 : 1 (Feb) to 3.7 : 1 (Aug) | Part 1 | Replace "6.4:1 skew toward gains" (FIGURE_INDEX, figure4_findings) with "gains predominate: 7,686/1,200 at 401-bp summit windows, 6,483/1,765 at count-filtered full peaks" |
| G3 | minor (sensitivity, not an error; numbers move > 20%) | Astra's 1.79 / 1.96 / 2.36 / 2.13 reproduce exactly. On the Aug region definition the same associations shrink by about a fifth: nearest-TSS gain OR 1.79 → 1.39 [1.16, 1.67]; any gain 1.96 → 1.56 [1.39, 1.75]; local gain 2.36 → 1.82 [1.52, 2.19]; stratified 2.13 → 1.89 [1.55, 2.31]; 5mCG contrast +1.89 → +1.58 [1.17, 1.99]; 5hmCG stays ≈ 0. Most of the change comes from the smaller tested universe (Feb restricted to the same genes: 1.46, 1.70, 2.03, 1.90) | Part 2 | Keep Astra's numbers; add a range in reviews/final/gst.md and any report: "local OR 2.4 at 401-bp summit windows and 1.8 at count-filtered full peaks of the same libraries (stratified 2.1 and 1.9); direction robust to region definition and count filter; magnitude depends on which low-count GST regions enter the comparison group" |
| G4 | major (interpretation of counts) | Age contrasts: age is aliased with run except in 260404 (1 adult v 2 P12 per genotype). Adult-higher direction replicates within 260404 on disjoint samples (slope 0.92 / 0.99, r 0.71 / 0.85; within-run single-library null slope −0.35 to 0.48); age effect size is not estimable apart from run; the call counts and most young-higher calls depend on run composition; the two adult runs differ by 6,958 (ctrl) and 1,033 (mut) calls | Part 3 | Result 1 may state that adult libraries show higher GST signal than young ones, with the direction replicated within one sequencing run. Do not cite 13,752 / 33,763, their ratio, or young-higher counts as age effects; state that adult libraries from 250724 and 250917 differ strongly and that the design cannot separate age from run |
| G6 | minor (open question) | The S48mut1 BAM (250724_index_42) on disk lacks the proper-pair filter recorded in the other 29 GST BAM headers (1.41 M singletons, 12% of mapped reads improperly paired). Dropping it from the Aug genotype refit retains 7,201 of 8,248 calls, none reversed | Part 0 | Lab to confirm which BAM version entered the Feb, Aug and age tables; rerun with a filtered BAM if the unfiltered one was used |
| G5 | note | ChIPseeker version (1.42.1 here) does not affect any §74 number (exact reproduction from re-annotated Feb table; SYMBOL agreement 99.96%) | Part 2 | None |

Proposed register entries for primary Opus (not written to memory files):

- *Feb vs Aug adult GST tables (W3-08).* Same 14 libraries, two DiffBind region definitions; Aug = count-filtered full-width version of the Feb consensus. No call changes sign; 35% of Feb calls untested in Aug. Astra's corrected §74 ORs reproduce exactly (1.79 / 1.96 / 2.36 / 2.13); on the Aug definition 1.39 / 1.56 / 1.82 / 1.89. Direction robust to region definition and count filter; magnitude depends on the tested universe. [gst_runs](README.md).
- *GST age contrasts and run (W3-08).* Age aliased with run except in 260404. Adult-higher direction replicates within run 260404 on disjoint samples (slope 0.92 ctrl, 0.99 mut; null slopes −0.35 to 0.48); effect size and the call counts 13,752 / 33,763 are not separable from run; young runs agree (0 calls), adult runs 250724 and 250917 differ (6,958 ctrl, 1,033 mut). [gst_runs](README.md#part-3-age-contrasts-and-sequencing-run).
- *S48mut1 BAM (W3-08).* 250724_index_42 on disk is not proper-pair filtered; dropping it keeps 7,201/8,248 Aug calls, none reversed. Open for the lab.

## Limitations

- The Aug filter rule (mean normalized count ≥ 16) is inferred from a hard floor in the kept regions; I did not count the dropped consensus regions to show they all fall below it. 54 of 36,804 Aug regions do not match the rebuilt consensus exactly. No Aug script invocation or log was found.
- Feb library identity is inferred from rebuilt Conc values (the table has no per-sample columns); the 14-library set fits far better than the alternatives and is the only set sequenced before February 9, 2026.
- The `~ run + age` model and the within-run ratio rest on one adult library per genotype in 260404 (twice the depth of the others). They show that the adult-higher direction is not a run artifact; they cannot give a precise age effect size.
- 250917 "adult" ages are not in the file names; the P90/250917 difference may be partly real age.
- All GST statements concern recombinant MeCP2-GST CUT&RUN signal under full-library-size normalization; percentile-scale issues are in `gst_scale`.
- Advisor review: one consultation before the analysis and one on the draft (its corrections are applied: Feb/Aug framed as one library set, M1 not used as an effect estimate, mutant sign-agreement baseline, matched within-run null, S48mut1 check, BH check, softened filter wording). A final consultation on this version was refused as rate-limited.

## Rerun

```bash
cd /data2/codex/research/reviews/opus_audit/gst_runs
PY=/data2/codex/work/environments/astra/bin/python
for i in 0 1 2; do $PY -I code/count_regions.py $i 3; done; $PY -I code/count_regions.py merge
$PY -I code/identity.py; $PY -I code/consensus_check.py; $PY -I code/aug_regions_filter.py; $PY -I code/aug_count_floor.py
$PY -I code/compare_runs.py; $PY -I code/feb_untested.py
E=/data2/codex/work/environments/mariner_env; RL="env -u R_LIBS R_LIBS_USER=$E/astra-R R_LIBS_SITE=$E/lib/R/library"
$RL $E/bin/Rscript code/annotate_aug.R; $RL $E/bin/Rscript code/annotate_feb_full.R
S=/data2/codex/work/scratch/opus_audit/gst_runs; H=$S/handoff; F=/data2/codex/repos/mariner_hi-c/peaks/mecp2/MeCP2_annotated.txt
$PY -I code/gene_lists.py symbols
$RL $E/bin/Rscript code/handoff_param.R /data2/codex $H/H1_feb_lab_source "" source
$RL $E/bin/Rscript code/handoff_param.R /data2/codex $H/H2_feb_lab_position "" position
$RL $E/bin/Rscript code/handoff_param.R /data2/codex $H/H3_feb_reannot_source $S/feb_reannotated.tsv.gz source
$RL $E/bin/Rscript code/handoff_param.R /data2/codex $H/H4_feb_lab_restricted_to_aug_genes_source "" source $S/aug_gst_symbols.txt
$RL $E/bin/Rscript code/handoff_param.R /data2/codex $H/H5_aug_source $S/aug_annotated.tsv.gz source
$RL $E/bin/Rscript code/handoff_param.R /data2/codex $H/H6_aug_position $S/aug_annotated.tsv.gz position
(source /data2/codex/research/code/activate.sh
 $PY code/local_gst.py feb_lab $F; $PY code/local_gst.py aug $S/aug_annotated.tsv.gz; $PY -I code/gene_lists.py local
 $PY code/local_gst.py feb_reannot $S/feb_reannotated.tsv.gz; $PY code/local_gst.py feb_lab_restricted_to_aug_local $F $S/aug_local_genes.txt)
$PY -I code/gene_label_agreement.py; $PY -I code/feb_bh_in_aug.py
$PY -I code/age_raw_counts.py; $PY -I code/age_table_summary.py; $PY -I code/age_ratios.py; $PY -I code/age_null_w.py
for g in ctrl mut; do conda run --prefix /home/ubuntu/miniconda3/envs/diffbind Rscript code/age_run.R $g; done
conda run --prefix /home/ubuntu/miniconda3/envs/diffbind Rscript code/aug_s48_sensitivity.R
```

Exact command lines with UTC start times are at the top of each log.
