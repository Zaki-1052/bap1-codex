# Review - Opus Audit - GST Scale - Overview

Source file: research/reviews/opus_audit/gst_scale/README.md
# Do the MeCP2-GST CUT&RUN claims depend on the percentile scale?

Unit `gst_scale` of the Opus closing audit. Written by a delegate. All checks were run after the lab's results had been seen, so they are sensitivity and defect checks, not prospective tests.

## Answer

The lab's GST claims rest on two different scales, and they need to be audited separately.

1. **Peak calls are on a depth scale.**
   - The adult DiffBind table (`MeCP2_annotated.txt`: 7,686 UP and 1,200 DOWN windows) and section 75's "gene-body MeCP2 fold" both use DiffBind's library-size scale.
   - Section 75's fold (`mecp2_mean_fold`) is a Conc-weighted mean of DiffBind peak `Fold` over peaks assigned to each gene.
   - The lab's percentile normalization does not enter this path.
   - The UP≫DOWN asymmetry survives every per-library scale tested, including the percentile scale (6,725 vs 2,032).
   - In scale-free form, the adult enrichment at the UP set replicates in held-out adult batches and is far smaller at P12 and P13.

2. **"Gene-body MeCP2 signal drops genome-wide" comes from the percentile tracks.**
   - This premise of sections 65e, 54 and 75 comes from the pooled bigWigs `MeCP2Ctrl.bw` and `MeCP2Mut.bw`.
   - Each is exactly the mean of the 8 adult percentile ("rnorm") tracks for its genotype, including the 260404 pair that DiffBind left out.
   - On those tracks the median gene-body log2(mut/ctrl) is −0.319, with 96% of genes negative.
   - On read-depth scales the median is −0.09 to −0.11 for pooled adults. By batch it is −0.08, −0.10 and −0.21 (share scale).
   - The direction survives as a relative statement, but about two-thirds of the plotted size comes from the percentile scale plus the 260404 pair.

Neither scale measures binding per nucleus (see "What depth or share scales can and cannot say").

## Inputs (absolute paths)

- **BAMs.** `/data2/rs_256/workdir/aligned.aug10/sorted/*GST-MeCP2*_aligned_reads.bam`, 30 libraries: adult 250724 (2 v 2), 250917 (5 v 5) and 260404 (1 v 1); P12 260404 (2 v 2); P13 260226 (5 v 5).
- **Fragments.** Astra's HDF5 files, `/data2/codex/work/retained/noncg/fragments/<track>.h5` (proper autosomal pairs with MAPQ and unique-endpoint flags).
  - Spot check against the BAM: chr19 of `adult_gst_ctrl_250917_1` gives 178,100 positive-TLEN proper pairs with MAPQ ≥ 30 in both ([log](logs/spotcheck_h5.log)).
- **Lab tracks.** RPKM tracks `/media/rs_256/normalization/sorted_*GST-MeCP2*.bam_norm.bw`, made by `bamCoverage --normalizeUsing RPKM` in `/data2/rs_256/workdir/aligned.aug10/create_bams.sh`.
  - Percentile tracks: `..._norm_rnorm.bw`, made by `/media/rs_256/normalization/master_files/ap_master_normalization_v2.r`. This is the same 99th-percentile rule as `backup_backupnormalization.r`, writing `rnorm = round(norm / nf, 2)`.
  - Pooled tracks: `/media/rs_256/normalization/MeCP2{Ctrl,Mut}.bw`, identical by md5 to `/data2/codex/repos/sdsc/bigwigs/`.
- **Lab DiffBind.**
  - Table: `/data2/codex/repos/mariner_hi-c/peaks/mecp2/MeCP2_annotated.txt` (202,650 windows of 401 bp).
  - Script: `/data2/rs_256/workdir/DPA/diffbind.R`.
  - Sample sheet: `/data2/rs_256/workdir/DPA/samplesheets/MeCP2_adult_Fall2025.csv`.
  - Young results: `/data2/rs_256/workdir/DPA/MeCP2/MeCP2_P13/MeCP2_P13_diffbind_diffbind_results.txt` and `.../MeCP2_P12_260528/MeCP2_P12_260528_diffbind_results.txt`.
  - Later adult run: `.../260806_MeCP2_adult_filtered_final/`.
- **Section code** (identical copies in `repos/early-modality/viz_sections/`): `/data2/codex/repos/mariner_hi-c/biomodal/downstream/scripts/viz_sections/section_{59,60,65,75,83,86}*.R`.
- **Section tables.** `/data2/codex/repos/mariner_hi-c/biomodal/downstream/plots/visualizations/tables/59_quadrant_master.tsv` and `72_neuronal_gene_set_go_derived.tsv`.
- **Gene bodies.** Run-5 gene-body DMR table, `.../modality/outputs/run-5/outputs_CG/Results/gencode.vM25.mouse.genes.annotation/DMR_20260402_191818/DMR_mc_control__mutant_20260402_191818.bed`, deduplicated as `dedup_by_gene`.
- **Class labels and mask.** Opus 50 bp labels: `/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz`. Lab mask: `/data2/codex/repos/mariner_hi-c/lab/pipeline-scripts/media_normalization/manual.mask.ultimate.bed`.
- **Software.**
  - Python: `/data2/codex/work/environments/astra/bin/python`.
  - samtools: `mariner_env`.
  - DESeq2: run read-only from the lab `diffbind` conda environment (DiffBind 3.16.0), which was inspected for its defaults.

## What each section uses

| Section | GST quantity | Scale |
|---|---|---|
| 11, 59, 60, 74, 75, 83, 86 (GST parts) | DiffBind window `Fold`, `FDR` and `Conc`; gene value = Conc-weighted mean `Fold` | DiffBind full library (depth) |
| 65e | Gene-body mean of pooled `MeCP2Ctrl.bw` / `MeCP2Mut.bw` | Percentile (pooled) |
| 54 | Per-TAD medians of the pooled tracks (0.976 → 0.815, log2 −0.26) | Percentile (pooled) |
| 62 | Pooled-track signal at GST peaks | Percentile (pooled); a uniform offset moves only the intercept, R² unchanged (not recomputed) |

## Method and results

### 1. The tracks are percentile-normalized, and the pooled tracks are means of them

- **The adult set was normalized as one group.** I applied the lab rule to the `_norm` tracks: 50 bp bins on chr1–19 and X, bins zero in every library dropped, the lab mask dropped (`s %/% 50` to `e %/% 50`), then the 99th percentile.
  - All 16 adult rnorm tracks have the identical p99 of 9.58 only when the 16 are taken together.
  - The rule's predicted relative factors match the observed ones within 0.0035 log2. The reference library, the one with nf ≈ 1, is probably `adult_gst_mut_250917_5` (nf 0.99996). The "best_reference" column in the set test is only the argmin of a reference-invariant metric and should be ignored.
  - P12 (4 tracks, p99 7.44, reference with nf ≈ 1 is ctrl1) and P13 (10 tracks, p99 9.77, ctrl1) were separate runs.
  - [Set test](results/percentile_set_test.tsv) · [All p99](results/percentile_groupings.tsv).
- **Per-track factors.** `nf = norm/rnorm` is constant within each track. Adult controls are 0.78–1.72 and adult mutants 0.99–1.72. [Factors](results/percentile_factors.tsv).
- **What the pooled tracks are.** On chr19, `MeCP2Ctrl.bw` equals the mean of the 8 adult control rnorm tracks (250724 ×2, 250917 ×5, 260404 ×1), with slope 1.000000, r = 1.000000 and relative RMSE 2×10⁻⁶. The mutant track is the same construction.
  - The 260404 pair is labelled "sensitivity / not in filtered adult DiffBind" in `chromatin_tracks.tsv`.
  - [Control fit](results/pooled_provenance_ctrl.tsv) · [Mutant fit](results/pooled_provenance_mut.tsv).
- **Track-total offsets.** Log2 mutant/control over readable autosomal bins, within batch. [Track offsets](results/track_offsets.tsv).

| Batch | Percentile (rnorm) | RPKM (norm) |
|---|---:|---:|
| adult 250917 (5 v 5) | −0.145 | −0.015 |
| adult 250724 (2 v 2) | −0.065 | +0.036 |
| adult 260404 (1 v 1) | **−0.759** | −0.071 |
| pooled tracks (8 v 8) | −0.211 | n/a |
| P12 260404 (2 v 2) | +0.022 | +0.005 |
| P13 260226 (5 v 5) | +0.053 | −0.003 |

- **Size-factor offsets against DiffBind's library size.** A positive offset means mutant folds are lowered by that amount on the scale. [Offsets](results/size_factor_offsets.tsv) · [Replicate spread](results/scale_spread.tsv).

| Batch | Percentile | Share (MAPQ ≥ 30, unique, autosomal) | Background |
|---|---:|---:|---:|
| 250917 | +0.132 | −0.025 | −0.042 |
| 250724 | +0.083 | −0.091 | −0.068 |
| 260404 | +0.672 | +0.046 | −0.164 |

- **Why the percentile rule lowers adult mutant tracks** (as it does for H2AK119ub), tested by masking bins before taking the 99th percentile. [Mask test](results/p99_upmask.tsv) · [Code](code/p99_upmask.py) · [Log](logs/p99_upmask.log).
  - Re-applying the rule to the 16 adult RPKM tracks reproduces the observed offsets: −0.094, −0.133 and −0.686 for 250724, 250917 and 260404 (observed −0.097, −0.132, −0.690).
  - Excluding the lab's UP windows (69,191 bins) reduces them to −0.036, −0.080 and −0.575.
  - Excluding every DiffBind window reduces them to −0.014, −0.063 and −0.484.
  - The UP windows therefore account for about 40–60% of the offset in the two larger batches. The rest, and most of the 260404 offset, comes from broader differences in the top percentile outside called windows, consistent with the 260404 mutant's higher fraction of reads in peaks.

### 2. Which DiffBind run section 75 used, and how it was normalized

- **Library set and scale.** The table matches the 14 libraries in `MeCP2_adult_Fall2025.csv`: 250724 ×4 and 250917 ×10, with no 260404 libraries.
  - I recounted fragments with MAPQ ≥ 15 and normalized them by DiffBind's own library size, MAPQ ≥ 15 records / 2. This matches DiffBind's stored `Reads` exactly for P13 ctrl1: 20,946,438 / 2 = 10,473,219.
  - The recount reproduces `Conc_ctrl` and `Conc_mut` within 0.1 log2 for 99.2% of 199,515 autosomal windows. The 10-library and 16-library alternatives fail (22–33%). [Provenance](results/diffbind_provenance.tsv).
- **Normalization defaults.** The script that generated the February 2026 table was not recovered.
  - The current `/data2/rs_256/workdir/DPA/diffbind.R`, last modified October 2026, uses `summits=TRUE`, which keeps full-width peaks. The table has 401 bp windows, consistent with the earlier default `summits=200`.
  - No DPA script calls `dba.normalize` or overrides the normalization (grep).
  - The normalization is established instead by three pieces of evidence: the Conc reconstruction below, the DiffBind 3.16 source defaults, and the lab's P13 and P12 GST DiffBind objects, which record `lib.method full`, `norm.method lib`, `summits 200` and `doBlacklist TRUE`. [Defaults and objects](logs/diffbind_defaults.log) · [Code](code/diffbind_defaults.R).
  - Those defaults are DESeq2 with library-size factors equal to MAPQ ≥ 15 records / 2 across the whole BAM. Fold is shrunk (apeglm or ashr), and there is no batch term.
  - The calls are therefore on raw BAMs with library-size normalization, and the percentile scale is not involved. For the adult table, the blacklist setting is inferred from the P12 and P13 objects, not observed.
- **Recount with DESeq2.** Same design, fixed size factors, local dispersion fit. The calls agree with the lab's for 7,361 of 7,571 UP and 1,193 of 1,195 DOWN windows. MLE log2FC versus `Conc_mut − Conc_ctrl` has Pearson r = 0.995. [Cross-tab](results/repro_calls.tsv).
- **Unusual library.** The `250724 mut1` BAM holds 21.2M unmapped records and about 1.9M mapped reads that are not in proper pairs (other BAMs have none of the former).
  - The MAPQ ≥ 15 library size excludes the unmapped records, and `Conc_mut` still reproduces (median residual −0.012). So DiffBind did not count them.
  - The non-proper mapped reads raise its library size by about 0.18 log2 relative to its proper fragments. That moves the mutant group mean by about −0.026, which is small.

### 3. Section 75 reproduced and recomputed on six scales

Section 75's "gene-body MeCP2 fold" is not a gene-body coverage measure. Each DiffBind window is assigned to its nearest gene by ChIPseeker, including distal intergenic windows (the first window in the table is 481 kb from the Etv1 TSS). Gene-body coverage is in step 4.

- **Reproduction.** The recomputed Conc-weighted `Fold` matches `59_quadrant_master.tsv` `mecp2_mean_fold` for 9,820 genes (largest difference 6×10⁻¹⁵).
  - Medians: UP-peak genes +0.224 (n = 1,204), DOWN-only genes −0.128 (307), no-significant-peak genes −0.021 (8,309). These are the reported values.
  - The 2,052 / 518 / 18,625 counts are all genes with a peak. The medians are on the quadrant-master subset.
- **Scale results.** Rows are DESeq2 MLE folds on the same 199,515 windows and the same Conc weights. Classes follow the lab's calls. [Gene classes](results/sec75_scales.tsv) · [Calls per scale](results/deseq/) · [Tipping shifts](results/sec75_tipping.tsv).

| Scale (14 libraries, ~Condition) | UP / DOWN windows | UP-gene median | No-sig-gene median | UP − no-sig |
|---|---|---:|---:|---:|
| Lab `Fold` (shrunk) | 7,571 / 1,195 | +0.218 | −0.021 | 0.239 |
| Lab `Conc_mut − Conc_ctrl` (unshrunk) | — | +0.311 | −0.135 | 0.446 |
| DiffBind full library (recount) | 7,375 / 1,318 | +0.282 | −0.153 | 0.435 |
| Autosomal MAPQ ≥ 15 | 7,400 / 1,021 | +0.311 | −0.125 | 0.437 |
| Share (MAPQ ≥ 30, unique) | 7,413 / 1,034 | +0.323 | −0.117 | 0.440 |
| Reads outside windows | 7,458 / 1,010 | +0.326 | −0.110 | 0.436 |
| Peak RLE | 7,478 / 1,029 | +0.319 | −0.125 | 0.444 |
| Percentile (bam_mapped × nf) | 6,725 / 2,032 | +0.172 | −0.261 | 0.432 |
| DiffBind full + batch term | 8,587 / 1,760 | +0.287 | −0.153 | 0.440 |
| Share + batch term | 8,966 / 1,402 | +0.327 | −0.116 | 0.444 |

- **The UP-minus-no-sig contrast does not depend on scale** (0.43–0.45 for every unshrunk estimator), as a per-library factor requires.
- **Tipping points.**
  - A uniform shift of −0.26 to −0.35 log2 on every fold would equalise UP and DOWN counts; with a batch term on the percentile scale it is −0.18. These are approximate, with dispersions held fixed.
  - A shift of +0.11 to +0.15 (+0.26 on the percentile scale) would bring the no-sig median to zero.
  - The measured genotype offsets between depth variants are −0.09 to +0.05 per batch. Replicate SD of the per-library offsets is 0.02–0.18.
  - The percentile offset for these 14 libraries is +0.08 to +0.13.
  - No measured offset reaches either tipping point. Both directions are therefore robust to the choice of per-library scale.
- **Closure.**
  - **Called windows alone are too small a source.** The share of reads in the lab UP windows rises from 0.53% to 2.07% in 250917, 0.96% to 3.38% in 250724 and 0.66% to 3.07% in 260404. Diluting everything else by that amount gives only −0.023, −0.036 and −0.035. The typical no-sig gene falls by −0.11 to −0.15 (pooled 14-library fit). [Closure](results/sec75_closure.tsv)
  - **The source is broader.** Composition across control-defined classes shows a larger share moving out of quiet chromatin (step 5). In 250917 quiet genic DNA goes from 27.6% to 26.2% and quiet intergenic from 30.5% to 29.6%. Flanks (+1.2 points), other H2AK119ub peaks (+0.7) and active sites (+0.5) gain.
  - **The no-sig windows do not behave consistently across batches.** Share-scale log2 mut/ctrl for the lab no-sig windows ([table](results/ns_aggregate_vs_median.tsv)):

| Batch | Median window | Aggregate | Lowest-count quintile | Highest-count quintile |
|---|---:|---:|---:|---:|
| 250917 (5 v 5) | −0.066 | −0.004 | −0.030 | +0.090 |
| 250724 (2 v 2) | −0.120 | −0.168 | −0.057 | −0.257 |
| 260404 (1 v 1) | +0.095 | +0.315 | −0.231 | +0.750 |

  - No single description fits all three batches. Neither "uniform slight thinning" nor a count-dependent tilt holds everywhere.
  - The batch-to-batch spread, about 0.4 log2 in the aggregate, exceeds every scale offset tested here. The pooled-design gene medians in the table above average over this heterogeneity.

### 4. Gene-body coverage (section 65e's premise) on depth scales

Gene bodies are the 20,087 autosomal run-5 genes. The value is median log2(mut/ctrl) across genes, with the fraction of genes below zero. [Summary](results/genebody_summary.tsv) · [Pooled variants](results/genebody_pooled_variants.tsv) · [Per gene](results/genebody_per_gene.tsv.gz).

| Pool | Percentile | RPKM | Share |
|---|---:|---:|---:|
| Pooled bigWigs (= rnorm 8 v 8) | **−0.319 (96%)** | — | — |
| 8 v 8 (all adult) | −0.319 | −0.123 (83%) | −0.111 (82%) |
| 7 v 7 (DiffBind's 14) | −0.228 (93%) | −0.101 (78%) | −0.094 (78%) |
| 250917 only | −0.242 (93%) | −0.119 (82%) | −0.097 (78%) |
| 250724 only | −0.158 (72%) | −0.043 (57%) | −0.077 (63%) |
| 260404 only | −0.967 (98%) | −0.278 (79%) | −0.212 (74%) |

- Section 65e's group medians reproduce from the pooled tracks: mC hyper 1.340 → 1.100, mC hypo 1.691 → 1.376, not significant 1.427 → 1.148.
- On the share scale, the gene-body change hardly differs by methylation status (250917: −0.093, −0.101, −0.100).
- Neuronal genes (section 72 GO set) do not differ from other genes: −0.018, +0.002 and +0.056 in the three batches. This between-set contrast does not depend on scale. [Neuronal contrast](results/neuronal_contrast.tsv).

### 5. "Increased binding in mature mutants, much weaker in young": scale-free tests

- **Design.** I selected UP and DOWN windows using the 250917 libraries only (6,755 UP and 460 DOWN, DESeq2, DiffBind scale).
  - In every library I computed log2(fragments in UP windows / fragments in all windows). A per-library factor cancels in this ratio.
  - Fragments are MAPQ ≥ 30 and unique.
- **Results** (mutant minus control). [Contrasts](results/heldout_contrasts.tsv) · [Per library](results/heldout_libraries.tsv).

| Batch | UP set | DOWN set | FRiP (log2) |
|---|---:|---:|---:|
| adult 250917 (in-sample, circular) | +1.73 | −1.32 | +0.12 |
| adult 250724 (held out, 2 v 2; ranges disjoint) | **+1.45** | −1.79 | +0.00 |
| adult 260404 (held out, 1 v 1) | **+1.64** | −0.88 | +0.48 |
| P12 260404 (2 v 2) | +0.25 | −0.17 | −0.12 |
| P13 260226 (5 v 5; ranges overlap) | +0.06 | −0.20 | −0.04 |

- The lab's own young DiffBind runs called no windows at all: P13 had minimum FDR 0.38 over 93,156 windows, P12 0.9999 over 164,974. P12 is 2 v 2.
- **Adult result.** The redistribution is robust and replicated in held-out adult batches.
  - "Held out" applies to selecting the UP and DOWN windows only. The window universe is the adult consensus built from all 14 DiffBind libraries, including 250724.
- **Young result.** The effect is 6 to 30 times smaller at P12 and P13, measured as an effect size rather than a count of calls.
  - P12 is not zero: +0.25 with disjoint ranges, at 2 v 2. The young statement should read "much weaker", not "no change".
- **Composition across control-defined classes** (share scale, log2 mut/ctrl). [Class shares](results/class_shares_effects.tsv).
  - Adult active sites: +0.08, +0.12, +0.57. Flanks: +0.08, +0.06, +0.26. Quiet genic DNA: −0.08, −0.04, −0.28 (250917, 250724, 260404).
  - H3K27me3-only domains: −0.03, −0.31, +0.18, inconsistent.
  - On the lab scale every adult class falls.
  - Young: P12 active sites −0.23, P13 −0.08.
  - Genome-wide, GST shifts toward active elements and their flanks, not toward heterochromatin.

## What depth or share scales can and cannot say

- **They can establish:**
  - Within-library composition: which classes, windows or genes hold a larger fraction of a library's GST reads.
  - Contrasts between sets of loci, which are unaffected by any per-library factor. Examples: UP-gene minus no-sig-gene, neuronal minus other, and UP-set enrichment.
- **They cannot establish:**
  - Whether total GST-MeCP2 binding per nucleus rose or fell.
  - Whether a class lost binding in absolute terms. A share drop in quiet genic DNA can be dilution by gains elsewhere, or reflect a higher signal-to-noise ratio in mutant libraries; adult FRiP is +0.12, +0.00 and +0.48.
- **Why.** Every scale here (library size, share, background, RLE, percentile) imposes some closure. The lab measured no spike-in, IgG or yield reference for these libraries.
- **Supportable wording.** "Increased GST-MeCP2 binding" is supportable only as "a larger fraction of GST signal at a specific set of about 7,000 windows (mostly distal) in adult mutants". "Increased binding per nucleus" is not supportable.

## Not checked

- The gene-subset R5 claim ("exclusively at neuronal structure genes, relocation from euchromatic to heterochromatic loci") beyond the genome-wide class shares and the neuronal gene-body contrast above. §74 was audited by Astra and not redone.
- Section 54's per-TAD values and section 62's models were not recomputed. They read the pooled tracks: section 54 has the same offset issue, and section 62's R² is unaffected by a constant offset.
- **Section 77/83 "aging" DiffBind** (adult 8 v young 7 per genotype, depth scale, across batches) — suspicion only:
  - Mutant FRiP rises 0.47 log2 from young to adult, against 0.27 in controls ([FRiP by age](results/frip_age.tsv)).
  - On a library-size scale this 0.20 log2 difference could inflate the "2.1× more aging-UP peaks in mutants" count (23,117 vs 10,930). The 260404 adult mutant (FRiP +0.48 over its control) is included.
  - Call counts were not recomputed.
- H2AK119ub gene-body values used by sections 59, 60 and 67 (`gb_log2fc`, from `preprocess_k119ub_bigwig.R`). If they come from the percentile H2AK119ub tracks (−0.28 offset), "K119ub gained at 72.8% of genes" depends on scale. This belongs to the H2AK119ub offset unit and was not traced.
- No absolute or per-nucleus scale. No IgG, spike-in or yield measurement for GST.

## Proposed corrections (lab code is not edited)

- **Section 65e and the "gene-body signal drops genome-wide" premise of sections 75 and 54.**
  - State that the pooled tracks are percentile-scaled means of 8 adult tracks, including 260404.
  - Replace −0.32 (96% of genes) with the depth-scale per-batch values: 250917 −0.10 (78%), 250724 −0.08 (63%), 260404 −0.21 (74%).
  - Do not compare pooled percentile tracks between genotypes as if they were absolute.
- **Section 75 text.** "The other ~90% lose signal slightly (median −0.021)" uses shrunk DiffBind folds.
  - Unshrunk folds give −0.11 to −0.15 on every depth scale, with UP minus no-sig about 0.44.
  - The behaviour of the no-sig windows is batch-dependent: their aggregate share is −0.004, −0.168 and +0.315 across batches. Report it per batch and avoid a single "thinning" description.
  - Also state that the gene value is a nearest-gene peak aggregate, not gene-body coverage.
- **R1 wording.** Change "increased MeCP2 binding … no changes in young neurons" to "increased relative GST-MeCP2 signal at about 7,000 windows (UP:DOWN ≈ 6:1, robust to normalization; held-out adult batches +1.45 and +1.64 log2 enrichment at those windows), much weaker at P12 (+0.25) and P13 (+0.06)".
- **R5 "relocation from euchromatic to heterochromatic".** Genome-wide composition shifts toward active and flank classes, not H3K27me3 domains, on the share scale. On the lab scale all classes fall. Test the gene-subset claim with a scale-free contrast before keeping the wording.
- **DiffBind design.** Add a batch term (calls rise to 8,587 / 1,760). Note the 250724 mut1 BAM anomaly.

## Severity summary

- **Major, reproduced.** The gene-body "drop" plotted from the pooled percentile tracks is about 3 times its depth-scale size: −0.32 pooled versus −0.09 to −0.11 pooled on depth scales.
  - Per batch on the share scale: 250917 −0.097 (78% of genes negative), 250724 −0.077 (63%), 260404 −0.212 (74%). On RPKM: −0.119 (82%), −0.043 (57%), −0.278 (79%).
  - The direction holds in every batch, weakly in the 2 v 2 batch 250724.
- **Minor, reproduced.** Section 75's −0.021 is a shrunk estimate. The unshrunk decrease is −0.11 to −0.15. This is an estimator choice, not a scale defect.
- **Minor.** "Increased binding" wording; no per-nucleus scale.
- **Note.** DiffBind peak calls are depth-scaled and their direction is robust. Reproduced to 99%.
- **Note.** Neuronal and methylation-status contrasts are about zero at the gene-body level.
- **Note.** Genome-wide composition does not show euchromatin-to-heterochromatin relocation.
- **Suspicion.** Aging DiffBind counts may be sensitive to an age-by-genotype FRiP difference.

## Proposed register entries (for primary Opus)

- **GS1.** The adult GST DiffBind calls (sections 11, 59, 75, 83) are on DiffBind's library-size scale (14 libraries, DESeq2 defaults). UP≫DOWN holds on all six per-library scales, and the tipping shift (−0.26 to −0.35) exceeds every measured offset. Scale-free held-out UP-set enrichment: adult +1.45 and +1.64; P12 +0.25; P13 +0.06. **Survives; wording limited to relative signal.**
- **GS2.** The section 65e/54/75 premise (gene-body drop) comes from pooled percentile tracks (8 v 8 including 260404): −0.32 versus −0.10 share-scale pooled. **Magnitude revised. Direction survives as a relative composition change.**
- **GS3.** Section 75's no-sig median of −0.021 is a shrunk DiffBind fold; unshrunk −0.11 to −0.15 on depth scales. The no-sig windows' aggregate share differs by batch (−0.004, −0.168, +0.315). **Minor. Report per batch.**
- **GS4.** GST composition by control class (share scale) shifts toward active and flank classes in all three adult batches; H3K27me3-only domains are inconsistent. **Euchromatin→heterochromatin relocation not supported genome-wide. Gene-subset claim untested.**

## Reproduce

Run from `/data2/codex/research/reviews/opus_audit/gst_scale` with the astra Python; each step writes a timestamped log in `logs/`.

1. `code/lib_table.py`
2. `code/count_peaks.py`
3. `code/libsize_q15.sh <bams>` (4 workers; logs `libsize_q15_w*.log`), then `code/merge_libsize.py` to add the column to `results/lib_table.tsv`
4. `code/make_cache_args.py`, then `code/track_cache.py <bins_dir> $(cat tmp/cache_args_<k>.txt)` (4 workers; caches in `/data2/codex/work/scratch/opus_audit/gst_scale/bins`, about 13 GB)
5. `code/percentile_scale.py`, then `code/p99_upmask.py`
6. `code/diffbind_defaults.R` (lab `diffbind` env, read-only), then `code/diffbind_provenance.py`
7. `code/size_factors.py`
8. `code/run_deseq.sh <joblist>` (R `deseq_scales.R`, lab `diffbind` env read-only; per-window outputs in scratch `deseq_*.tsv.gz`, summaries in `results/deseq/`)
9. `code/repro_calls.py`
10. `code/sec75_scales.py`
11. `code/genebody.py`
12. `code/genebody_pooled_variants.py`
13. `code/neuronal_contrast.py`
14. `code/heldout.py`
15. `code/class_shares.py`
16. `code/spread_and_frip.py`

The failed first attempt of step 2 (`read_csv` argument) is kept in `logs/count_peaks_attempt1_failed.log`. `code/__pycache__` is a Python import artefact.
