# Review - Opus Audit - Offset Consumers - Overview

Source file: research/reviews/opus_audit/offset_consumers/README.md
# Who reads the percentile-scaled tracks, and which results move with the mutant offset

Unit `offset_consumers` of the Opus closing audit. Last updated 19:50 UTC, December 19, 2026. All checks come after the outcomes they check were seen. No lab, Astra or Opus code was edited; everything below was written in this folder.

## Question

The lab's percentile rule (`media_normalization/backup_backupnormalization.r`, line 122) equalizes the 99th percentile of non-zero 50 bp bins across a mark's libraries. When the strongest peaks change with genotype, it multiplies every mutant library by one constant relative to read depth (Opus O1).

A constant per-library factor leaves three things unchanged: within-library contrasts, within-library ranks, and models with a per-library intercept. It moves mutant-minus-control levels, sign counts, threshold calls, mean changes and every absolute comparison across genotypes.

Which analyses (lab, Astra, Opus) read these tracks, which of those uses move with the factor, and by how much for the uses that feed current statements?

## Answer in brief

- **Coverage.** I screened 675 files.
  - **73 uses are classified individually** in [consumers.tsv](consumers.tsv), each with file, line and statistic: 30 sensitive, 24 invariant, 8 near-invariant, 5 by design (Opus measuring the scale), 5 matched the search but read no track values, and 1 producer.
  - **Every other screened file has a bulk, content-based disposition** in [results/dispositions.tsv](results/dispositions.tsv):
    - 353 have no track values;
    - 96 read methylation, RNA or external bigWigs only;
    - 22 are normalization producers;
    - 18 are archival tools;
    - 14 are tables or configs;
    - 1 matched only R's `rnorm()`.
  - **121 files name lab tracks but are not individually classified.** 53 are in Astra's polycomb study and 11 in non-CG; the 31 lab files are mostly job wrappers, configs, BAM/bigWig producers, browser scripts and early-modality copies of the biomodal sections.
- **Lab methylation-project and Hi-C-paper statistics are mostly invariant**, for two reasons:
  - Zara's scripts often rescale the mutant to a median gene body, enhancer or anchor (`preprocess_k119ub_bigwig.R:179`, ABC, loop anchors, the P12 gene-body limma). This makes the result invariant to the percentile factor, but each rescale imposes its own closure: the median region is assumed unchanged.
  - The Hi-C paper Figures 2, 3, 5, 6 and 7 select on control-only ranks.
- **Astra mostly used within-library ratios or ranks**, as `code/core/README.md` states. The exceptions are absolute effects at site sets, threshold selections, single-locus effects and polycomb thresholds.
- **No direction or between-group contrast changes** in the five quantified uses. One reported set of magnitudes (Q1) changes materially with a percentile offset that is well established for that mark.

## Verdicts for the documents named in the task

| Document | Track use | Verdict |
|---|---|---|
| Bap1 manuscript, Figure 1 heatmaps and 6 v 6 volcanoes (Methods line 499) | Percentile-scaled tracks and region quantitation | **Sensitive.** Already quantified by Opus ([lab_trace](../../../investigations/ub_composition/lab_trace/README.md) `region_limma.tsv`, `region_stats.tsv`); not redone. The Figure 2–3 analogues (H3K27ac +0.151, H3K27me3 +0.237) are quantified at class level in Opus `lab_scale_other_marks.tsv`. |
| Methylation-Paper.md result 5 ("increase in H2AK119ub leads to 5mC increase", sections 18/87) and the "Ub vs MeCP2 log2 plot" (section 59) | `k119ub_gene_signal.tsv` | **Invariant.** The input is median-gene-rescaled, so "increase" means relative to the median gene. |
| Methylation sections 67b, 65 and 55 (MeCP2-GST / chromatin at selected genes, DMRs, TADs) | Merged SDSC tracks | **Sensitive.** 67b quantified below (Q3). 65 and 55 are deferred to unit `gst_scale`, which found that merged MeCP2 is the mean of the 8 adult rnorm tracks per genotype; its factor here is −0.211. |
| Hi-C note ([research/paper/README.md](../../../paper/README.md)) | DiffBind peak overlaps, Hi-C counts. The one bigWig use (2E README, ρ −0.11) reads control H3K27ac only | **Not affected.** No file under `research/` reads `anchor_span_signal.tsv`. |
| Lab Hi-C paper tree (`/data2/rs_256/hic/cool/paper`, 20 bigWig-reading scripts) | Mostly control-only ranks or within-condition z-scores. Exceptions: the Figure 1 TAD deltas (`tad_signal.py`) and Supplementary S4 (median-centered) | **Figure 1 TAD correlations are sensitive** (Q2); the rest are invariant. |
| Astra FINDINGS headline (higher-H3K4me3/RING1B vs lower-H3K27ac groups; −13.22) | Groups come from raw-fragment CPM screens (`acquisition/activation.md`). Tracks enter only as `lab_*_d` balancing covariates | **Near-invariant.** A near-constant shift applied to both arms of a balance cancels; the +1 pseudocount leaves a level-dependent residue. |
| Astra FINDINGS "What if both groups gain H2AK119ub?" (−8.62 vs +6.28) | Selection on track ub_d ≥ 0.10 | **Sensitive in membership, not in the contrast** (Q5). Already superseded by Astra's raw-count reselection (−7.46 vs +7.36). |
| OPUS_REPORT finding 1 and lab-scale tables | — | **By design.** These scripts measure the scale. |

## Inputs

- Manifest of 194 tracks: `/data2/codex/research/manifests/chromatin_tracks.tsv`. Astra's 50 bp repacks: `/data2/codex/work/retained/signal/<track>.h5`.
- Merged and representative tracks: `/data2/codex/repos/sdsc/bigwigs/*.bw`, which is byte-identical to `/data2/rs_256/hic/ref_bigwigs/*.bw` per `research/results/core/reference_identity.tsv`.
- Collection dates: `/data2/codex/research/investigations/fragments/results/public_metadata.tsv`.
- **Searched:**
  - `/data2/codex/research`;
  - `/data2/codex/repos/{early-modality,mariner_hi-c,emseq-repo}`;
  - `/data2/rs_256/hic/cool/paper`.

  [code/search.sh](code/search.sh) holds the exact patterns. The lists it produced are saved in [results/search/](results/search/).
- **Not searched for consumers:** `/data2/rs_256/workdir`, other parts of `/data2/rs_256` and `/data/rs_256`, `/media/rs_256` and `/home/ubuntu`. Opus lab_trace searched these only for the Figure 1 notebooks.
- `rnorm` also matches R's `rnorm()`. Those hits were checked and dropped. Eight disposition rows labelled `missing_now` are artefacts of paths containing spaces.

## Method

1. **Offsets** ([code/track_totals.py](code/track_totals.py), [log](logs/track_totals.log)).
   - Depth-normalized RPKM tracks have nearly equal autosomal totals, so log2(total mut / total ctrl) of a percentile-scaled pair estimates its factor relative to depth. This is the Opus O1 method.
   - The date-paired means reproduce Opus: H2AK119ub −0.276, H3K27ac +0.151 and H3K27me3 +0.237. Opus's +0.155 for H3K27ac uses the readable mask.
   - Two earlier attempts failed on a QC column index; their logs are kept ([1](logs/track_totals_attempt1_failed.log), [2](logs/track_totals_attempt2_failed.log)).
   - **Noise floor.** The ATAC plotting tracks were not percentile-scaled. Their totals still vary with a within-genotype SD of 0.069 log2, so a single control–mutant pair carries about ±0.10 log2 of noise unrelated to the rule. Factors from single pairs or merged pairs smaller than about 0.2 cannot be distinguished from this noise.
2. **Inventory** ([code/build_consumers.py](code/build_consumers.py)). The script fails unless the cited substring is on the cited line. The bulk disposition comes from [code/dispositions.py](code/dispositions.py) ([log](logs/dispositions.log)).
3. **Recomputation.** Each quantification first reproduces the reported lab-scale numbers exactly. It then removes the factor in one of two ways:
   - rescale each library to the geometric-mean autosomal total of its set; or
   - divide the mutant member of a merged pair by 2^factor.
4. **Merged-pair check** ([code/merged_p99.py](code/merged_p99.py), [results](results/merged_p99.tsv), [log](logs/merged_p99.log)). This computes an approximate 99th percentile per merged file, without the lab's mask or the union-of-non-zero-bins rule.
   - **The test did not discriminate.** A known rule-scaled pair (numbered H2AK119ub ctrl1/mut1) gave +0.062 log2, and an unscaled pair (ATAC ctrl1/mut1) gave +0.045. It is not used for inference.
   - Means of rnorm tracks would not share a 99th percentile in any case. Provenance statements in the table below come from hashes (Astra) and from gst_scale.

## Factors relative to depth (log2 mutant/control of autosomal totals)

| Set | Factor | Pair range or composition | Reading |
|---|---:|---|---|
| Adult H2AK119ub (plotting) | −0.276 | 4 dates, −0.435 to −0.172 | Percentile factor, well above noise |
| Adult H3K27ac (plotting) | +0.151 | 3 dates, −0.048 to +0.342 | Percentile factor |
| Adult H3K27me3 (plotting) | +0.237 | 3 dates, +0.160 to +0.378 | Percentile factor |
| Adult ATAC (plotting) | +0.009 | not rule-scaled | Noise reference |
| P12 H2AK119ub / H3K27ac / H3K27me3 | −0.176 / +0.075 / +0.305 | 2 runs each | — |
| Adult MeCP2-GST / P13 / P12 | −0.105 / +0.053 / +0.023 | — | — |
| RING1B, H3K36me2, H3K36me3 | +0.097, −0.054, −0.192 | 1 run each | — |
| H2A.Z, H2A.Zac, H2A.Zub (adult) | −0.222, −0.038, −0.286 | 1 run each | — |
| H2A.Z, H2A.Zac, H2A.Zub (early) | +0.071, +0.463, −0.248 | 1 run each | — |
| Merged H2AK119ub (sdsc = ref) | −0.152 | Numbered ctrl4 (2024-07-25) vs mut2 (2024-01-03); both rule-scaled | Single pair ±0.10; consistent with −0.276 |
| Merged MeCP2 | −0.211 | Mean of 8 rnorm tracks per genotype (gst_scale) | Percentile-derived |
| Merged H3K27ac | −0.089 | Ctrl = numbered ctrl1; mutant composition unknown | Within noise |
| Merged H3K27me3 / ATAC / H3K4me3 | −0.008 / +0.036 / −0.015 | Unknown composition; ATAC not rule-scaled | Within noise |

[All values](results/offsets_by_mark.tsv). Unit `offset_marks` computes these independently.

**Factors measured on the numbered tracks cannot be carried over to consumers of the merged files.** For several merged pairs the measured factor is within noise, and their percentile provenance is unknown.

## Quantified effects

| # | Consumer and statement | Lab scale (reproduced) | Factor removed | Reading |
|---|---|---|---|---|
| Q1 | Astra `nuclear/phenotypes.py:78` → `timing.md` line 55. **H3K27ac** at the Zhao ED9c Etv1-loss / Etv1-gain sites (each library rescaled; 5 v 5 libraries) | 390/559 and 338/496 sites negative; ratio-of-means effects −0.370 and −0.478 | 446/559 and 376/496; −0.558 and −0.667 | Same direction, 40–51% larger. Loss-minus-gain difference stays +0.109 |
| | Same sites, adult **H2AK119ub** (6 v 6) | +0.209 and +0.213 | +0.454 and +0.458 | About 2.2× larger. The difference between sets stays −0.004 |
| | Same sites, P12 **H2AK119ub** (not stated in timing.md) | −0.017 and +0.146 | +0.158 and +0.320 | Sign flips for the loss set |
| Q2 | Lab Hi-C `fig1_compartment_tad.py:113` (linear TAD deltas from `tad_signal.py`, ref pair). **dPC1 vs dK119ub span**, 4,709 TADs | Pearson −0.129, Spearman −0.185; 1,396 TADs gain | At −0.152: −0.081, −0.145, 1,885 gain. Across plausible factors 0 to −0.35: Pearson −0.113 to −0.027, Spearman −0.171 to −0.111, 1,555 to 2,492 gain | Sign of the correlation holds; strength is scale-dependent. The majority TAD direction flips at about −0.3. dK27ac and dK27me3 change little ([sweep](results/q2_sensitivity.tsv)) |
| Q3 | Lab methylation 67b (`section_67…R:268`). 356 MeCP2-GST-up / no-methylation genes, one-sample Wilcoxon | H3K27ac median −0.242 (p 1.7e−12); H3K27me3 +0.162; ATAC +0.074 | With the merged-pair factors: −0.153 (p 1.9e−6); +0.170; +0.038 | The statistic is sensitive by construction. For these files the factors are within noise, and ATAC is not rule-scaled, so **no demonstrable percentile effect** |
| Q4 | Lab early-modality §96 (`section_96…R:130`), 113 escaper peaks. Spearman of delta with RNA | H3K27ac +0.304, H3K27me3 −0.384, ATAC +0.337 | +0.297, −0.385, +0.347 | Invariant within 0.011. Per-peak signs move with the percentile-derived factors: MeCP2-GST positive at 42/113 → 67/113 (mean −0.18 → +0.38); H2AK119ub 46/113 → 53/113 (mean −0.79 → −0.08) |
| Q5 | Astra `regulatory_dna/geography.py:58` "rise" set (adult DiffBind gain and track ub_d ≥ 0.10) | Split 11: 822 higher-H3K4me3/RING1B and 2,020 lower-H3K27ac windows; mean ub_d +0.36 / +0.52; unweighted DNA contrast −19.52 | 954 and 2,176 windows (+288 of 2,842, +10%; the two groups +16% and +8%; none removed); mean ub_d +0.51 / +0.68; contrast −19.66 | Contrast moves by 0.12–0.16 points in all 4 assignments. The weighted −8.62/+6.28 was not rerun |

Code: [Q1](code/q1_ed9c.py) · [Q2](code/q2_hic_tad.py) and [sensitivity](code/q2_sensitivity.py) · [Q3](code/q3_section67.py) · [Q4](code/q4_section96.py) · [Q5](code/q5_geography_ub.py). Results are in `results/q*.tsv` and logs in `logs/q*.log`. Each lab-scale value matched the reported number before the factor was removed.

**Rule for reading other statements.** Removing a factor multiplies the mutant track by 2^(−factor).
- **Negative factor** (H2AK119ub, MeCP2-GST, H3K36me3, H2A.Z, H2A.Zub, CTCF): lab-scale gains are conservative, while lab-scale losses can shrink or flip.
- **Positive factor** (numbered H3K27ac, H3K27me3, RING1B, early H2A.Zac): lab-scale losses are conservative, while lab-scale gains can shrink or flip.

Two examples:
- Astra's "both early- and late-active sets lose adult H3K27ac on the supplied scale" (`nuclear/timing_strength.py:68`) can only get stronger.
- The polycomb track-based H3K27me3 increase counts (`polycomb/code/joint.py:43`, `me3_d > 0, 0.5, 1`) are inflated. The polycomb headline (1,897/4,752) comes from the raw-fragment model instead.

## Findings

1. **Q1, major, reproduced.** The absolute adult H3K27ac and H2AK119ub effects at the Etv1 ED9c site sets (`nuclear/timing.md`) depend on scale.
   - H3K27ac: −0.370 → −0.558 and −0.478 → −0.667. H2AK119ub: about ×2.2. Directions and between-set differences hold.
   - The factors are the well-established 5 v 5 and 6 v 6 percentile offsets. Per-library noise averages over the libraries.
2. **Q2, minor, reproduced.** The strength of the Hi-C Figure 1 dPC1–dK119ub TAD correlation is scale-dependent (Pearson −0.129 on the lab scale, −0.027 to −0.113 across plausible factors). Its sign holds.
   - The fraction of TADs "gaining" H2AK119ub runs from 30% to 53%.
   - `f1_correlations.csv` is not on disk, so use in the paper is unconfirmed.
   - The ref H2AK119ub pair is one control library against one mutant library from different dates, which is a separate weakness.
3. **Q4, minor, reproduced.** The §96 correlations are invariant. The per-peak MeCP2-GST and H2AK119ub gain/loss counts at escapers are scale-dependent, and the MeCP2-GST mean changes sign.
4. **Q5, minor, reproduced.** The geography "rise" selection is offset-sensitive in membership (+10%) but not in its DNA contrast. Astra's raw-count reselection already supersedes it.
5. **Q3, note.** The §67b statistic is sensitive by construction, but no percentile factor is demonstrable for the merged H3K27me3, H3K27ac and ATAC files it reads.
6. **Merged-file provenance, note.** Merged SDSC/ref files differ in composition: single libraries, means of rnorm tracks, or unknown. Any correction has to be computed for the exact pair. For unknown pairs, state the ±0.10 noise floor.
7. **Median-rescaled lab analyses, note.** Sections 18, 59, 67a and 87, ABC K119ub, loop-anchor K119ub and the P12 gene-body limma are invariant to the percentile factor. Their "vs zero" statements mean "relative to the median region", which is a third scale, neither depth nor percentile.
8. **Bap1 manuscript Figure 1, sensitive.** Already quantified by Opus; not repeated here.

## Not checked

- The weighted −8.62/+6.28 geography estimate. Rerunning it needs Astra's screening and calibration code, which writes into Astra's folder.
- Sections 65 and 55 and `add_mecp2_tad_signal.R` (MeCP2-GST). These belong to unit `gst_scale`.
- The 121 files that name tracks but are not individually classified, especially 53 polycomb and 11 non-CG scripts. I classified their three patterns from representative scripts: thresholds on `_d` are sensitive, terciles near-invariant, and reference-peak self-scaling invariant.
- Eomes promoter absolute effects (`cell_identity/chromatin.py:30`). Removing the factors would deepen the H3K27ac loss and enlarge the H2AK119ub gain, so nothing was recomputed.
- Provenance of the Figure 1J/1M/1N notebooks and of the Illustrator layouts.
- The equal-RPKM-total assumption for every mark. **Neither scale is per nucleus.**

## Proposed register entries (for primary Opus)

- **OC1.** 675 files screened, 73 uses classified individually, 30 sensitive. Lab methylation and Hi-C-paper figures are mostly invariant through median rescaling or control-only ranks; Astra's uses are mostly within-library. Evidence: `consumers.tsv`, `results/dispositions.tsv`.
- **OC2.** The ED9c absolute effects in Astra's nuclear/timing.md are 40–51% larger for H3K27ac and about 2.2× for H2AK119ub on the depth scale. Directions and set differences hold. Action: label these as lab-scale values or report both scales.
- **OC3.** The Hi-C Figure 1 dPC1–dK119ub correlation has the same sign but a scale-dependent strength. Action: if it is used, compute it from replicate tracks with log ratios or depth scaling.
- **OC4.** The §96 per-peak MeCP2-GST sign at escapers flips with scale (mean −0.18 → +0.38). The correlations are invariant.
- **OC5.** The geography "rise" set gains 10% more windows with the offset removed. Its DNA contrast is unchanged, and the selection is already superseded by the raw-count reselection.
- **OC6.** Merged files differ in composition, and factors must be measured per pair. Single-pair factors below 0.2 are within the depth-total noise floor (±0.10).
