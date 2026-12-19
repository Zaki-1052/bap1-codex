<!-- research/reviews/opus_audit/SUMMARY.md -->
# Closing audit: what changed

Opus closing audit, December 19, 2026, 16:00–21:xx UTC. It covered the settle items, Opus's own code and claims, lab analyses behind the BAP1, methylation and Hi-C manuscripts that earlier audits had not covered, Astra's studies without outside review, and the normalization stretch goal. About 40 auditor and verifier agents ran in five workflows.

- **Row-level evidence and verification status:** [README.md](README.md).
- **Unit folders** (code, logs, results, verifier reports): [offset_marks/](offset_marks/), [chromhmm/](chromhmm/), [parmar_method/](parmar_method/) and the rest in this directory.
- **Status of these checks:** they come after the outcomes were seen, so they look for defects and measure sensitivity. None is a prospective test.
- **Pending verifiers:** items marked *(verifier pending)* had not yet been checked by a second agent when this summary was written.

## 1. Opus's own results

| Item | Before | After audit | Status |
|---|---|---|---|
| Finding 3: H3K27me3 share gain at active sites gaining H2AK119ub vs sites without a call | +1.14 vs +0.48 (excess 0.66), "consistent with H2AK119ub-dependent PRC2 recruitment" | Excess about +0.4 after balancing acetylation level and loss, H2AK119ub level and width (range +0.13 to +0.45 by method; 4/4 pairs positive). At equal H2AK119ub change, H3K27ac loss predicts H3K27me3 gain by +0.47 to +0.56 (4/4). Two partly separable associations; no H2AK119ub-specific reading | Verified ([me3_matching](me3_matching/README.md)) |
| RING1B class effects | Hox −0.66 raw, −0.34 scaled; domains −0.42; ub-up +0.40; ub-down −0.20 | Raw losses mix two signal-fraction groups (−0.08 vs −0.77). Scaled Hox (−0.43 on the 260810 pairs) rests largely on one mutant (mut3 −0.65; mut1/mut2 −0.27/−0.35, similar to the control scatter −0.25/+0.33/−0.12); a three-pairing null cannot judge it, so it is not established. **Robust: RING1B gain at H2AK119ub-gained sites (+0.40)**; ub-down borderline. Reported on Cole's three 260810 pairs, with the 260430 pair as a sensitivity | Verified ([ring1b_propagation](ring1b_propagation/README.md)) |
| Gene-body H2AK119ub (depth scale) | median −0.20 (68% negative), aggregate −0.01 | −0.23 (70%), aggregate −0.04 (fragment-length bias corrected) | Verified ([code_delegates_1](code_delegates_1/README.md)) |
| H3K27me3 regions minus matched quiet windows | −0.33 to −0.38 | −0.28 to −0.41 depending on masking and filter choices | Verified |
| Lab-scale offsets | H3K27ac +0.155; H3K27me3 dates +0.374/+0.164/+0.171 | +0.152; +0.159 (2024-01-03), +0.379 (2024-07-25), +0.172; mean +0.236 unchanged; float32 and track-order bugs fixed and rerun | Verified, fixed |
| Lab-BAM fragment files (P12, RING1B) | half of proper pairs | All pairs; effects move ≤0.04 | Fixed; rerun in [fix_rerun](fix_rerun/README.md) |
| O2 timing control-developmental change, level strata | used selection-date controls; level not held out | Held out: H3K27ac +1.45 vs +0.82, H2AK119ub +0.45 vs +0.12; lowest-decile H3K27ac −0.12 | Fixed; rerun |
| Panel D (activity scaling) | ub +0.08 → +0.46 | Like-for-like hold-out +0.07 → +0.44; trend unchanged | Verified |
| P12 H3K27me3 "weak-IP; every bound class falls" | stated | False: active sites and other ub peaks rise in all pairs; the weak-IP pattern fits one of two dates | Verified |
| ESC comparison "excludes one-eighth of the ESC contrast" | 4-date interval | Library level excludes about one-quarter; an ESC-sized depletion is still excluded | Verified |
| Adult H3K27me3 domain loss "4/4 pairs" | stated | 3/3 dates; library-level interval [−0.51, +0.03]; −0.24 → about −0.17 to −0.24 without the Cre-positive control's pair | Verified |
| Background-model range for domains' signal-pool share | −0.57 to +0.44 | −0.57 to about +1.7 | Verified |
| IgG background (O5) | "IgG mut vs ctrl" | Cole's IgG files are the same tracks; neither IgG library is a Bap1 mutant, so that contrast carries no genotype information. Shape conclusions unchanged (0.94–1.48× territory) | Verified ([igg_new](igg_new/README.md)) |

**Withdrawn during the audit:**
- Ctrl3 "probably heterozygous" (19:30). Cole: Cre-positive, Bap1-intact. One low value among about 30 controls does not overrule the record.
- RING1B "two mutants not deleted" (19:58). The read counts included unflagged PCR duplicates; deduplicated, the genotype cannot be determined.

**Unchanged:**
- The lab percentile offset (H2AK119ub −0.276, reproduced blind).
- Activity-graded H2AK119ub gain at active elements.
- About half of the adult change present at P12.
- The megabase map (not a background effect; IgG shape flat, r −0.03).
- No independent regional RNA link.

## 2. Sample and label integrity

- **DNA methylation, Hi-C and RNA:** all 68 libraries carry their labelled Bap1 state. Cre evidence agrees in each assay. ([genotype_sweep_dna_hic_rna](genotype_sweep_dna_hic_rna/README.md), verifier pending.)
- **Chromatin:** 248 libraries checked, with 1 corroborated disagreement: **ATAC_mut1** (2025-03-10) retains 0.59 (0.37–0.91) of the floxed core with near-control Cre signal, a diluted mutant. ([genotype_sweep_chromatin](genotype_sweep_chromatin/README.md), verified.)
- **Early H2A.Zac mut3 and H2A.Zub mut2 carry each other's antibody profile**, in BAMs and plotted bigwigs. This affects only Astra's exploratory covariate sets.
- **The 2024-07-25 Cre-positive, Bap1-intact control animal** (Cole's note) appears in H2AK119ub (Ctrl3), H3K27me3 (Ctrl2) and adult RNA (Ctrl6, which expresses cre).
- **Unexplained:** H2AZ_adult_ctrl5 has 0 floxed-core reads, and the 260812 "Bap1 mut" H3K27ac library shows no deletion (tissue and age unrecorded).
- **Genetic background** ([snp_blocks](snp_blocks/README.md), verified): every animal carries segregating non-B6 segments (colony B6J;B6N mixed). Only a Math1-Cre-linked block at chr8:~47.5–69 Mb tracks genotype; it lies outside the lab's Cre exclusion list and explains none of the reported results tested (megabase map, Hox, chemosensory clusters, RNA). H3K27me1 libraries contain 1–4% BALB/c-like reads (balanced by genotype; possibly reagent-derived).
- **Upstream peak calling:** all 30 adult SEACR peak files were called on all fragments with duplicates kept, as the Methods state ([seacr_adult](seacr_adult/README.md)).

## 3. BAP1 manuscript (cerebellum histone paper)

The percentile ("rnorm") rule produced nearly every plotted CUT&RUN track (220/238), with genotype offsets per mark ([offset_marks](offset_marks/README.md)):

| Mark | Offset |
|---|---:|
| H2AK119ub | −0.28 |
| H3K27ac | +0.15 |
| H3K27me3 | +0.24 |
| H2A.Z | −0.22 |
| H2A.Zub | −0.29 |
| H3K36me3 | −0.19 |
| MeCP2-GST | −0.21 |
| P12 H2AK119ub | −0.17 |
| P12 H3K27me3 | +0.30 |

DiffBind calls on BAMs are on the library-size scale and unaffected. Panel-level consequences:

| Panel or statement | Finding | Status |
|---|---|---|
| **1J, 1M** (H2AK119ub down in H3K27me3 regions and gene bodies) | The Parmar 2025 method uses percentile tracks, so the offset is inherited. On equal track totals down calls and effect sizes halve (late H3K27me3 regions 9,916/456 → 4,888/1,238). Down outnumbers up only while the mutant total is below about 1.07–1.15× the equal-total scale. That break-even lies inside the range of unvalidated scales (−0.28 to +0.65), so the sign is not identified by these data. If the total per nucleus is unchanged, as the blot is taken to show, 1J/1M keep their direction at about half the size | Verified ([parmar_method](parmar_method/README.md)) |
| **1L** (H2AK119ub down in ChromHMM bivalent state) | Lab scale −0.22; depth scale +0.02; 0/4 dates fall | Verified ([chromhmm](chromhmm/README.md)) |
| 1I, 2C, 4E, 4F, 4J (ChromHMM panels) | Directions hold; magnitudes shift about ±0.2. The 4J "bivalent promoters" are mostly not promoters (19.5% of segments near a coding TSS). Legends cite the MACS2 reference for ChromHMM | Verified |
| **4H / S7D** (H3K27ac up within H3K27me3 peaks; "euchromatinized") | Within the same libraries H3K27ac share rises nearly as much in quiet chromatin as in H3K27me3 peaks (+0.19 vs +0.28), so 'heterochromatin became euchromatinized' overstates a specific excess of about +0.09; a few hundred specific peaks remain | Verified ([crossmark_diffbind](crossmark_diffbind/README.md)) |
| 4C (H3K27me3 up within H3K27ac peaks) | Stands under every normalization (13–18 up per down against bulk references) | Verified |
| S7A/S7C, S1D/S3A/S4A PCA "genotype explains most variance" | By construction (FDR<0.05 sites only). On all sites, collection run or date is PC1 | Verified ([diffbind_runs](diffbind_runs/README.md)) |
| Text, line 118 "12%" | True only for full-peak DiffBind (5,097/41,392); 401 bp version 4.0% | Verified |
| Text, line 144 "slightly more H3K27me3 down" | True only for 401 bp windows; full peaks about 2.1-fold | Verified |
| Text, line 144 "more perturbed over time" | Not supported by call counts in either version (P12 > adult); only the 401 bp share of tested regions weakly supports it | Verified |
| Text, line 60 "12% of heterochromatic loci" | Under full peaks the 12% is the all-region denominator (24–29% of heterochromatic regions); under 401 bp windows 10–11% of heterochromatic windows | Verified |
| 1D (promoters more commonly depleted of H2Aub) | Holds only relatively (14.5% vs 11.8% down); promoter peaks were up 2,760 vs down 1,177 | Verified ([chipseeker](chipseeker/README.md)) |
| S6D (ATAC gains at promoters) | Against unchanged peaks, gains are under-represented at promoters (24.1% vs 28.9%); holds only against losses | Verified (minor unless the drawn bar shows it) |
| 3C (adult H3K27me3 losses "similarly distributed to invariant") | Not similar (intron +9 points) | Verified |
| S2 RING1B heatmaps; RING1B "more lost than gained" | Only matrices found use the 260430 pair (Cole: ignore). The 3v3 loss/gain balance flips under RLE (789/1,061 → 1,923/1,112) | Verified |
| Methods: normalization | Script takes the 99th percentile of all non-zero bins with a 158-interval mask, not "local maxima" with 271 regions. The factor is genotype-systematic, not "small, non-compensating" | Verified |
| ChIPseeker window | ±1 kb promoter window (not the default ±3 kb), unstated | Verified |

| S6A–C, 4K/4L (ATAC counts) | Text uses the full-peak table (12.2% up, 5.5% down: "6%" should be 5%); the volcano/MA plots and 4K/4L region sets come from a 401 bp run (7,620 up, 3,744 down). Full-peak table counted mates as reads (about 11% more calls). The 2:1 gain-to-loss ratio depends on normalization (about 1:1 under RLE/TMM); individual changes replicate across dates; vector reads cannot make peaks | Verified ([atac_counts](atac_counts/README.md)) |

## 4. Methylation manuscript

| Result | Finding | Status |
|---|---|---|
| 1. Increased MeCP2-GST binding; none in young | Peak-level UP≫DOWN robust on six scales. Gene-body "drop" (−0.32, 96% of genes) is about two-thirds scale plus pooling (−0.08 to −0.21 by batch on depth scales). Young effect is a bound: P13 at most about 10–14% of adult at adult-up sites; not a power artefact. Archived "0 vs 8,248" is not like-for-like. February and August adult tables are the same 14 libraries. Age contrasts aliased with sequencing run | [gst_scale](gst_scale/README.md) verified; [gst_young](gst_young/README.md), [gst_runs](gst_runs/README.md) verifiers pending |
| 4. DMR contexts and sex | Context counts reflect feature number, information and overlap; binomial call fractions inflated (gene bodies 52.6% → 41.6%); CpG islands and TSSs mostly unmeasured; the **PCA sex difference is chrX** (autosomal sex effect small, about 40 islands); chrX/chrY never excluded; GO without a universe inflates terms 3.8-fold | Verified ([meth_result4](meth_result4/README.md)) |
| 5. Coordinated changes, promoters, MeCP2 Down at Polycomb | Magnitudes and prevalence are selection-conditional (+1.72 → +0.84 pp; 78.7% → 51.9%); "promoter" classes are gene bodies; MeCP2-GST Down peaks enriched (OR 3.1) but not specific to Polycomb (77% elsewhere) | Verified ([meth_result5](meth_result5/README.md)) |

## 5. Hi-C manuscript

| Item | Finding | Status |
|---|---|---|
| Fig 7C/7E/7H, S9D–F (100 kb FitHiC2 trans) | No effective bias correction (1/ICE weights out of FitHiC2 bounds; 95% of loci discarded): the calls are raw-count binomial tests (equivalent to count ≥12–13). Replacement call counts after correction are approximate | Verified ([hic_outside_note](hic_outside_note/README.md)) |
| Fig 7H "76% weakened, net loss" | Inflated by control-heavy edge selection. The adult RING1B⁺ trans loss is real but smaller: pooled edge selection gives log2 ΣO/E −0.33 to −0.36 (published −0.51) and median −0.34 to −0.40 (published −0.66) | Verified (sizes from the verifier) |
| Fig 1 dPC1–dK119ub TAD correlation | Scale-dependent strength (−0.13 → −0.03 to −0.11) | Verified ([offset_consumers](offset_consumers/README.md)) |
| Methods aligner | bwa-mem named; pipeline records say Bowtie2 v2.5.4 via nf-core/hic v2.1.0; merged .hic files carry KR only | Verified |
| Cross-age trans comparisons | P13 trans fraction higher in every library | Note |

## 6. Astra's work

- **Reproduced:** headline numbers in seven studies without outside review, the trans-contact contrasts and the timing contrasts. No change.
- **Interpretation notes:**
  - The late/early H3K27ac sign reversal fits a uniform compression of the late–early difference.
  - The +54% developmental Hi-C magnitude is confounded with sex, batch and trans fraction.
  - The "higher H3K4me3/RING1B" group is H3K4me3-led.
  - Absolute ED9c enhancer effects are scale-dependent.

## 7. Normalization stretch goal

- **Literature** ([norm_literature](norm_literature/README.md), verified): Cole's premise is right. An end-added spike corrects library preparation, not lysis. But the percentile rule also removes lysis only by assuming top-peak height is invariant, and Bap1 gains violate that.
- **Computation** ([norm_compare](norm_compare/README.md), verified): nine retrospective methods, validated on the fly-calibrated ESC Bap1-KO data. **None recovers the calibrated ESC H2AK119ub rise.** The lab percentile rule recovers about 4% of it (+0.06/+0.07 of +1.43/+1.72). For the adult data, the H2AK119ub scale spans −0.28 (lab) to +0.38 across methods that do not rely on background bounds, and to +0.65 with them. Across that range, domains, quiet chromatin and gene bodies change sign, and down calls run from 104 to 12,082. Active-site and gained-peak increases hold on every scale.
- **Recommendation:**
  - Report within-library contrasts.
  - Show absolute statements across stated scales, with break-even values.
  - Make one per-reaction measurement: DNA quantified at the end of the reaction with a calibrated spike-in, an IgG per genotype, replicate tubes and an efficiency control (design in [norm_literature/review.md](norm_literature/review.md)), or quantitative H2AK119ub/H2A in the same nuclei.

## 8. Operational notes

- `/data/fastq` (lab) was emptied at 20:01:35 UTC during the audit. This sandbox cannot write there; the cause is outside this session.
- An unused third adult RING1B experiment (260522, index 41–44) exists as tracks.
- Several agents reported the advisor tool rate-limited.
