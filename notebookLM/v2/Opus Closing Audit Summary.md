# Opus Closing Audit Summary

<!-- research/reviews/opus_audit/SUMMARY.md -->
# Closing audit: what changed

Opus closing audit, December 19, 2026, from 16:00 UTC (last verifier report about 22:45 UTC). It covered the settle items, Opus's own code and claims, lab analyses behind the BAP1, methylation and Hi-C manuscripts that earlier audits had not covered, Astra's studies without outside review, and the normalization stretch goal. About 75 auditor and verifier agents (38 units, each checked by a verifier) ran in six workflows, followed by a final fact-check workflow.

- **Row-level evidence and verification status:** [README.md](README.md).
- **Unit folders** (code, logs, results, verifier reports): [offset_marks/](offset_marks/), [chromhmm/](chromhmm/), [parmar_method/](parmar_method/) and the rest in this directory.
- **Status of these checks:** they come after the outcomes were seen, so they look for defects and measure sensitivity. None is a prospective test.
- **Pending verifiers:** none. The last, align_filters (register row AF; finished about 22:45 UTC), confirmed that DiffBind summit counting counts each mate as a read: P12 H2AK119ub gives 2,044 calls (1,884 up / 160 down) with fragment counting against 2,838, and RING1B calls fall from 1,850 to 1,310 after deduplication.

**What "Verified" means here.** A second agent (the same model as the auditor, with a separate context) re-derived the auditor's numbers by its own route, saw the auditor's result, and tried to refute it. Primary Opus read every result and re-derived three lab-facing majors directly from source files:
- the Figure 1L state-3 values (`chromhmm/results/state_genotype_scale.tsv`);
- the FitHiC2 log line "Out of 24639 loci 23512 were discarded with biases not in range [0.5 2]" (`fithic_trans/ctrl_100_out/FitHiC.fithic.log`, median bias 286);
- the 12% count, 5,097 of 41,392 adult H2AK119ub regions at FDR<0.05 with Fold<0 (`mariner_hi-c/peaks/diffbind/K119ub_diffbind_results_summit_appended_ap.txt`).

None of this is review by a different model or an independent laboratory.

## 1. Opus's own results

| Item | Before | After audit | Status |
|---|---|---|---|
| Finding 3: H3K27me3 share gain at active sites gaining H2AK119ub vs sites without a call | +1.14 vs +0.48 (excess 0.66), "consistent with H2AK119ub-dependent PRC2 recruitment" | Excess about +0.4 after balancing acetylation level and loss, H2AK119ub level and width (range +0.13 to +0.45 by method; 4/4 pairs positive). At equal H2AK119ub change, H3K27ac loss predicts H3K27me3 gain by +0.47 to +0.56 (4/4). Two partly separable associations; no H2AK119ub-specific reading | Verified ([me3_matching](me3_matching/README.md)) |
| RING1B class effects | Hox −0.66 raw, −0.34 scaled; domains −0.42; ub-up +0.40; ub-down −0.20 | Raw losses track each pair's signal fraction (R_quiet 1.04, 0.91, 0.59, 0.70; r 0.86 with raw Hox), largest in mut3 and the 260430 pair; the p2 Hox loss also reflects ctrl2's high Hox enrichment. Scaled Hox (−0.43 on the 260810 pairs) rests largely on one mutant (mut3 −0.65; mut1/mut2 −0.27/−0.35, similar to the control scatter −0.25/+0.33/−0.12); a three-pairing null cannot judge it, so it is not established. **Robust: RING1B gain at H2AK119ub-gained sites after signal-fraction scaling (+0.42 on the 260810 pairs; +0.40 on all four)**; ub-down borderline. Reported on Cole's three 260810 pairs, with the 260430 pair as a sensitivity | Verified ([ring1b_propagation](ring1b_propagation/README.md)) |
| Gene-body H2AK119ub (depth scale) | median −0.20 (68% negative), aggregate −0.01 | −0.23 (70%), aggregate −0.04 (fragment-length bias corrected) | Verified ([code_delegates_1](code_delegates_1/README.md)) |
| H3K27me3 regions minus matched quiet windows | −0.33 to −0.38 | −0.28 to −0.41 depending on masking and filter choices | Verified |
| Lab-scale offsets | H3K27ac +0.155; H3K27me3 dates +0.374/+0.164/+0.171 | +0.152; +0.159 (2024-01-03), +0.379 (2024-07-25), +0.172; mean +0.236 unchanged; float32 and track-order bugs fixed and rerun | Verified, fixed |
| Lab-BAM fragment files (P12, RING1B) | half of proper pairs | All pairs; effects move ≤0.04 | Fixed; rerun in [fix_rerun](fix_rerun/README.md) |
| O2 timing control-developmental change, level strata | used selection-date controls; level not held out | Held out: H3K27ac +1.45 vs +0.82, H2AK119ub +0.45 vs +0.12; lowest-decile H3K27ac −0.12 | Fixed; rerun |
| Panel D (activity scaling) | ub +0.08 → +0.46 | Like-for-like hold-out +0.07 → +0.44; trend unchanged | Verified |
| P12 H3K27me3 "weak-IP; every bound class falls" | stated | False: active sites and other ub peaks rise in all pairs; quiet chromatin rises on one of two dates only, so the weak-IP pattern fits one date at most, and only partly | Verified |
| ESC comparison "excludes one-eighth of the ESC contrast" | 4-date interval | Library level excludes depletions larger than about one-quarter (27%) of the ESC contrast; an ESC-sized depletion is still excluded | Verified |
| Adult H3K27me3 domain loss "4/4 pairs" | stated | 3/3 dates; library-level interval [−0.51, +0.03]; −0.24 → −0.22 (−0.25 → −0.23 by date) without the Cre-positive control's pair; domain minus unmarked −0.29 → −0.24 | Verified |
| Background-model range for domains' signal-pool share | −0.57 to +0.44 | −0.57 to about +1.7 | Verified |
| IgG background (O5) | "IgG mut vs ctrl" | Cole's IgG files are the same tracks; neither IgG library is a Bap1 mutant, so that contrast carries no genotype information. Shape conclusions unchanged (0.94–1.48× territory) | Verified ([igg_new](igg_new/README.md)) |

**Withdrawn during the audit:**
- Ctrl3 "probably heterozygous" (19:30). Cole: Cre-positive, Bap1-intact. One low value among about 30 controls does not overrule the record.
- RING1B "two mutants not deleted" (19:58). The read counts included unflagged PCR duplicates; deduplicated, the genotype cannot be determined.

**Unchanged:**
- The lab percentile offset (H2AK119ub −0.276, reproduced blind).
- Activity-graded H2AK119ub gain at active elements.
- At the canonical elements, P12 already shows 45% of the adult H2AK119ub gain and 33.5% of the H3K27ac loss.
- The megabase map (the IgG shape is uncorrelated with it, r −0.03, and flat after blacklist masking; a background-fraction change explains at most 28–44% of its variance).
- No independent regional RNA link.

## 2. Sample and label integrity

- **DNA methylation, Hi-C and RNA:** all 68 libraries carry their labelled Bap1 state. Cre evidence agrees in each assay. ([genotype_sweep_dna_hic_rna](genotype_sweep_dna_hic_rna/README.md), verified for 50 of 68 rows; the P11/P12 RNA and pilot EM/WGBS rows were not rechecked.)
- **Chromatin:** 248 libraries checked, with 1 corroborated disagreement: **ATAC_mut1** (2025-03-10) retains 0.59 (0.37–0.91) of the floxed core with low Cre-transgene signal (about a third of the other mutants'), a diluted mutant whose DNA is a mixture. ([genotype_sweep_chromatin](genotype_sweep_chromatin/README.md), verified.)
- **Early H2A.Zac mut3 and H2A.Zub mut2 carry each other's antibody profile**, in BAMs and plotted bigwigs. This affects only Astra's exploratory covariate sets.
- **The 2024-07-25 Cre-positive, Bap1-intact control animal** (Cole's note) appears in H2AK119ub (Ctrl3) and adult RNA (Ctrl6, which expresses cre; matched by SNPs), and probably in H3K27me3 (Ctrl2) and H2A.Z (ctrl_1) (shared label and Cre carriage).
- **Unexplained:** H2AZ_adult_ctrl5 has 0 floxed-core reads, and the 260812 "Bap1 mut" H3K27ac library shows no deletion (tissue and age unrecorded).
- **Genetic background** ([snp_blocks](snp_blocks/README.md), verified): every animal carries segregating non-B6 segments (colony B6J;B6N mixed). Only chr8 tracks genotype (associated windows chr8:33–71 Mb; the tightly Math1-Cre-linked core, about 47.5–69 Mb, lies outside the lab's Cre exclusion list except for the 175 kb insertion site). It does not explain the megabase map, Hox or chemosensory results; an RNA enrichment in the core is not detected but not excluded (OR 1.62, 95% CI 0.77–3.08). H3K27me1 libraries contain 1–4% BALB/c-like reads (balanced by genotype; possibly reagent-derived).
- **Upstream peak calling:** all 30 adult SEACR peak files were called on all fragments with duplicates kept, as the Methods state ([seacr_adult](seacr_adult/README.md)).

## 3. BAP1 manuscript (cerebellum histone paper)

The percentile ("rnorm") rule produced nearly every plotted CUT&RUN track (220 of 238 plotted tracks lie on its 0.01 grid; the rest are 12 ATAC, 2 P12 H3K4me3 references and 4 averaged proxies), with genotype offsets per mark ([offset_marks](offset_marks/README.md)):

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
| **1J, 1M** (H2AK119ub down in H3K27me3 regions and gene bodies) | The Parmar 2025 method uses percentile tracks, so the offset would be inherited (inferred; the 1J/1M notebook is not on disk). On equal track totals down calls and effect sizes halve (late H3K27me3 regions 9,916/456 → 4,888/1,238). Down outnumbers up only while the mutant total is below about 1.07–1.15× the equal-total scale. That break-even lies inside the range of unvalidated scales (−0.28 to +0.38 without background bounds; +0.65 with the unsupported bounds), so the sign is not identified by these data. If the total per nucleus is unchanged, as the blot is taken to show, 1J/1M keep their direction at about half the size | Verified ([parmar_method](parmar_method/README.md)) |
| **1L** (H2AK119ub down in ChromHMM bivalent state) | In ChromHMM state 3 segments (±5 kb): lab −0.22, depth +0.02, 0/4 dates fall. The peak-defined bivalent class (control H3K27me3 + H3K4me3 bins) falls on both scales (depth −0.15, lab −0.43), so the statement depends on the region set as well as the scale | Verified ([chromhmm](chromhmm/README.md)); re-read by primary Opus |
| 1I, 2C, 4E, 4F, 4J (ChromHMM panels) | Directions hold; magnitudes shift about ±0.2. The 4J "bivalent promoters" are mostly not promoters (19.5% of segments near a coding TSS). Legends cite the MACS2 reference for ChromHMM | Verified |
| **4H / S7D** (H3K27ac up within H3K27me3 peaks; "euchromatinized") | Within the same libraries H3K27ac share rises nearly as much in quiet chromatin as in H3K27me3 peaks (+0.19 vs +0.28), so 'heterochromatin became euchromatinized' overstates a specific excess of about +0.1 (+0.08 to +0.15 by reference), carried mainly by the 2025-04-01 pair; against local-flank or remote references 73–98 peaks remain called up (374–380 with a date term) | Verified ([crossmark_diffbind](crossmark_diffbind/README.md)) |
| 4C (H3K27me3 up within H3K27ac peaks) | Direction stands under every reference (about 13–18 up per down against closure and remote references); the gain is regional, as large in 5–20 kb flanks (+0.71 vs +0.69; median −0.05 against that neighbourhood), so it is not peak-specific | Verified |
| S7A/S7C, S1D/S3A/S4A PCA "genotype explains most variance" | The displayed genotype variance is by construction (FDR<0.05 sites only). On all sites genotype still separates samples: on PC1 for S7A and P12 H3K27ac/H3K27me3, on PC2 for S7C and P12 H2AK119ub, where collection date or run is PC1 | Verified ([diffbind_runs](diffbind_runs/README.md)) |
| Text, line 118 "12%" | True only for full-peak DiffBind (5,097/41,392); 401 bp version 4.0% | Verified |
| Text, line 144 "slightly more H3K27me3 down" | True only for 401 bp windows; full peaks 2.1–2.2-fold more down | Verified |
| Text, line 144 "more perturbed over time" | Not supported by call counts in either version (P12 > adult); only the 401 bp share of tested regions weakly supports it | Verified |
| Text, line 60 "12% of heterochromatic loci" | Under full peaks the 12% is the all-region denominator (24–29% of heterochromatic regions); under 401 bp windows 10–11% of heterochromatic windows | Verified |
| 1D (promoters more commonly depleted of H2Aub) | Holds only relatively (14.5% vs 11.8% down); promoter peaks were up 2,760 vs down 1,177 | Verified ([chipseeker](chipseeker/README.md)) |
| S6D (ATAC gains at promoters) | Against unchanged peaks, gains are under-represented at promoters (24.1% vs 28.9%); holds only against losses | Verified (minor unless the drawn bar shows it) |
| 3C (adult H3K27me3 losses "similarly distributed to invariant") | Not similar (intron +9 points) | Verified |
| S2 RING1B heatmaps; RING1B "more lost than gained" | Only matrices found use the 260430 pair (Cole: ignore). The 3v3 loss excess appears only under library-size factors with duplicates kept (789/1,061); it flips under RLE (1,923/1,112) and after deduplication (542/435) | Verified |
| Methods: normalization | Script takes the 99th percentile of all non-zero bins with a 158-interval mask, not "local maxima" with 271 regions. The factor is genotype-systematic (about −0.28 for H2AK119ub), whereas the Methods call the factors "small" ("less than 10%") and say the scaling "is not compensating for a global shift" | Verified |
| ChIPseeker window | ±1 kb promoter window (not the default ±3 kb), unstated | Verified |
| S6A–C, 4K/4L (ATAC counts) | Text uses the full-peak table (12.2% up, 5.5% down: "6%" should be 5%); the volcano/MA plots and 4K/4L region sets come from a summit-window run (99.1% of windows 401 bp; 7,620 up, 3,744 down). Full-peak table counted mates as reads (about 6–8% more calls than fragment counting). The 2:1 gain-to-loss ratio depends on normalization (about 1:1 under RLE/TMM); individual changes replicate across dates; vector reads cannot make peaks | Verified ([atac_counts](atac_counts/README.md)) |

## 4. Methylation manuscript

| Result | Finding | Status |
|---|---|---|
| 1. Increased MeCP2-GST binding; none in young | Peak-level UP≫DOWN robust on six scales. Gene-body "drop" (−0.32, 96% of genes) is about two-thirds scale plus pooling (−0.08 to −0.21 by batch on the read-share scale, negative in each but not resolved within any batch; pooled about −0.11 to −0.12, stratified permutation p = 0.02 one-sided). Young effect is weak: P13 at most about 8–13% of adult at adult-up sites (library-size scale); not a power artefact. P12 (2 v 2) cannot be tested alone; the two young batches together show a small held-out enrichment (stratified permutation p ≈ 0.02, one-sided). Archived "0 vs 8,248" is not like-for-like. February and August adult tables are the same 14 libraries. Age contrasts aliased with sequencing run | [gst_scale](gst_scale/README.md) verified; [gst_young](gst_young/README.md) verified with the bound corrected; [gst_runs](gst_runs/README.md) verified (the February table's library identity is inferred) |
| 4. DMR contexts and sex | Context counts reflect feature number, information, baseline methylation and overlap; binomial call fractions inflated (gene bodies 52.6% → 41.6%); CpG islands and TSSs mostly unmeasured; the **PCA sex difference is chrX** (autosomal sex effects small but not absent: about 42–46 CpG-island, up to 13 TSS and 1–4 gene-body 5mC calls against 0–13 for null contrasts); chrX/chrY never excluded; GO without a universe inflates terms 3.8-fold | Verified ([meth_result4](meth_result4/README.md)) |
| 5. Coordinated changes, promoters, MeCP2 Down at Polycomb | Magnitudes and prevalence are selection-conditional (+1.72 → +0.84 pp; 78.7% → 51.9%); "promoter" classes are gene bodies; MeCP2-GST Down peaks enriched (OR 3.1) but not specific to Polycomb (77% elsewhere) | Verified ([meth_result5](meth_result5/README.md)) |

## 5. Hi-C manuscript

| Item | Finding | Status |
|---|---|---|
| Fig 7C/7E/7H, S9D–F (100 kb FitHiC2 trans) | No effective bias correction (1/ICE weights out of FitHiC2 bounds; 95% of loci discarded): the calls are raw-count binomial tests (equivalent to count ≥12–13). The auditor's replacement call counts are not supported: an approximate corrected FitHiC2 rerun moves anchor calls by +10% and +14% in adults and −15% and −18% at P13 (verifier: partly confirmed) | Verified ([hic_outside_note](hic_outside_note/README.md)) |
| Fig 7H "76% weakened, net loss" | Inflated by genotype-specific edge selection (raw count ≥12 in either genotype; the 305 control-only edges are 98.4% weakened); at matched n about 68–70% weaken (published 76%), with all 3 cKO animals below all 3 controls. The adult RING1B⁺ trans loss is real but smaller: pooled edge selection gives log2 ΣO/E −0.33 to −0.36 (published −0.51) and median −0.34 to −0.40 (published −0.66) | Verified (sizes from the verifier) |
| Fig 1 dPC1–dK119ub TAD correlation (legacy table for dropped panels; no current claim uses it) | Scale-dependent strength (−0.13 → −0.03 to −0.11) | Verified ([offset_consumers](offset_consumers/README.md)) |
| Methods aligner | bwa-mem named; pipeline records say Bowtie2 v2.5.4 via nf-core/hic v2.1.0; merged .hic files carry KR only | Verified |
| Cross-age trans comparisons | P13 trans fraction higher in every library | Note |

## 6. Astra's work

- **Reproduced:** headline numbers in seven studies without outside review, the trans-contact contrasts and the timing contrasts. No change.
- **Interpretation notes:**
  - The late/early H3K27ac sign reversal follows from the control ratio's own sign reversal: mutants retain a smaller share of the late–early difference at both ages. Whether that share differs by age is not identified.
  - The +54% developmental Hi-C magnitude is confounded with sex, batch and trans fraction.
  - The "higher H3K4me3/RING1B" group is H3K4me3-led.
  - Absolute ED9c enhancer effects are scale-dependent.

## 7. Normalization stretch goal

- **Literature** ([norm_literature](norm_literature/README.md), verified): Cole's premise is right. An end-added spike corrects library preparation, not lysis. But that limitation does not favour the percentile scale over other relative scales: the percentile rule removes lysis only by assuming top-peak height is invariant, which for H2AK119ub amounts to asserting 17% less total signal per genome in mutants, an untested assumption.
- **Computation** ([norm_compare](norm_compare/README.md), verified): nine retrospective methods, validated on the fly-calibrated ESC Bap1-KO data. **None recovers the calibrated ESC H2AK119ub rise.** The lab percentile rule recovers about 4% of it (+0.06/+0.07 of +1.43/+1.72). For the adult data, the H2AK119ub scale spans −0.28 (lab) to +0.38 across methods that do not rely on background bounds, and to +0.65 with them. Across that range, domains, quiet chromatin and gene bodies change sign, and down calls run from 104 to 12,082. Active-site and gained-peak increases hold on every scale.
- **Recommendation:**
  - Report within-library contrasts.
  - Show absolute statements across stated scales, with break-even values.
  - Make one per-reaction measurement: DNA quantified at the end of the reaction with a calibrated spike-in, an IgG per genotype, replicate tubes and an efficiency control (design in [norm_literature/review.md](norm_literature/review.md)), or quantitative H2AK119ub/H2A in the same nuclei.

## 8. Operational notes

- The FASTQ files in `/data/fastq` (lab) were removed at 20:01:35 UTC during the audit; the fastqc/multiqc folders and reports remain. This sandbox cannot write there; the cause is outside this session. The Bap1-locus reads from three 260812 libraries survive in `work/retained/opus/fastq_260812_bap1_locus/`.
- The 260522 PRC2/PRC1 panel (EZH2, SUZ12, JARID2, RING1B; index 29–44) exists only as tracks, and all 16 fail an IP-quality gate: about 1× territory in every class, like IgG, while the same code recovers 23–28× bivalent enrichment in 260810 RING1B controls ([prc2_panel](../../investigations/prc2_panel/README.md)). Do not use them as occupancy data.
- Several agents reported the advisor tool rate-limited.
