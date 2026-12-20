# Review - Opus Audit - Genotype Sweep Chromatin - Verify - Overview

Source file: research/reviews/opus_audit/genotype_sweep_chromatin/verify/README.md
# Verification of `genotype_sweep_chromatin`

This is an adversarial verifier delegated by primary Opus. It ran from 20:19 to 20:45 UTC on December 19, 2026. All writes went to this folder and to `work/scratch/opus_audit/genotype_sweep_chromatin_verify/`. Lab data were read only, and no messages were sent. Every command is listed in [COMMANDS.md](COMMANDS.md).

## Verdicts in brief

| ID | Auditor severity | Verdict | One line |
|---|---|---|---|
| GSC-1 RING1B | major | **partly confirmed** | Counts are exact, and per-library "unresolved" is right. The primary had already withdrawn the claim at 19:58. The residual signal is weak: it is limited to flank B and its strength depends on the duplicate key. The three cited supports do not hold. |
| GSC-2 ATAC_mut1 | major | **confirmed** | Exact recount and Cre markers agree. Calibrating against null loci and checking cell-type promoters rules out scatter, test inflation and dissection composition. |
| GSC-3 early H2A.Z swap | major | **confirmed** | Reproduced on another chromosome with other metrics and in the lab bigwigs. Its consumers are exploratory covariate panels; no report headline found. |
| GSC-4 Ctrl3 | minor | **partly confirmed** | The numbers hold. The "corroborated mismatch" and the "fl/+;Cre" rewording conflict with the PI record. The headline count should be 1/248, not 2/248. |
| GSC-5 260812 i18 | minor | **partly confirmed** | Bap1 is intact even against an enrichment-free reference. A label mismatch and the RING1B link cannot be verified. The library shares lanes 4 and 5, not lane 4 only. |
| GSC-6 half parquets | minor | **partly confirmed** | Halving is real. "Intervals too narrow" has the direction wrong: halving widens them. |
| GSC-7 S8 | note | confirmed | i44 bigwig retention is 0.092. |
| GSC-8 Bap1-only | note | partly confirmed | H2AZ_adult_ctrl5 has 0 core reads at any MAPQ. ATAC_ctrl6 is 0.465. |
| GSC-9 /data/fastq | note | partly confirmed | Emptied at 20:01:35. No rm or mv in the auditor's scripts. No copy found where searched. |
| GSC-10 allele | note | unverifiable | Not attempted. |

## Methods (independent of the auditor's code)

- **Fragments.** [v_count.py](v_count.py) pairs mates by query name. It requires both mates to have MAPQ ≥ 30 and imposes no proper-pair flag. The fragment is [min start, max end), assigned by midpoint. The auditor instead used read 1 with |TLEN| and the proper-pair flag.
- **Windows.** The core is GENCODE vM25 ENSMUST00000022458 exon 6 start to exon 12 end, chr14:31,254,033–31,256,791. I rechecked this against the GTF.
- **Readable bases** in the lab's hard-masked mm10: core 2,705; Ld 2,279; promoter 3,707; R 9,447. Flank B is therefore 11,726 readable bp.
- **Intervals.** All odds ratios come from R `fisher.test` (exact conditional) on my own counts ([v_or.R](v_or.R), [v_ctrl3.R](v_ctrl3.R)).
- **Duplicate keys.** Two keys were compared:
  - **ns** collapses on (start, end) without strand. This is the auditor's convention.
  - **st** adds read-1 strand.

  For the 260810 RING1B libraries, adding strand raises i2's unique core-plus-flank-A count from 55 to 82 ([v_diag_keys.log](v_diag_keys.log)). In ATAC it barely changes anything. The CJF37 manifest names NEBNext Ultra II ligation prep for the 260812 libraries. For the 260810 RING1B libraries that kit is inferred, not documented. In ligation libraries both strands of one duplex appear as F1R2 and F2R1, so **ns is the appropriate primary key**. I report st and raw counts only as sensitivities.

## GSC-1 RING1B: partly confirmed (the core claim was already corrected; the residual suspicion is unsupported)

**Reproduction.** With my name-paired fragments and the ns key, all 8 libraries give exactly the auditor's core, flank A and flank B counts ([v_ring1b_keys.tsv](v_ring1b_keys.tsv)). Library-wide duplicate fractions on chr14:30–35 Mb also match to four decimals: 0.409–0.8125 under ns, 0.302–0.719 under st. Exact intervals ([v_or.tsv](v_or.tsv)):

| Contrast (ns key) | Flank A | Flank B |
|---|---|---|
| p1 i2/i1 | 1.73 (0.36–7.14) | 1.98 (0.36–9.47) |
| p2 i4/i3 | 0.65 (0.06–3.63) | 0.52 (0.04–3.59) |
| i2+i4 vs 4 controls | 0.96 (0.31–2.54) | 1.17 (0.34–3.48) |
| i2+i4 vs i6+i10 (auditor's direct contrast) | 2.29 (0.47–14.6), p 0.31 | 5.31 cond. / 5.43 sample (1.02–35.8), p 0.023 |
| i2+i4 vs i6, 260810 only | 2.26 (0.39–23.6), p 0.47 | 4.60 (0.73–50.7), p 0.069 |
| i6 alone vs its 3 controls (260810) | 0.46 (0.05–2.02) | 0.24 (0.03–1.12), p 0.059 |
| i6+i10 vs 4 controls | 0.42 (0.08–1.43) | 0.22 (0.04–0.77), p 0.011 |

**Key sensitivity, flank B, i2+i4 vs i6 (260810 only)** ([v_or.tsv](v_or.tsv)):
- strand-aware key: 6.17 (1.16–62.8), p 0.021
- raw fragments with duplicates: 7.08 (1.93–39.2)
- flank A, every key: 2.3–3.0, not significant

**Calibration at null loci** ([v_ring1b_null_analyze.log](v_ring1b_null_analyze.log)). I ran the same contrast at 3,000 random autosomal loci with the Bap1 geometry and the ns counting, in the 8 RING1B BAMs.
- The exact test is roughly calibrated there: one-sided p ≤ 0.05 at 3.7–5.8% of loci.
- The Bap1 contrast lies in the one-sided upper tail at count-matched loci:
  - 260810 only: OR ≥ 4.71 at 3.1% of 897 loci; p ≤ 0.062 at 4.3%.
  - With i10: OR ≥ 5.43 at 2.3% of 1,369 loci; p ≤ 0.023 at 1.7%.

**Reading.** This is a weak residual signal on flank B. That flank was added after seeing the RING1B promoter signal, and the signal rests on 6 versus 2–3 core fragments. Flank A does not show it. The auditor's "suspected, not established" is fair. Its supporting arguments are not:

1. **The claim it corrects is already gone.** At 19:58 the primary withdrew the settle_ctrl3 RING1B call, in the "Correction" section of [settle_ctrl3/README.md](../../settle_ctrl3/README.md). The PI record ([pi_notes.md](../../../../memory/pi_notes.md)) treats the 260810 pairs as good mutants. The auditor's report (20:15) quotes the withdrawn text.
2. **The direct contrast is stronger with i10.** i10 is the 260430 library, which the PI says to ignore. Restricted to 260810, ns flank B gives 4.60 (0.73–50.7).
3. **The test has little power per library.** Even i6, the "deleted" 260810 mutant, is unresolved against its own controls (0.24, 0.03–1.12).
4. **None of the "three independent observations" points toward no deletion.**
   - The chr8 marker shows Cre carriage, which is what the mutant label predicts.
   - The control-like class shares of mut1/mut2 follow library signal fraction ([ring1b_propagation](../../ring1b_propagation/README.md), section 3). That unit and code_delegates_2 found i2/i4 phenotypically mutant at H2AK119ub-gain sites.
   - The 260812 i18 library is a different preparation from an unrecorded tissue (GSC-5). Sharing a lane says nothing about genotype.
5. **The proposed fix conflicts with other records.** "Keep the pairs 3–4 restatement as a sensitivity" conflicts with the PI, since pair 4 is 260430, and with ring1b_propagation ("do not drop them").

**Corrected effect.** Per library, the RING1B Bap1 test is unresolved at this depth. The i2+i4 versus i6(+i10) contrast is a weak, post hoc, flank-B-only hint (one-sided null tail about 2–4%). It does not justify restating results or a "suspicion stands" headline. The question belongs with the lab genotype records.

## GSC-2 ATAC_mut1: confirmed

- **Counts.** Core and flank B are identical: 28/222 ([v_atac.tsv](v_atac.tsv)). Against ctrl1–6 the odds ratio is 0.587 (0.368–0.907), and 0.556 (0.349–0.862) against ctrl1–5. Against mut2–6 it is 3.08 (1.59–6.14). mut2–6 against ctrl1–6 give 0.190 (0.107–0.319).
- **Cre markers, recounted with samtools read-1 counts** ([v_atac_markers.tsv](v_atac_markers.tsv)). Atoh1 density ratio: mut1 5.08, controls 2.77–4.23, other mutants 11.2–14.9.
- **pUC19 junctions** ([puc19_summary.tsv](../../../../investigations/noncg/results/puc19_summary.tsv)) agree: 2 in 71.83 M pairs, against 9+4+2+13+8 = 36 in 110.5 M pairs, and 0 in all six controls.
- **Not locus-to-locus scatter or test inflation.** I placed 3,000 random autosomal loci with the Bap1 geometry, seed 20261219 ([v_atac_null.py](v_atac_null.py), [summary](v_atac_null_summary.tsv), [strict](v_atac_null_strict.log), [thinned](v_atac_null_thinned.log)).
  - **Against controls.** At 235 count-matched loci (pooled-control core ≥ 120, flank B ≥ 500; Bap1 has 169 and 786), 1 reaches mut1's ≤ 0.587.
  - **Against the other mutants.** At Bap1 the mutant reference has only 17 core fragments, so I simulated the null at Bap1-like counts. At 204 loci with Bap1-like flank-B counts, I binomially thinned both mut1 and mut2–6 cores by 0.19, over 200 replicates. One-sided Fisher p ≤ 3.5 × 10⁻⁴ (the Bap1 value) occurred in 0.07% of simulated tables.
  - So locus-level overdispersion inflates the exact test at most about 2×. The Bap1 contrast against the other mutants remains far in the tail.
  - Raw overdispersion at null loci is 1.1–2.7× binomial.
- **Not a merged run, a sex mix or a dissection difference** ([v_atac_headers.log](v_atac_headers.log), [composition](v_atac_markers_composition.tsv)).
  - The library comes from a single lane (22YW7JLT3:6) shared with five other batch-1 libraries.
  - It is male, with chrY short-arm reads at the level of the other batch-1 males.
  - Accessibility at granule, Purkinje and glial marker promoters (Neurod1, Cbln1, Cbln3, Gabra6, Zic1, Pcp2, Calb1, Gfap, Mbp, Plp1, Olig2) lies within the range of the other 11 libraries. A dissection with fewer granule cells would have raised Bap1 retention. It would also have lowered the accessibility-weighted Cre markers, but it is not seen.
- **Wording caveat.** In ATAC, both Cre markers are accessibility-weighted. "Little Cre DNA" should read "low Cre-transgene signal".
- **Interpretation unverifiable.** The data cannot choose between admixture and a germline Δ allele without lab records.

## GSC-3 early H2A.Zac mut3 ↔ H2A.Zub mut2: confirmed

**Different chromosome and metrics** (chr11; GENCODE transcript TSS ±1 kb; Pearson on log2 CPM in 10 kb bins; [v_h2az_identity.tsv](v_h2az_identity.tsv)):

- **H2AZac_early_mut3.** TSS fraction 0.157 (other H2A.Zac 0.29–0.40; H2A.Zub 0.153–0.21). r with H2A.Zub 0.974, with H2A.Zac 0.821.
- **H2AZub_early_mut2.** TSS fraction 0.347. r with H2A.Zac 0.981, with H2A.Zub 0.859.

**Lab bigwigs** used by Astra ([v_bw_tss.log](v_bw_tss.log)): 0.158 and 0.345, against 0.29–0.39 for H2A.Zac and 0.15–0.21 for H2A.Zub.

**Where the swap arose.** The BAM headers name FASTQs that match the labels, so the swap happened at or before FASTQ naming. All 27 libraries were sequenced on one lane, so lane data cannot help.

**Caveat on "24/24 match their own mark".** On my metric H2AZ_early_ctrl1 is ambiguous: r with H2A.Zub 0.953 against 0.938 with its own mark, and TSS fraction 0.185. The auditor's Spearman on chr19 assigns it to its own mark. H2A.Z and H2A.Zub profiles are similar, so this is metric-dependent, not evidence of a third swap.

**Consumers.** I ran a full grep, excluding `reviews/opus_audit` ([v_consumers.log](v_consumers.log)). Astra's `early_zac`/`early_zub` sets use ctrl1–4 and mut1–4, which include both files. They feed:
- long_genes `lab100_assays.tsv` / `lab25_assays.tsv`
- contacts `multi25_samples.tsv`, `multi25_correlations.tsv` and `switch_atlas.tsv` (early_zac/zub baseline and response columns)
- nuclear `locus_summary.tsv`
- `results/core/` track tables, `code/core/track_catalog.py` and `reviews/final/source_integrity.tsv`

A grep of FINDINGS.md, OPUS_REPORT.md and README.md found no early H2A.Zac/H2A.Zub statement, and the asymmetry analysis does not use the early tracks. Severity "major" fits the lab dataset. The impact on reported Opus and Astra headline results appears limited to exploratory covariates.

## GSC-4 H2AK119ubLateCtrl3: partly confirmed (numbers hold; classification and fix refuted)

- **Numbers.** The parquet recount ([v_parquet.tsv](v_parquet.tsv)) reproduces 11/132 collapsed and 15/239 raw. Exact results ([v_ctrl3.tsv](v_ctrl3.tsv)):
  - Collapsed, flank B: 0.514 (0.241–1.000), p 0.052.
  - Raw, flank A (the primary's convention): 0.507 (0.269–0.896).
  - Against same-date Ctrl4: 0.53 (0.20–1.34).
  - Quasi-binomial across the six controls (dispersion 0.94 among the other five): odds ratio 0.51, t-test p 0.11. The printed normal-quantile interval in the log is not appropriate with 4 df, so I do not use it.
- **Multiplicity.** With about 80 controls tested, p ≈ 0.05 is unremarkable.
- **Refuted as a "corroborated mismatch".** The PI record says "H2AK119ubLateCtrl3 is a cre positive, bap1 intact control" ([pi_notes.md](../../../../memory/pi_notes.md)). A Cre marker therefore corroborates the recorded Cre status, not Bap1 loss. The proposed rewording "consistent with fl/+;Cre" contradicts the record.
- **Corrected wording.** "Cre-positive, Bap1-intact control per the PI record. Collapsed-count retention 0.51 (0.24–1.00) is compatible with intact."
- **Headline.** It should read 1/248 corroborated disagreements (ATAC_mut1).
- **Reference pool.** Putting Ctrl3 back changes pooled adult H2AK119ub mutant retention only from 0.188 to 0.207 (flank B, collapsed).
- **For the primary.** settle_ctrl3's 19:58 line says these retentions "came from deduplicated fragment files". The public parquets are not collapsed: Ctrl3 has 15 raw and 11 unique core fragments. On collapsed counts the Ctrl3 interval reaches 1.00, so the "lowest of about 30 controls (0.28–0.85)" sentence should cite 0.24–1.00.

## GSC-5 260812 i18: partly confirmed

- **Recount.** My recount of the scratch `full.bam` gives core 53 and flank B 209 ([v_260812.tsv](v_260812.tsv)). Against adult H3K27ac controls this is 1.72 (1.06–2.84), and against adult mutants 5.96 (3.15–11.9).
- **Enrichment-free reference.** Core/flank B is 1.10× the uniform readable-bp expectation (0.80–1.49). Adult H3K27ac controls sit at 0.64× and mutants at 0.18×. So "intact" does not depend on IP strength or on the low promoter share.
- **cre reads** in mini.sam, counted as read names with either mate on `cre`: i13 control 154, i18 mutant 86, i21 control 211. The highest count is in a control, as the auditor reports.
- **Lane correction.** The 260812 and 260810 libraries share flowcell 23YY2FLT4 **lanes 4 and 5**, not lane 4 only.
- **Unverifiable.** Whether this is a label mismatch: [grant_scope.md](../../../../manifests/grant_scope.md) records no tissue, age or perturbation for CJF37. Its cortical-culture remark concerns a separate 2025 PRC1-inhibit collection. If the tissue was not one targeted by Math1-Cre, an intact Bap1 would be expected.
- **Unsupported.** "Consistent with the RING1B i2/i4 suspicion on the same lane."

## GSC-6 half parquets: partly confirmed

- **Halving is real.** It was already reported in [rederive_offsets_background](../../rederive_offsets_background/README.md) F1 and in code_delegates_2.
- **Full collapsed P12 H3K27me3 recount** ([v_p12_me3.tsv](v_p12_me3.tsv)): EarlyCtrl2 has 11 core / 102 flank A fragments, against 4/68 flank A in the half file. On flank B it is 11/81 against the other controls' 29/122, which gives the auditor's 0.57.
- **The direction is wrong.** Halving widens intervals, so the primary's P12 intervals are conservative, not "too narrow". Uncollapsed duplicates narrow them only slightly. The 0.205 → 0.57 shift is sampling noise at 4 versus 11 core fragments.
- **H3K27me3 is a poor marker here.** P12 H3K27me3 controls themselves vary 0.14–0.39 in core/flank B. No call changes.

## Notes

- **GSC-7.** The H3K36me3 i44 bigwig (file label `mut4`) gives retention 0.092, against the auditor's 0.098 ([log](v_k36me3_bw.log)).
- **GSC-8.** H2AZ_adult_ctrl5 has 0 core reads at any MAPQ and 72 flank-B reads at MAPQ 30. The other adult H2A.Z controls have 12–19 and 76–153 ([log](v_h2az_adult_ctrl.log)). ATAC_ctrl6 is 0.465 (0.19–0.99).
- **GSC-9.**
  - `/data/fastq` now holds 11 entries, with mtime 2026-12-19 20:01:35.17 UTC.
  - The auditor's FASTQ scripts contain no rm, mv or unlink.
  - No relocated 260812 FASTQ was found by name (`find` depth 4 over `/data2/rs_256` and `/home/ubuntu`; depth 4 under `/data`).
  - An mtime search (19:55–20:10) at depth 3 over `/data` and `/media/rs_256` found only `/data/fastq` changed. `/media/rs_256` was not searched by name.
  - "`/data2/rs_256/fastq/` never existed" cannot be verified. It is absent now, and Astra's manifest says 48 files were verified there.
  - **Primary should raise the deletion with Zara.**
- **Tally.** 155/72/2 is reproduced from `genotype_chromatin.tsv`. For the dispersion sensitivity I count 100/154 that keep the same class, against the auditor's 99. This is bookkeeping and does not matter.

## Proposed register entry

> **Verifier, genotype_sweep_chromatin (20:19–20:40 UTC).**
> - Confirmed: ATAC_mut1 is diluted for both Bap1 and Cre. Robust to null-locus calibration (control side 1/235 count-matched loci; mutant side, the exact p is inflated at most about 2×) and to cell-type composition.
> - Confirmed: early H2A.Zac mut3 ↔ H2A.Zub mut2 antibody-profile swap, including in the lab bigwigs. Consumers are Astra's exploratory early_zac/zub covariate sets.
> - RING1B: per library unresolved, including i6 (0.24, 0.03–1.12). The i2+i4 versus i6(+i10) contrast is a weak, post hoc hint on flank B only (one-sided null tail 2–4%). The primary's 19:58 withdrawal stands. The auditor's three supporting observations do not support it.
> - Ctrl3 is not a mismatch given the PI record; collapsed retention is 0.51 (0.24–1.00).
> - 260812 i18 is Bap1-intact against the uniform reference (1.10×). Tissue is unknown.
> - Half parquets widen intervals rather than narrow them.
