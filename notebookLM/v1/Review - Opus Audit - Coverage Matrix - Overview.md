# Review - Opus Audit - Coverage Matrix - Overview

Source file: research/reviews/opus_audit/coverage_matrix/README.md
# Coverage matrix: which analyses behind current claims have not been audited?

Delegated unit `coverage_matrix` of the Opus closing audit. Opus 5.5 subagent. Work ran on December 19, 2026, 16:12–16:40 UTC and 19:21–19:35 UTC, after a pause. Read-only on lab data and other records. No messages were sent. Writes went only to this folder and `work/scratch/opus_audit/coverage_matrix/`.

**Bottom line.** [coverage.tsv](coverage.tsv) maps 82 claims and panels to their producing runs and to existing audits. Tallies come from [logs/gen_coverage.log](logs/gen_coverage.log):

| Priority | Rows |
|---|---:|
| done | 15 |
| done by a sibling | 2 |
| high | 3 |
| high, owned by a wave 1 or 2 sibling | 10 |
| medium | 22 |
| medium, owned by a sibling | 2 |
| low | 28 |

Thirty-two rows feed **15 wave-3 audit units** (W3-01 to W3-15, below). The most consequential gaps are:

- **DiffBind run identity.** Which run, sample sheet and geometry produced each paper panel and each number quoted in the text is undocumented, and the candidate runs disagree.
- **MeCP2-GST in young neurons.** The claim of no change in young neurons compares 2 v 2 and 5 v 5 runs against a 7 v 7 run.
- **Methylation Result 4.** DMR context and sex claims have never been checked.

One upstream worry is largely settled here. Lab SEACR peaks for RING1B and P12 H2AK119ub were called on **all fragments**, not on fragments under 120 bp (TF mode). The developmental H2AK119ub peaks behave the same way. Only the adult histone sets remain untested, because their BAMs are not on EC2.

I found no defect that changes a reported number. Every finding is a `note`, and the reproduced counts are listed under Results.

## Question

Which lab and Astra analyses that feed a current claim have not yet been audited for correctness? The claims come from:

- `bap1-paper.md`: Results, legends for Figures 1–7 and S1–S8, and Methods. The task also names S9, which is absent from the supplied draft.
- `Methylation-Paper.md`: Results 1–6.
- The Hi-C note `research/paper/README.md`.
- Astra's `FINDINGS.md` and `README.md`.
- `OPUS_REPORT.md`.

## Inputs (absolute paths, all read only)

- **Claims:**
  - `/data2/codex/repos/astra-sources/research/bap1-paper.md`
  - `/data2/codex/repos/astra-sources/research/Methylation-Paper.md`
  - `/data2/codex/research/paper/README.md`
  - `/data2/codex/research/FINDINGS.md`
  - `/data2/codex/research/README.md`
  - `/data2/codex/research/OPUS_REPORT.md`
- **Existing audits:**
  - `/data2/codex/research/reviews/*/`, including `final/README.md` and `audit_scope.md`
  - `/data2/codex/research/memory/delegates.md` and `hypotheses.md`
  - `/data2/codex/research/reviews/opus_audit/README.md`: siblings, and register entry S2 as read at 19:24 UTC
  - the lab's own `/data2/rs_256/hic/cool/paper/METHODS_AUDIT_2026-12-19.md`
- **Lab code and outputs:**
  - `/data2/rs_256/workdir/{integrated.sh, length, aligned.aug10/*.sh, DPA/*.R, DPA/samplesheets/*.csv, DPA/fin_forfigures/*, DPA/original/*, DPA/MeCP2/*, DPA/in_K27ac/*, DPA/in_K27me3/*, Func_annotation_v2/subtracted_bedfiles/*}`
  - `/data/rs_256/workdir/{integrated_atac.sh, blklist_subtract/*, seacr.aug12*}`
  - `/home/ubuntu/cutruntools/{filter_below.awk, kseq_test.c}`
  - `/data/rs_256/genomewide_plots/*` and `/data2/rs_256/genomewide_plots/*`
- **Repository code:**
  - `/data2/codex/repos/mariner_hi-c/biomodal/downstream/scripts/viz_sections/`
  - `/data2/codex/repos/early-modality/{viz_sections,timecourse/scripts,data/PI/adult,data/fullpeak}`
  - `/data2/codex/repos/emseq-repo/scripts/`
  - `/data2/codex/repos/mariner_hi-c/peaks/mecp2/`
  - `/data2/codex/research/{manifests/chromatin_tracks.tsv, code/core/regions.py, investigations/*}`

## Method

1. I extracted claims and panels from the documents above.
2. I traced each one to its producing run (lab scripts, sample sheets, output folders, Astra or Opus records).
3. I classified existing coverage by `audit_type`:
   - replayed: same code and inputs;
   - re-measured: independent implementation;
   - logic-only;
   - input-only: the table was consumed, not checked;
   - none.
4. I marked rows owned by wave 1 or 2 sibling units and set risk, priority and a wave-3 unit.

Inspection stopped at what scoping needed. Every cited number comes from a saved script and its UTC-stamped log:

| Script | Log | What it does |
|---|---|---|
| [scope_checks.py](scope_checks.py) | [log](logs/scope_checks.log) | Counts 15 DiffBind tables and the full-peak BEDs. Reads all 44 DiffBind sample sheets (rows, groups, files on EC2). Tests byte identity of the H2AK119ub track copies. Quotes the pipeline lines that matter. |
| [scope_checks_2.py](scope_checks_2.py) | [log](logs/scope_checks_2.log) | Reads sample columns of every MeCP2-GST run. Scans labels in 127 deepTools matrices across both `genomewide_plots` trees. Lists SEACR folders by fragment class and rebuilds the developmental peaks from them. Checks run IDs in the P12 sheet, the `kseq_test` rule, and the investigation-to-review map. |
| [seacr_class_test.py](seacr_class_test.py) | [log](logs/seacr_class_test.log) | For 300 random peaks in each of four libraries, compares SEACR's max signal (column 5) with the fragment pileup recomputed from the lab BAM, using all fragments and using fragments under 120 bp. |
| [read_lengths.sh](read_lengths.sh) | [log](logs/read_lengths_subsample.log) | Read length, MAPQ and fragment length on a 0.2% genome-wide subsample of three lab BAMs. [logs/read_lengths.log](logs/read_lengths.log) came from an earlier version that read only the first 200,000 coordinate-sorted records; it is superseded and not cited. |
| [gen_coverage.py](gen_coverage.py) | [log](logs/gen_coverage.log) | Writes coverage.tsv, asserts a constant 14 columns, and prints the tallies and wave-3 assignments. The revisions made after review are explicit in `REVISE` and `NEW`. |

coverage.tsv columns: `row_id, source_doc, claim_or_panel, claim_status, pipeline_id, producing_code, inputs, inputs_on_EC2, audit_type, audited_by_where, sibling_unit, risk, priority, wave3_unit`.

## Results

### What is already covered

- **Hi-C note panels:** 1C, 2E, S1F, 2C/D/F, 4G, loop selection and ABC.
- **Histone permutations:** S1G and 4M.
- **H3K27me1:** S5.
- **RNA:** Figure 5 counts.
- **Methylation sections:** §§11, 59, 60, 62, 67, 74, 77, 78, 83, 86, 90, 91, 26 and 102.
- **Tet (Result 6):** retired.
- **emseq differential:** replayed by Astra's non-CG delegate.
- **Astra's headline DNA and strand results.**
- **Astra's scale, cell-state and kinetics studies:** reviewed in `dyads`, `mixture_critique`, `alternatives` and `acquisition`.
- **Opus's percentile offsets.**

### What is uncovered or logic-only

- DiffBind run identity and consensus construction.
- The cross-mark DiffBind panels (4C/4H/S6G/S6I/S7).
- ATAC processing and counts.
- ChIPseeker annotations.
- ChromHMM state provenance.
- Methylation Result 1 (MeCP2-GST young against adult, and run identity), Result 4 (DMR contexts, sex), and parts of Result 5 (§§05, 07, 10, 63, 30).
- Astra studies with no outside numerical audit:
  - nuclear trans-contact preference;
  - valleys;
  - development timing;
  - four_dna, inside_genes, perturbation_rna, local_rna, cerebellar_dnmt, nsd_check and asymmetry.
- Hi-C paper panels outside the note.

### Reproduced observations (all `note`; none yet changes a claim)

1. **Candidate DiffBind runs disagree. The text is consistent with quoting different versions** ([log](logs/scope_checks.log)).
   - Adult H2AK119ub 401 bp runs have 7,203 (original), 11,700 (v2) and 7,414 (v3) calls at FDR < 0.05. Decreases are 6.6%, 13.9% and 16.9% of calls.
   - Full-peak BEDs give 16,710 up, 5,086 down and 19,558 invariant. 5,086/41,354 = **12.3%** of tested regions matches "12% of regions".
   - "Slightly more H3K27me3 down than up at both ages" fits the adult 401 bp run (1,563 vs 1,373). It does not fit the full-peak calls: 4,810 vs 2,293 in adults and 7,144 vs 3,192 at P12.
   - This is consistent with mixed versions, not proof of it. Each panel's run is unknown (W3-02).
2. **SEACR peaks come from all fragments where testable** ([log](logs/seacr_class_test.log), [log](logs/scope_checks_2.log)).
   - Column 5 equals the recomputed all-fragment pileup maximum in 298/300 and 300/300 peaks for two RING1B libraries, and in 297/300 and 297/300 for two P12 H2AK119ub libraries.
   - It equals the pileup of fragments under 120 bp in 0/300 for each.
   - Three developmental H2AK119ub peak files equal the `seacr.aug12.all.frag` calls minus the blacklist, line for line.
   - The under-120 bp SEACR folders hold no stringent BED files on EC2. The adult H2AK119ub, H3K27ac and H3K27me3 files keep SEACR columns 4–6, but their BAMs are absent, so they remain untested (W3-01).
   - The P12 sheet's peak names (runs 230815/241206, S11–S28_L004) differ from its BAM names (S39–S46_L001), yet the maxima match. These are renamed copies of the same data.
3. **RING1B calls depend on which pairs enter the run.**
   - The 4-pair run has 154 calls (112 up, 42 down) among 17,528 regions.
   - The 3-pair 260810 run, which Astra used ([regions.py line 64](../../../code/core/regions.py)), has 1,850 calls (789 up, 1,061 down) among 17,175 regions.
   - settle_ctrl3 reports that two of those three mutants show no Bap1 deletion. Primary Opus checked this. At 19:24 UTC the wave-2 verifier was still pending. This belongs to `ring1b_propagation`.
4. **MeCP2-GST design** ([log](logs/scope_checks_2.log)).

   | Run | Design | Sites | Calls at FDR < 0.05 |
   |---|---|---:|---:|
   | P12 | 2 v 2 | 164,974 | 0 |
   | P13 | 5 v 5 (`FILTERED_USED` sheet; same 10 samples as the unfiltered sheet) | 93,156 | 0 |
   | Adult `filtered_final` | 7 v 7: 2 v 2 from run 250724 (P90) and 5 v 5 from run 250917 | 36,804 | 8,248 |
   | Age contrasts | per genotype: 8 adult (2 P90 and adult 1–6) against 7 young (5 P13 and 2 P12) | — | 13,752 in controls; 33,763 in mutants |

   - The script family that writes these file names uses a condition-only design, so I infer there is no batch term.
   - The sixth adult pair in the age contrasts is absent from the genotype run.
   - The lab's Biomodal analyses and Astra's GST review use a different adult table, `peaks/mecp2/MeCP2_annotated.txt`: 202,650 rows and 8,886 calls (7,686 up, 1,200 down).
5. **Lab pipeline settings** ([log](logs/read_lengths_subsample.log)).
   - **No MAPQ filter** before peak calling. MAPQ < 10 in 5.5% (RING1B), 5.8% (P12 H2AK119ub) and 10.8% (MeCP2-GST) of sampled reads.
   - **No fragments over 500 bp**, consistent with the Bowtie2 default `-X 500` combined with `-f 3`.
   - **Duplicates kept**, as the Methods state.
   - **Read lengths.** At full length (150–151 or 100–101 bp): 71.7%, 48.9% and 38.9% of reads. The rest were shortened by Trimmomatic.
   - **`kseq_test`** trims 6 bp only from reads of exactly `length` = 42 bp (`kseq_test.c` lines 28–44), which is benign.
6. **Track copies.**
   - 11 of 12 `H2AK119ub*-ab.bw` files are byte-identical to the unsuffixed tracks.
   - `H2AK119ubCtrl5-ab.bw` (61,964,288 bytes) is truncated and cannot be opened.
   - Across 127 matrices in both trees, 7 use `-ab` labels. Each takes the intact `H2AK119ubCtrl5ab` copy, so no matrix uses the truncated file.
7. **H3K4me3 behind Astra's KR screen.** The screen uses public libraries: 3 v 3 (one P50 pair and two P60 per genotype), with the P68 control for sensitivity only (`investigations/acquisition/methods.md`). The uncertain 240927 pair is not used.
8. **Input availability.**
   - Missing on EC2: lab BAMs for adult H2AK119ub, H3K27ac, H3K27me3, H3K4me3, H3K36 and ATAC. Replays need the public-FASTQ realignments in `/data2/codex/work/retained/fragments/` and Opus's parquets.
   - Present: BAMs for RING1B, P12 H2AK119ub, all MeCP2-GST, and the H2A.Z developmental sheets.

### Notes for sibling units

- **`offset_consumers`:** confirm these panels are in its inventory:
  - **3F:** "most points bottom-left". On the lab scale, H3K27me3 at its own domains changes about −0.04 log2, against −0.25 on the depth scale.
  - **5H/5I:** every mark carries its genotype offset.
  - **4K/4L:** "no H2Aub difference at ATAC-up sites" sits on a scale that lowers mutants by 0.28.
  - 1G/1J/1M, 1H/I/K/L/N, 2C, 4D–F and 4I/J.
- **`ring1b_propagation`:** use the 3-pair against 4-pair counts above. Astra's KR screen, `ring_dna` and `valleys` (the 57.7% and −13.67 figures) depend on the 3-pair calls.
- **`genotype_sweep_chromatin`:** the KR screen's H3K4me3 3 v 3 set is listed in observation 7.

## Wave-3 audit units, in priority order

"Fragments" means the realigned public libraries in `/data2/codex/work/retained/fragments/*.parquet` and Opus's `/data2/codex/work/retained/opus/`.

1. **W3-02, DiffBind run identity (high).**
   - **Files:** `/data2/rs_256/workdir/DPA/{diffbind.R, diffbind_summits_false.R, ap_ml_diffbind*.R, original/*, fin_forfigures/*}` (tables plus volcano, MA and PCA SVGs), `/data2/codex/repos/early-modality/data/PI/adult/K119ub_fullpeak_*.bed`, `data/fullpeak/*.bed` and `DPA/samplesheets/*`.
   - **Claim:** Figures 1B/1C/S1D–F, 2A/2B/S3B–C, 3A/3B/S4B–C, and the text figures "12%" and "slightly more down".
   - **Test:**
     - Count points in each SVG and match them to a table and sheet.
     - Rerun one run with the installed DiffBind on the P12 H2AK119ub BAMs to confirm summits, `minOverlap` and full-library normalization.
     - Deliver a table mapping each panel to its run and sheet, and flag text numbers drawn from different versions.
2. **W3-03, MeCP2-GST "no change in young neurons" (high).**
   - **Files:** `DPA/MeCP2/*` and `DPA/samplesheets/MeCP2_{P12_DiffBind_260528, DiffBind_P12and13_260608, adult_Fall2025}.csv`. BAMs and peaks are on EC2.
   - **Claim:** Methylation Result 1.
   - **Test:**
     - Count all ages on one common region set with identical settings.
     - Compare young effects at adult-significant sites (sign agreement, slope).
     - Subsample adults to 5 v 5 and 2 v 2 to estimate power.
     - Add a run term for 250724 against 250917.
3. **W3-04, Methylation Result 4 (high).**
   - **Files:** `viz_sections/section_03_dmr_statistics.R`, `section_08_enrichment.R`, `section_85_qc_pca_sex.R` (plus early-modality 85/85b), the run-5 `outputs_CG/Results` per annotation, and `modality/metadata.tsv`.
   - **Claim:** most DMRs fall in gene bodies, CpG shores and shelves; sex differences exist.
   - **Test:**
     - For each context, report features, CpGs, coverage, and the called fraction under the lab binomial model and a pool-level model (`investigations/assay_model`). Compare with the count expected from per-CpG power.
     - For sex, run a pool-level PCA and exact relabeling of sex against batch and genotype over the 8 pools. Check that sex chromosomes are excluded.
4. **W3-08, MeCP2-GST run identity and age contrasts (medium).**
   - **Files:** `/data2/codex/repos/mariner_hi-c/peaks/mecp2/MeCP2_annotated.txt` (Feb), `DPA/MeCP2/260806_MeCP2_adult_filtered_final` (Aug) and `DPA/MeCP2/MeCP2_{ctrl,mut}_adultvsyoung`.
   - **Test:**
     - Measure call overlap and sign concordance between the two adult runs.
     - Recompute one corrected §74-style summary on the August run.
     - Quantify how far the age contrasts confound age with run.
5. **W3-06, cross-mark DiffBind (medium).**
   - **Files:** `DPA/in_K27ac/{K27me3_inK27ac_Bap1_adult, ATAC_inK27ac_Bap1}`, `DPA/in_K27me3/{K27ac_inK27me3_Bap1_adult, ATAC_inK27me3_Bap1}` and `DPA/diffbind_peaklist*.R`.
   - **Claims:** 4C/S7A–B, 4H/S7C–D, S6G/S6I.
   - **Test:**
     - Identify the script variant, geometry and normalization.
     - Recount from fragments in the same control peaks with full-library and TMM normalization.
     - Compare up and down counts.
6. **W3-05, Methylation Result 5 secondary panels (medium).**
   - **Files:** `section_05_coordinated_changes.R`, `section_07_effect_size.R`, `section_10_chromatin_state.R`, `section_68`–`70`, `section_63_mecp2_master_heatmap.R` and `section_30_polycomb_target_enrichment.R`.
   - **Claims:** the effect-size and asymmetry plots; active promoters gain and repressed promoters lose methylation; MeCP2-down sites are specific to Polycomb targets.
   - **Test:**
     - Check whether the plots use significant DMRs only.
     - Rebuild the promoter-state tables with denominators.
     - Rerun §63 and §30 with `reviews/audit_methylation/correct_gene_handoff.R` against invariant MeCP2 peaks.
7. **W3-07, ATAC (medium).**
   - **Files:** `/data/rs_256/workdir/integrated_atac.sh`, `DPA/samplesheets/ATAC_instance.csv`, `DPA/fin_forfigures/ATAC_adult_Bap1_all` (plots only), `/data/rs_256/genomewide_plots/ATAC_{up,down}.bed` and the ATAC tracks.
   - **Claims:** S6A–C ("more than 13,000 of more than 75,000; 12% up, 6% down"), S6D, and the 4K/4L regions.
   - **Test:**
     - Locate the table and reproduce the counts.
     - Check Tn5 offset, chrM and the fragment class for MACS2.
     - Check whether the genotype-linked vector reads in mutant ATAC libraries create peaks.
8. **W3-01, adult SEACR fragment class (medium, quick).**
   - **Files:** the 6-column adult peak files named in `K119ubsamples_instance.csv`, `K27acsamples_instance.csv` and `K27me3samples_instance.csv`, plus [seacr_class_test.py](seacr_class_test.py).
   - **Test:** rerun the column-5 test from realigned fragments, counting duplicates and without a MAPQ filter. If the parquets are deduplicated, use the ratio of the two pileup maxima rather than exact equality.
9. **W3-09, lab alignment filters (medium).**
   - **Files:** `/data2/rs_256/workdir/integrated.sh` line 62, `aligned.aug10/integrated.step2.sh` line 58, the BAMs present, and the fragments.
   - **Test:** compute genotype log-ratios per chromatin class with and without MAPQ ≥ 10/30 and deduplication. Do this especially for MeCP2-GST (10.8% low MAPQ) and for the poorly mappable megabase losses.
10. **W3-11, Astra trans contacts and valleys (medium).**
    - **Files:** `investigations/nuclear/contact_effects.py` and its results (−6.42% and −6.62% enhancer self-preference; +54.47% against +54.13% developmental gain), and `investigations/valleys`.
    - **Test:**
      - Recompute the trans-preference effects from the 12 lab 100 kb matrices independently.
      - Recompute the early-only valley numbers (143–145/756, −13.67, 57.7%), after `ring1b_propagation` settles the RING1B calls.
11. **W3-13, Astra development timing (medium).**
    - **Files:** `investigations/{development, lineage, specificity, nuclear/history*}`.
    - **Claims:** the late/early H3K27ac interaction (+0.352/−0.508; raw −0.873) and the history contrast (−0.490).
    - **Test:** recompute from fragment counts with both the ratio-of-means and the mean-of-logs estimator, plus a library-level bootstrap.
12. **W3-12, Astra studies without outside review (medium/low).**
    - **Files:** `investigations/{four_dna, inside_genes, perturbation_rna, local_rna, cerebellar_dnmt, nsd_check, asymmetry}`.
    - **Claims:** the FINDINGS "Histones and RNA" and "Long genes" sections, for example the four-group +1.12 H and the −0.126 RNA difference.
    - **Test:** blind recomputation of 3–5 headline numbers per study from its retained inputs, plus a check that selection and outcome do not reuse libraries.
13. **W3-14, ChromHMM state provenance (medium).**
    - **Files:** `/data/rs_256/genomewide_plots/251230-Challana-EmissionState{12,2,3}*.bed` and the copies in `repos/mariner_hi-c/peaks/`.
    - **Claims:** 1I, 1L, 2C, 4E, 4F and 4J.
    - **Test:**
      - Locate the model and command (marks, samples, age, number of states).
      - Measure overlap with control peaks.
      - Confirm that no mutant or P12 data entered.
14. **W3-10, ChIPseeker annotation (medium-low).**
    - **Files:** `DPA/ap_ml_diffbind.R` lines 59–78, `ap_ml_diffbind_peaklist.R` lines 49–64, and `/data2/rs_256/workdir/Func_annotation*`.
    - **Claims:** 1D ("promoters more commonly depleted of H2Aub"), 2D, 3C, S3D, S6D.
    - **Test:** reannotate the full peaks and the 401 bp summits one-to-one, and report fractions with denominators and intervals.
15. **W3-15, Hi-C paper outside the note (low).**
    - **Files:** `/data2/rs_256/hic/cool/paper/METHODS_AUDIT_2026-12-19.md`, `Figure3`–`7` and `Supplementary/S3, S5–S9`.
    - **Test:** cover the lab audit's unchecked items (S3 and S5–S9 pileups, FitHiC2 trans parameters, mapping QC) and replay one or two self-association numbers.

**Why the timecourse and P12 sections (row X1) have no unit.** No claim in the listed documents uses them. The P12 genotype and cross-age numbers that FINDINGS cites were re-derived by Astra (`assay_model`, `progression`) and checked in `reviews/stage`.

## What I could not check

- **Adult histone peak class.** The adult H2AK119ub, H3K27ac and H3K27me3 BAMs are not on EC2 (W3-01).
- **Limma and edgeR code.** The lab code behind 1G/1J/1M/2H/3F/3G/5H/5I exists only in Slack.
- **Methylation figures.** I did not confirm which viz_section draws each outline figure. The outline names figure ideas, not files.
- **External tools.** GIGGLE/Cistrome runs as a web service.
- **Forebrain data.** Figures 6–7 and 1A have no data on EC2.
- **Hi-C note claims.** I did not re-verify them. The existing reviews are extensive.
- **Sibling outputs.** At 19:24 UTC the wave 1 and 2 siblings had no README, so I could not confirm their scope.

## Proposed register entries (for primary Opus)

- **CM1 (note, reproduced counts).** The candidate adult H2AK119ub DiffBind runs give 7,203, 11,700 and 7,414 calls. "12% of regions" equals the full-peak calls (5,086/41,354). "Slightly more H3K27me3 down" fits only the 401 bp run (1,563/1,373); full peaks give 4,810/2,293. Action: W3-02.
- **CM2 (note, reproduced).** RING1B and P12 H2AK119ub SEACR peaks come from all fragments: column 5 matches 297–300/300 against 0/300. The developmental H2AK119ub peaks equal the all-fragment calls minus the blacklist. The adult histone sets remain untested. Action: W3-01.
- **CM3 (note, reproduced counts).** The MeCP2-GST young/adult comparison is unbalanced: 2 v 2 and 5 v 5 against 7 v 7, different region counts, an inferred condition-only design across two adult runs. Lab analyses use a different adult table (8,886 against 8,248 calls). Action: W3-03 and W3-08.
- **CM4 (note, for `ring1b_propagation`).** RING1B calls number 154 with 4 pairs and 1,850 with the 3 pairs Astra used.
- **CM5 (note, reproduced).** The lab pipeline applies no MAPQ filter before peak calling (5.5–10.8% of reads below MAPQ 10) and retains no fragments over 500 bp. `kseq_test` is benign. Action: W3-09.
- **CM6 (note, for `provenance`).** `H2AK119ubCtrl5-ab.bw` is truncated. None of 127 matrices uses it, and the other 11 `-ab` copies are byte-identical.
