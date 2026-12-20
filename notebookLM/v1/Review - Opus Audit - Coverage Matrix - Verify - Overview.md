# Review - Opus Audit - Coverage Matrix - Verify - Overview

Source file: research/reviews/opus_audit/coverage_matrix/verify/README.md
# Verification of the `coverage_matrix` audit unit

Adversarial verifier for primary Opus's closing audit. Opus 5.5 subagent. Work ran on December 19, 2026, 19:30–19:50 UTC. Lab data, other units and every research record were read only. No messages were sent. Writes went only to this folder and to `/data2/codex/work/scratch/opus_audit/coverage_matrix_verify/`.

## Bottom line

### Corrections that affect units already running (wave 3 has started)

The `atac_counts`, `diffbind_runs`, `chipseeker` and `gst_young` folders already exist, so these should reach the sibling units first.

- **V1 (minor): the ATAC table has been located.** Row BS6B says the counts were never reproduced, but the table is on EC2: `/data2/codex/repos/mariner_hi-c/peaks/diffbind/ATAC_allATAC_diffbind_results_summit_appended_ap.txt`. It gives 75,867 regions, 13,422 calls, 9,263 up (12.2%) and 4,159 down (5.48%). Three of the four text quantities in Figure S6 match. The fourth, "6% less accessible", does not: 5.48% rounds to 5%, and the `crefiltered` version is also 5.48%.
- **V2 (minor): W3-02 omits the full-peak tables.** The adult tables in `repos/mariner_hi-c/peaks/diffbind/` (March 24, 2026) are the source of the "12%" figure. W3-02 should also cover the four candidate P12 H2AK119ub runs, which give 0, 6, 6 and 2,838 calls.
- **V3 (note): W3-10 cites the wrong script for ChIPseeker.** It names `ap_ml_diffbind.R`, which contains no ChIPseeker call. No lab ChIPseeker code turned up in the 66 lab R files I searched, nor in `repos/mariner_hi-c/lab/pipeline-scripts`.

### Verdicts

- **Nothing in the auditor's report was refuted.** Every reproduced count I rechecked by a different method agreed, either exactly or within subsampling error.
- **Part (1) of the task had nothing to test.** It asks for verdicts on critical, major and minor findings, and all 21 of the auditor's findings are `note`. I still gave verdicts on CM1–CM6, the notes marked as reproduced.
- **CM2 holds for six of the eight RING1B peak files.** The other two files (`260810_index_1` ctrl1 and `260430_index_10` mut4) have only 3 columns. Their peak edges are not SEACR boundaries of any fragment class in their BAMs (0 of 200, against 200 of 200 in a 6-column control). Their origin is unknown, and both enter the RING1B DiffBind consensus.
- **Rows marked `done` are mostly accurate.** Row M1c understates its coverage: it says `logic-only`, but `audit_methylation` reproduced those counts. A11 overstates its coverage: the kinetic path was checked by consultation and by Astra's own closed-form check, not recomputed independently.
- **One addition is consistent with CM1, without proving it.** The P12 H3K27me3 401 bp run `K27me3_P12_08052025_CT` also fits "slightly more down" (1,913 down against 1,594 up). However, it has more calls than the adult 401 bp run (3,507 against 2,936). By count, that contradicts "became more perturbed over time"; by fraction it does not (13.8% against 16.7%). The other P12 401 bp run on the same 25,494 regions gives 3 calls, and what `_CT` stands for is unknown.
- **No finding needs upgrading to critical or major.** CM1 may become `minor` (wording) once W3-02 maps each panel to its run.

## Inputs (absolute paths, all read only)

- **Auditor's outputs:** `/data2/codex/research/reviews/opus_audit/coverage_matrix/{README.md, coverage.tsv, *.py, *.sh, logs/*}`.
- **DiffBind tables:** all 98 non-AppleDouble `*diffbind_results*.txt` files under `/data2/rs_256/workdir/DPA/` (list in scratch `all_results_files.txt`), plus `/data2/codex/repos/mariner_hi-c/peaks/diffbind/*_summit_appended_ap*.txt` and `/data2/codex/repos/mariner_hi-c/peaks/mecp2/MeCP2_annotated.txt`.
- **Full-peak BEDs:** `/data2/codex/repos/early-modality/data/{PI/adult,fullpeak}/*.bed`.
- **Sample sheets and saved objects:** `/data2/rs_256/workdir/DPA/samplesheets/*.csv` and `/data2/rs_256/workdir/DPA/MeCP2/*/{diffbind_object.rds, diffbind_meCP2_object.rds}`.
- **BAMs and peaks:**
  - lab BAMs named in `Ring1B_instance.csv` and `P12_K119ubsamples_instance.csv`;
  - `/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/`;
  - `/data/rs_256/workdir/{seacr.aug12*, blklist_subtract}`.
- **Pipeline code:**
  - `/data2/rs_256/workdir/{integrated.sh, aligned.aug10/integrated.step2.sh, length}`;
  - `/home/ubuntu/cutruntools/{kseq_test.c, change.bdg.py, SEACR_1.1.sh}`;
  - `/data2/rs_256/workdir/DPA/*.R`.
- **Tracks and matrices:** `/data/rs_256/genomewide_plots/` and `/data2/rs_256/genomewide_plots/`.
- **Claims:**
  - `/data2/codex/repos/astra-sources/research/bap1-paper.md` (lines 60, 118, 144, 156);
  - `/data2/codex/repos/astra-sources/research/Methylation-Paper.md` (lines 25–55).
- **Cross-checks:**
  - `/data2/codex/research/reviews/opus_audit/settle_ctrl3/README.md`;
  - `/data2/codex/research/code/core/regions.py`;
  - `/data2/codex/research/reviews/{audit_methylation, merged_genes, final/rna, gst, dyads, acquisition, histone_overlap}`;
  - `/data2/codex/research/investigations/{acquisition/methods.md, rna/REPORT.md}`.

## Method and scripts

Each script was saved here, run with its command recorded, and logged with UTC stamps.

| Script | Log | What it checks |
|---|---|---|
| [count_diffbind_awk.sh](count_diffbind_awk.sh) | [all 98 DPA tables](logs/count_all_results.log) | Recounts rows, FDR < 0.05 calls and Fold sign with awk rather than pandas. Prints each header (or HEADERLESS) to show the group order. |
| [mariner_fullpeak_counts.sh](mariner_fullpeak_counts.sh) | [log](logs/mariner_fullpeak_counts.log) | The adult full-peak tables in `repos/mariner_hi-c/peaks/diffbind`, standard and `crefiltered`: counts, fractions, and ATAC decreases without chrM. |
| [sign_concordance.sh](sign_concordance.sh) | [log](logs/sign_concordance.log) | Fold sign in headerless 401 bp tables, by overlap with the full-peak up and down BEDs. The labels in those BEDs follow a headed table. Also a line-level check of the P12 full-peak BED against its table. |
| [seacr_class_verify.py](seacr_class_verify.py) | [log](logs/seacr_class_verify.log) | CM2 on five new libraries with a new seed. Fragments come from read 1 with min(pos, mate pos) and \|TLEN\|. Three classes are tested: all fragments with duplicates, all fragments deduplicated, and fragments under 120 bp. Tests SEACR column 5 (max) and column 4 (AUC). |
| [seacr_3col_boundaries.py](seacr_3col_boundaries.py) | [log](logs/seacr_3col_boundaries.log) | For the two 3-column RING1B peak files, whether peak edges are SEACR zero-coverage boundaries in each fragment class. A 6-column file is the positive control. |
| [dev_peaks_fullline.sh](dev_peaks_fullline.sh) | [log](logs/dev_peaks_fullline.log) | Compares the developmental peak files with all-fragment SEACR minus the blacklist on all columns, not only 1–3. Lists the under-120 bp folder. |
| [mapq_exact.sh](mapq_exact.sh) · [mapq_genome.sh](mapq_genome.sh) | [chr19](logs/mapq_exact.log) · [whole BAM](logs/mapq_genome.log) | CM5 MAPQ < 10 fraction, exact rather than subsampled. Also duplicate flags, proper pairs and maximum TLEN. |
| [readlen_chr19.sh](readlen_chr19.sh) | [log](logs/readlen_chr19.log) | Full-length read fraction, and the 36 bp signature of `kseq_test`. |
| [mecp2_design.R](mecp2_design.R) | [log](logs/mecp2_design.log) | Design, normalization and minOverlap saved inside the P12 and P13 MeCP2-GST DiffBind objects. |
| [matrix_scan_wide.py](matrix_scan_wide.py) | [log](logs/matrix_scan_wide.log) | CM6, widened from `matrix_*.gz` to every `*.gz`, plus readability of the Ctrl5 track copies. |
| [w3_paths.sh](w3_paths.sh) | [log](logs/w3_paths.log) | Every path and glob cited in the wave-3 specs exists. Looks for `annotatePeak` in the W3-10 scripts. |

## Verdicts on the auditor's reproduced notes

### CM1: confirmed, with additions

**Recounts.** The adult H2AK119ub 401 bp runs give:

| Run | Rows | Calls at FDR < 0.05 | Up | Down |
|---|---:|---:|---:|---:|
| original | 37,228 | 7,203 | 6,726 | 477 |
| v2 | 40,659 | 11,700 | 10,068 | 1,632 |
| v3 | 33,093 | 7,414 | 6,164 | 1,250 |

The adult H3K27me3 401 bp run gives 1,373 up and 1,563 down out of 17,609 rows. These match the auditor exactly.

**Sign check, which the auditor assumed.** The original, v2, v3 and H3K27me3 tables have no header. I tested the sign by overlap with the full-peak BEDs. The P12 full-peak BED counts match the headed (`Conc_mut|Conc_ctrl`) P12 table: 3,192 up against the table's 3,193 positive calls, and 7,144 down against 7,144. Overlaps of significant 401 bp calls:

| Table | Positive Fold in full-peak up | Negative Fold in full-peak up | Positive Fold in full-peak down | Negative Fold in full-peak down |
|---|---:|---:|---:|---:|
| v2 H2AK119ub | 9,615 | 1 | 0 | 1,403 |
| adult H3K27me3 | 1,319 | 0 | 0 | 1,494 |
| P12 H3K27me3 (`K27me3_P12_08052025_CT`) | 1,518 | 0 | 0 | 1,873 |

Column 7 is therefore the mutant group, and a positive Fold means a gain in mutants.

**Source of the full-peak BEDs.** The adult full-peak tables are on EC2 in `/data2/codex/repos/mariner_hi-c/peaks/diffbind/`, dated March 24, 2026:

| Table | Rows | Up | Down |
|---|---:|---:|---:|
| `K119ub_…summit_appended_ap.txt` | 41,392 | 16,715 | 5,097 |
| `K27me3_…` | 18,324 | 2,293 | 4,811 |

5,097/41,392 = 12.3%, the same as the auditor's 5,086/41,354 from the BEDs. The BEDs are a filtered subset; the `_crefiltered` version has 41,188 rows, so neither file matches the BEDs exactly. Their number of decreases is about 2.1 times their number of increases.

**"At both ages", which the auditor did not test for P12.** Two P12 H3K27me3 401 bp runs cover the same 25,494 regions:

| Run | Up | Down | Calls | Fraction of regions |
|---|---:|---:|---:|---:|
| `K27me3_P12_08052025_CT` | 1,594 | 1,913 | 3,507 | 13.8% |
| `H3K27me3_early_BAP1` | 0 | 3 | 3 | — |

What `_CT` denotes is unknown.

Line 144 makes two claims, and each run fits only one:

- **`_CT`** fits "slightly more down". By count it contradicts "became more perturbed over time": 3,507 P12 calls against 2,936 in the adult 401 bp run. By fraction it does not (13.8% against 16.7%).
- **`early`** fits "more perturbed over time" but is close to empty.

The full-peak runs give twice as many decreases as increases at both ages: P12 3,193 up and 7,144 down; adult 2,293 up and 4,811 down. "12% of regions" (line 118) and three of the four ATAC quantities (line 156; see V1) fit the full-peak tables. **The text is consistent with mixed versions: 401 bp for H3K27me3, full peaks for H2AK119ub and ATAC. This is not proven until the panels are mapped to runs (W3-02).**

**P12 H2AK119ub has the same issue, not raised by the auditor.** The four candidate P12 runs give:

| Run | Calls at FDR < 0.05 |
|---|---:|
| `H2AK119ub_early_BAP1` | 0 |
| `K119ub_P12_08052025` | 6 |
| `261008_P12K119ub_originaldb` | 6 |
| `250823_Bap1_early_K119ub` | 2,838 (2,568 up) |

"Far fewer at P12" holds for all four, but Figure 1B's run is unknown.

**New wording point.** Line 60 says "loss of H2Aub at 12% of heterochromatic loci". The H2AK119ub tables restricted to H3K27me3 regions on EC2 give these fractions of regions decreasing:

| Table | Fraction decreasing |
|---|---:|
| `in_K27me3/H2AK119ub_K27me3only` | 0.8% |
| `in_K27me3/H2AK119ub_v3_BAP1_K27me3` | 4.0% |
| `enhancer/H2AK119ub_v2_BAP1_K27me3` | 7.5% |
| `enhancer/*_K4me1K27me3` | 13.6% and 15.3% |

None gives 12%. The only 12% on EC2 is 12.3% of **all** tested regions (line 118). Line 60's denominator ("heterochromatic loci") therefore matches no table found here.

**Severity.** I keep CM1 as `note`. It may become `minor` (wording) once W3-02 identifies the run behind Figures 3A and 3B. If those panels use full peaks, "slightly more" understates a twofold excess.

### CM2: confirmed for 6-column peak files; two RING1B files are of unknown origin

**Scope.** Two of the eight RING1B peak files in `Ring1B_instance.csv` have only 3 columns:

- `260810_index_1` ctrl1: 14,526 peaks, median width 1,143 bp;
- `260430_index_10` mut4: 14,329 peaks.

For 200 peaks in each, neither edge is a SEACR boundary in any fragment class ([seacr_3col_boundaries.py](seacr_3col_boundaries.py), [log](logs/seacr_3col_boundaries.log)). A SEACR boundary means zero coverage just outside the peak and non-zero coverage at its first and last base. Results, out of 200 peaks:

| File | All fragments, duplicates kept | All fragments, deduplicated | Under 120 bp |
|---|---:|---:|---:|
| ctrl1 (3 columns) | 0 | 0 | 0 |
| mut4 (3 columns) | 0 | 0 | 0 |
| `index_6` (6 columns, control) | 200 | 200 | 3 |

These two files are therefore not SEACR stringent calls from their sheet BAMs. Their origin is unknown. ctrl1 enters both the 3-pair and the 4-pair consensus, and mut4 enters the 4-pair consensus. This should go to `ring1b_propagation` and W3-01.

**New libraries.** I tested RING1B mut3 and ctrl4 (run 260430) and P12 mut2 and ctrl3, 200 peaks each, seed 2027, with a different fragment construction. Matches between SEACR and the recomputed pileup:

| Fragment class | Column 5 (max) | Column 4 (AUC) |
|---|---|---|
| All fragments, duplicates kept | 200, 200, 198, 196 of 200 | 199, 200, 194, 193 of 200 |
| All fragments, deduplicated | 0, 0, 34, 0 | 0, 0, 2, 0 |
| Fragments under 120 bp | 0, 1, 0, 0 | 0, 0, 0, 0 |

So the peaks came from all fragments with duplicates kept. That also supports, for these libraries, the auditor's "duplicates kept, as the Methods state".

**Developmental peaks.** The three developmental H2AK119ub files equal all-fragment SEACR minus the blacklist **in all six columns**: 21,692, 23,152 and 26,680 lines, byte-identical after sorting.

**The under-120 bp folders.** `seacr.aug12` and `seacr.aug12.dedup` contain only 11 footprinting scripts and no SEACR output at all. That is stronger than "no stringent BEDs".

**Limits.**

- RING1B ctrl1's peak file has only 3 columns (14,526 lines), so it cannot be tested this way.
- My check of the SEACR max-signal region (column 6) matched less often (127–175 of 200). I did not resolve this; it may come from tie handling or coordinate conventions. It does not affect the column 4 and 5 results.

### CM3: confirmed, strengthened

**Recounts** (awk):

| Run | Rows | Calls at FDR < 0.05 |
|---|---:|---:|
| P12 | 164,974 | 0 |
| P13 | 93,156 | 0 |
| Adult, August | 36,804 | 8,248 (6,483 up, 1,765 down) |
| Adult, February `MeCP2_annotated.txt` | 202,650 (all coordinates unique) | 8,886 (7,686 up, 1,200 down) |
| Age contrast, controls | — | 13,752 |
| Age contrast, mutants | — | 33,763 |

**Design.** The auditor inferred a condition-only design. I read it from the saved objects for the two young runs: `design: ~Condition`, contrast mut against ctrl, DESeq2, `lib.method: full`, `norm.method: lib`, `minOverlap: 2`. The adult August run has no saved object. All seven DPA DiffBind script variants on EC2 call `dba.contrast(categories = DBA_CONDITION)` and none adds a block term.

**Imbalances the auditor did not report.**

- **Region geometry.** The young runs use 401 bp summit windows (mean widths 401.1 and 402.7). The adult August run uses full peaks (mean width 1,638).
- **Combined young run.** A 14-row young sheet (`MeCP2_DiffBind_P12and13_260608.csv`, 7 v 7) exists, but I found no output for it on `/data2/rs_256`, `/data/rs_256` or `/media/rs_256` (depth 6). So a young 7 v 7 run with zero calls cannot be cited.
- **Site counts.** The P12 summary reports 173,036 sites in the matrix, against 164,974 rows in the results table.

**Scope.** Methylation-Paper line 27 ("P12 – no DMRs, no apparent clustering in PCA") sits under "MeCP2 volcano plots", so it is a MeCP2-GST statement. The auditor's reason for giving row X1 (P12 and timecourse DUET sections) no unit therefore stands.

### CM4: confirmed

- **Counts.** 154 calls (112 up, 42 down) among 17,528 regions with 4 pairs; 1,850 (789 up, 1,061 down) among 17,175 regions with 3 pairs.
- **Astra's input.** `regions.py` line 64 reads the `260929_adult_Ring1B_3rep` table.
- **The 3-pair sheet** lists `260810_index_1` to `index_6`.
- **`settle_ctrl3`** states: "Two of the four RING1B 'mutant' libraries show no Bap1 deletion". These are `index_2` and `index_4`, both in the 3-pair run, so the auditor's "two of those three mutants" is accurate.
- **Astra's fragment work** also uses the "RING1B 3+3 main panel" (`acquisition/methods.md` line 44).

### CM5: confirmed

**MAPQ.** Exact whole-BAM counts on read-1 primary records give MAPQ < 10 fractions of 5.70%, 5.88% and 10.38%. The auditor's 0.2% subsample gave 5.5%, 5.8% and 10.8%.

| BAM | Autosomes | chr19 | chrX/Y |
|---|---:|---:|---:|
| RING1B | 4.55% | 1.6% | 40% |
| P12 H2AK119ub | 5.08% | 2.3% | 25% |
| MeCP2-GST | 8.59% | 3.8% | 33% |

5.8% of MeCP2-GST read-1 records are on chrM.

**Other filters.**

- No fragment exceeds TLEN 500 on chr19, in any of the three BAMs.
- No duplicate flags are set: these `sorted/` BAMs predate MarkDuplicates.
- Every record is a proper pair.

**Read length.** Full-length fractions on chr19 are 73.8%, 50.8% and 41.7%, against the auditor's genome-wide 71.7%, 48.9% and 38.9%.

**`kseq_test`.** `integrated.sh` line 35 reads `len` from the `length` file (42) in the working directory and passes it on lines 57–58. The 36 bp signature is visible in the P12 BAM: 1.26% of reads are 36 bp, against 0.47% at 35 bp and 0.60% at 37 bp. So about 1% of reads lose 6 bp. That is benign, as the auditor said. One caveat: this is benign only if `length` held 42 when each library ran. The read-length profiles show that full-length reads were not cut in the three BAMs tested.

### CM6: confirmed

- **Track copies.** `H2AK119ubCtrl5-ab.bw` is 61,964,288 bytes and cannot be opened. `H2AK119ubCtrl5.bw` and `H2AK119ubCtrl5ab.bw` are both 113,900,237 bytes and readable.
- **Wider scan.** Every `.gz` in both `genomewide_plots` trees is a deepTools matrix (127 of 127), so the auditor's glob missed none. Seven matrices carry `-ab` labels, and their Ctrl5 label is `H2AK119ubCtrl5ab`. No matrix carries the label `Ctrl5-ab`.
- **Caveat.** A deepTools label is not a file path. That the matrices used the intact file is an inference, although a strong one, because deepTools labels default to the file's basename.

## Scoping errors in the coverage matrix (new)

### V1 (minor): the ATAC table has been located; three of four text quantities match

Row BS6B says "Counts not reproduced" and "fin_forfigures holds plots only". The table is `/data2/codex/repos/mariner_hi-c/peaks/diffbind/ATAC_allATAC_diffbind_results_summit_appended_ap.txt`. It has:

- 75,867 consensus regions (the paper says "more than 75,000");
- 13,422 calls at FDR < 0.05 ("more than 13,000");
- 9,263 up, 12.2% of regions ("12%");
- 4,159 down, 5.48% of regions ("6%"). This does not match: 5.48% rounds to 5%.

The `crefiltered` version gives 75,584 regions, 9,226 up (12.2%) and 4,143 down (5.48%). Excluding chrM leaves 4,159 decreases. The older `DPA/original/ATAC_*` runs give 3,286 and 1,360 calls and do not match at all.

W3-07 item 1 should read: "table located; down fraction differs by rounding or version". The unit should keep its processing questions: Tn5 offset, chrM, the MACS2 fragment class and vector reads.

### V2 (minor): W3-02 sources omit the full-peak tables

Add `/data2/codex/repos/mariner_hi-c/peaks/diffbind/{K119ub,K27ac,K27me3,ATAC_allATAC}_diffbind_results_summit_appended_ap{,_crefiltered}.txt`. These are the tables the "12%" and ATAC text numbers trace to, and the ones Astra's `regions.py` reads for the H2AK119ub, H3K27ac, H3K27me3 and ATAC peaks. Also add the P12 H2AK119ub run ambiguity (CM1 above).

### V3 (note): W3-10 assigns ChIPseeker to the wrong script

Row B1D attributes the 1D, 2D, 3C, S3D and S6D annotation to `ap_ml_diffbind.R` ("summits=200 windows matched with select='first'"). That script only appends summit coordinates; line 67 is a `findOverlaps(..., select="first")` call. It contains no `annotatePeak` or ChIPseeker call. I found none in these places either:

- the 66 lab R files at depth 4 or less under `/data2/rs_256/workdir`, `/data/rs_256/workdir` and `/data/rs_256/genomewide_plots`;
- `/data2/codex/repos/mariner_hi-c/lab/pipeline-scripts`.

The only `annotatePeak` I found is the `chipseeker` sibling's own reimplementation (`reviews/opus_audit/chipseeker/code/annotate.R`), which works from the lab workbooks. The lab code behind the annotation panels is therefore not located. The concern that the panels annotate 401 bp summits is an inference.

### V4 (note): row M1c understates prior coverage

Row M1c is marked `logic-only`. `reviews/audit_methylation/README.md` (lines 149–153, `age_and_peaks_audit.py`) reproduced:

- the age-contrast denominators (10,930 and 2,822 of 397,170; 23,117 and 10,646 of 395,715);
- the sign encoding;
- the paired median log₂ folds.

That is "replayed + logic". What remains uncovered is how far age is confounded with sequencing run, which is the auditor's own addition.

### V5 (note): minor provenance gaps the auditor did not mention

- The P12 H3K27me3 full-peak BEDs omit one significant gain present in their table, `chr11:100873735-100875692` (FDR 0.0042), and 6 of 25,879 rows overall.
- The adult H2AK119ub BEDs (41,354 rows) match neither the 41,392-row table nor its 41,188-row `crefiltered` version.

These are too small to matter.

### V6 (note): no explicit H3K4me3 row

The assignment did not name H3K4me3, but it matters: the README headline group "gains H3K4me3 and RING1B". It is covered only indirectly, through rows A1 and B5H and the auditor's observation 7. That observation is accurate: `acquisition/methods.md` line 44 describes one P50 pair and two P60 libraries per genotype, with the P68 control used only for sensitivity.

## Checks of the matrix's "done" rows

I opened the reviews cited by nine `done` rows.

**Seven reproduce or re-measure the cited quantity:**

| Row | Cited review | What it reproduces |
|---|---|---|
| BS5 | `merged_genes` | 344 and 458 of 20,519 |
| B5A | `final/rna` | four refits and 21 subsets |
| M6 | `rna/REPORT` | Tet estimates, by rerun |
| M2, M3 | `audit_methylation` | sections 11, 59, 60, 67, 74, 83, 86 |
| M3b | `dyads` | 189 comparisons from BigWigs |
| B4M | `histone_overlap` | 4M |

**Two are only partly covered:**

- **A7.** `reviews/gst` re-measured CAC at all GST gains: 7,395 of 7,518 positive. The 949/972 subset is only cited in `final/gst.md`, not recounted.
- **A11.** `reviews/acquisition` recounted the age comparison from all 16 exports. The kinetic path itself (4.77 to 0.76 points) was reviewed only by an Opus consultation. Its prompt left the counterexample out (`assessment.md` line 16). The remaining support is Astra's own closed-form check (`logs/kinetics_validation.log`). A11 is therefore "logic + self-check", not "re-measured".

**Tallies, recounted from `coverage.tsv`:** 82 rows; 15 done; 2 done by a sibling; 3 high; 10 high owned by a sibling; 22 medium; 2 medium owned by a sibling; 28 low. 32 rows carry a wave-3 unit, 15 units in all, and every line has 14 columns. All agree with `gen_coverage.log`.

**Required topics.** Every topic the assignment named has at least one row: blacklist and consensus (UP3), DiffBind normalization, ChromHMM, deepTools and limma, H3K27me1, H3K36, ATAC, RING1B, H2A.Z, timecourse/P12, emseq and dedup. H3K4me3 is the exception (V6).

**Wave-3 paths.** Every path and glob cited in W3-01 to W3-15 exists on EC2.

## What I could not check

- **Adult histone peak class.** Fragment class for the adult H2AK119ub, H3K27ac and H3K27me3 peak sets is untestable here; their lab BAMs are absent, as the auditor said.
- **Adult MeCP2-GST design.** The adult August run left no saved object, so its design remains inferred from the scripts.
- **Panel-to-run mapping.** Which run drew each figure panel (W3-02) is beyond verification scope.
- **ChIPseeker code.** I did not locate it.
- **Hi-C note claims.** Not re-verified, as in the audit.

## Proposed register entries (for primary Opus)

- **CMV1 (note).** CM1–CM6 were confirmed by independent recounts (awk), new-library SEACR tests and exact MAPQ counts. No number changed.
- **CMV2 (note, CM1 extension).** "Slightly more H3K27me3 down" fits the 401 bp runs at both ages (adult 1,563 down vs 1,373 up; P12 `_CT` 1,913 vs 1,594). The P12 `_CT` run has more calls than the adult run (3,507 vs 2,936), which conflicts with "more perturbed over time" by count but not by fraction. The full-peak runs give twice as many decreases as increases. "12%" (H2AK119ub) and three of the four ATAC S6 quantities fit the full-peak tables. This is consistent with mixed versions, pending W3-02. Line 60's "12% of heterochromatic loci" matches no H3K27me3-restricted table on EC2.
- **CMV3 (minor, matrix).** The ATAC S6 table is located: `mariner_hi-c/peaks/diffbind/ATAC_allATAC_diffbind_results_summit_appended_ap.txt`. It matches ">13,000", ">75,000" and "12% up", but gives 5.48% down against the text's "6%".
- **CMV4 (minor, matrix).** Add the `mariner_hi-c/peaks/diffbind` full-peak tables and the four P12 H2AK119ub runs (0, 6, 6, 2,838 calls) to W3-02.
- **CMV5 (note, RING1B).** Two of the eight RING1B peak files (ctrl1 `260810_index_1`, mut4 `260430_index_10`) have 3 columns and edges that are not SEACR boundaries in their BAMs (0 of 200). They are of unknown origin and enter the DiffBind consensus. For `ring1b_propagation` and W3-01.
- **CMV6 (note, matrix).** W3-10's attribution of ChIPseeker to `ap_ml_diffbind.R` is unsupported, and the lab annotation code is not located. Row M1c should read "replayed + logic"; A11 should read "logic + self-check"; A7 is re-measured on the full GST-gain set, but its 949/972 subset was not recounted.
- **CMV7 (note, CM3 extension).** The young MeCP2-GST runs used `~Condition`, DESeq2 and full library-size normalization on 401 bp windows, while the adult run used full peaks (mean 1,638 bp). No young 7 v 7 output exists.
