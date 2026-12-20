# Review - Opus Audit - Diffbind Runs - Verify - Overview

Source file: research/reviews/opus_audit/diffbind_runs/verify/README.md
# Verification of audit unit `diffbind_runs`

An adversarial verifier (Opus 5.5 delegate of primary Opus) checked this on December 19, 2026, 20:49–21:08 UTC. It read lab data and the auditor's folder without changing them. It wrote only to this folder and to `work/scratch/opus_audit/diffbind_runs_verify/`, apart from one stray write: matplotlib, imported by bioframe, created a cache directory `work/scratch/matplotlib-va7q20lo` on the first run before `MPLCONFIGDIR` was set. I left it in place (no `rm`). It sent no messages. Commands, timings and three failed attempts are in [logs/commands.md](logs/commands.md).

**Verdict in one paragraph.** I recomputed every headline count from the lab tables with my own code. All of them reproduce. The core finding stands: the manuscript text uses two DiffBind versions. "12% of regions" (line 118) needs the full-peak tables. "Slightly more H3K27me3 down than up" (line 144) needs the 401 bp windows. Four findings need correcting:

- **DR3 depends on the version.** The 29% figure holds only for full peaks. In the 6 v 6 401 bp run, about 11% of heterochromatic H2Aub windows lose H2Aub, close to the text's 12%.
- **DR2 is overstated.** Call counts do not support "more perturbed over time". In the 401 bp version, though, the share of tested regions does rise (13.8% → 16.7%). So the claim is unsupported rather than contradicted.
- **DR6 has numerical and wording errors.** There are 44, 19 and 7 regions under 150 bp, not 44, 20 and 9. DiffBind 3.14 was never tested.
- **DR4's "every lab script" is false.** `diffbind_plotunsig.R` draws an all-site PCA. Its outputs exist only for MeCP2 and H3K36me3.

DR5 is confirmed, and more strongly than the auditor reported once the May runs are scored against the unshrunk group difference.

## Inputs (read only)

- DiffBind result tables in `/data2/rs_256/workdir/DPA/{original,fin_forfigures,early}/` and the adult full-peak tables `/data2/rs_256/hic/cool/mariner_hi-c/peaks/diffbind/{K119ub,K27ac,K27me3}_diffbind_results_summit_appended_ap{,_crefiltered}.txt`.
- Sample sheets in `DPA/samplesheets/`; SEACR peak files they name; lab consensus scripts `Func_annotation_v2/subtracted_bedfiles/{rep_intersect.sh,condition_merge.sh}`.
- `Epi/K27me3_ctrl.bed`, `Epi/K27ac_ctrl.bed`; ChromHMM state 2 `/data/rs_256/genomewide_plots/251230-Challana-EmissionState2-facultativeheterochromatin.bed`.
- Lab-saved per-library normalized counts of the three P12 full-peak runs.
- P12 ctrl1 H2AK119ub BAM `aligned.aug10/sorted/P12/index_7_early_ctrl_1_H2AK119ub_S39_L001_aligned_reads.bam`.
- DiffBind 3.16.0 source in the lab env `diffbind`.
- From the auditor's folder I used only `results/rerun/*` (replay outputs and normalization records) and the sibling `genotype_sweep_chromatin/genotype_chromatin.tsv`. None of the auditor's code was run.

## Checks and results

| Check | Code | Result |
|---|---|---|
| Recount FDR < 0.05 by Fold sign in 17 tables | [v_counts.py](code/v_counts.py) → [v_counts.tsv](results/v_counts.tsv) | All up/down/region counts equal the auditor's table in section 1 |
| Direction of headerless tables | [v_direction.py](code/v_direction.py) → [v_direction.tsv](results/v_direction.tsv) | Every 401 bp table except the May 2025 H2Aub and H3K27me3 runs (adult April and July 2025 runs, August 2025 P12 runs, and the May 2025 P12 H3K27ac run): Fold correlates r = 0.78–0.97 with the headed full-peak table (`Conc_mut − Conc_ctrl`), sign agreement 0.9999–1.0 at jointly significant regions. Their Fold is mutant minus control. The May 2025 H2Aub and H3K27me3 tables give r = 0.37 and 0.12. |
| Heterochromatic denominator (DR3) | [v_hetero.py](code/v_hetero.py), [v_hetero_chromhmm.py](code/v_hetero_chromhmm.py) | See DR3 |
| Lab PCA call, DiffBind defaults | [v_diffbind_src.R](code/v_diffbind_src.R), grep of lab scripts | `dba.count` default `summits = 200`; `dba.plotPCA(contrast=)` calls `pv.getPlotData`, which subsets to `dba.report(th = 0.05)` sites |
| P12 PCA on all vs DB sites | [v_pca.py](code/v_pca.py) → [v_pca.tsv](results/v_pca.tsv) | See DR4 |
| May 2025 grouping | [v_may_partition.py](code/v_may_partition.py) → [v_may_partition.tsv](results/v_may_partition.tsv) | See DR5 |
| Adult H3K27me3 consensus rebuild | [v_consensus_me3.sh](code/v_consensus_me3.sh), [extras log](logs/v_consensus_extras.log) | Without the 150 bp filter: 18,324/18,324 table regions reproduced exactly. With it: 18,315/18,324. The rebuild has 251 extra regions; 236 overlap the ENCODE mm10 blacklist v2, which DiffBind removes. |
| Sub-150 bp regions | [v_width150.log](logs/v_width150.log) | 44 (H2Aub), 19 (H3K27ac), 7 (H3K27me3); minimum BED lengths 1, 1, 18 bp |
| Counting unit | [v_bam_ctrl1.log](logs/v_bam_ctrl1.log) | The BAM has 28,445,712 reads in 14,222,856 pairs. Reads with MAPQ ≥ 15: **26,726,054**, DiffBind's full-pass library size. Read1 with MAPQ ≥ 15: **13,363,027**, its 401 bp-pass library size. Mates vs fragments is independently confirmed. |
| Replay vs archive | [v_replay_compare.py](code/v_replay_compare.py) | The auditor's replay output matches `250823` exactly (39,337 rows, 2,838 calls, identical FDR and Conc, Fold within 3.8e-8) and `261008` (6 calls, Fold within 0.011). This compares the auditor's replay with the archive. I did not rerun DiffBind myself. |
| Cre-filtered tables | [v_crefiltered.log](logs/v_crefiltered.log) | H2Aub 5,092/41,188 = 12.36%; H3K27me3 4,785 vs 2,276. Same conclusions. |

## Verdicts on findings

**DR1 (major): confirmed.**
- *The 12% sentence.* Adult H2Aub full-peak: 5,097/41,392 = 12.31%. The 6 v 6 401 bp `v2` run: 1,632/40,659 = 4.01% of regions and 13.9% of 11,700 calls. The 4 v 4 runs give 1.28% and 3.78%. The Cre-filtered full-peak table gives 12.36%. No other candidate gives 12%.
- *The "slightly more down" sentence.* H3K27me3 at 401 bp: P12 1,913 vs 1,594 (ratio 1.20); adult 1,563 vs 1,373 (1.14). Full peaks: 7,144 vs 3,193 (2.24) and 4,811 vs 2,293 (2.10).
- *Direction.* The 401 bp direction convention was checked independently against headed tables (above).
- *Dates.* Both versions existed when the manuscript was submitted:
  - cover letter: November 12, 2026;
  - P12 H3K27ac and H3K27me3 full-peak runs: November 1, 2026;
  - P12 H2Aub full-peak run: August 23, 2026;
  - adult full-peak tables: a mariner Git commit (`2149a050`, March 24, 2026) touched these paths. I did not check that the content then matched the current file. The November 1, 2026 lab exports already show both versions existed before submission.

**DR2 (major): partly confirmed.**
- *Confirmed.* Call counts favour P12 in both versions: 3,507 vs 2,936 at 401 bp and 10,337 vs 7,104 with full peaks.
- *Not confirmed: "contradicts".* In version A the share of tested regions called rises from 13.8% (3,507/25,494) to 16.7% (2,936/17,609), and the maximum significance is higher in adults.
- *Effect sizes.* Mean |Fold| over all regions is higher at P12 in both versions (0.377 vs 0.336; 0.462 vs 0.433). Median |Fold| among calls is mixed (0.861 vs 0.876; 0.714 vs 0.651).
- *Confounds.* The two ages differ in consensus size and, for full peaks, in BAM source.
- *Corrected effect.* "More perturbed over time" is not supported by call counts in either version and only weakly by region share in version A. It is ambiguous, not contradicted. The proposed fix (drop it or define a measure) stands.

**DR3 (major): partly confirmed.** The 12% (5,097/41,392) does use the all-region denominator in version B. Among full-peak regions overlapping control H3K27me3 consensus, 2,540/8,657 = 29.34% lose H2Aub, and 2,532/8,574 = 29.53% after excluding control H3K27ac. With the lab's ChromHMM state 2 (facultative heterochromatin) the share is 24.0% (any overlap, 2,669/11,101) or 28.2% (≥ 50% overlap, 1,934/6,850).

The auditor did not report version A:

| Version A run | Denominator | Losses / windows | Share |
|---|---|---|---|
| `v2` (6 v 6) | control H3K27me3 | 838/7,868 | 10.65% |
| `v2` (6 v 6) | ChromHMM state 2 | 659/6,830 and 591/5,741 | 9.65% and 10.29% |
| `v3` | control H3K27me3 | 593/6,872 | 8.63% |

So line 60's "12% of heterochromatic loci" is roughly right if version A is used and wrong (24–29%) if version B is used. Line 118 is right only in version B. Under either version, only 36–52% of H2Aub losses lie in heterochromatin by these definitions. **Corrected effect:** version B, 12% → 24–29% depending on the heterochromatin definition; version A, about 10–11%. This is another symptom of DR1, not an independent denominator error under every reading.

**DR4 (major): confirmed, with one wording correction.**
- *Source code.* The DiffBind 3.16.0 source confirms that `dba.plotPCA(…, contrast = 1)` uses only the `th = 0.05` report sites.
- *My PCA (log2(x + 1), centred) on the lab-saved P12 normalized counts:*

  | Mark | Sites | PC1 / PC2 | Separation |
  |---|---|---|---|
  | H2AK119ub | all 39,338 | 39.1% / 25.2% | PC1 = collection run (3.04; genotype 0.36); PC2 = genotype (3.91) |
  | H2AK119ub | 2,838 DB sites | 74.0% / 8.8% | genotype on PC1 (8.07) |
  | H3K27ac | all | 44.5% on PC1 | genotype 2.27 vs collection 1.25 |
  | H3K27me3 | all | 47.8% on PC1 | genotype 4.58 |

- *DiffBind's own all-site plot.* The auditor's replay plot shows the same 39% / 25% layout.
- *S6A.* Inspected by eye: S6A in the older ATAC artwork is `ATAC_adult_Bap1_all_PCA_plot.png` with the x axis mirrored. Variance (67% / 7%) and point positions agree.
- *Correction.* "Every lab script draws `contrast=1`" is false. `DPA/diffbind_plotunsig.R` (June 2026) draws `dba.plotPCA(dbObj, DBA_CONDITION)` on all counted sites. Its outputs (`DiffBind_PCA.pdf`) exist only for MeCP2 and H3K36me3, not for the in-scope marks.
- *Additional point.* The 401 bp P12 H2Aub run cannot produce a lab-style `contrast=1` PCA (6 sites; its SVG is empty). A `contrast=1` P12 H2Aub panel in S1D must therefore come from version B or another run. An all-site PCA of the 401 bp counts would be possible.
- *Still unverifiable.* Whether submitted S1D, S3A and S4A used `contrast=1`.

**DR5 (minor): confirmed.**
- *Same counts, different grouping.* The May and August P12 401 bp tables have identical window sets and identical overall `Conc` (maximum difference 0 for both H2AK119ub and H3K27me3).
- *My 35-split search.* Using lab full-peak normalized counts mapped to windows by maximum overlap:

  | Mark | Target | Best split | r | Next | Genotype split |
  |---|---|---|---|---|---|
  | H2AK119ub | shrunken `Fold` | {mut1, ctrl3, mut3, mut4} vs {ctrl1, ctrl2, mut2, ctrl4} | 0.695 | 0.602 | — |
  | H2AK119ub | unshrunk `ConcA − ConcB` | same | 0.717 | 0.642 | 0.31 |
  | H3K27me3 | shrunken `Fold` | same | 0.342 | 0.317 | — |
  | H3K27me3 | unshrunk `ConcA − ConcB` | same | **0.855** | 0.800 | 0.657 |

  The auditor scored only against the shrunken `Fold` (May mean |Fold| 0.012 and 0.005). The same split wins under both targets for both marks. Against the unshrunk difference all correlations rise, but the margin over the next split stays modest (0.855 vs 0.800; 0.717 vs 0.642).
- *Which libraries.* The swapped pair is sheet `mut2` (2023-08-15, H2Aub `index_10`) and `ctrl3` (2024-12-06, `index_25` / H3K27me3 `EarlyCtrl3`).
- *H3K27ac.* `P12_K27acsamples_instance.csv` (written 2025-05-14 20:15) lists six libraries and omits `230815index15P12mut2H3K27ac` and `_241206_index_29_…ctrl_1`. Legend 2A says n = 4 + 4.
- *Is the May split just sex?* No. In the sibling sweep's sex calls only sheet `ctrl3` and `mut3` (2024-12-06) are male, in all three marks ([log](logs/v_sex_chrx.log)). The May grouping puts both males in one group ({mut1, **ctrl3**, **mut3**, mut4} vs four females), so that contrast is partly confounded with sex. That explains why its 3 H3K27me3 calls are all on chrX with Fold ≈ −2. The genotype-consistent 4 v 4 runs have one male per group. In the August P12 H3K27me3 401 bp run chrX contributes 4 up and 19 down calls, 15 of the 319-call down excess, so sex does not drive line 144. The May 3 v 3 H3K27ac run has 0 males among controls and 1 among mutants.
- *Deletion evidence (sibling sweep, unchanged by me).*
  - `index_10`: retention 0.12, but on **1 core read** (interval 0.003–0.74).
  - H3K27me3 `EarlyCtrl3`: 1.95 (0.81–4.39), intact.
  - H2Aub `index_25`: too sparse.

  The contradiction with the May grouping therefore rests on modest per-library evidence.

**DR6 (minor): partly confirmed.** The substance holds:
- the adult full-peak consensus reproduces exactly without the 150 bp filter (H3K27me3 rebuilt independently);
- `ap_ml_diffbind.R` counts on DiffBind's internal consensus (`dba.count(dbObj, summits=TRUE)` with no `peaks=`);
- DiffBind's default is `summits = 200`;
- the counting unit differs exactly 2× (MAPQ ≥ 15 mates vs read1, reconciled to the BAM);
- the stored start is the BED start read as 1-based (DiffBind width = BED length + 1).

Three corrections:
1. "44, 20 and 9 regions < 150 bp" should be **44, 19 and 7** regions under 150 bp. Separately, applying the filter per condition changes **9** H3K27me3 table regions (18,315/18,324 reproduced), so the auditor's "would drop" count of 9 is right in that sense. I did not verify the H3K27ac 20.
2. "Exact" reconstruction is one-directional: every table region is rebuilt, but the rebuild has 251 extra H3K27me3 regions (236 on the mm10 blacklist).
3. "DiffBind 3.16.0, not 3.14" is untested for 3.14. Say "3.16.0 reproduces the archived run; 3.14 was not tested."

The approximate DESeq2 split of the counting-unit effect (about 1.5-fold) was not re-derived. It remains indicative.

**DR7 and DR8 (notes): not reverified**, except that `diffbind.R` (mtime 2026-10-08 21:29:17, `summits=TRUE` at line 33) post-dates the `261008` 401 bp output (20:56:35), as stated.

## Proposed changes to the auditor's report

- DR2: replace "contradicts the panel counts it cites" with "is not supported by call counts in either version; in the 401 bp version the share of tested regions rises (13.8% → 16.7%), so the statement is ambiguous rather than contradicted".
- DR3: make the effect version-dependent: "version B: 12% of all regions, 24–29% of heterochromatic regions (definition-dependent); version A: about 10–11% of heterochromatic windows, 4% of all windows".
- DR4: "every lab script" → "every lab script that produced the in-scope runs (`diffbind_plotunsig.R` draws an all-site PCA but was used only for MeCP2 and H3K36me3)".
- DR5: add the unshrunk-target scores (H3K27me3 0.855 vs 0.800; H2Aub 0.717 vs 0.642). Note that the May grouping puts both male P12 libraries in one group, explaining its chrX-only H3K27me3 calls, and that the `index_10` deletion call rests on one core read.
- DR6: 44/19/7 regions under 150 bp (9 H3K27me3 regions change under the per-condition filter); 3.14 untested; the consensus has 251 rebuilt-only regions, mostly blacklisted. Only the H3K27me3 consensus was rebuilt independently here.

## Limitations

- I did not rerun DiffBind. The 6 vs 2,838 comparison rests on the auditor's replay outputs, which I compared with the archived tables.
- The PCA and partition checks use lab-saved full-peak normalized counts mapped to 401 bp windows; no per-library 401 bp counts were re-derived from BAMs.
- Public-SRA H3K27me3/H3K27ac library numbering is assumed to follow the `_instance` sheet order, as the auditor assumed.
- No submitted artwork was available. Panel-to-version assignment remains open, as the auditor said.
