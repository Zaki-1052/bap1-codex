# Review - Opus Audit - Diffbind Runs - Overview

Source file: research/reviews/opus_audit/diffbind_runs/README.md
# DiffBind run identity behind the histone manuscript's differential panels

Audit unit `diffbind_runs` (coverage-matrix W3-02) of the Opus closing audit. Opus 5.5 subagent, December 19, 2026, 19:32–20:58 UTC. Read-only on lab data. Wrote only to this folder and `work/scratch/opus_audit/diffbind_runs/`. No messages sent.

**Bottom line.** The lab keeps two complete versions of every DiffBind result in scope, and the manuscript text quotes both.

- **Version A, 401 bp summit windows.** DiffBind's own consensus (`minOverlap=2`), recentred with the default `summits=200`. The lab exports these as `consensus/*_DPA/default_summits/`.
- **Version B, full peaks.** `summits=TRUE`, mostly on the multiinter consensus the Methods describe. The lab exports these as `consensus/*_DPA/fullpeak_summits/`; they are the tables behind the downloaded `*_fullpeak_*.bed` files and the Hi-C paper reference workbooks.

"12% of regions lost H2Aub" (line 118) is true only of version B (5,097/41,392 = 12.3%). "Slightly more H3K27me3 down than up at both ages" (line 144) is true only of version A (1,913 vs 1,594 at P12; 1,563 vs 1,373 adult); version B gives about twice as many losses as gains at both ages. "H3K27me3 became more perturbed over time" fails on call counts in both versions once genotype-consistent P12 runs are used. Every direction-of-change statement survives in every version. No finding here is critical.

The submitted artwork for Figures 1–3 and S1, S3 and S4 is not on EC2, so I cannot say which version each panel shows. I give fingerprints (title count, point count, PCA variance, n per group) that settle it in a minute for anyone holding the PDF.

## Claims checked

`/data2/codex/repos/astra-sources/research/bap1-paper.md`:

- Figures 1B, 1C, S1D–F (H2AK119ub), 2A, 2B, S3A–C (H3K27ac), 3A, 3B, S4A–C (H3K27me3) and their legends (lines 240–241, 274–275, 286–287, 377–378, 391–393, 405–407).
- Line 60: "a paradoxical loss of H2Aub at 12% of heterochromatic loci".
- Line 118: "far fewer significantly dysregulated loci at P12 … than in the adult" and "12% of regions at the adult timepoint had undergone a paradoxical reduction in H2Aub (Figure 1C)".
- Line 136: "a greater number of H3K27ac peak regions lost this mark than gained it at both time points, though more loci were affected in adult neurons".
- Line 144: "H3K27me3 became more perturbed over time and, at both ages, slightly more H3K27me3 peak regions were significantly downregulated than upregulated".
- Methods line 493: consensus construction, "DiffBind (v. 3.14) with default parameters (summits=TRUE)", DESeq2, non-normalized BAMs, 401 bp annotation windows.

## Inputs (read only)

- DiffBind scripts: `/data2/rs_256/workdir/DPA/{diffbind.R, diffbind_summits_false.R, diffbind_html.R, diffbind_plotunsig.R, diffbind_peaklist_summits_false.R, ap_ml_diffbind.R, ap_ml_diffbind_peaklist.R, ap_ml_diffbind_peaklist_summits_false.R}`.
- Run folders: `DPA/original/H2AK119ub_adult_BAP1`, `DPA/fin_forfigures/{H2AK119ub_adult_BAP1_v2, H2AK119ub_adult_BAP1_v3, H3K27ac_adult_BAP1, H3K27me3_adult_BAP1}`, `DPA/early/{H2AK119ub_early_BAP1, H3K27ac_early_BAP1, H3K27me3_early_BAP1, K119ub_P12_08052025, K27ac_P12_08052025, K27me3_P12_08052025_CT, 250823_Bap1_early_K119ub, 261008_P12K119ub_originaldb, 261031_P12_K27ac_fullpeak, 261031_P12_K27me3_fullpeak}`, `DPA/earlylate_v2`.
- Full-peak adult tables (no run folder on EC2): `/data2/rs_256/hic/cool/mariner_hi-c/peaks/diffbind/{K119ub,K27ac,K27me3}_diffbind_results_summit_appended_ap.txt` (byte-identical to the `repos/mariner_hi-c` copies). Astra's crosswalk ([workbooks.tsv](../../../paper/evidence/workbooks.tsv)) already showed these equal the paper reference workbooks in `/data2/rs_256/hic/cool/paper/reference/diffbind/fullpeak_diffbind/`.
- Sample sheets: `DPA/samplesheets/*.csv`. SEACR peak files: `/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/` (and `P12/`). Lab consensus and DPA exports: `…/subtracted_bedfiles/consensus/{Epi, adult_DPA, P12_DPA}/`. Consensus scripts `…/subtracted_bedfiles/{rep_intersect.sh, condition_merge.sh}`.
- Lab P12 H2AK119ub BAMs `/data2/rs_256/workdir/aligned.aug10/sorted/P12/index_*_H2AK119ub_*.bam`; public-SRA P12 H3K27me3 realignments `…/sorted/P12/sorted_H3K27me3Early*_SRR*.bam`.
- Downloaded BEDs: `/data2/codex/repos/early-modality/data/{PI/adult,fullpeak}/*.bed`.
- Older lab figure artwork: `/data2/rs_256/hic/cool/mariner_hi-c/figs/ai/Fig S6 - ATAC (1).{ai,png}` (style reference only).
- Genotype verdicts from the sibling sweep: `../genotype_sweep_chromatin/genotype_chromatin.tsv`.
- DiffBind 3.16.0 in the lab env `/home/ubuntu/miniconda3/envs/diffbind` (run unchanged with `conda run`).

## What I did

| Step | Script | Log | Output |
|---|---|---|---|
| Inventory of 20 candidate result tables (rows, widths, calls by Fold sign, chromosomes) | [inventory.py](code/inventory.py) | [log](logs/inventory.log) | [run_inventory.tsv](results/run_inventory.tsv) |
| Count plotted points in every volcano, MA and PCA SVG; read PNG titles | [svg_fingerprints.py](code/svg_fingerprints.py) | [log](logs/svg_fingerprints.log) | [svg_fingerprints.tsv](results/svg_fingerprints.tsv) |
| Which sheet built each 401 bp run's consensus | [window_sheet_identity.py](code/window_sheet_identity.py) | [log](logs/window_sheet_identity.log) | [window_sheet_identity.tsv](results/window_sheet_identity.tsv) |
| Which peak files and rule built each full-peak table's regions | [consensus_identity.py](code/consensus_identity.py) | [log](logs/consensus_identity.log) | [consensus_identity.tsv](results/consensus_identity.tsv) |
| Summit-window identity between full-peak and 401 bp runs | [summit_identity.py](code/summit_identity.py) | [log](logs/summit_identity.log) | [summit_identity.tsv](results/summit_identity.tsv) |
| P12 runs with identical windows: same counts, different grouping? | [same_consensus_pairs.py](code/same_consensus_pairs.py) | [log](logs/same_consensus_pairs.log) | log only |
| Lab DPA exports matched to runs | [lab_exports_match.py](code/lab_exports_match.py) | [log](logs/lab_exports_match.log) | log only |
| Text numbers recomputed per run; heterochromatic denominator; BED reconciliation | [text_numbers.py](code/text_numbers.py) | [log](logs/text_numbers.log) | [text_numbers.tsv](results/text_numbers.tsv) |
| Origin of the lab `Epi/*_consensus.bed` files | [lab_consensus_origin.py](code/lab_consensus_origin.py), [lab_consensus_subsets.py](code/lab_consensus_subsets.py) | [log](logs/lab_consensus_origin.log), [log](logs/lab_consensus_subsets.log), [log](logs/lab_ctrl_consensus_dev_test.log), [log](logs/epi_consensus_coverage.log) | [lab_consensus_origin.tsv](results/lab_consensus_origin.tsv), [lab_consensus_subsets.tsv](results/lab_consensus_subsets.tsv) |
| DiffBind replay of P12 H2AK119ub on the lab BAMs | [rerun_p12_h2aub.R](code/rerun_p12_h2aub.R) | [log](logs/rerun_p12_h2aub.log) | [rerun/](results/rerun/) |
| Replay vs archived tables | [compare_rerun.py](code/compare_rerun.py) | [full](logs/compare_rerun_full.log), [401 bp](logs/compare_rerun_401.log) | logs |
| Which library grouping each P12 run used | [partition_from_fullpeak.py](code/partition_from_fullpeak.py) | [log](logs/label_partition.log) | [H2AK119ub](results/label_partition_h2aub.tsv), [H3K27me3](results/label_partition_h3k27me3.tsv) |
| Counting-unit sensitivity (mates vs halved counts) on the replayed full-peak counts | [mate_counting_test.R](code/mate_counting_test.R) | [log](logs/mate_counting_test.log) (three attempts recorded) | log only |
| P12 PCA on all regions vs FDR < 0.05 regions, three marks | [pca_p12_marks.py](code/pca_p12_marks.py) | [log](logs/pca_p12_marks.log) | [pca_p12_marks.tsv](results/pca_p12_marks.tsv) |
| Panel and text-number map (deliverable) | hand-assembled from the tables above | — | [panel_map.tsv](results/panel_map.tsv) |

Failed or abandoned attempts, all kept in the logs: a headerless-table parse error in `inventory.py`; two `text_numbers.py` runs stopped by a negative BED start (two full-peak rows have `Peak_Start = 0`); `window_sheet_identity.py` first stopped because the peak files of `Juan_K27acsamples_instance.csv` (a 3 v 3 P108 sheet) are not on EC2, so that candidate was dropped. For the grouping test I first counted reads in the H3K27me3 windows: `bedtools multicov` (stopped by me as too slow, pid 22941), then [count_windows.py](code/count_windows.py) (first attempt failed because multiprocessing semaphores are blocked in the sandbox; the sequential rerun was stopped, pids 27025 and 27026, once I found the lab's saved per-library counts). [label_partition.py](code/label_partition.py) was written for those counts and never run; [pca_all_vs_db.R](code/pca_all_vs_db.R) was superseded by the Python PCA. Logs: [multicov and pysam](logs/p12_me3_counting.log).

## Results

### 1. Every run in scope, identified

All counts are FDR < 0.05 split by the sign of DiffBind's `Fold` (mutant minus control). Twelve of the tables are headerless (11 excluding `earlylate_v2`). Their "mut vs. ctrl" direction was checked as follows: plot title read from the run's own PNG for `original`, `v2`, `v3`, adult H3K27me3, P12 H3K27ac `08052025` and the May 2025 P12 H3K27ac run; row-for-row match of the lab's separately named up/down exports for adult H3K27ac and P12 H3K27me3 `_CT` (and again for `v2` and P12 H3K27ac `08052025`); identical signs in the headed October 2026 replay for P12 H2AK119ub `08052025`. The two May 2025 runs with a different grouping (section 4) cannot be checked this way; their direction convention is assumed to be the same. Plotted point counts match the tables exactly wherever an SVG exists (section 2).

| Mark, age | Version | Run (date written) | Samples, identified how | Regions | Up | Down | Down as % of regions |
|---|---|---|---|---:|---:|---:|---:|
| H2AK119ub adult | A, 401 bp | `original/H2AK119ub_adult_BAP1` (2025-04-10) | first 8 libraries of `K119ubsamples_instance.csv` (P56, P68, P51 ×2 pairs; **4 v 4**); every window in one rebuilt region | 37,228 | 6,726 | 477 | 1.3 |
| H2AK119ub adult | A, 401 bp | `fin_forfigures/H2AK119ub_adult_BAP1_v2` (2025-07-08) | `K119ubsamples_instance.csv` (**6 v 6**) | 40,659 | 10,068 | 1,632 | 4.0 |
| H2AK119ub adult | A, 401 bp | `fin_forfigures/H2AK119ub_adult_BAP1_v3` (2025-07-08) | `K119ubsamples_instance_v3.csv` (P51 + P60; **4 v 4**) | 33,093 | 6,164 | 1,250 | 3.8 |
| H2AK119ub adult | B, full peaks | mariner `K119ub_diffbind_results_summit_appended_ap.txt` (folder absent) | consensus built from the 6 v 6 peak files (rebuilt multiinter consensus matches **41,392/41,392** regions); libraries counted not recorded, 6 v 6 assumed from the non-`v3` name | 41,392 | 16,715 | 5,097 | **12.3** |
| H2AK119ub P12 | A, 401 bp | `early/K119ub_P12_08052025` (2025-08-05); replayed as `261008_P12K119ub_originaldb` | `K119ubsamples_P12_08052025.csv` (4 v 4, genotype-consistent) | 39,455 | 6 | 0 | 0.0 |
| H2AK119ub P12 | B, full peaks | `early/250823_Bap1_early_K119ub` (2026-08-23) | `P12_K119ubsamples_instance.csv` (4 v 4); **exact replay** (section 3) | 39,337 | 2,568 | 270 | 0.7 |
| H2AK119ub P12 | (A, superseded) | `early/H2AK119ub_early_BAP1` (2025-05-14) | same windows and same overall `Conc` as 08052025, different grouping (section 4) | 39,455 | 0 | 0 | 0.0 |
| H3K27ac adult | A | `fin_forfigures/H3K27ac_adult_BAP1` (2025-07-08) | `K27acsamples_instance.csv` (5 v 5) | 25,257 | 3,328 | 5,408 | 21.4 |
| H3K27ac adult | B | mariner `K27ac_…_ap.txt` | 5 v 5 peak files; 25,669/25,669 regions match | 25,669 | 5,077 | 6,706 | 26.1 |
| H3K27ac P12 | A | `early/K27ac_P12_08052025` (2025-08-06) | `K27acsamples_P12_08052025.csv` (4 v 4) | 29,913 | 320 | 1,445 | 4.8 |
| H3K27ac P12 | B | `early/261031_P12_K27ac_fullpeak` (2026-11-01) | peaks of the 4 v 4 lab libraries (29,278/29,282 regions); BAMs are the public-SRA realignments in `P12_K27acsamples_peaksonly.csv` | 29,282 | 1,703 | 5,013 | 17.1 |
| H3K27ac P12 | (A, superseded) | `early/H3K27ac_early_BAP1` (2025-05-14) | `P12_K27acsamples_instance.csv` (**3 v 3**; PCA shows 3 + 3) | 28,831 | 280 | 816 | 2.8 |
| H3K27me3 adult | A | `fin_forfigures/H3K27me3_adult_BAP1` (2025-07-08) | `K27me3samples_instance.csv` (4 v 4) | 17,609 | 1,373 | 1,563 | 8.9 |
| H3K27me3 adult | B | mariner `K27me3_…_ap.txt` | 4 v 4 peak files; 18,324/18,324 regions match | 18,324 | 2,293 | 4,811 | 26.3 |
| H3K27me3 P12 | A | `early/K27me3_P12_08052025_CT` (2025-08-06) | `P12_K27me3samples_instance.csv` (4 v 4) | 25,494 | 1,594 | 1,913 | 7.5 |
| H3K27me3 P12 | B | `early/261031_P12_K27me3_fullpeak` (2026-11-01) | peaks of the 4 v 4 lab libraries (25,875/25,879); public-SRA BAMs | 25,879 | 3,193 | 7,144 | 27.6 |
| H3K27me3 P12 | (A, superseded) | `early/H3K27me3_early_BAP1` (2025-05-14) | same windows and same overall `Conc` as `_CT`, different grouping (section 4) | 25,494 | 0 | 3 | 0.0 |

How the identities were established:

- **401 bp runs** ([window_sheet_identity.tsv](results/window_sheet_identity.tsv)). I rebuilt DiffBind's default consensus (peaks merged across samples, kept where ≥2 samples have a peak) from the SEACR files of each candidate sheet. With the right sheet, every one of the run's windows falls in exactly one rebuilt region and the only spare regions are the few hundred DiffBind removes (mm10 blacklist, zero counts). Example: `v2` against the 6 v 6 sheet gives 40,659 regions with one window, 0 with two or more, 708 empty; against the 4 v 4 v3 sheet only 79.7% of windows fall inside. Where two or more sheets were tested, only one gave this one-to-one pattern; where one was tested, it gave it.
- **Full-peak runs** ([consensus_identity.tsv](results/consensus_identity.tsv)). The adult H2AK119ub, H3K27ac and H3K27me3 tables reproduce **exactly** (41,392/41,392, 25,669/25,669, 18,324/18,324 regions) from the Methods rule (`rep_intersect.sh` multiinter ≥2 replicates per condition, merge, then `condition_merge.sh` union) applied to the 6 v 6, 5 v 5 and 4 v 4 sheets, **without** the 150 bp minimum. With the 150 bp filter, 44, 20 and 9 regions would drop (minimum widths in the tables: 2, 2 and 19 bp). The tables carry the BED 0-based start as DiffBind's 1-based start (one extra base on the left), the offset Astra already documented; two regions therefore start at 0. The P12 H2AK119ub full-peak table instead matches DiffBind's internal consensus (39,331/39,337), not the Methods rule (12/39,337). Region identity establishes which peak files built the consensus, not which libraries were counted: the lab's `adult_H2AK119ub_v3_fullpeak` export (note N3) is 4 v 4 counting on this same 6 v 6 consensus. The only evidence that the adult H2AK119ub table counted 6 v 6 is that it is the non-`v3` version; for H3K27ac and H3K27me3 the 5 v 5 and 4 v 4 sheets are the only candidates on disk. The counting call is not identifiable either: `summits=TRUE` (as in `ap_ml_diffbind_peaklist.R`) and `summits=FALSE` (as in `ap_ml_diffbind_peaklist_summits_false.R`, which also sets `minMembers=3`) give the same regions but, per section 3, possibly different counting units. The `_ap` summit columns and the chrM row (which `dba()` would drop with `bRemoveM=TRUE`) show a user-supplied peakset and an `ap_ml_*peaklist*` script.
- **Down counts for adult H2AK119ub.** The table has 5,097 losses among 41,392 regions; the lab export `adult_DPA/fullpeak_summits/adult_H2AK119ub_fullpeak_down.bed` has 5,095; the downloaded `K119ub_fullpeak_down.bed` has 5,086 among 41,354. The 38 rows missing from the downloaded files are 21 regions without a summit window plus contig and chrM rows (11 losses, 5 gains among them; [log](logs/text_numbers.log)). All three give 12.3%.
- **Lab exports** ([log](logs/lab_exports_match.log)). `consensus/adult_DPA/default_summits/*` are row-for-row the version A calls of `v2`, `H3K27ac_adult_BAP1` and `H3K27me3_adult_BAP1` (minus chrY and contig rows), and `P12_DPA/default_summits/*` are the August 2025 P12 runs. `…/fullpeak_summits/*` are the version B calls. There is also an `adult_H2AK119ub_v3_fullpeak` export (17,079 up, 6,317 down) whose up calls are 92% exact 6 v 6 consensus regions, i.e. 4 v 4 counts on the 6 v 6 consensus; no table for it is on EC2.
- **Summit windows.** The 401 bp windows recorded inside the five Methods-consensus full-peak tables rarely coincide with the windows of the matching 401 bp runs (0.3–3.1% exact; [summit_identity.tsv](results/summit_identity.tsv)), while the DiffBind-consensus P12 H2AK119ub full-peak table coincides at 99.9–100%. The P12 H3K27ac and H3K27me3 full-peak runs used different BAMs (public-SRA realignments) from their 401 bp runs; for the adult full-peak tables the BAMs are not recorded. I did not resolve whether the region geometry or the BAM set moves the summits; it does not affect any count above.
- **Lab consensus files.** `Epi/K27ac_consensus.bed` and `Epi/K27me3_consensus.bed` are the Methods rule with the 150 bp filter on the 5 v 5 and 4 v 4 sheets (26,055/26,055; 18,473/18,474). `Epi/K119ub_consensus.bed` is not: its mutant half is the five mutants without P56, and its control half matches no subset of the six adult control peak files (best Jaccard 0.07) nor the developmental control peaks. None of the audited H2AK119ub DiffBind tables uses it (23.5% of full-peak regions match). See note N1.

### 2. Plot fingerprints

The DiffBind default plots saved with each run match their tables exactly ([svg_fingerprints.tsv](results/svg_fingerprints.tsv)). Counts come from the SVGs; where only a PNG exists I read the plot title ("Contrast: mut vs. ctrl [N FDR<=0.050]"), which I did for six runs (`original`, `v2`, `v3`, adult H3K27me3, P12 H3K27ac `08052025` and May 2025). PC shares were read from the PNGs. Each volcano SVG draws one point per tested region plus one legend key per colour; each MA SVG draws one pink point per FDR < 0.05 region and 100 smoothScatter outliers; each PCA draws one symbol per library plus a legend key.

| Run | FDR < 0.05 sites plotted | Volcano points | MA up / down | PCA n (mut, ctrl) | PC1 / PC2 | Max −log10 FDR |
|---|---|---:|---|---|---|---:|
| adult H2AK119ub `original` | 7,203 | (PNG only) | — | 4, 4 | 77% / 7% | 18.0 |
| adult H2AK119ub `v2` | 11,700 | (PNG only) | 10,068 / 1,632 | 6, 6 | 66% / 7% | 25.7 |
| adult H2AK119ub `v3` | 7,414 | (PNG only) | 6,164 / 1,250 | 4, 4 | 74% / 7% | 16.7 |
| adult H2AK119ub full peaks | — | no plots on EC2 | — | — | — | 80.8 |
| P12 H2AK119ub `08052025` / `261008` | 6 | 39,456 (`261008`) | 6 / 0 | **no PCA (177-byte empty SVG)** | — | 1.8 |
| P12 H2AK119ub `250823` full | 2,838 | 39,337 | 2,568 / 270 | 4, 4 | 74% / 9% | 17.3 |
| adult H3K27ac `fin_forfigures` | 8,736 | 25,257 | 3,328 / 5,408 | 5, 5 | 75% / 10% | 50.6 |
| P12 H3K27ac `08052025` | 1,765 | (PNG only) | 320 / 1,445 | 4, 4 | 74% / 9% | 9.5 |
| P12 H3K27ac `261031` full | 6,716 | 29,282 | 1,703 / 5,013 | 4, 4 | 75% / 11% | 31.2 |
| P12 H3K27ac May 2025 | 1,096 | (PNG only) | — | **3, 3** | 83% / 7% | 6.4 |
| adult H3K27me3 `fin_forfigures` | 2,936 | 17,609 | 1,373 / 1,563 | 4, 4 | 75% / 9% | 20.7 |
| P12 H3K27me3 `_CT` | 3,507 | 25,494 | 1,594 / 1,913 | 4, 4 | 71% / 13% | 14.2 |
| P12 H3K27me3 `261031` full | 10,337 | 25,879 | 3,193 / 7,144 | 4, 4 | 75% / 13% | 38.9 |
| P12 H2AK119ub May 2025 (mis-grouped) | 0 | no plots saved | — | — | — | 0.1 |
| P12 H3K27me3 May 2025 (mis-grouped) | 3 | (MA PNG only) | 0 / 3 | no PCA saved | — | 1.7 |

The lab's redrawn panels print "(N peak regions)" and "X sig down (p%) / Y sig up (q%)", as in the older artwork `mariner_hi-c/figs/ai/Fig S6 - ATAC (1).png`. Its PCA panel S6A (PC1 67%, PC2 7%) is the DiffBind default plot `DPA/fin_forfigures/ATAC_adult_Bap1_all/ATAC_adult_Bap1_all_PCA_plot.png` redrawn with the x axis mirrored: same variance shares and, compared by eye, the same 12 point positions. So at least one lab PCA panel is a redrawn `contrast=1` plot (finding DR4). The values of N, X, Y and p in the submitted Figures 1B/C, 2A/B and 3A/B therefore identify the version at a glance using the table in section 1 or [panel_map.tsv](results/panel_map.tsv).

### 3. Replay of one run on the lab BAMs: settings confirmed

I reran DiffBind 3.16.0 (lab env `diffbind`, serial) on the eight P12 H2AK119ub lab BAMs and SEACR files of `P12_K119ubsamples_instance.csv` ([script](code/rerun_p12_h2aub.R), [log](logs/rerun_p12_h2aub.log), [outputs](results/rerun/)).

- **Full peaks (`dba.count(summits=TRUE)`, DiffBind consensus, `minOverlap=2`, `minMembers=2`, default `dba.analyze`)** reproduce `early/250823_Bap1_early_K119ub` exactly: 39,337/39,337 regions, identical `Conc`, `p.value` and `FDR`, `Fold` within 3.8 × 10⁻⁸ (text rounding), 2,838/2,838 calls (2,568 up, 270 down), all signs equal ([log](logs/compare_rerun_full.log)). DiffBind built 40,237 merged regions; 39,337 remained after its mm10 blacklist and count filters.
- **Normalization.** `dba.normalize(bRetrieve=TRUE)` reports `norm.method = "lib"`, `lib.method = "full"` (full library sizes 13.1–43.7 M, counted as single reads in this pass; see the 401 bp bullet), no spike-in, no background bins, `filter.value = 1`. This is DiffBind 3's default and agrees with Cole's note that DiffBind does not use spike-ins. The Methods' "non-normalized BAM files were used as input" is accurate; the analysis is library-size normalized inside DiffBind.
- **401 bp windows (`dba.count(summits=200)`, the DiffBind default).** reproduce the archived 401 bp table `early/261008_P12K119ub_originaldb` (39,456/39,456 windows, identical `Conc`, `p.value` and `FDR`, 6/6 calls, all up; `Fold` differs by up to 0.011, cause not determined) and `K119ub_P12_08052025` closely (39,384 shared windows, the same 6 calls, sign agreement 0.99992; that run named BAMs under `sorted/` that are not on EC2, so whether they are the same files is unverified) ([log](logs/compare_rerun_401.log)). Normalization is again full library size, but the library sizes are exactly half those of the full-peak pass (13,363,027 vs 26,726,054 for `ctrl1`): the `summits=TRUE` pass counts with DiffBind's built-in counter, each mate as a 125 bp read (`bam125` in the log), while the `summits=200` recount prints "Reads will be counted as Paired-end" and counts fragments. So with the **same eight libraries and the same DiffBind consensus**, the 401 bp version gives 6 calls and the full-region version 2,838. The two versions differ in width and in counting unit (fragments vs mates). An approximate check ([script](code/mate_counting_test.R), [log](logs/mate_counting_test.log)) refits DESeq2 on the raw full-region counts with DiffBind's size factors: 1,619 calls with mates counted and 1,045 with counts halved. My refit does not reproduce DiffBind's 2,838, so this is indicative only, but the counting unit is worth about 1.5-fold in calls while the versions differ about 470-fold; width dominates. Together they move the P12 H2AK119ub result by a factor of about 470, and the adult-to-P12 ratio of calls from about 2,000 (11,700 vs 6) to about 8 (21,812 vs 2,838). "Far fewer at P12" holds either way, but how much fewer depends entirely on the version.
- **PCA.** With `contrast=1`, `dba.plotPCA` uses only the 2,838 FDR < 0.05 sites (DiffBind 3.16 `pv.getPlotData`) and reproduces the lab plot (PC1 74%, PC2 9%, genotypes split on PC1). With all 39,338 consensus sites, PC1 explains 39% and PC2 25%, and genotype separates on PC2, not PC1 ([plots](results/rerun/), [all three P12 marks](results/pca_p12_marks.tsv)).

Replay outputs kept here: gzipped result tables, normalization records, PCA plots and `sessionInfo` (R 4.4.2, DiffBind 3.16.0, DESeq2 1.46.0) in [results/rerun/](results/rerun/). The counted DiffBind objects (`dbF_counted_summitsTRUE.rds`, `dbS_counted_summits200.rds`) stay in `/data2/codex/work/scratch/opus_audit/diffbind_runs/rerun_p12ub/out/`; checksums in [checksums.txt](results/rerun/checksums.txt). Rerun command: `cd <scratch>/rerun_p12ub && OMP_NUM_THREADS=1 conda run --prefix /home/ubuntu/miniconda3/envs/diffbind Rscript <this folder>/code/rerun_p12_h2aub.R P12_K119ubsamples_instance.csv out` (about 50 minutes serially on the loaded instance).

The archived `diffbind.R` (mtime 2026-10-08 21:29 UTC) now says `summits=TRUE`, yet the 401 bp `261008_P12K119ub_originaldb` output it is named after was written at 20:56 that day. Every 401 bp table was therefore written by an earlier state of the script that used the default `summits=200`; the script on disk is not the one that produced them.

### 4. Two May 2025 P12 runs grouped the libraries differently from every later run

`early/H2AK119ub_early_BAP1` (0 calls) and `early/H3K27me3_early_BAP1` (3 calls), both written 2025-05-14, have the same windows and **identical** overall `Conc` at every window as the August 2025 runs (`K119ub_P12_08052025`, 6 calls; `K27me3_P12_08052025_CT`, 3,507 calls), but different group means; their `Fold` correlates with the August `Fold` at only r = 0.48 and 0.13 ([log](logs/same_consensus_pairs.log)). Same counts, different grouping.

Using the per-library normalized counts of the matching full-peak runs, I scored all 35 ways to split the eight libraries 4 + 4 against each run's window `Fold` ([script](code/partition_from_fullpeak.py), [log](logs/label_partition.log), [H2AK119ub](results/label_partition_h2aub.tsv), [H3K27me3](results/label_partition_h3k27me3.tsv)):

| Run | Best split (called mutant vs control) | r | Genotype split r |
|---|---|---:|---:|
| H2AK119ub Aug 2025 and Oct 2026 replay | mut1–4 vs ctrl1–4 | 0.79 | 0.79 |
| H2AK119ub May 2025 | **mut1, ctrl3, mut3, mut4** vs ctrl1, ctrl2, **mut2**, ctrl4 | 0.71 (next 0.61) | 0.37 |
| H3K27me3 Aug 2025 `_CT` | mut1–4 vs ctrl1–4 | 0.95 | 0.95 |
| H3K27me3 May 2025 | **mut1, ctrl3, mut3, mut4** vs ctrl1, ctrl2, **mut2**, ctrl4 | 0.34 (next 0.30) | 0.17 |

Both May runs swapped the same pair: the second mutant of the 2023-08-15 collection (H2AK119ub `index_10`; H3K27me3 `EarlyMut2`) and the first control of the 2024-12-06 collection (H2AK119ub `index_25`; H3K27me3 `EarlyCtrl3`). The sibling genotype sweep ([genotype_chromatin.tsv](../genotype_sweep_chromatin/genotype_chromatin.tsv)) gives floxed-exon retention:

| Library | Label (August and later) | Retention | Sweep call |
|---|---|---:|---|
| H2AK119ub `index_10` (EarlyMut2) | mutant | 0.12 | deleted, consistent |
| H2AK119ub `index_25` (EarlyCtrl3) | control | 0.84 | unresolved, consistent |
| H3K27me3 `EarlyMut2` | mutant | 0 (0 core reads) | unresolved, sparse |
| H3K27me3 `EarlyCtrl3` | control | 1.95 | intact, consistent |

The May grouping therefore contradicts the deletion evidence at the two informative libraries (H2AK119ub `index_10` deleted, H3K27me3 `EarlyCtrl3` intact); the August grouping agrees with it. The H3K27me3 inference alone is weak (r 0.34 against 0.30 for the next split; counts from realigned public reads over full peaks) but repeats the H2AK119ub swap exactly.

The May 2025 P12 H3K27ac run is the third member of the same event. Its 3 v 3 sheet (`P12_K27acsamples_instance.csv`) omits exactly this pair: the 2023 second mutant (`230815index15P12mut2H3K27ac`) and the 2024 first control (`_241206_index_29_…ctrl_1_H3K27ac`). In May 2025 the lab apparently either mislabeled or set aside these two libraries in all three marks; by August 2025 all three marks were rerun 4 v 4 with labels that agree with the deletion test. Whether the pair was deliberately excluded is a question for the lab.

### 5. Text numbers against each version

| Statement (line) | Version A, 401 bp | Version B, full peaks | Verdict |
|---|---|---|---|
| "12% of regions … paradoxical reduction in H2Aub (Figure 1C)" (118) | 6 v 6 `v2`: 1,632/40,659 = **4.0%** of regions (13.9% of calls). 4 v 4 runs: 1.3%, 3.8% | 5,097/41,392 = **12.3%** (BED files 5,086/41,354 = 12.3%) | Only version B |
| "loss of H2Aub at 12% of heterochromatic loci" (60) | — | Among tested regions overlapping control H3K27me3 peaks, **2,540/8,657 = 29.3%** lose H2Aub; only 2,540/5,097 = 49.8% of losses overlap control H3K27me3 | 12% is the all-region denominator |
| "far fewer … at P12 than in the adult" (118) | 6 vs 11,700 | 2,838 vs 21,812 (7.7-fold) | Holds in every genotype-consistent pairing |
| "greater number of H3K27ac regions lost than gained at both time points, more loci affected in adult" (136) | P12 1,445 vs 320; adult 5,408 vs 3,328; 1,765 vs 8,736 calls | P12 5,013 vs 1,703; adult 6,706 vs 5,077; 6,716 vs 11,783 | Holds in every pairing |
| "H3K27me3 became more perturbed over time" (144) | P12 **3,507** calls vs adult **2,936**; % of regions 13.8 vs 16.7; max −log10 FDR 14.2 vs 20.7 | P12 **10,337** vs adult **7,104**; % of regions 40.0 vs 38.8; max −log10 FDR 38.9 vs 100.9 | Not supported by call counts; mixed on other measures. Holds by count only with the mis-grouped May 2025 P12 run (3 calls) |
| "at both ages, slightly more … down than up" (144) | P12 1,913 vs 1,594 (1.20); adult 1,563 vs 1,373 (1.14) | P12 7,144 vs 3,193 (2.24); adult 4,811 vs 2,293 (2.10) | Only version A |
| "predicted genotype effect predominated at both ages … mostly increasing H2Aub" (118) | P12 6 up / 0 down; adult 10,068 / 1,632 | P12 2,568 / 270; adult 16,715 / 5,097 | Holds |

Directions never change between versions. What changes is the size of the losses: the share of H2Aub losses triples and the H3K27me3 loss excess doubles in version B.

### 6. Methods text against the runs (Methods line 493)

- "Merged regions shorter than 150 bp were removed": not applied in the adult version B tables (44, 20 and 9 regions under 150 bp for H2AK119ub, H3K27ac and H3K27me3; minimum widths 2, 2, 19 bp). The P12 H3K27ac and H3K27me3 full-peak tables have minimum widths 202 and 208 bp and match either rule. The lab's own `Epi/K27ac_consensus.bed` and `K27me3_consensus.bed` do apply the filter but were not the inputs of the tables.
- "consensus … multiinter … union": true for five of the six version B tables. The P12 H2AK119ub full-peak table uses DiffBind's internal consensus (`ap_ml_diffbind.R`).
- "DiffBind (v. 3.14) with default parameters (summits=TRUE)": the DiffBind default is `summits=200` (re-centred 401 bp windows), which is what version A used; version B set `summits=TRUE` explicitly. The EC2 lab environment has DiffBind 3.16.0 and reproduces the P12 run exactly, so 3.14 cannot be confirmed for that run.
- "For functional annotation, each consensus region was re-counted with dba.count (summits=200)": matches the `ap_ml_*` scripts. The summit window recorded for the five Methods-consensus tables rarely coincides with the 401 bp run windows (section 1); readers should not assume the two versions' summit windows are interchangeable.
- The supplied peaks are read as 1-based starts, adding one base on the left of every region (two regions start at 0). Astra's coordinate audit already corrected downstream uses.

### 7. Notes for other units (not part of this unit's claims)

- **N1, Figure 4M universe.** The Methods-matched 4M candidate (`overlap/runs/261101_inputs_capped/prep_capped_inputs.py`, line 123) takes `Epi/K119ub_consensus.bed` as the H2AK119ub background. That file is not the tested region set: 1,917/16,710 gained, 759/5,086 lost and 2,758/19,558 invariant full-peak H2AK119ub regions have no overlap with it ([log](logs/epi_consensus_coverage.log)), and its control half comes from peak files I could not identify. Relevant to `reviews/histone_overlap`.
- **N2, ATAC S6 (W3-07).** The older lab artwork `Fig S6 - ATAC (1).png` prints 80,061 peak regions, 3,744 down (5%), 7,620 up (10%), PCA PC1 67%; the draft text says ">13,000 … out of more than 75,000 …, 12% … more accessible and 6% less so". Its MA x-axis reads "log10(H2AK119ub concentration)" for ATAC data.
- **N3, `adult_H2AK119ub_v3_fullpeak` export.** A 4 v 4 version B call set (17,079 up, 6,317 down) exists only as BED exports; its source table is not on EC2. It is not the 6 v 6 set the legend describes.

## Findings

Severity follows the audit scale (critical changes a headline claim or its direction; major changes a reported number by more than about 20% or an interpretation).

| ID | Severity | Finding | Evidence |
|---|---|---|---|
| DR1 | major | The text quotes two DiffBind versions. "12% of regions" (line 118) exists only in the full-peak version (5,097/41,392); the 6 v 6 401 bp run gives 4.0% (1,632/40,659). "Slightly more H3K27me3 down than up at both ages" (line 144) exists only in the 401 bp version (1,913 vs 1,594; 1,563 vs 1,373); full peaks give 2.2- and 2.1-fold more losses. If all panels show one version, one of the two sentences misdescribes its own figure. If 1C shows full peaks and 3A/3B show 401 bp windows, each sentence fits its panel, but the figures then use two different methods while the Methods describe one. | Sections 1, 5; [text_numbers.tsv](results/text_numbers.tsv) |
| DR2 | major | "H3K27me3 became more perturbed over time" (line 144) is not supported by call counts in either version: P12 3,507 vs adult 2,936 (401 bp), 10,337 vs 7,104 (full peaks). It holds by count only with the May 2025 P12 run (3 calls), whose grouping contradicts the genotype evidence (DR5). Other measures disagree with each other (share of regions 13.8% vs 16.7% at 401 bp, 40.0% vs 38.8% with full peaks). | Section 5 |
| DR3 | major | "loss of H2Aub at 12% of heterochromatic loci" (line 60) uses the wrong denominator. 12% is the share of all tested H2Aub regions. Among tested regions in control H3K27me3 peaks, 29.3% (2,540/8,657) lose H2Aub, and half of all losses (2,540/5,097) lie in control H3K27me3 peaks. | [log](logs/text_numbers.log) |
| DR4 | major | Every lab script draws `dba.plotPCA(dbAnalyze, contrast=1)`, which uses only the FDR < 0.05 sites. On those sites genotype must separate (PC1 66–83% in every saved plot). On all consensus regions at P12, H2AK119ub PC1 (39%) separates the two collection runs (2023 vs 2024; difference of group means over pooled SD 3.0, against 0.4 for genotype) and genotype falls to PC2 (25%; 3.9). For P12 H3K27me3 genotype stays on PC1 (47.8%; separation 4.6), and for P12 H3K27ac it is mostly on PC1 (44.5%; separation 2.3, against 1.3 for collection run). The 401 bp P12 H2AK119ub runs cannot produce a PCA at all (6 sites). The one lab PCA panel I could trace, S6A in the older ATAC artwork, is a redrawn `contrast=1` plot (section 2). If S1D, S3A and S4A were made the same way, "genotype accounting for most of the observed variability" (line 116) is true by construction, and for P12 H2Aub it is false on all regions. Adult runs could not be tested (no per-library counts or BAMs on EC2). | Section 3; [pca_p12_marks.tsv](results/pca_p12_marks.tsv); [rerun PCA plots](results/rerun/) |
| DR5 | minor | In May 2025 the same two P12 libraries (the 2023 second mutant and the 2024 first control) were swapped in the H2AK119ub run (0 calls) and the H3K27me3 run (3 calls) and left out of the 3 v 3 H3K27ac run (1,096 calls; legend 2A says 4 v 4). The swap contradicts the deletion test (H2AK119ub `index_10` retention 0.12; H3K27me3 `EarlyCtrl3` 1.95). The August 2025 and later runs, and the lab's DPA exports, use the genotype-consistent 4 v 4 grouping (6, 1,765 and 3,507 calls at 401 bp). Minor unless a panel or sentence was drawn from the May runs; DR2 is the one sentence that holds only with them. | Section 4 |
| DR6 | minor | Methods line 493 differs from the runs: no 150 bp filter in the adult full-peak tables; DiffBind's internal consensus for the P12 H2AK119ub full-peak table; "default parameters (summits=TRUE)" conflates the default (`summits=200`, version A) with the full-peak setting (version B); the two versions also count different units (fragments vs each mate as a read in the P12 replay); DiffBind 3.16.0 reproduces the archived P12 run on EC2. | Sections 3, 6 |
| DR7 | note | The adult full-peak run folders, sheets and plots are not on EC2; exact consensus reconstruction identifies the peak files (6 v 6, 5 v 5, 4 v 4), not the libraries counted or the counting mode. `diffbind.R` on disk is not the script state that wrote the 401 bp tables. Without the submitted artwork no panel can be assigned to a version. | Sections 1, 3 |
| DR8 | note | `Epi/K119ub_consensus.bed`, the H2AK119ub universe of the 4M candidate run, is not the tested region set (N1). The S6 ATAC artwork and text disagree (N2). | Section 7 |

## Proposed corrections

The first decision is which version the figures should show. The Methods describe version B (full peaks, multiinter consensus), the lab's current exports and the Hi-C paper use version B, and Zara prefers full peaks. If the panels are version B:

- **Line 118** stays: "12% of regions … reduction in H2Aub" (5,097 of 41,392 tested regions; 5,086 of 41,354 after the export filter).
- **Line 60**, replace "at 12% of heterochromatic loci" with "at 12% of H2Aub peak regions, about half of them within H3K27me3-marked heterochromatin" (2,540/5,097), or "at 29% of H2Aub peak regions that lie within H3K27me3 domains" (2,540/8,657).
- **Line 144**, replace "H3K27me3 became more perturbed over time and, at both ages, slightly more H3K27me3 peak regions were significantly downregulated than upregulated" with: "At both ages, about twice as many H3K27me3 peak regions were significantly downregulated as upregulated (P12: 7,144 vs 3,193 of 25,879; adult: 4,811 vs 2,293 of 18,324)." Drop "more perturbed over time", or support it with an explicit measure; call counts point the other way.
- **Line 116 and legends S1D, S3A, S4A.** Either redraw the PCA on all consensus regions and describe what PC1 shows (at P12 for H2Aub it is the collection run, genotype is PC2 at 25%), or state that the PCA uses only differentially bound regions and drop "genotype accounting for most of the observed variability".
- **Methods line 493.** "…kept. Merged regions shorter than 150 bp were removed" → remove the 150 bp sentence or rerun with the filter (it drops 44, 20 and 9 regions). Replace "with default parameters (summits=TRUE)" with "counting reads over full consensus regions (dba.count, summits=TRUE)", and state the counting unit (in the replayed P12 run each mate counts as a read). State that the P12 H2Aub consensus was built by DiffBind (minOverlap=2), or rerun it on the multiinter consensus. Report the DiffBind version actually used (3.16.0 reproduces the P12 run).

If the panels are version A (401 bp): line 118 becomes "4% of regions" (1,632 of 40,659; 14% of significant regions), line 60 must change accordingly, line 144 "slightly more … down" stands, "more perturbed over time" still fails (3,507 vs 2,936), and the Methods must describe the DiffBind default consensus and `summits=200` counting.

In either case: legend 1C "age 3 months" covers P51–P68 animals (Astra's earlier note); confirm the P12 panels come from the August 2025 or later runs (DR5).

## Limitations

- No figure artwork for Figures 1–3, S1, S3 or S4 exists on EC2. Astra found a likely submission PDF in lab Slack that exceeds the 10 MB reader limit; I did not access Slack. Panel-to-run assignment needs that PDF or the Illustrator files.
- Adult BAMs are not on EC2, so only the P12 H2AK119ub run was replayed. Adult full-peak identities rest on exact consensus reconstruction from the sheets' SEACR files, not on a replay; which BAMs they counted is unrecorded.
- The H3K27me3 May 2025 grouping inference uses full-peak counts from realigned public reads and has a small margin (r 0.34 vs 0.30); it is supported by repeating the H2AK119ub swap exactly.
- The P12 PCA comparison uses the per-library normalized counts the lab saved; my unweighted PCA reproduces DiffBind's plotted PC1 and PC2 shares to within 0.3 points.
- For the adult full-peak tables the counting call (`summits=TRUE` or `FALSE`), the counting unit, the libraries counted, the BAMs and the date are not recorded; exact region reconstruction identifies only the peak files.
- The heterochromatin denominator uses the lab's `Epi/K27me3_ctrl.bed` (control H3K27me3 consensus, rebuilt exactly from the 4 v 4 sheet with the 150 bp filter); excluding regions that also overlap control H3K27ac gives 29.5% (2,532/8,574); ChromHMM states were not tested.

## Open questions for the lab

- Which version do the submitted Figures 1B/C, 2A/B, 3A/B, S1D–F, S3A–C and S4A–C show? The candidate submission PDF (Slack file F0CHCUQHFUJ, 11.5 MB) or the Illustrator files would settle it with the fingerprints in section 2.
- In May 2025, why were the 2023 second mutant and the 2024 first control swapped in two marks and omitted in the third?
- Where did the control half of `Epi/K119ub_consensus.bed` come from? It matches none of the six adult control peak files.
- Where are the adult full-peak run folders (sheets, plots, normalized counts)? Which libraries and counting mode did they use? The adult BAMs are not on EC2.

## Proposed register entries (for primary Opus)

- **DR-runs (closing audit), recorded after the outcomes were seen.** Question: which DiffBind runs underlie Figures 1B/C, 2A/B, 3A/B and S1D–F, S3A–C, S4A–C, and do the text numbers come from one version? Two complete versions exist: 401 bp windows (DiffBind default consensus, `summits=200`) and full peaks (multiinter consensus without the 150 bp filter; DiffBind consensus for P12 H2AK119ub). All directional statements hold in both. "12%" (line 118) requires full peaks; "slightly more H3K27me3 down" (line 144) requires 401 bp windows; "more perturbed over time" fails on counts in both; line 60's denominator is wrong (29.3% of H2Aub regions in control H3K27me3 peaks lose H2Aub). The PCA panels, if drawn as in the lab scripts, use only FDR < 0.05 sites; on all regions the P12 H2Aub PC1 is the collection run. In May 2025 one 2023 mutant and one 2024 control were swapped (H2AK119ub, H3K27me3) or dropped (H3K27ac); later runs are genotype-consistent. The P12 H2AK119ub full-peak run replays exactly with DiffBind 3.16.0 (full-library-size normalization, mm10 blacklist, `summits=TRUE`). Status: run identities established except the panel-to-run assignment, which needs the submitted artwork. Evidence: `reviews/opus_audit/diffbind_runs/`.
