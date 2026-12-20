# Review - Opus Audit - Crossmark Diffbind - Verify - Overview

Source file: research/reviews/opus_audit/crossmark_diffbind/verify/README.md
# Verification of unit `crossmark_diffbind` (BAP1 manuscript 4C/S7A–B, 4H/S7C–D, S6G, S6I)

An adversarial verifier, a delegate of primary Opus, wrote this file between 20:44 and 21:02 UTC on December 19, 2026. I edited nothing outside this folder and `work/scratch/opus_audit/crossmark_diffbind_verify/`. I did not reuse the auditor's counts, bins or analysis code. The only file of theirs I used is the exported DiffBind/GreyListChIP mm10 blacklist BED, a data file used to mask the reference classes. Every check came after both the lab's and the auditor's outcomes had been seen.

## Verdicts in brief

| ID | Auditor severity | Verdict | One line |
|---|---|---|---|
| CM1 | major | **confirmed** | My own recount and DESeq2 refit reproduce the collapse. 4H depth-scale 783 / 40 becomes 73–98 up without date and 374–380 up with date, against local-flank or remote references. The median per-peak change falls from +0.26 to +0.03–0.05. What is confirmed is that the gain is not specific beyond bulk chromatin; the excess is about +0.1 log2 in share. Calling the depth-scale gain a "transfer" is the auditor's interpretation. The excess comes mainly from the 2025-04-01 pair (+0.21 over flank). It is +0.05 at 2024-01-03, where no class shifts on depth, and −0.02 at 2024-08-12. |
| CM2 | minor | **partly confirmed** | The direction stands under every reference I tried. Against closure and remote (≥ 50 kb) references it holds at about 13–18 up per down. The auditor's floor of "≥5 up per down" and "814 / 148 lower bound" do not hold as floors. The H3K27me3 gain is regional: peaks +0.69, 5–20 kb flanks +0.71, ≥ 50 kb +0.22 log2 share. Against the 5–20 kb neighbourhood, which is not a neutral reference because it carries the phenotype, the calls are 646 / 192 and 718 / 271 with date, with median −0.05. That is a peak-specificity result. The supporting statement that the two marks come from "different animals" is probably wrong for 3 of 5 H3K27ac and 3 of 4 H3K27me3 pairs. |
| CM3 | minor | **confirmed** | The lab table gives Fold > 0 in 58.36%, median `Conc_mut − Conc_ctrl` +0.0566, and 1,292 / 6,086 vs 65 / 10,161 at H3K27ac-loss vs unchanged peaks. The manuscript sentence generalizes from calls to "reduces accessibility within active enhancers". |
| CM4 | minor | **partly confirmed** (suggest note) | The numbers are exact: Fold > 0 43.54%, median dConc −0.0695, 1,065 / 43 calls. But the manuscript sentence is already scoped: "differential analysis … showed an overall increase". The issue is the word "overall", not a misreport. |
| CM5 | minor | **confirmed** | The DiffBind 3.16 source shows `dba.plotPCA(contrast=)` plots only FDR ≤ `th` sites. Lab PNGs show PC1 81% / 73%; my significant-sites PCA gives 80.5% / 73.1%. On all sites, S7C genotype is PC2 (11.3%, perfect split) and PC1 (49.8%) has date R² 0.79. On all sites genotype still separates samples (S7A on PC1, S7C on PC2), so the text claim survives, but not by the variance the panels display. |

The notes CM6–CM8 were not re-tested, except CM7: the median Fold − dConc is −0.2726 and −0.1501, with 0 sign disagreements among significant rows.

## Inputs

- Lab tables: `/data2/rs_256/workdir/DPA/in_K27ac/*/` and `in_K27me3/*/` `*_diffbind_results.txt`. Control peak BEDs: `/data2/rs_256/workdir/DPA/consensus_peaksets/220310index25H3K27acLatePeakRegions_subtracted.bed` and `220310index29H3K27me3LatePeakRegions_subtracted.bed`.
- Fragments:
  - H3K27ac (10): `/data2/codex/work/retained/fragments/SRR37101552–562.parquet` (no 560).
  - H3K27me3 (8): `/data2/codex/work/retained/polycomb/fragments/SRR3710154[3-8],550,551.parquet`.
  - Library identities and dates come from `research/investigations/fragments/results/public_metadata.tsv`.
- Software: DiffBind 3.16.0, DESeq2 and R from `/home/ubuntu/miniconda3/envs/R_env` (unmodified). Python 3.12 from `work/environments/astra`.

## What I did

1. **Lab tables, recomputed directly** ([code/lab_tables_check.py](code/lab_tables_check.py), [log](logs/lab_tables_check.log)).
   - Up/down calls at FDR ≤ 0.05; FDR < 0.05 gives the same counts.
   - Fold and dConc distributions.
   - Co-location of 4C and S6G calls with the lab's H3K27ac-in-H3K27ac classes.
2. **Independent fragment recount** ([code/recount.py](code/recount.py), [log](logs/recount.log)).
   - Per-peak counts: a fragment counts when its outer span overlaps the lab-table interval `[start−1, end)` by at least 1 bp. Counting used sorted-array search.
   - Class counts by fragment midpoint on a 100 bp grid:
     - own and other-mark peaks;
     - local flanks 5–20 kb outside each peak of a set, excluding ±5 kb around any peak of either set and the blacklist;
     - remote chromatin ≥ 50 kb from any peak, not blacklisted.
   - The classes are defined independently of the auditor's 15 kb quiet mask.
   - Two variants: all fragments (q0) and minimum mate MAPQ ≥ 15 (q15).
3. **Class shares and excess** ([code/shares.py](code/shares.py), [log](logs/shares.log), [results/class_shares_verify.tsv](results/class_shares_verify.tsv), [results/excess_by_date_verify.tsv](results/excess_by_date_verify.tsv)). For each class, log2(mutant share / control share) within each collection date, then the mean over dates.
4. **DESeq2 refit with four references** ([code/deseq_refs.R](code/deseq_refs.R), [log](logs/deseq_refs_indepfilter.log), [results/deseq_refs_verify_indepfilter.tsv](results/deseq_refs_verify_indepfilter.tsv)).
   - Fitting follows DiffBind's defaults: `fitType = "local"`, Wald test, and `results()` with independent filtering. I confirmed independent filtering in DiffBind's `pv.DESeq2` ([log](logs/diffbind_results_calls.log)).
   - Size factors are proportional to one of four references:
     - depth;
     - closure: fragments outside the mark's own peak set;
     - local flank;
     - remote.
   - An earlier run without independent filtering ([results/deseq_refs_verify.tsv](results/deseq_refs_verify.tsv)) gave proportionally the same collapse at lower absolute numbers. That run is kept for the record.
5. **PCA** ([code/pca_check.py](code/pca_check.py), [results/pca_verify.tsv](results/pca_verify.tsv)).
   - DiffBind's code path was dumped: [dba.plotPCA](logs/dba_plotPCA_source.log), [pv.getPlotData](logs/pv_getPlotData_source.log) and [pv.pcmask](logs/pv_pcmask_source.log). It runs `prcomp` on log2 normalized scores.
   - The lab PNGs were read directly.
   - A full grep of `/data2/rs_256/workdir/DPA/*.R` covered `diffbind.R`, `diffbind_html.R` (via `save_plot`), `diffbind_summits_false.R`, `diffbind_peaklist_summits_false.R` and the three `ap_ml_*` scripts. Each writes `*_PCA_plot.png` with `dba.plotPCA(dbAnalyze, contrast = 1)`.
   - The exception is `diffbind_plotunsig.R`, which plots all sites (`DBA_CONDITION`, no contrast) to `DiffBind_PCA.pdf`. No such PDF exists in the cross-mark folders.
   - The lab PNG titles read "PCA: ID", and their PC1 values match the significant-sites PCA.
   - The generating script is missing, so the call in the Aug 2025 run is inferred, not read.
6. **Bivalent-overlap check for 4H** ([code/overlap_subset.py](code/overlap_subset.py), [results/overlap_subset_verify.tsv](results/overlap_subset_verify.tsv)).

## Results

### Reproduction of the lab tables from my own counts (DESeq2, depth, independent filtering, q15, autosomes)

| Panel | Lab | Mine | Lab calls recovered | Sign flips among lab-significant rows |
|---|---|---|---|---|
| 4H | 763 / 40 | 783 / 40 | 748 / 763 up, 40 / 40 down | 0 |
| 4C | 1,599 / 70 | 1,602 / 68 | 1,573 / 1,599 up, 68 / 70 down | 0 |

Correlation of my depth-scale log2 ratio with the lab dConc: 0.996 for 4H and 0.973 for 4C.

### CM1: H3K27ac in control H3K27me3 peaks (4H)

Class shares of H3K27ac libraries, q15, log2(mutant / control) by date (2024-01-03; 2024-08-12; 2025-04-01) and their mean:

| Class | Mean | Per date | Auditor |
|---|---|---|---|
| Own (H3K27ac) peaks | −0.199 | +0.018; −0.403; −0.212 | −0.20 (+0.02, −0.40, −0.21) |
| H3K27me3 peaks | +0.278 | −0.019; +0.330; +0.524 | +0.28 (−0.02, +0.33, +0.52) |
| Local flank of H3K27me3 peaks | +0.198 | −0.066; +0.348; +0.311 | (quiet) +0.19 |
| Remote (≥ 50 kb) | +0.174 | −0.125; +0.357; +0.289 | |
| Outside own peaks (closure) | +0.131 (pooled log2(0.6139 / 0.5472) = +0.166) | | 0.453 → 0.387, +0.165 |

- **Excess of the H3K27me3-peak share over references (mean over dates):** +0.080 over the flank, +0.105 over remote, +0.147 over closure.
- **Per date, over the flank:**
  - 2024-01-03: +0.047.
  - 2024-08-12: −0.018. This pair has the largest depth-scale shift, and its excess is zero.
  - 2025-04-01: +0.213.
- **Not a bivalent artifact.** Only 259 of 15,125 H3K27me3 peaks lie within 1 kb of an H3K27ac peak. The remaining 14,866 rise +0.298 in share, about as much as all peaks (+0.278).
- **Signal-to-background argument.** In controls, H3K27ac density in H3K27me3 peaks is 3.7× the remote density (450 vs 122 fragments per Mb per million). If mutant libraries simply had lower enrichment, the partly enriched H3K27me3 peaks would rise *less* than remote chromatin. On average they rise slightly *more*, by about 0.1 log2. Most of that comes from the single 2025-04-01 pair (+0.21 over flank, +0.24 over remote), so it is not established as reproducible across date pairs.
- **Within-genotype covariation test: inconclusive.** I asked whether H3K27me3-peak share tracks outside-own share among controls. The five controls span a narrow range (outside-own share 0.53–0.56), and collection date dominates the variation. The control slope (−0.06) is therefore uninformative, and the mutant residual from that line (+0.35) only restates the raw shift ([logs/shares.log](logs/shares.log)). The per-date excess table above is the usable form of this check.

DESeq2 calls on my counts, q15, up / down (median per-peak log2 ratio):

| Reference | ~genotype | ~date + genotype | Median |
|---|---|---|---|
| Depth (DiffBind) | 783 / 40 | 1,096 / 47 | +0.261 (77.5% > 0) |
| Closure (outside own peaks) | 282 / 43 | 541 / 64 | +0.100 |
| Local flank | 98 / 22 | 374 / 79 | +0.031 |
| Remote | 73 / 18 | 380 / 73 | +0.051 |
| *Auditor: quiet / bin TMM* | *117 / 30, 73 / 18* | *384 / 77, 400 / 66* | *+0.04 to +0.08* |

**Verdict: confirmed.** Against bulk references, increases fall by 87–91% without a date term and by about 65% with it. Increases still outnumber decreases, 3–5 : 1. The mask-free closure reference is a third view; it also removes about two thirds of the depth-scale calls. The "overall increase" and "euchromatinized" reading rests on the depth scale. What the data show is a gain not specific beyond bulk chromatin. Whether the bulk rise is background or a real pervasive gain is not identifiable without a per-nucleus reference.

### CM2: H3K27me3 in control H3K27ac peaks (4C)

- **Shares.** H3K27me3 own peaks −0.252 (per date −0.285, −0.274, −0.198); H3K27ac peaks +0.692 (+0.574, +0.938, +0.564); remote +0.224. These match the auditor's −0.25, +0.69 and +0.22.
- **The H3K27me3 gain is a gradient:** H3K27ac peaks +0.692, local flank +0.707, remote chromatin +0.224. The flank lies 5–20 kb out and excludes ±5 kb around any peak.
  - The flank therefore carries the phenotype and is not a neutral reference.
  - The flanks may also contain active elements missed by the single-library 2022 peak calls.
- **The bulk offset is not peak-proximity contamination.** My ≥ 50 kb remote class gives +0.224, matching the auditor's quiet mask (+0.22) rather than their genome-wide bin TMM (+0.07).

DESeq2 calls on my counts, q15:

| Reference | ~genotype | ~date + genotype | Median |
|---|---|---|---|
| Depth | 1,602 / 68 | 1,651 / 77 | +0.534 |
| Closure | 1,344 / 75 | 1,386 / 92 | +0.425 |
| Remote | 1,185 / 80 | 1,288 / 102 | +0.355 |
| **Local flank** | **646 / 192 (3.4:1)** | **718 / 271 (2.65:1)** | **−0.049 (47% > 0)** |

**Verdict: partly confirmed.**
- **What holds.** The direction stands in every reference: about 13–18 up per down under closure and remote.
- **The ≥5:1 floor and 814 / 148 lower bound do not hold.** These numbers are correct for the auditor's arms but are not floors. A local-neighbourhood reference gives fewer increases and a ratio near 3:1. Like the auditor's in-peak TMM arm, this is a peak-versus-neighbourhood specificity test, not a bulk reference.
- **The median peak does not exceed its own neighbourhood.** The gain is a regional rise of H3K27me3 around active elements. That still supports the manuscript's "euchromatin gains H3K27me3", but not a peak-specific reading.
- **Co-location numbers.** Recomputed exactly from the lab tables: 1,143 / 6,043 (18.91%), 449 / 10,075 (4.46%), 7 / 1,699 (0.41%).
- **The "different animals" statement should be removed.** The auditor's §5 says "the two marks come from different animals". The evidence points the other way:

  | Date | Pairs | Evidence of shared animals |
  |---|---|---|
  | 2024-01-03 | 1 pair per mark | Identical birth and collection dates, age and sex; lab file names `P68_ctrl_1` / `P68_mut_1` for both marks |
  | 2025-04-01 | 2 pairs per mark | Same controls (P61, born 2025-01-30); lab names `P60_ctrl3/ctrl4/mut3/mut4` for both marks. The public metadata disagree for the mutants (H3K27ac P60, born 01-31; H3K27me3 P61, born 01-30). |

  So 3 of 5 H3K27ac pairs and 3 of 4 H3K27me3 pairs probably share animals or nuclei preparations. The co-location still excludes shared library normalization, but not shared animal-level biology or same-day processing.

### CM3 and CM4: ATAC (S6G, S6I), from the lab tables

| Table | Rows | Fold > 0 | Median dConc | Calls up / down |
|---|---|---|---|---|
| ATAC in H3K27ac peaks | 18,287 | 58.36% | +0.0566 | 634 / 1,376 (autosomes 619 / 1,358) |
| ATAC in H3K27me3 peaks | 15,534 | 43.54% | −0.0695 | 1,065 / 43 (autosomes 1,036 / 37) |

- **ATAC decreases by H3K27ac class:** 1,292 / 6,086 (21.2%) at H3K27ac-loss peaks, 65 / 10,161 (0.64%) at unchanged peaks, 1 / 1,709 at gaining peaks, all on autosomes.
- **S6G sentence** (bap1-paper.md line 160): "Quantification of the ATAC-seq signal … showed a predominant decrease, indicating that Bap1 loss reduces accessibility within active enhancers". It is not scoped to calls, so CM3 stands as minor.
- **S6I sentence:** "differential analysis of ATAC-seq data within H3K27me3 peak regions showed an overall increase". It is scoped to the differential analysis, and 1,065 vs 43 is an accurate description of that analysis. CM4 is a wording nuance. I suggest severity **note**.

### CM5: PCA

My PCA uses log2 depth-normalized counts, floored at 1, centred `prcomp`, as in DiffBind.

| Panel | Sites | PC1 % | Genotype on | Date R² on PC1 | Lab PNG |
|---|---|---|---|---|---|
| 4H / S7C | all (15,125) | 49.8 | PC2 (11.3%, perfect split; PC1 \|r\| 0.24) | 0.787 | |
| 4H / S7C | lab FDR ≤ 0.05 (803) | 73.1 | PC1 (\|r\| 0.97) | 0.03 | 73% |
| 4C / S7A | all (17,817) | 34.6 | PC1 (\|r\| 0.91, perfect split) | 0.04 | |
| 4C / S7A | lab FDR ≤ 0.05 (1,669) | 80.5 | PC1 (\|r\| 1.00) | 0.00 | 81% |

**Verdict: confirmed**, with one clarification. The genotype separation shown at 73–81% of variance comes from selecting significant sites. All-site PCA still separates samples by genotype, so "PCA separated samples by genotype" is true but not shown independently by these panels. The auditor's all-site 4C PC1 of 30.8% is slightly below my 34.6%; that is a counting or normalization detail.

## Limitations

- **Input listing.** Contrary to the auditor's Inputs table, `work/retained/opus/fragments_me3_adult/` does contain `SRR37101551.parquet` (LateCtrl1). I used the polycomb copies, as the auditor did.

- **Fragment overlap rule and midpoint classes.** My recount uses whole-fragment overlap for the per-peak counts and midpoint assignment for the classes. Neither is DiffBind's `summarizeOverlaps` on reads. Library size is the count of autosomal parquet fragments.
- **chrX is excluded.**
- **No reference is per nucleus.** The local-flank and remote references are assumptions, like depth.
- **CM2's regional statement depends on the flank definition** (5–20 kb, excluding ±5 kb around any peak). I tried only that one flank geometry.
- **Shared-animal inference.** It rests on metadata and lab file names. The mutant age and birth-date mismatch at 2025-04-01 leaves it probable rather than certain.

## Proposed corrections for primary Opus

- **CM1.** Keep the finding as major. Replace "median +0.04 to +0.08" by "+0.03 to +0.08 by reference". Add that the small bulk-referenced excess (about +0.1 log2 in share) comes mainly from the 2025-04-01 pair (+0.21 over flank). It is +0.05 at 2024-01-03 and −0.02 at 2024-08-12. Describe it as "not specific beyond bulk chromatin"; treat "transfer" as an interpretation. Add that it is not driven by the 259 bivalent-overlap peaks.
- **CM2.** Remove "≥5 up per down in every fit" and "814 / 148 as a lower bound". Add that the direction holds at about 13–18 up per down under closure and remote references. Add that the H3K27me3 gain is regional: peaks +0.69, 5–20 kb flanks +0.71, ≥ 50 kb +0.22 log2 share. Against the (non-neutral) 5–20 kb neighbourhood the calls are 646 / 192 and 718 / 271 with date, median −0.05, so there is no peak-specific excess. Replace "different animals" by "different libraries; probably shared animals for three date pairs".
- **CM4.** Downgrade to note, because the manuscript sentence is scoped to "differential analysis".
- **CM5.** Keep. Add that all-site PCA still separates genotypes (S7A on PC1, S7C on PC2), so the text claim is true. Only the displayed variance is produced by the site selection.

## Files

- `code/`: `lab_tables_check.py`, `recount.py`, `shares.py`, `deseq_refs.R` (third argument `indepfilter`), `pca_check.py`, `overlap_subset.py`, `find_results_calls.R`.
- `logs/`: one log per step. The DiffBind source dumps are `dba_plotPCA_source.log`, `pv_getPlotData_source.log`, `pv_pcmask_source.log`, `plotPCA_source.log` and `diffbind_results_calls.log`.
- `results/`:
  - `lab_table_summary_verify.tsv`
  - `colocalization_verify.tsv`
  - `class_shares_verify.tsv`
  - `excess_by_date_verify.tsv`
  - `class_counts_verify.tsv`
  - `deseq_refs_verify{,_indepfilter}.tsv`
  - `pca_verify.tsv`
  - `overlap_subset_verify.tsv`
- Scratch (reproducible): `/data2/codex/work/scratch/opus_audit/crossmark_diffbind_verify/`, holding `class_counts.tsv`, `peakcounts_{4H,4C}_{q0,q15}.tsv.gz`, `libraries.tsv` and `territory_bp.json`.
- Rerun: [run.sh](run.sh).
