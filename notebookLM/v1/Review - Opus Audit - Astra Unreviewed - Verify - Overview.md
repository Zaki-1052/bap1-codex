# Review - Opus Audit - Astra Unreviewed - Verify - Overview

Source file: research/reviews/opus_audit/astra_unreviewed/verify/README.md
# Adversarial verification of the `astra_unreviewed` audit

Verifier delegate of primary Opus. Run on 2026-12-19, 20:10–20:25 UTC. Every script, command and log is in [code/](code/) and [logs/](logs/), and the tables are in [results/](results/). The advisor tool was rate-limited at the first call, so this verification had no outside review.

## Bottom line

- **The auditor's arithmetic holds.** I recomputed 14 headline numbers by routes that differ from the auditor's, and every one reproduces. Some go back to integer counts on all autosomes; others use different weight sources or my own population rebuild.
- **The auditor reported no critical, major or minor findings, and I add none.** No claim in the seven studies changes.
- **Two of the auditor's notes need correcting:**
  - **F2 is refuted.** It rests on a genotype dispute that Opus withdrew at 19:58 UTC, before the audit README was written at 20:09 UTC.
  - **F6 overstates selection bias.** The auditor's 1.6-point gap mixes selection bias with a batch difference. A mirror design attributes about 0.6–0.9 points to selection and about 0.7–1.0 to batch.

## 1. Verdicts on the auditor's findings

All nine findings are notes, so step (1) of the task, which covers critical, major and minor findings only, had nothing to refute. I tested each note anyway.

| ID | Verdict | Why |
|---|---|---|
| F1 (four_dna +1.12, no batch split) | confirmed | Integer counts on **all** autosomes give the four pools b1 F +1.127, b1 M +0.936, b2 F +1.194, b2 M +1.216, mean +1.118 [0.781, 1.456]. The original weights give +1.024 [0.702, 1.347]. The 4,752 window means match the study to 3.2 × 10⁻⁹. Addition: the concordant H contrast was first seen at 01:32 UTC as +1.02 with original weights ([hypotheses.md](../../../../memory/hypotheses.md), "Four marks and position within genes"). The +1.12 is a DNA-balanced re-estimate on the same pools, not a test on new data. The four_dna README says the follow-up came after those results. |
| F2 (RING1B flags depend on disputed 260810 mutants) | **refuted** (premise withdrawn) | That `flag_ring` uses only the 260810 index 1–6 libraries is correct: `acquisition/reach.py::mark_increase` requires `ring_pool ≥ 10 & ring_d > 0.5`, and the separate 260430 preparation enters only the `repeat` sensitivity. But [settle_ctrl3](../../settle_ctrl3/README.md) withdrew the deletion call at 19:58 UTC: "These data cannot determine the Bap1 genotype of any RING1B library. The chromatin pattern supports the mutant labels, and Cole's record stands." [pi_notes](../../../../memory/pi_notes.md) records the same at 19:59. The audit README was written at 20:09 UTC and still cites the withdrawn result. Nothing about these flags is open. |
| F3 (inside_genes gene counts weighting unstated) | confirmed | The study's own `primary_per_gene.tsv.gz` gives exactly 794/558 (share), 658/694 (T), 604/748 (M) and 746/606 (H). The README says only "after combining overlapping assignments for each gene" and does not name the weighting. |
| F4 (perturbation_rna population for 249/455 unstated) | confirmed | The 7,750-gene joint table gives 160 adult genes with Brd4 LFC ≤ −0.585, of which 99 are Bap1-negative. The study's direction table (`full_exon_bap1_directions.tsv`, panel brd4) gives 455 and 249. The 455 therefore comes from a different, larger population, and CORE_BRD4.md line 38 says only "expressed genes". I did not rebuild the 11,361-gene population. |
| F5 ("replication" means reprocessing) | confirmed | Matching lines in CORE_BRD4.md: "independent control-split replication" links to 24 rotations of the same controls, and "Matched raw/pooled replication" links to reprocessing of the same libraries. |
| F6 (held-out batch avoids about 1.6 points of selection bias) | **partly confirmed** | The numbers reproduce from integer counts on the 541 tiles: held-out batch 2 −7.42, selecting batch 1 −9.06, all four pairs −8.24. I also confirmed that `gain11` is exactly `screen11 ≥ 20` (adult batch-1 controls minus P12 suffix-1 controls, max difference 6.9 × 10⁻⁶) and that `total_adult11` is the batch-2 effect (max difference 7.4 × 10⁻⁶). The **attribution** to selection is overstated. In the mirror split 22, the selecting batch is 2 and the held-out batch is 1, and the gap nearly vanishes or reverses (see §3). |
| F7 (asymmetry baseline imbalance at bands of 2 kb or more) | confirmed | The README itself reports the 8.01-point imbalance at 2–5 kb and the unbalanced +0.27/+0.89. The study's `oriented.tsv.gz` (ub_A, all, top fifth) matches the auditor's per-batch oriented values at bands 3–5. The auditor selects one centre fewer per band, which is a rounding difference. I did not independently recompute the imbalances at 5–12.5 and 12.5–50 kb (11.0 and 6.1). |
| F8 (cerebellar scores table holds oriented differences) | not tested | This is documentation of the auditor's own units error. It does not touch any study claim. |
| F9 (−0.126 uses held-out libraries) | confirmed | Details in §2. |

## 2. Independent recomputations

| Claim | Study value | My value | Route |
|---|---|---|---|
| four_dna concordant adult 5hmCG | +1.12 [0.78, 1.46] | **+1.118 [0.781, 1.456]** | 4,752 windows rebuilt from integer evoC counts on all 19 autosomes ([v_four_dna_L2_all.py](code/v_four_dna_L2_all.py)). The auditor's L2 covered chr18–19 only. Saved weights, delete-one-autosome jackknife. |
| four_dna concordant adult total; P12 5hmCG | +1.19 [0.37, 2.01]; +0.05 | +1.189 [0.372, 2.006]; +0.050 [−0.038, 0.138] | same |
| four-group RNA: adult held, P11/P12, difference | −0.225, −0.099, **−0.126** | −0.22509, −0.09878, **−0.12632** | Weights taken from `polycomb/results/methyl_keys_genes.tsv`; these equal four_dna's `genes_original_weights` within 1 × 10⁻¹⁶. Own least-squares design; also checked as the plain mean of pair differences ([v_four_rna.py](code/v_four_rna.py)). |
| RNA selection/outcome disjoint | claimed | **confirmed** | `methyl_disjoint.py` uses `vals[:,[0,1,3]]` with `LIBS = Ctrl1..7, Mut1..7`, so gene_control uses Ctrl1, Ctrl2 and Ctrl4. `window_rna_test.HELD = [2,4,5,6,9,11,12,13]` is Ctrl/Mut 3, 5, 6 and 7. The overlap is empty. For `program == 'genes'`, `specification()` returns `SIMPLE`, and gene_control is the only RNA term in that list; the held-RNA terms enter only the `follow` checks. |
| local_rna 541 tiles; 308 zero core; 170 zero across ±2 kb | 541, 308, 170 | 541, 308, 170 | Population rebuilt from `windows.parquet` flags plus my own GENCODE vM25 gene-record overlap within ±2 kb of the **tile centre**. The ±2 kb-of-edges reading gives 536. Zero RNA counted from the 14 archived per-library arrays ([v_local_rna.py](code/v_local_rna.py)). |
| local_rna DNA effect at the 170; contributions | −7.00 [−9.22, −4.78]; 29.7% [19.3, 40.0]; zero core 53.4% [43.2, 63.7] | −7.001 [−9.220, −4.781]; 29.66% [19.35, 39.96]; 53.44% [43.21, 63.68] | Jackknife over 19 autosomes |
| local_rna `total_adult11` from integer counts | — | Max difference 7.4 × 10⁻⁶ across all 131,550 tiles | My own tile means ([tile_T_L2.tsv.gz](results/tile_T_L2.tsv.gz)) |
| nsd_check KR − Ac | −1.36 [−2.08, −0.63] (2,649 / 6,341) | −1.357 [−2.081, −0.634] (2,649 / 6,341); normal gain 74,104/83,834, −1.624 | L1 from `nsd_check/results/windows.parquet` ([v_small_checks.py](code/v_small_checks.py)) |
| inside_genes 5hmCG share (high − low H3K36me2 block) | +0.180 [0.089, 0.271] | +0.1799 [0.0889, 0.2708]; total −0.0422; 5hmCG +0.0821 | Different route: the study's per-gene table weighted by gene weight ([v_inside_genes_pergene.py](code/v_inside_genes_pergene.py)) |

## 3. F6: selection or batch?

Tiles selected on batch-1 controls (split 11) show a more negative effect in batch 1 than in held-out batch 2. If that were only selection (regression to the mean), selecting on batch-2 controls (split 22) should give the mirror image: batch 2 more negative than batch 1. It does not. [Table](results/selection_vs_batch.tsv) · [code](code/v_selection_vs_batch.py).

| Population | Split 11: selecting batch 1 − held batch 2 | Split 22: selecting batch 2 − held batch 1 | Implied selection component | Implied batch 1 − batch 2 |
|---|---:|---:|---:|---:|
| All normal-gain tiles (83,834 / 81,542) | −1.56 | −0.16 | −0.86 | −0.70 |
| Distal, outside RING1B tests, dual mark (1,517 / 1,466) | −1.62 | +0.42 | −0.60 | −1.02 |
| Normal-loss tiles | +0.93 | +1.30 | +1.11 | −0.18 |

Under a simple additive decomposition, the selection component is half the sum of the two gaps, and the batch component is half their difference. This assumes similar selection bias in both splits; the populations overlap but are not identical. For gain tiles, roughly half of the auditor's 1.6-point gap is selection. The rest is a real between-batch difference: batch 1, whose animals are not shared with H3K36, shows larger deficits. The held-out design remains correct, and the local_rna numbers are unaffected.

**Proposed F6 wording:** "The held-out batch avoids a selection bias of roughly 0.6–0.9 points. The remaining 0.7–1.0 of the 1.6-point gap between batches is a batch difference that appears in both selection directions."

## 4. Other checks

- **Selection and outcome sets are disjoint in the study files:**
  - asymmetry: [splits.tsv](../../../../investigations/asymmetry/results/splits.tsv) assigns each mark's libraries to A or B without overlap;
  - local_rna: `gain11` uses batch-1 and suffix-1 controls only (the batch-2/suffix-2 screen agrees with `gain11` for just 72.5% of tiles);
  - four_dna: DNA weights for train t are evaluated only in the other batch.

  This confirms the auditor's §2 table.
- **No study presents the shared adult pools as biological replication.** I found nothing to add to F1 and F5.

## 5. Proposed corrections to the audit README

1. **Withdraw F2** as an open dependency. State that the flags use the 260810 pairs that Cole endorsed and that the genotype dispute was withdrawn at 19:58 UTC ([settle_ctrl3](../../settle_ctrl3/README.md)). `ring1b_propagation` does not need to recompute these populations for genotype reasons.
2. **Reword F6** as in §3.
3. **Optional addition to F1:** the concordant H contrast was first observed at 01:32 UTC (+1.02, original weights). The +1.12 re-estimates it with DNA balancing on the same pools; it is not a new test.

## 6. Limitations

- These checks reuse the study's saved weights (maximum-entropy, nomination and assignment) and the study's chromatin flags (`flag_k4`, `flag_ring`, `distal`, `ring_tested`). No weight was refitted.
- Zero RNA was taken from the archived tile arrays, not from the BAMs. The auditor's BAM check covers 30 + 30 tiles.
- The cerebellar_dnmt, asymmetry split correlations and perturbation correlation numbers were not recomputed here. The auditor's L2 for −34.60 stands unverified by me.
- The first [v_local_rna.py](code/v_local_rna.py) run computed its batch split on the 536 edge-defined tiles; the log keeps that run. [v_local_rna_split541.py](code/v_local_rna_split541.py) recomputes it on the 541 centre-defined tiles.
- The F6 decomposition assumes symmetric selection bias across splits 11 and 22.
