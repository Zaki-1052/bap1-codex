# Review - Opus Audit - Meth Result5 - Overview

Source file: research/reviews/opus_audit/meth_result5/README.md
# Methylation Result 5: secondary panels (audit unit W3-05, meth_result5)

**Delegate of primary Opus. Read-only on lab data and on other audits.** Written 2026-12-19 19:36–20:10 UTC. Advice from the advisor tool was **unavailable** (rate-limited on the first call); no outside review of these checks has been done.

## Bottom line

| # | Claim (Methylation-Paper.md, Result 5) | Verdict | Severity |
|---|---|---|---|
| 1 | Asymmetric direction bar: 5mC mostly up, 5hmC mostly down (§03b) | **Direction survives** the full distribution, all four sex × batch pairs and edgeR. The plotted percentages are shares of significant genes. | minor |
| 2 | Effect-size plot and 5mC/5hmC quadrant (§07, §05) | **Magnitudes and prevalence are selection-conditional.** The "net mean" of +1.72 / −1.66 pp is the mean over significant genes only. Over all tested genes it is +0.84 / −0.98 pp. "78.7% coordinated" applies to co-significant genes; across all tested genes 51.9% fall in that quadrant. About half of the 5mC/5hmC anticorrelation also appears in within-genotype null contrasts. | major (numbers and interpretation) |
| 3 | "Active promoters are increasingly methylated while repressed promoters are losing methylation" (§10, §30) | **Direction survives, but the unit is mislabelled.** §10 classifies whole gene bodies. 20,181 of 20,969 gene intervals contain a TSS, so the "≤2 kb from TSS" rule is almost always met. 93% and 94% are shares among significant DMRs. With all tested units as denominator: gene bodies 71.4% significant gain vs 50.0% significant loss. Actual 1 kb promoters: 8.7% vs 13.7%, mean +1.22 vs −2.48 pp, the same sign in 4/4 pairs. | major (unit and numbers) |
| 4 | "Heatmap shows that MeCP2 down sites are specific to polycomb targets" (§63, §30 logic) | **Not specific. Enriched about 2–4-fold.** §63 clustered only significant peaks, with no comparator. Against all 193,764 below-threshold peaks, 23.4% of Down peaks are in Polycomb-like states vs 8.9% of the comparator: OR 3.13, 1.91 after stratifying by peak strength. 76.6% of Down peaks lie outside Polycomb states, and only 1.6% of Polycomb-state peaks are Down. Gene-level §30 logic on the corrected handoff gives OR 3.87 (nearest peak) and 3.20 (any loss), attenuating to 2.72 and 1.39 after stratifying by number of assigned peaks. | major (interpretation) |
| 5 | §70 colour-by-significance scatters | The single Spearman ρ pools the 5mC and 5hmC changes, which move in opposite directions, and drops "Neither" genes. The pooled ρ = 0.044 (Active) mixes +0.170 (5mC) and −0.072 (5hmC). | minor |

![summary](results/meth_result5_summary.png)

[PDF](results/meth_result5_summary.pdf). A: gene-body change for all tested genes vs q<0.05 genes. B: significant 5mC calls as a percentage of all tested units, gene body vs actual promoter. C: MeCP2-GST Down and Up rates across deciles of control H3K27me3 signal at all 202,650 tested peaks.

## Inputs

- run-5 CG DMR BEDs (modality binomial GLM, sex + batch) for gene bodies, 1 kb promoters and TSS regions: `repos/mariner_hi-c/biomodal/downstream/modality/outputs/run-5/outputs_CG/Results/gencode.vM25.mouse.{genes,promoters,tss_region}.annotation/DMR_*/`. Also the promoter per-sample `Extract_*_regional-frac`.
- Reference histone peaks used by §10/§22/§30/§63: `repos/mariner_hi-c/peaks/beds/{H3K27acCerebellumLate2,H3K27me3CerebellumLate1,H3K4me1CerebellumLate1,H3K4me3CerebellumLate2,Bivalent_Cerebellum_Late}.bed` and `peaks/CTCF.bed`. These are single reference sets for the adult stage and are not condition-specific. TSSs come from TxDb.Mmusculus.UCSC.mm10.knownGene 3.10.0.
- MeCP2-GST DiffBind (adult, library-size scale): `repos/mariner_hi-c/peaks/mecp2/MeCP2_annotated.txt`, with 202,650 tested peaks: 7,686 Up, 1,200 Down, 193,764 below threshold.
- Control merged tracks used by §62/§63: `repos/sdsc/bigwigs/{H3K27me3Ctrl,H2AK119ubCtrl}.bw`. These are the EC2 copies of the `/Users/.../sdsc/bigwigs/` paths in `_shared_config.R`.
- Astra's adult gene count release and pool-level models: `research/investigations/counts/results/{adult_genes_records,genes_sex_batch_models}.tsv.gz`, with edgeR quasi-likelihood, sex + batch.
- The corrected gene handoff, rerun here: `research/reviews/audit_methylation/correct_gene_handoff.R`. It reproduced Astra's §74 values: nearest-gain OR 1.79, any-gain OR 1.96 ([log](logs/correct_gene_handoff.log)).
- Lab output tables checked: `plots/visualizations/tables/{chromatin_state_summary,polycomb_fisher_tests,polycomb_per_chromatin_state_enrichment,63_cluster_assignments,69_*,70_*,diffbind_gene_level_all_marks}.tsv`.

## 1. Are the plots built from significant DMRs only? (§03b, §05, §07)

What each section plots:

- **§03b** plots the share increased among significant genes only.
- **§07** histograms show all genes, coloured by significance. The subtitle's "Net mean" and the violin, however, use significant genes only.
- **§05** uses co-significant genes only. It joins genes by symbol, with an independent minimum-q record chosen for each mark.
- **§10** uses significant 5mC DMRs only.
- **§63** uses significant GST peaks only: a random 5,000 of 8,886.

Reproduction is exact: 10,775/11,484 significant genes, 69.7% / 17.1% increased, means +1.72 / −1.66 pp, and 8,371 co-significant genes with 6,589 in the 5mC-up/5hmC-down quadrant (78.7%).

[Table](results/p1_direction_selected_vs_all.tsv) · [quadrants](results/p1_quadrants_selected_vs_all.tsv) · [per pair](results/p1_per_pair_distribution.tsv) · [edgeR](results/p1_edger_directions.tsv) · [null contrasts](results/p1b_within_genotype_coupling.tsv) · [significance by effect size](results/p1_significance_by_effect_bin.tsv)

| Quantity | 5mC | 5hmC |
|---|---:|---:|
| Share increased among q<0.05 genes (§03b) | 7,513/10,775 = 69.7% | 1,963/11,484 = 17.1% |
| Share >0 among all 20,969 tested genes | 12,218 = 58.3% | 5,763 = 27.5% |
| Mean change, significant only (§07 subtitle) | +1.72 pp | −1.66 pp |
| Mean change, all tested | +0.84 pp (autosomes +0.87, chromosome bootstrap [+0.81, +0.94]) | −0.98 pp (autosomes −0.99 [−1.06, −0.92]) |
| Median change, all tested | +0.43 pp | −0.69 pp |
| Mean change in each sex × batch pair (F, M, F-B2, M-B2) | +1.03, +0.98, +0.70, +0.80 | −1.24, −1.03, −1.00, −0.71 |
| edgeR (sex + batch) calls, analysis set of 18,589 | 7,738 calls, 75.3% up | 9,665 calls, 84.0% down |

- **Direction.** The asymmetry is a shift of the whole distribution, not an artefact of thresholding. It reproduces in every pool pair and under a pool-level model. Total modified CG barely moves: pair means are −0.21, −0.05, −0.31 and +0.10 pp.
- **No literal "gap at zero".** The binomial test calls very small effects on long genes. 10.8% of significant 5mC genes have |Δ| < 1 pp, and the smallest is 0.16 pp. Nevertheless, restricting to significant genes roughly doubles the apparent typical effect: the median goes from +0.43 to +2.03 pp. The extra calls reflect the binomial model's underestimated dispersion, already audited in `investigations/assay_model`.
- **Quadrant.** Among co-significant intervals (8,383, interval-paired), 78.7% are 5mC-up/5hmC-down. If the two signs were independent at the observed marginal rates, 66.9% would be. Across all 20,991 tested intervals the same quadrant holds 51.9%, against 42.1% expected from the marginals. The other quadrants hold 21.2% (5mC down/5hmC up), 6.3% (both up) and 20.3% (both down). Spearman ρ is −0.69.
- **The anticorrelation is partly generic.** Within-genotype single-pool contrasts (same genotype, different batch or sex) give ρ between −0.32 and −0.38. Genotype pairs give −0.57 to −0.62. The genotype-specific feature is the directional imbalance. Q4 minus Q2 is +25 to +34 points in genotype pairs (Q4 49–53%, Q2 19–23%). In null contrasts it is −8 to +14 points, with a sign that depends on the arbitrary contrast direction. A negative ρ by itself is not evidence of a coupled mechanism. 5mC and 5hmC are fractions of the same calls, and pools vary in total modification.

**Proposed corrections.**
- Report the §03b direction with all-tested denominators (58.3% / 27.5% >0), and keep the significant-only shares as a secondary statistic.
- Replace the §07 "Net mean" subtitle with the all-gene mean and median, and label the violin "significant genes only".
- State that 78.7% is conditional on co-significance (51.9% of all tested intervals), and show the within-genotype null ρ beside the genotype ρ.

## 2. Promoter-state tables with full denominators (§10, §22, §30)

**Reproduction.** §10's `classify_chromatin_state` reproduces `chromatin_state_summary.tsv` exactly: Active_Promoter 4,562 hyper / 344 hypo, Repressed_Promoter 97 / 1,621, and so on ([counts](results/section10_reproduction_counts.tsv), [log](logs/classify_states.log)).

**The unit is a gene body, not a promoter.** The DMR interval is the whole GENCODE gene. 20,181/20,969 gene intervals have distance 0 to a knownGene TSS, and 20,274 are within 2 kb. In effect:
- "Active_Promoter" means the gene body overlaps any H3K4me3 peak and no H3K27me3 peak.
- "Repressed_Promoter" means the gene body overlaps any H3K27me3 peak and no H3K27ac peak.

Of the 6,388 gene-body "Active_Promoter" genes, 5,243 also have an Active state at their own 1 kb promoter. 992 have an Unmarked promoter ([crosswalk](results/p2_genebody_vs_promoter_state.tsv)).

[Full tables](results/p2_state_tables_all_tested.tsv) · [bootstrap contrasts](results/p2_active_vs_repressed_bootstrap.tsv) · [CpG-count strata](results/p2_genebody_states_by_cpg_quintile.tsv) · [pool level, gene body](results/p2_genebody_states_pool_level.tsv) · [pool level, promoters](results/p2b_promoter_state_per_pair.tsv) · per-unit state tables: [gene 5mC](results/gene_mc_states_labconv.tsv.gz), [gene 5hmC](results/gene_hmc_states_labconv.tsv.gz), [promoter 5mC](results/prom_mc_states.tsv.gz), [promoter 5hmC](results/prom_hmc_states.tsv.gz)

| Unit, state | n tested | Sig 5mC gain, % of tested | Sig 5mC loss, % of tested | % gain among sig (lab metric) | Mean Δ5mC, all tested (pp) | Mean Δ5mC per pair (F, M, F-B2, M-B2) | Median control 5mC |
|---|---:|---:|---:|---:|---:|---|---:|
| Gene body, Active | 6,388 | 4,562 (71.4%) | 344 (5.4%) | 93.0% | +2.54 | +3.04, +2.42, +2.51, +2.29 | 63.9% |
| Gene body, Repressed | 3,244 | 97 (3.0%) | 1,621 (50.0%) | 5.6% | −1.24 | −1.24, −1.16, −1.42, −1.20 | 73.4% |
| Gene body, Unmarked | 10,987 | 2,744 (25.0%) | 1,208 (11.0%) | 69.4% | +0.48 | +0.51, +0.77, +0.25, +0.53 | 74.6% |
| Promoter 1 kb, Active | 5,471 | 474 (8.7%) | 84 (1.5%) | 84.9% | +1.22 | +1.51, +1.09, +1.09, +1.18 | 10.7% |
| Promoter 1 kb, Repressed | 2,661 | 10 (0.4%) | 364 (13.7%) | 2.7% | −2.48 | −2.33, −2.48, −2.62, −2.50 | 39.3% |
| Promoter 1 kb, Unmarked | 12,186 | 481 (3.9%) | 262 (2.2%) | 64.7% | +0.17 | +0.15, +0.46, −0.13, +0.20 | 59.8% |
| TSS region, Active / Repressed | 3,107 / 1,480 | 9 / 0 | 3 / 47 | — | +0.14 / −1.95 | — | 0% / 7.1% |

- **Promoter rows.** Promoter states are classified on the promoter interval itself, with coordinates converted from BED to 1-based. Per-pair promoter means use the modality per-sample regional fractions, which are rounded to 0.001.
- **Active minus Repressed, mean Δ5mC (autosomes, chromosome bootstrap).** Gene body +3.82 pp [3.65, 3.99]; promoter +3.76 pp [3.60, 3.92].
- **Pool-level model.** edgeR on gene bodies: Active 64.0% up / 3.8% down vs Repressed 1.8% up / 36.4% down.
- **Gene length.** The gene-body contrast holds in every CpG-count quintile, for example Q1 +2.41 vs −2.22 pp and Q5 +2.36 vs −0.86 pp. Power differences do not explain it.
- **5hmC.** In gene bodies the reverse pattern appears: Repressed genes have 35.2% of tested with a significant 5hmC gain and mean +0.31 pp. At actual promoters 5hmC shows little: Active −0.26 pp, Repressed +0.13 pp, with 1–2% called in each direction.

**Proposed corrections.**
- Relabel the §10 bar as gene bodies classified by any overlap with reference H3K4me3/H3K27me3 peaks, which is in practice expressed vs Polycomb-marked genes. Do not call the classes promoters.
- Report all-tested rates (71.4% vs 50.0%) instead of 93% / 94%.
- If the text claims promoters, use the 1 kb promoter numbers: 8.7% vs 13.7% significant, mean +1.22 vs −2.48 pp, consistent in 4/4 pairs. The direction holds at real promoters, with much lower prevalence, and is a 5mC effect only.
- §30's per-state table already uses a 20,915-gene universe. It is mislabelled the same way, and its "Other" row reflects an older state label ("Unmarked" in the current code).

## 3. Are MeCP2-GST Down sites specific to Polycomb targets? (§63 peaks, §30 logic on genes)

**§63's design.** §63 clusters a random 5,000 of 8,886 significant peaks (694 Down, 4,306 Up). It has no below-threshold comparator. Its source table `62_mecp2_peak_chromatin_signal.tsv` and the `/Users/...` BigWig paths are absent on EC2, so the clustering could not be rerun. Instead, the §63 chromatin-state classification was reproduced for all 202,650 tested peaks and matches all 5,000 subsampled peaks exactly in both class and state ([check](logs/check_63_states.log)).

In the subsample, 166/694 Down peaks (23.9%) are in Polycomb-like states (Repressed_Promoter + Polycomb + Bivalent), against 85/4,306 Up peaks (2.0%). Cluster 3, the "Polycomb-leaning" cluster, holds 474 of the Down peaks, but only 152 of those 474 are in Polycomb-like states ([clusters](results/p3_section63_clusters_polycomb.tsv)).

[Per state](results/p3_gst_peaks_per_state.tsv) · [odds](results/p3_gst_peaks_polycomb_odds.tsv) · [H3K27me3 deciles](results/p3b_gst_down_by_ctrl_k27me3_decile.tsv) · [top-decile odds](results/p3b_top_decile_odds.tsv) · [gene-level §30 logic](results/p3_gst_genes_polycomb_section30_logic.tsv) · [peak states](results/gst_peaks_states.tsv.gz)

| Peak-level comparison (all 202,650 tested) | Down | Below threshold (FDR ≥ 0.05) | OR (Fisher) | OR, autosome chromosome bootstrap | OR, Mantel–Haenszel over Conc deciles |
|---|---:|---:|---:|---:|---:|
| Polycomb-like states (§30 broad: Rep + Pol + Biv) | 281/1,200 (23.4%) | 17,265/193,764 (8.9%) | 3.13 | [2.62, 3.76] | 1.91 |
| Strict invariant comparator (FDR ≥ 0.5) | 281/1,200 | 15,249/174,462 (8.7%) | 3.19 | [2.67, 3.84] | 1.94 |
| Any H3K27me3 peak overlap | 280/1,200 (23.3%) | 17,288/193,764 (8.9%) | 3.11 | [2.61, 3.73] | 1.90 |
| Top decile of control H3K27me3 signal | 383/1,200 (31.9%) | 19,608/193,764 (10.1%) | 4.16 | — | 2.25 |
| Up peaks in Polycomb-like states, for contrast | 151/7,686 (2.0%) | 8.9% | 0.20 | [0.16, 0.27] | 0.12 |

- **Specificity fails.**
  - 919/1,200 Down peaks (76.6%) are outside Polycomb-like states. 735 (61.3%) are Unmarked and 158 (13.2%) are Poised_Enhancer.
  - Only 281 of the 17,697 tested Polycomb-like peaks (1.6%) are Down.
  - The Down rate rises steadily with control H3K27me3: 0.19% in the lowest decile, 1.89% in the highest. The Up rate falls from 6.2% to 1.4%.
  - Across all peaks, Spearman ρ between control H3K27me3 and log2 fold is −0.058.
- **The enrichment is real but moderate.** It persists against a strict invariant comparator and under chromosome resampling. It attenuates from OR 3.1 to 1.9 once peaks are compared within deciles of DiffBind concentration. Polycomb-state peaks have a higher median Conc (2.69 vs 2.43 Unmarked), which gives more power to call changes.
- **Gene level (§30 Fisher logic on the corrected all-assigned handoff, 16,941 genes with both a gene-body state and an assigned GST peak).**
  - Nearest-peak loss genes: 28/59 Polycomb-broad (47.5%) vs 3,178/16,786 below-threshold genes (18.9%). OR 3.87, p = 6.7×10⁻⁷. Mantel–Haenszel OR by quintile of assigned-peak count 2.72.
  - Any-loss genes: 230/554 (41.5%) vs 2,714/14,965 (18.1%). OR 3.20, falling to 1.39 after the same stratification.
  - Using H3K27me3 gene-body overlap instead: nearest loss OR 5.53 (Mantel–Haenszel 4.02); any loss OR 4.66 (1.90).
  - Polycomb genes carry more assigned GST peaks, which inflates "any loss" calls.
- **Normalization caveat (untested here).** DiffBind ran on a library-size scale, with no spike-in (see PI notes). A relative decrease in Polycomb chromatin could partly reflect compositional scaling, with gains elsewhere: 7,686 Up vs 1,200 Down, and mean log2 fold +0.048 overall. The unthresholded mean log2 fold is −0.04 in Polycomb-like states, +0.05 in Unmarked and +0.22 in Active_Enhancer. These are small relative differences that cannot be put on a per-nucleus scale.

**Proposed correction.** Replace "MeCP2 down sites are specific to polycomb targets" with wording such as: "Sites with reduced GST-MeCP2 signal are enriched about 3-fold at Polycomb-marked chromatin compared with invariant peaks (about 2-fold at matched peak strength), although most reduced sites (77%) lie outside Polycomb-marked chromatin." Show the comparator and denominators. A heatmap of significant peaks alone cannot support a specificity claim.

## 4. Sections 68–70

- **§68/§69** use all genes that have both a DMR record and an assigned GST peak, with the mean fold over all assigned peaks. They do not use the biased §11 cache. §69 coefficients reproduce exactly ([table](results/p4_sections69_70_correlations.tsv)).
- **§70** drops genes where neither mark is significant. Its single ρ pools 5mC dots and 5hmC dots, two for genes significant in both. The four archived values reproduce exactly (0.044, 0.191, 0.139, 0.041) and are mixtures. In the Active category: 5mC ρ = +0.170, 5hmC ρ = −0.072 within the §70 selection; +0.160 and −0.060 in all genes.
- **Correction.** Use §69's separate coefficients. Do not interpret §70's ρ.
- These scatters share the gene-body overlap definition criticized in §2.

## Notes on provenance and documentation

- `docs/FIGURES.md` describes §03b/§04 with 8,836 and 9,930 significant genes, which belong to an older run. run-5 has 10,775 and 11,484.
- `biomodal/CLAUDE.md` and `downstream/CLAUDE.md` state "92.3%" coordinated. run-5 gives 78.7%.
- `PAPER_RESULTS_SYNTHESIS.md` already marks the MeCP2-down/Polycomb heatmap as "Partial". It also describes §63 as showing "chromatin-heterogeneous" sites, which contradicts the Result 5 wording.
- Independent per-mark minimum-q symbol deduplication (`_shared_config.R`) pairs different intervals for 11 symbols. This was already noted by `audit_methylation`. The interval-paired quadrant result (78.7%, 6,597/8,383) is unchanged.

## Limitations

- **DMR calls.** These are the lab's binomial run-5 calls, whose variance is underestimated (`investigations/assay_model`). The edgeR checks use Astra's count release, analysis set of 18,589 genes.
- **Uncertainty intervals.** Chromosome bootstrap intervals resample genomic regions and condition on the 8 pools. They are not biological replication; the per-pair rows provide that, at n = 4 pairs, each a pool of 3 mice.
- **Reference peaks.** State labels come from single reference peak sets for the adult stage, with no condition-specific calls. "Polycomb" means overlap with a reference H3K27me3 call.
- **Peak strength.** Conc stratification partly conditions on the outcome, because Conc averages mutant and control.
- **GST peaks.** These are 401 bp DiffBind windows from one adult run. The run-identity questions belong to unit W3-08 / gst_runs. The H2AK119ub control signal was extracted but not used.
- **Causation.** The causal phrasing of the Result 5 headline ("H2AK119ub increase leads to ...") is outside this unit's scope (see `investigations/counts`, `investigations/spatial`).

## Proposed entries for `memory/hypotheses.md` (for primary Opus to integrate)

- **O-audit meth_result5-1** (post hoc audit of existing panels). Does the Result 5 5mC-up/5hmC-down asymmetry depend on significance selection? **Not for direction.** All tested genes: 5mC 58.3% >0, mean +0.84 pp; 5hmC 27.5% >0, mean −0.98 pp. 4/4 pairs agree, as do edgeR calls (75.3% / 84.0%). Magnitudes and prevalence in §05/§07 are selection-conditional: +1.72 vs +0.84 pp; 78.7% vs 51.9% Q4. Within-genotype null contrasts show ρ ≈ −0.35 between Δ5mC and Δ5hmC.
- **O-audit meth_result5-2.** Are "active promoters" more methylated and "repressed promoters" less? **Direction yes, unit no.** §10 classes are gene bodies (20,181/20,969 contain a TSS). All-tested rates are 71.4% gain vs 50.0% loss. At actual 1 kb promoters: 8.7% vs 13.7%, mean +1.22 vs −2.48 pp, the same sign in 4/4 pairs. No 5hmC pattern at promoters.
- **O-audit meth_result5-3.** Are MeCP2-GST Down peaks specific to Polycomb targets? **No. Enriched.** 23.4% of Down vs 8.9% of below-threshold peaks: OR 3.13 [2.62, 3.76], 1.91 within Conc deciles. 76.6% of Down peaks are outside Polycomb states; 1.6% of Polycomb peaks are Down. Gene-level §30 logic on the corrected handoff: OR 3.87 / 3.20, Mantel–Haenszel 2.72 / 1.39.

## Rerun

```bash
cd /data2/codex/research/reviews/opus_audit/meth_result5/code
S=/data2/codex/work/scratch/opus_audit/meth_result5
bash run_r.sh classify_states.R /data2/codex $S/states                     # states for gene bodies, promoters, TSS, GST peaks
bash run_r.sh /data2/codex/research/reviews/audit_methylation/correct_gene_handoff.R /data2/codex $S/handoff
PY=/data2/codex/work/environments/astra/bin/python
$PY -u part1_selection.py; $PY -u part1b_null_coupling.py                 # §03b/§05/§07
$PY -u part2_states.py; $PY -u part2b_promoter_pairs.py                   # §10/§22/§30 denominators
$PY -u part3_gst_polycomb.py; $PY -u part3b_k27me3_signal.py; $PY -u check_63_states.py   # §63/§30 MeCP2-down
$PY -u part4_sections68_70.py; MPLCONFIGDIR=$S/mpl $PY -u figure.py
```

Software: R 4.4.2 in `work/environments/mariner_env` (GenomicRanges 1.58.0, GenomicFeatures 1.58.0, TxDb.Mmusculus.UCSC.mm10.knownGene 3.10.0, dplyr). Python 3.12 in `work/environments/astra` (pandas, scipy, statsmodels, pyBigWig). Bootstrap seed 20261219, 2,000 replicates.

Logs are in [logs/](logs/). A first part-3 run was stopped by me (its own PID) because the bootstrap was too slow ([log](logs/part3_gst_polycomb_attempt1_killed.log)); the vectorized rerun is [here](logs/part3_gst_polycomb.log). A first part-4 run misparsed boolean columns; its rerun is in the same log.
