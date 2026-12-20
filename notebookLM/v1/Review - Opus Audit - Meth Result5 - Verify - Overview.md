# Review - Opus Audit - Meth Result5 - Verify - Overview

Source file: research/reviews/opus_audit/meth_result5/verify/README.md
# Verification of audit unit meth_result5 (Methylation Result 5 secondary panels)

**Adversarial verifier, delegate of primary Opus.** Written 2026-12-19 20:06–20:20 UTC. Read-only on lab data, Astra's records and the auditor's folder. The advisor tool was available and was consulted once, before this write-up. Its points are applied below: count-based strength adjustment, reading §63, and labelling what was and was not recomputed.

## Verdicts

| ID | Auditor severity | Verdict | My severity | One line |
|---|---|---|---|---|
| MR5-1 | major | **confirmed**, with a refinement | major (interpretation) | MeCP2-GST Down peaks are enriched about 3-fold at Polycomb-like chromatin, not specific to it. At matched peak strength the OR is 1.67–1.91, depending on which strength measure is used. Against Up peaks the contrast is large (OR 15.3), and that is the contrast the heatmap shows. |
| MR5-2 | major | **confirmed** | major (unit and numbers) | The "promoter" classes are whole gene bodies: 20,181/20,969 contain a TSS. Every all-tested denominator and every per-pair mean reproduced exactly. |
| MR5-3 | major | **partly confirmed** | **minor** | All numbers reproduce. The lab panels already label their populations as significant genes, so nothing is misreported. The issue is interpretive. "About half of the anticorrelation is null" is loose. Unmatched genotype contrasts show the same coupling as matched ones, so the extra coupling is genotype-associated. |
| MR5-4 | minor | **confirmed** | minor/note | 58.3% / 27.5% of all tested genes >0 vs 69.7% / 17.1% of significant genes. The §03b subtitle already says "significant genes". |
| MR5-5 | minor | **confirmed** | minor | §70 pools 5mC and 5hmC dots into one ρ: Active pooled 0.0442, 5mC dots 0.170, 5hmC dots −0.072. The two components have opposite signs only in the Active panel. |

MR5-6 (note) was not re-examined.

## How I checked (independent of the auditor's code)

- [`code/verify.py`](code/verify.py) reimplements the lab's 7-state rule (`_shared_config.R::classify_chromatin_state`) in numpy.
  - It uses closed-interval overlaps and distance to the nearest TSS, starting from the raw run-5 DMR BEDs, the reference peak BEDs, `MeCP2_annotated.txt`, `diffbind_gene_level_all_marks.tsv` and Astra's per-pool count release.
  - Only the TSS coordinates come from R ([`code/export_tss.R`](code/export_tss.R), TxDb knownGene 3.10.0, the lab's source).
  - It was rerun twice to save extra tables, with identical printed output ([log](logs/verify.log), [rerun](logs/verify_rerun.log), [rerun 2](logs/verify_rerun2.log)).
- [`code/verify_mh_k27.py`](code/verify_mh_k27.py) computes count-based Mantel–Haenszel ORs over strength deciles and the control H3K27me3 decile gradient (pyBigWig, own extraction, plus a ±2 kb window) ([log](logs/verify_mh_k27.log)).
- [`code/verify_extra.py`](code/verify_extra.py) clusters Down/Polycomb peaks into H3K27me3 domains and rebuilds the gene-level §30 2×2s ([log](logs/verify_extra.log)).
  - Its two logistic spline fits printed ConvergenceWarnings and are **not** cited.
  - The gene-level tables use the auditor's scratch output of `research/reviews/audit_methylation/correct_gene_handoff.R`, crossed with my own gene states.
- [`code/verify_pairs.py`](code/verify_pairs.py) computes per-pair Active and Repressed means ([log](logs/verify_pairs.log)).
- The lab code read directly: §03b, §05, §07 (subtitles), §10, §63 (`sig_peaks <- peaks[mecp2_class != "Not Significant"]`; `set.seed(42); sample(nrow(mat), 5000)`) and §70 (`plot_data` stacks 5mC and 5hmC rows; `cor(..., method = "spearman")` on all dots).

Exact matches to the auditor's numbers are evidence that the computation is right. They are not evidence that the definitions are right. I used the same single reference peak sets, the same lab state rule and the same TSS source.

## Results

### MR5-1. MeCP2-GST Down vs Polycomb-like chromatin

Reproduced exactly:
- 202,650 tested peaks: 7,686 Up, 1,200 Down, 193,764 below threshold. Peak states agree 100% with the auditor's table.
- Down peaks in Rep+Pol+Biv: 281/1,200 (23.4%). Below threshold: 17,265/193,764 (8.9%). OR 3.126.
- Any H3K27me3 overlap: 280 vs 17,288, OR 3.107. The result is unchanged with the start+1 coordinate convention.
- 919/1,200 Down peaks lie outside Polycomb-like states (735 Unmarked, 158 Poised_Enhancer).
- 281/17,546 = 1.60% of Polycomb-like peaks in the Down-or-below-threshold set are Down.
- Control H3K27me3 decile gradient, per decile:
  - Down rate 0.19% → 1.89%, identical to the auditor's.
  - Top decile 383/1,200 vs 19,608/193,764, OR 4.16.
  - With a ±2 kb window: top decile OR 4.56, gradient 0.12% → 2.01%.
  - This check does not depend on peak calls ([table](results/k27me3_decile_down_rate_reimplemented.tsv)).
- MH OR over Conc deciles: 1.913 (deciles over all peaks, the auditor's choice) or 1.942 (deciles within Down+NS).

New checks:
- **Strength adjustment is a bracket.**
  - Conc averages mutant and control, so Down peaks have lower Conc by construction.
  - Conc_ctrl has the opposite bias: Down peaks are selected for high control signal (median 4.25 vs 2.52 below threshold).
  - MH OR over Conc_ctrl deciles is 1.67.
  - "About 2-fold at matched strength" therefore becomes "about 1.7–1.9-fold".
- **Not driven by a few domains.**
  - The 280 Down peaks with an H3K27me3 hit fall in 202 distinct H3K27me3 clusters (peaks merged within 10 kb).
  - The ten largest clusters hold 15% of them.
  - A cluster-level bootstrap of the Polycomb side gives OR 95% [2.61, 3.63], close to the auditor's chromosome bootstrap [2.62, 3.76].
- **The charitable reading of the heatmap holds.** Down vs Up in Polycomb-like states: 281/1,200 vs 151/7,686, OR 15.3. Of significant peaks in Polycomb-like states, 281/432 (65.0%) are Down. Any rewording should keep this contrast, which is what §63 displays, while dropping "specific to".
- **Gene level, §30 logic.**
  - Nearest-peak loss: 28/59 vs 3,178/16,786, OR 3.87 (p 6.7×10⁻⁷). Spline adjustment for log number of assigned peaks gives 2.76; the auditor's MH gives 2.72.
  - Any loss: 230/554 vs 2,714/14,965, OR 3.20, adjusted 1.34; the auditor's MH gives 1.39.

**Proposed wording:** "Sites with reduced GST-MeCP2 signal are about 3-fold enriched at Polycomb-marked chromatin relative to peaks below threshold (about 1.7–1.9-fold at matched peak strength), and about 15-fold relative to sites with increased signal. Most reduced sites (77%) lie outside Polycomb-marked chromatin, and 1.6% of Polycomb-marked peaks are reduced." Keep the auditor's untested caveat: DiffBind library-size scaling with 7,686 gains vs 1,200 losses could contribute to relative decreases.

### MR5-2. "Active/repressed promoters" are gene bodies

Reproduced exactly ([state tables](results/state_tables_all_tested_reimplemented.tsv), [§10 counts](results/section10_counts_reimplemented.tsv)):
- §10 significant 5mC counts: Active 4,562 hyper / 344 hypo; Repressed 97 / 1,621, matching `chromatin_state_summary.tsv`.
- Gene bodies at TSS distance 0: 20,181/20,969 (20,274 within 2 kb).

| Unit, state | n tested | Sig gain (% of tested) | Sig loss (% of tested) | % gain among sig | Mean Δ5mC (pp) | Per-pair means (F, M, F-B2, M-B2) |
|---|---:|---:|---:|---:|---:|---|
| Gene body, Active | 6,388 | 4,562 (71.4%) | 344 (5.4%) | 93.0% | +2.54 | +3.04, +2.42, +2.51, +2.29 |
| Gene body, Repressed | 3,244 | 97 (3.0%) | 1,621 (50.0%) | 5.6% | −1.24 | −1.24, −1.16, −1.42, −1.20 |
| Promoter 1 kb, Active | 5,471 | 474 (8.7%) | 84 (1.5%) | 84.9% | +1.22 | +1.51, +1.09, +1.09, +1.18 |
| Promoter 1 kb, Repressed | 2,661 | 10 (0.4%) | 364 (13.7%) | 2.7% | −2.48 | −2.33, −2.48, −2.62, −2.50 |

- The direction holds at both units and in every pool pair. The finding stands as written.
- The per-pair gene-body rows are computed on the 20,087 genes that join to the count release (Active 6,231, Repressed 3,124).
- Caveat on the claim itself: Repressed promoters start higher (median control 5mC 39% vs 11% for Active). Part of a "loss at high, gain at low" pattern can come from baseline-dependent behaviour. That bears on interpretation, not on the auditor's numbers.

### MR5-3. Selection-conditional magnitudes and quadrant

Reproduced exactly:
- 5mC mean: significant genes +1.717 pp, all genes +0.840 pp. Medians +2.03 / +0.43 pp.
- 5hmC mean: −1.660 / −0.978 pp.
- §05 symbol join: 6,589/8,371 (78.71%).
- Interval-paired quadrant, co-significant: 6,597/8,383 (78.69%), 66.9% expected from the marginal sign rates, ρ −0.752.
- Interval-paired quadrant, all tested: 10,895/20,991 (51.90%), 42.1% expected, ρ −0.685.

Why I downgrade it to minor:
- The lab figures already state their populations:
  - §07: "Net mean: %+.2f%% (all %d sig.)".
  - §07 combined figure: "Significant genes show opposite directions".
  - §05: "%d genes significant in both | %.0f%% show mC↑/hmC↓".
  - §03b: "%d significant genes".
- No number is misreported, so the "major" criterion is not met. Reporting all-gene magnitudes beside significant-only magnitudes remains a good suggestion.
- The violin panel's own subtitle does not repeat "significant". The auditor's labelling fix applies to that panel only.

Null contrasts, over all 28 pool pairs ([table](results/null_contrast_rho_all_pool_pairs.tsv)):
- Within-genotype contrasts (12): ρ from −0.384 to −0.321.
- Matched genotype contrasts (4): ρ from −0.617 to −0.574.
- Unmatched genotype contrasts (12, differing also in sex or batch): ρ from −0.621 to −0.553.

So the extra anticorrelation goes with genotype, not with sex or batch mismatch. This **supports** a genotype-associated coupling. "About half of the anticorrelation appears in null contrasts" should be replaced by these ranges, because ρ is not additive. The within-genotype contrasts also carry sex or batch biology, so they are not pure noise.

### MR5-4. §03b direction

Reproduced: 5mC 7,513/10,775 significant genes increased (69.7%) vs 12,218/20,969 all genes >0 (58.3%). 5hmC 1,963/11,484 (17.1%) vs 5,763/20,969 (27.5%). Non-significant genes have mean −0.09 pp (5mC) and −0.15 pp (5hmC). Confirmed.

### MR5-5. §70 pooled ρ

I rebuilt `master` from `diffbind_gene_level_all_marks.tsv`, the per-symbol mean GST fold and the K27me3/K27ac reference overlaps. The pooled ρ reproduces the archived values exactly: Active 0.0442, Bivalent 0.1907, FacHet 0.1387, Neither 0.0413, with dot counts 9,464 / 676 / 3,114 / 6,991.

Separate ρ by dot type ([table](results/section70_rho_reimplemented.tsv)):

| Panel | 5mC dots | 5hmC dots |
|---|---:|---:|
| Active | 0.170 | −0.072 |
| Bivalent | 0.356 | 0.017 |
| FacHet | 0.181 | 0.074 |
| Neither | −0.013 | 0.093 |

Over all genes in the Active panel: 0.160 / −0.060. The finding is confirmed: the pooled ρ is a mixture and should not be cited. The components have opposite signs only in the Active panel; in the other panels both are positive or the pattern reverses.

## Not independently recomputed (taken from the auditor, labelled unverified)

- The edgeR call shares: 75.3% / 84.0%; gene-body 64.0% up Active vs 1.8% up Repressed.
- The chromosome-bootstrap intervals for the all-gene means and for Active minus Repressed (+3.82 [3.65, 3.99]; +3.76 [3.60, 3.92]).
- The CpG-quintile strata.
- Promoter 5hmC means (−0.26 / +0.13 pp).
- The gene-body 5hmC state numbers.
- The §63 subsample composition (166/694 Down in Polycomb-like states; cluster 3).
- The section 74 handoff reproduction.

## Limitations

- State definitions rest on single, condition-agnostic adult reference peak sets (genotype and replicate unrecorded). Agreement here tests the implementation only. The H3K27me3 decile check is the one MR5-1 line that avoids peak calls.
- Every peak-level OR treats peaks as units. Domain-cluster and chromosome bootstraps address dependence among genomic regions. Neither one addresses biological replication: n = 4 pools per genotype in the DMR and DiffBind fits.
- Both strength adjustments condition on the outcome in opposite directions. Neither is a clean matched comparison.
- DMR calls are the lab's binomial run-5 calls, whose dispersion is underestimated (`investigations/assay_model`). This affects every significant-only statistic.

## Proposed corrections for primary Opus

1. MR5-1: keep major. In the proposed wording, replace "~2-fold at matched peak strength" with "about 1.7–1.9-fold, depending on the strength measure". Add the Down-vs-Up contrast (OR 15.3; 65% of significant Polycomb-state peaks are Down).
2. MR5-3: downgrade to minor. Note that the lab panels label significant-only populations. Replace "about half of the anticorrelation" with the ρ ranges above. Add that unmatched genotype contrasts match the matched ones.
3. MR5-5: say that the components have opposite signs in the Active panel only.
4. Register entry O-audit meth_result5-3: add "1.7–1.9 at matched strength (Conc and Conc_ctrl MH); Down vs Up OR 15.3".

## Rerun

```bash
V=/data2/codex/research/reviews/opus_audit/meth_result5/verify
S=/data2/codex/work/scratch/opus_audit/meth_result5_verify
P=/data2/codex/work/environments/mariner_env; PY=/data2/codex/work/environments/astra/bin/python
conda run --prefix $P env R_LIBS_USER=$P/astra-R R_LIBS_SITE=$P/lib/R/library R_LIBS= Rscript --vanilla $V/code/export_tss.R $S
cd $V/code
$PY -u verify.py $S $V/results
$PY -u verify_extra.py $V/results /data2/codex/work/scratch/opus_audit/meth_result5/handoff/mecp2_gene_level_all_assigned.tsv
$PY -u verify_mh_k27.py $V/results
$PY -u verify_pairs.py $V/results
```

Software: Python 3.12 (`work/environments/astra`: pandas, numpy, scipy, statsmodels, pyBigWig); R 4.4.2 (`mariner_env`, TxDb knownGene 3.10.0). Seed 20261219. All scripts use at most 3 threads.
