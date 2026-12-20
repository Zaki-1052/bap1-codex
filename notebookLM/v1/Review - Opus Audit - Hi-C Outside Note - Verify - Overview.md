# Review - Opus Audit - Hi-C Outside Note - Verify - Overview

# Verification of unit hic_outside_note (Hi-C paper outside Astra's note)

Adversarial verifier for primary Opus, December 19, 2026, 20:48–22:05 UTC. I tried to refute the auditor's findings HO1 (major), HO2 (major) and HO3 (minor). I did not check the notes HO4–HO6 except where they share numbers.

I read lab data only. Every script, command line and log is in this folder (`code/`, `logs/`, `results/`). Scratch is in `/data2/codex/work/scratch/opus_audit/hic_outside_note_verify/`. The advisor was consulted twice, at planning and on the draft.

## Verdicts

| ID | Auditor | Verdict | Corrected effect |
|---|---|---|---|
| HO1 | major: the 100 kb FitHiC2 trans calls carry no bias correction; with normalized biases 19–30% of anchor calls drop out | **partly confirmed** | The mechanism is confirmed exactly: the calls are uncorrected binomial tests, i.e. a raw count threshold (≥ 12 adult, ≥ 13 P13), and the Methods misdescribes them. The replacement counts are not supported. They hold intra p at 1, but a corrected `-x All` run tests about 15 M intra pairs too. 1.1–1.8 M of those fall below the inter call threshold and push the inter q down. Depending on the rerun configuration, adult anchor calls run from 400/183 to about 539/262 against 492/229 as run, so the sign of the change in n is not identified in general. Under the spline-based corrected rerun, the change is +10% and +14% in adults and −15% and −18% at P13 (5,238 → 4,472; 3,820 → 3,116), all under 20%. Membership changes. Severity standalone: **minor**. It is a Methods error; the effect on panel n's ranges from −30% to +14% across configurations and from −18% to +14% under the full `-x All` model. Its scientific consequence is HO2. |
| HO2 | major: Fig 7H "369 lost / 115 gained" is inflated by genotype-specific edge selection; held-out 56.5–58.3% weakened | **partly confirmed** | The selection artifact is confirmed and is starker than the auditor reported. The published union is exactly "raw count ≥ 12 in either genotype". Its 305 control-only edges are 98.4% weakened and its 61 cKO-only edges 100% strengthened. The loss itself is real and specific. On the same RING1B⁺ anchor pairs, a selection-symmetric (pooled-count) estimate at a matched n gives log2 Σ O/E about −0.35 (published −0.51), median about −0.34 to −0.40 (published −0.66) and about 68–70% weakened (published 76%). All 3 cKO animals fall below all 3 controls (exact one-sided p = 0.05). Strong non-anchor trans pixels show no loss. The auditor's 56.5–58.3% describes a different, P13-selected population and should not be quoted as the corrected value. |
| HO3 | minor: Methods names bwa-mem v0.7.17; lab records say Bowtie2 v2.5.4 via nf-core/hic v2.1.0 | **confirmed** | The Methods paragraph contradicts itself: it names nf-core/hic v2.1.0 (a HiC-Pro/Bowtie2 pipeline) and bwa-mem together. The paper's coolers come from the same Expanse `.hic`/hictk route, so no separate bwa alignment is implied. The merged `.hic` files carry only KR, not "KR and SCALE/INTER_SCALE". |

## HO1. FitHiC2 bias handling

**Mechanism: confirmed.**
* `fithic_trans.py` writes `1/weight` (1.0 for a NaN weight) and runs `fithic -x All -p 1` without `-tL/-tU`. The script is identical to the copy in `paper/Figure7_ring1b/scripts/upstream/` (empty `diff`).
* In FitHiC2 v2.0.8:
  * the bias bounds default to [0.5, 2] (fithic.py lines 255–256);
  * out-of-range biases become −1 (lines 823, 826);
  * the intra branch returns p = 1 when either bias is negative (line 1057);
  * the inter branch has no such guard: `interChrProb*(bias1*bias2)` (line 1100) becomes interChrProb × (−1)(−1).
* My own count over the four bias files: bias == 1.0 for 1,127 / 1,178 / 1,118 / 1,112 bins; outside [0.5, 2] for 23,512 / 23,461 / 23,521 / 23,527 of 24,639. This matches the FitHiC2 logs ([log](logs/v0_bias_counts.log)).
* Every lab-called anchor pair carries bias1 = bias2 = −1.
* `bdtrc(count−1, observedInterAllSum, interChrProb)` reproduces the file p-values for all 492 / 229 / 5,238 / 3,820 called rows, with a maximum relative deviation of 4.8 × 10⁻⁷ ([log](logs/v1_pcheck.log)).
* interChrProb is exactly 1/observedInterAllCount. Each call is therefore a raw count threshold: the minimum called count is 12 in adults and 13 at P13.
* Methods paragraph 23 by my count (the auditor's ¶22) says "a bias file equal to the inverse ICE weight". That is misleading.

**Replacement counts: not supported.** [`code/v2_fithic_from_cooler.py`](code/v2_fithic_from_cooler.py) recomputes everything from the merged cooler pixels, without the significance file or the auditor's tables.
* Autosomal nnz and sums equal the FitHiC2 log exactly (adult control: inter 122,820,041 / 227,688,806; intra 15,635,318 / 1,192,222,403).
* As run, I recover 492 / 229 / 5,238 anchor calls (lab: identical).
* Genome-wide adult-control inter calls are 417,818, against 418,176 in the file. The 358 extra calls in the file are pairs between two NaN-weight bins (bias 1.0 × 1.0), which my code does not test. Anchors are unaffected.
* With normalized biases and intra p held at 1 (the auditor's model), I reproduce 400 / 183 exactly.

A corrected `-x All` run would also test the intra pairs against the distance spline, under one BH. FitHiC2's BH is a running maximum with n = observedInterAllCount + possibleIntraInRangeCount (fithic.py line 1139; myStats.py). Intra p-values below the inter threshold therefore push the inter ranks down and lower their q.

| Anchor-pair calls, q < 1e-3 | adult control | adult cKO | P13 control | P13 cKO |
|---|---:|---:|---:|---:|
| As run (lab) | 492 | 229 | 5,238 | 3,820 |
| Normalized bias [0.5, 2], intra p = 1 (auditor's model; reproduced) | 400 | 183 | 3,885 | 2,693 |
| Same, `-x interOnly` BH n (auditor's table; not recomputed) | 412 | 189 | 3,952 | 2,737 |
| Normalized bias [0.1, 10], intra p = 1 | 411 | 195 | 3,904 ([attempt-2 log](logs/v2_P13_ctrl_attempt2_failed_del.log)) | n.d. |
| Rank shift by K = 10⁵ / 10⁶ / 5 × 10⁶ hypothetical intra p's ([0.5, 2]) | 415 / 493 / 601 | n.d. | n.d. | n.d. |
| **Normalized bias [0.5, 2] plus intra p from FitHiC2's pass-1 spline (approximate corrected `-x All` rerun)** | **539** (465 kept, 74 new) | **262** (207 kept, 55 new) | **4,472** (4,421 kept, 51 new) | **3,116** (3,075 kept, 41 new) |

Intra pairs below the inter call threshold: 1,782,340 (adult control), 1,642,547 (adult cKO), 1,150,432 (P13 control), 1,223,227 (P13 cKO).

**Spline step, validated against FitHiC2's own output.** The as-run file contains 13,108 intra pairs between two NaN-weight bins. Their biases were 1.0 and in bounds, so FitHiC2 computed real spline p-values for them. My spline reproduces their ExpCC within 0.3% and their p-values with a median relative deviation of 1.6 × 10⁻⁹ (maximum 12%, at 2–3 Mb). Both sets give 289 pairs with p < 10⁻⁶ ([log](logs/v10_spline_check.log), [code](code/v10_spline_check.py)).

**Bounds.** In adult control, 26 of the 92 pairs that the auditor's model loses touch one of only 10 bins whose normalized bias lies outside [0.5, 2]; in cKO it is 22 of 48. A mixed-sign prior makes FitHiC2's p NaN.

**Corrected effect.** The defect is real. The Methods should say the calls are uncorrected raw-count binomial tests, or the analysis should be rerun with mean-1 biases. The count consequence depends on the rerun configuration (above), so the auditor's replacement n's should not be relayed: adult union 568 → 463, P13 union 6,194 → 4,441, 7C 5,365 → 3,994 and 7H 484 → 416. I did not recompute medians and ρ under the spline model. They were stable in the auditor's model. Under the spline model the calls move by +9.6% (adult control), +14.4% (adult cKO), −14.6% (P13 control) and −18.4% (P13 cKO). Every change is below 20%, and the sign differs between ages. The auditor's uniform 19–30% loss overstates the drop and has the wrong sign in adults. [P13 control counts](results/v2_P13_ctrl_counts.tsv) · [P13 cKO counts](results/v2_P13_mut_counts.tsv).

## HO2. Genotype-specific edge selection in Fig 7H

**Same-population split from the published files** ([code](code/v3_fig7h_split.py), [table](results/v3_fig7h_split.tsv), [log](logs/v3_fig7h_split.log)):

| Fig 7H subset | n | weakened / strengthened | fraction weakened | median log2 | log2 Σ O/E |
|---|---:|---:|---:|---:|---:|
| all (published) | 484 | 369 / 115 | 0.762 | −0.663 | −0.510 |
| in control call set | 423 | 369 / 54 | 0.872 | −0.778 | −0.716 |
| in cKO call set | 179 | 69 / 110 | 0.385 | +0.158 | +0.092 |
| control-only | 305 | 300 / 5 | 0.984 | −1.025 | −1.020 |
| cKO-only | 61 | 0 / 61 | 0.000 | +0.862 | +0.899 |
| both | 118 | 69 / 49 | 0.585 | −0.180 | −0.216 |

On the merged coolers, "raw count ≥ 12 in control or in cKO" over RING1B⁺ anchor pairs gives exactly 484 / 369 / 115. My single-pixel O/E reproduces all 484 published log2 values to 1.5 × 10⁻¹³ ([code](code/v4_symmetric_selection.py), [log](logs/v4_symmetric_selection.log)). The lost/gained split is therefore set largely by which genotype's raw count crossed 12. Edges called in only one genotype are, by construction, high in that genotype.

**Selection-symmetric estimate in the same population.** I took all 52,373 inter-chromosomal pixels between the 336 RING1B⁺ adult anchor bins (same ±50 kb rule) and selected on the pooled raw count, control + cKO ≥ t. Under a null of no genotype effect, the split of a pixel's pooled count does not depend on the selection, which removes the winner's curse. Trans expected was recomputed as cooltools' `balanced.avg` and validated through the exact reproduction above.

| pooled ≥ t | n | log2 Σ O/E | median log2(cKO/ctrl) | fraction weakened | raw control share (depth share 0.521) |
|---:|---:|---:|---:|---:|---:|
| 10 | 2,565 | −0.279 | −0.304 | 0.620 | 0.570 |
| 15 | 950 | −0.330 | −0.344 | 0.677 | 0.582 |
| 20 | 381 | −0.362 | −0.404 | 0.698 | 0.593 |
| 25 | 205 | −0.369 | −0.429 | 0.707 | 0.600 |

The published n = 484 falls between t = 15 and t = 20. At matched size the published panel overstates the change about 1.4–1.5× in summed O/E (−0.51 against about −0.35) and about 1.7–1.9× in median (−0.66 against about −0.34 to −0.40). The fraction weakened is 76% against about 68–70%. The fraction weakened rises with t, so it partly reflects count depth; summed O/E is the better summary.

**Per animal** ([code](code/v6_replicate_direction.py), [table](results/v6_replicate_direction.tsv)). For the same pixels I computed per-replicate ICE O/E against each library's genome-wide trans expected. At t ≥ 10, 15 and 20, all 3 cKO animals lie below all 3 controls (complete separation; exact one-sided permutation p = 1/20 = 0.05). log2(mean cKO / mean control) is −0.295, −0.354 and −0.411.

**Specificity baseline** ([code](code/v11_baseline_nonanchor.py), [table](results/v11_baseline_nonanchor.tsv)). Strong pixels between non-anchor bins (t ≥ 10–25, n 3.84 M to 239 k, Cre mask applied) show no loss:

| Set | fraction weakened | log2 Σ O/E | raw control share |
|---|---|---|---|
| Non-anchor pixels | 0.46–0.48 | +0.04 to +0.06 | 0.519–0.521, equal to the depth share |
| All anchor–anchor pixels | 0.60–0.69 | −0.24 to −0.31 | — |

The loss is specific to the Polycomb-hub anchor pairs.

**Corrected effect.** The adult loss of RING1B⁺ trans contacts is real and specific. It holds in all three animals per genotype, but at about two-thirds of the published summed-O/E size and about 50–60% of the published median.

The auditor's replacement (56.5–58.3%, median −0.27/−0.31) uses edges selected at P13 and scored in adults, a different population. Whether it is biased toward 50% was not tested. It should not be quoted as the corrected value for 7H.

The "both-called" subset (58.5%, −0.18) is biased toward zero, because requiring both genotypes to pass selects against large differences.

I did not re-estimate the S9 adult 3×3 median (−0.245). The same mechanism applies: 339 of its 568 edges are control-only (reproduced).

## HO3. Aligner and `.hic` normalizations

* **Methods text.** `METHODS_hic_analysis.docx` (mtime 2026-12-19 09:48:30 UTC, md5 a5c9a78d0ed60f7b08fa27cd420ede18; [extract](logs/v8_methods_aligner.log)), paragraph 6 by my count: "Trimmed reads were processed with the nf-core/hic pipeline v2.1.0 … each mate was aligned to mm10 with bwa-mem v0.7.17 … two-step ligation-aware strategy". nf-core/hic implements HiC-Pro's two-step Bowtie2 mapping, so the paragraph contradicts itself. `Hi-C_Pipeline.md` (lines 126 and 149), `loops-stats.md` (lines 9 and 13) and `final-hic-methods.md` (lines 11, 15 and 69) all say Bowtie2 v2.5.4.
* **Lab audit file.** The lab audit `paper/METHODS_AUDIT_2026-12-19.md` (31,303 bytes, mtime 09:54:52 UTC) was readable at about 20:55 UTC. Its line 195 lists "fastp, bwa-mem, pipeline version" as NOT verified. By 21:18 UTC the file was gone; `find` over `/data2/rs_256`, `/data2/codex/repos` and `/data2/codex/research` found no copy at 21:28 UTC. The paper folder's READMEs were rewritten at 21:10 UTC. The quoted lines are kept in [logs/v12_audit_file_quotes.txt](logs/v12_audit_file_quotes.txt) ([search](logs/v12_audit_file_search.log)).
* **No separate alignment.** The `mark_saddle` coolers are coarsened from `/data2/rs_256/hic/cool/{ctrl,mut}_merged.mcool` (`adult/scripts/stageA_coarsen.py`). Those files carry `generated-by: hictk-v2.1.4-bioconda` and assembly `/expanse/lustre/projects/csd940/ctea/HiC/restriction_sites/mm10.filtered.chrom.sizes`, the same Expanse workspace as the `.hic` files.
* **Normalizations.** `hictk dump --table normalizations` on `repos/hic/250402/ctrl_merged.hic` and `250831/mut_merged.hic` lists only `KR` ([log](logs/v7_hictk_normalizations.log)). Methods ¶7 says "KR and SCALE/INTER_SCALE". The per-replicate `.hic` files used by HiCCUPS are not on EC2.
* **QC claims.** fastp flags, valid pairs and duplicates cannot be tested here; the source files are not on EC2.

## Independently recomputed numbers

| Number | Auditor | Mine | Agree |
|---|---|---|---|
| Loci discarded / kept, adult control bias file | 23,512 / 1,127 | 23,512 / 1,127 | yes |
| As-run p re-derivation, called rows | max rel. dev 4.8e-7 | 4 runs, all called rows, max 4.8e-7 | yes |
| As-run anchor calls from cooler pixels | 492 / 229 / 5,238 | 492 / 229 / 5,238 | yes |
| Normalized bias, intra p = 1 | 400 / 183 | 400 / 183 | yes |
| Corrected `-x All` with intra spline | "slight" (not computed) | 539 / 262 / 4,472 / 3,116 (+10%, +14%, −15%, −18%) | **no**: under 20% everywhere, sign differs by age |
| Fig 7H control / cKO call-set split | 423 (369/54), 179 (69/110) | same | yes |
| Fig 7C split P13-only / adult-only / both | 4,873 / 127 / 365 | same | yes |
| Fig 7H corrected size | 56.5–58.3% weakened (P13-selected) | same population: Σ O/E −0.33 to −0.36, 68–70% at matched n; 3/3 vs 3/3 animals | **no** (magnitude, population) |
| Merged trans fraction, adult ctrl / cKO, P13 ctrl / cKO | 0.160 / 0.159, 0.242 / 0.231 | 0.1604 / 0.1589, 0.2415 / 0.2312 ([log](logs/v5_trans_fraction_merged.log)) | yes |

## Proposed corrections for primary Opus

1. **HO1.** Keep the finding as a Methods defect. Methods ¶22/23(i) should say the 100 kb trans calls are uncorrected binomial tests on raw counts, equivalent to count ≥ 12 (adult) or ≥ 13 (P13); otherwise rerun with mean-1 biases. Withdraw the replacement n's. An approximate corrected `-x All` rerun gives 539 / 262 adult (+10%, +14%) and 4,472 / 3,116 at P13 (−15%, −18%), against the auditor's −19% to −30%. Severity standalone: minor.
2. **HO2.** Keep the finding, with the same-population numbers. Fig 7H's direction and specificity stand, with 3/3 versus 3/3 animal separation. Its size does not: summed O/E is about −0.35 rather than −0.51, and the median about −0.4 rather than −0.66. Present "369 lost / 115 gained" only together with a genotype-neutral selection.
3. **HO3.** Confirmed. Add that the paragraph names nf-core/hic and bwa-mem together, and that the merged `.hic` files carry only KR.

## Limitations

* **Corrected-rerun counts.** These come from a re-implementation of FitHiC2's spline and BH, validated on FitHiC2's own 13,108 in-bound intra pairs, not from running FitHiC2. An `interOnly` or count ≥ 2 configuration would give other numbers.
* **Code revisions.** The adult results came from the pre-lean revision of v2 ([code/v2_fithic_from_cooler_prelean.py](code/v2_fithic_from_cooler_prelean.py); full K sweep and both bounds). The P13 results came from the current memory-lean revision in `fast` mode ([0.5, 2], K = 0). Both reproduce the as-run counts and the auditor's K = 0 counts exactly. The `exit` lines in `logs/v2_rest.cmd` written before 21:35 UTC are unreliable, because `$?` was read after `$(date -u)` ran.
* **Memory.** The first P13 control recompute reached 13.7 GB and was killed ([log](logs/v2_P13_ctrl_attempt1_killed_memory.log)). The memory-lean BH replacing it was unit-tested against the original ([test](code/test_bh_lean.py), [log](logs/test_bh_lean.log)).
* **Selection-symmetric estimate.** Like the published 7H statistic, it uses single pixels. Pooled-count selection is neutral to sampling noise but not to genotype-specific coverage bias at individual bins; ICE O/E corrects for that bias.
* **Replicate O/E.** It uses one genome-wide trans expected per library, not one per chromosome pair.
* **Animal-level test.** 3 v 3 gives at best p = 0.05.
