# Verification of unit hic_outside_note (Hi-C paper outside Astra's note)

Adversarial verifier for primary Opus, December 19, 2026, 20:48–21:50 UTC. I tried to refute the auditor's findings HO1 (major), HO2 (major) and HO3 (minor). I left the notes HO4–HO6 unchecked except where they share numbers. Lab data were read only. Every script, command line and log is in this folder (`code/`, `logs/`, `results/`).

## Verdicts

| ID | Auditor | Verdict | What changes |
|---|---|---|---|
| HO1 | major: 100 kb FitHiC2 trans calls carry no bias correction; with normalized biases 19–30% of anchor calls drop out | **partly confirmed** | The mechanism is confirmed exactly. The replacement counts are not supported. A corrected `-x All` run also tests intra pairs. About 1.6–1.8 M intra p-values then rank ahead of the inter p-values, so anchor calls **rise**: adult control 492 → ~539, adult cKO 229 → ~262. They do not fall to 400 and 183. P13: see the table below. |
| HO2 | major: Fig 7H "369 lost / 115 gained" is inflated by genotype-specific edge selection; held-out 56.5–58.3% weakened | **partly confirmed** | The selection effect is confirmed and is starker than reported. The as-run union is exactly "raw count ≥ 12 in either genotype". The 305 control-only edges are 98.4% weakened and the 61 cKO-only edges are 100% strengthened. The auditor's 56.5% comes from a different (P13-selected) population. A selection-symmetric estimate in the **same** RING1B⁺ anchor population gives **62–71% weakened, median log2 −0.30 to −0.43** (published 76%, −0.66). All 9 cKO-versus-control animal pairs show lower O/E. The loss is real; its published size is about doubled in log2. |
| HO3 | minor: Methods names bwa-mem v0.7.17; lab records say Bowtie2 v2.5.4 via nf-core/hic v2.1.0 | **confirmed** | The Methods paragraph is internally inconsistent: it names nf-core/hic v2.1.0, a HiC-Pro/Bowtie2 pipeline, together with bwa-mem. The paper's coolers derive from the same Expanse `.hic` files (hictk v2.1.4 conversion), so no separate bwa alignment is implied. The merged `.hic` files carry only KR (hictk), not the "KR and SCALE/INTER_SCALE" the Methods state. |

## HO1. FitHiC2 bias handling

**Mechanism, confirmed.**
* `fithic_trans.py` (identical to the `paper/Figure7_ring1b/scripts/upstream/` copy, `diff` empty) writes `1/weight`, or 1.0 for NaN weights, and runs `fithic -x All -p 1` with no `-tL/-tU`.
* FitHiC2 v2.0.8 defaults the bias bounds to [0.5, 2] (fithic.py lines 255–256) and sets out-of-range biases to −1 (lines 823 and 826).
* The intra branch returns p = 1 when either bias is negative (line 1057). The inter branch has no such guard, so it computes `interChrProb*(bias1*bias2)` = interChrProb × (−1)(−1) (line 1100).
* Independent counts on the four bias files: bias == 1.0 for 1,127 / 1,178 / 1,118 / 1,112 bins and outside [0.5, 2] for 23,512 / 23,461 / 23,521 / 23,527 of 24,639 (`logs/` awk output in my session; matches the FitHiC2 logs).
* Every lab-called anchor pair has bias1 = bias2 = −1.
* `bdtrc(count−1, observedInterAllSum, interChrProb)` reproduces the file p-values for all 492 / 229 / 5,238 / 3,820 called rows. Max relative deviation is 4.8 × 10⁻⁷. One P13 row per genotype has p = 0 in the file and < 10⁻³⁰⁰ recomputed ([log](logs/v1_pcheck.log)).
* interChrProb = 1/observedInterAllCount exactly, so each call is a raw-count threshold: count ≥ 12 in adults and ≥ 13 at P13.
* Methods ¶23 (my paragraph count; the auditor's ¶22) describes "a bias file equal to the inverse ICE weight". That is misleading.

**Replacement counts, not supported.** [Code](code/v2_fithic_from_cooler.py) recomputes everything from the merged cooler pixels. It does not use the significance file or the auditor's tables.
* Autosomal nnz and sums equal the FitHiC2 log exactly (adult control: inter 122,820,041 / 227,688,806; intra 15,635,318 / 1,192,222,403).
* As run, I recover 492 and 229 anchor calls (lab 492, 229). Genome-wide inter calls are 417,818 against the auditor's 418,176 from the file. The 358 extra calls in the file come from pairs between two NaN-weight bins (bias 1.0 × 1.0), which I did not test. That does not affect anchors.
* With normalized biases and intra p held at 1 (the auditor's model), I reproduce 400 and 183 exactly.

That model is not what a corrected run would produce. With valid biases, `-x All` also tests the 15 M intra pairs against the distance spline, and these share one BH correction with the inter pairs. FitHiC2 uses a running-max BH with n = observedInterAllCount + possibleIntraInRangeCount (fithic.py line 1139, myStats.py). Every intra p-value below the inter threshold pushes the inter ranks down and lowers their q.

| Adult anchor-pair calls, q < 1e-3 | control | cKO |
|---|---:|---:|
| As run (lab) | 492 | 229 |
| Normalized bias [0.5, 2], intra p = 1 (auditor) | 400 | 183 |
| Same, bounds [0.1, 10] (the S9 `fithic_run.py` bounds the auditor cites as the fix) | 411 | 195 |
| Normalized bias, rank shift K = 10⁵ / 10⁶ / 5 × 10⁶ hypothetical intra p's | 415 / 493 / 601 | n.d. |
| **Normalized bias plus intra p from FitHiC2's own pass-1 spline (approximate corrected rerun)** | **539** (465 retained, 74 new) | **262** (207 retained, 55 new) |

The intra pairs with p below the inter call threshold number 1,782,340 (control) and 1,642,547 (cKO), so the plausible K is about 1.6–1.8 M, where the K sweep is already back at about 492 or above. The spline step follows `fit_Spline`: `UnivariateSpline(s=min(y)²)` on the pass-1 table (which does not depend on the biases), isotonic decreasing, `bisect_left` lookup, and intra p = `bdtrc(count−1, observedIntraInRangeSum, spline(d)·b1·b2)`. It is an approximation of a rerun, not a rerun. [Counts](results/v2_adult_ctrl_counts.tsv) · [cKO](results/v2_adult_mut_counts.tsv) · [log](logs/v2_adult_ctrl.log).

Bounds matter too. In adult control, 26 of the 92 pairs the auditor counts as lost touch one of only 10 bins whose normalized bias falls outside [0.5, 2] (22 of 48 in cKO). These pairs then have a negative prior (NaN in FitHiC2), not a weak p.

P13 (5,238 / 3,820 as run): PENDING_P13

**Corrected effect.** The mechanism and the Methods misdescription stand. A bias-corrected rerun changes membership: in adult control 27 of 492 calls are lost and 74 added. In adults it changes the counts by about +10–15%, not −19–30%. The proposed replacement n's (adult union 568 → 463, P13 union 6,194 → 4,441, 7C 5,365 → 3,994, 7H 484 → 416) should not be relayed. Medians and ρ were stable in the auditor's model and are probably stable here (not recomputed). Severity: the Methods defect is real. Its effect on panel numbers is probably below the 20% threshold, and the direction of the change in n is opposite to the auditor's claim. Grade it minor-to-major, pending P13.

## HO2. Genotype-specific edge selection in Fig 7H

**Same-population split from the published files** ([code](code/v3_fig7h_split.py), [table](results/v3_fig7h_split.tsv), [log](logs/v3_fig7h_split.log)):

| Fig 7H subset | n | weakened / strengthened | fraction weakened | median log2 |
|---|---:|---:|---:|---:|
| all (published) | 484 | 369 / 115 | 0.762 | −0.663 |
| in control call set | 423 | 369 / 54 | 0.872 | −0.778 |
| in cKO call set | 179 | 69 / 110 | 0.385 | +0.158 |
| control-only | 305 | 300 / 5 | 0.984 | −1.025 |
| cKO-only | 61 | 0 / 61 | 0.000 | +0.862 |
| both | 118 | 69 / 49 | 0.585 | −0.180 |

On the merged coolers, "raw count ≥ 12 in control or in cKO" over RING1B⁺ anchor pairs gives exactly 484, 369 and 115. Single-pixel O/E reproduces all 484 published log2 values to 1.5 × 10⁻¹³ ([code](code/v4_symmetric_selection.py), [log](logs/v4_symmetric_selection.log)). The panel's lost/gained split is therefore set mostly by which genotype's raw counts crossed 12. A difference near threshold also guarantees that genotype-only edges move in the calling genotype's favour.

**Selection-symmetric estimate in the same population.** I scored all 52,373 inter-chromosomal pixel pairs between the 336 RING1B⁺ adult anchor bins, using the same RING1B ±50 kb rule. I selected on the **pooled** raw count (control + cKO ≥ t). Given the pooled count, a null split does not depend on t, which removes the winner's curse. Trans expected was recomputed as cooltools' `balanced.avg` and validated by the exact reproduction of the 484 published values.

| pooled ≥ t | n | fraction weakened | median log2(cKO/ctrl) | log2 Σ O/E | raw control share (depth share 0.521) |
|---:|---:|---:|---:|---:|---:|
| 10 | 2,565 | 0.620 | −0.304 | −0.279 | 0.570 |
| 15 | 950 | 0.677 | −0.344 | −0.330 | 0.582 |
| 20 | 381 | 0.698 | −0.404 | −0.362 | 0.593 |
| 25 | 205 | 0.707 | −0.429 | −0.369 | 0.600 |

**Per animal** ([code](code/v6_replicate_direction.py), [table](results/v6_replicate_direction.tsv)). Same pixels, per-replicate ICE O/E against each replicate's genome-wide trans expected. All three cKO replicates are below all three controls at t ≥ 10, 15 and 20 (9/9 pairs each). log2(mean cKO / mean control) is −0.295, −0.354 and −0.411.

**Corrected effect.** The adult loss of RING1B⁺ trans contacts is real and replicates across animals. Its published size is inflated: 76% weakened and median −0.66 against about 62–71% and −0.30 to −0.43 in a selection-neutral analysis of the same anchors. The auditor's replacement range (56.5–58.3%, median −0.27/−0.31) uses P13-selected edges, which Fig 7C shows fade by adulthood. It also relies on adult single pixels with a mean of about one read. It is therefore biased toward 50% and should not be quoted as the corrected value. The "both-called" subset (58.5%, −0.18) is biased toward zero, because requiring both genotypes to pass selects against large differences. I did not re-estimate the S9 adult 3×3 median (−0.245); the same mechanism applies, since 339 of its 568 edges are control-only (reproduced).

## HO3. Aligner and `.hic` normalizations

* `METHODS_hic_analysis.docx` (mtime 2026-12-19 09:48 UTC, md5 a5c9a78d0ed60f7b08fa27cd420ede18), paragraph 6 by my count: "Trimmed reads were processed with the nf-core/hic pipeline v2.1.0 … each mate was aligned to mm10 with bwa-mem v0.7.17 … two-step ligation-aware strategy". nf-core/hic implements HiC-Pro's two-step Bowtie2 mapping, so the paragraph contradicts itself. The lab audit (`METHODS_AUDIT_2026-12-19.md` line 195) lists "fastp, bwa-mem, pipeline version" as NOT verified, so it has not been fixed.
* Could the paper's coolers come from a different bwa/pairtools alignment? The `mark_saddle` coolers are coarsened from `/data2/rs_256/hic/cool/{ctrl,mut}_merged.mcool` (`adult/scripts/stageA_coarsen.py`). Those carry `generated-by: hictk-v2.1.4-bioconda` and assembly `/expanse/lustre/projects/csd940/ctea/HiC/restriction_sites/mm10.filtered.chrom.sizes`, the same Expanse nf-hic workspace as the `.hic` files. I found no evidence of a separate alignment.
* `hictk dump --table normalizations` on `repos/hic/250402/ctrl_merged.hic` and `250831/mut_merged.hic` lists only `KR` ([log](logs/v7_hictk_normalizations.log)). Methods ¶7 says the `.hic` files carry "KR and SCALE/INTER_SCALE". The per-replicate `.hic` files used by HiCCUPS are not on EC2.
* I could not test the QC claims (fastp flags, valid pairs, duplicates): the files are not on EC2, as the auditor says.

## Independently recomputed numbers

| Number | Auditor | Mine | Agree |
|---|---|---|---|
| Loci discarded / kept (adult control bias file) | 23,512 / 1,127 | 23,512 / 1,127 (awk on `ctrl_100_bias.gz`) | yes |
| As-run p re-derivation, called rows | max rel. dev 4.8e-7 | 492/229/5,238/3,820 rows, max 4.8e-7 | yes |
| As-run adult anchor calls from cooler pixels | 492 / 229 | 492 / 229 | yes |
| Normalized bias, intra p = 1 | 400 / 183 | 400 / 183 | yes |
| Normalized bias plus intra spline (corrected rerun) | not computed (claimed "slight") | 539 / 262 | **no**: direction of change in n reversed |
| Fig 7H control/cKO call-set split | 423 (369/54), 179 (69/110) | same | yes |
| Fig 7C split P13-only / adult-only / both | 4,873 / 127 / 365 | same | yes |
| Fig 7H corrected fraction weakened | 56.5–58.3% (P13-selected) | 62–71% (same population, pooled selection); 9/9 animal pairs | **no** (magnitude) |
| Merged trans fraction adult ctrl/cKO, P13 ctrl/cKO | 0.160/0.159, 0.242/0.231 | 0.1604/0.1589, 0.2415/0.2312 (from FitHiC logs) | yes |

## Proposed corrections for primary Opus

1. **HO1.** Keep the finding. Methods ¶22/23(i) should say the 100 kb trans calls are uncorrected binomial tests on raw counts, equivalent to a count threshold of 12 (adult) or 13 (P13). Otherwise rerun with mean-1 biases. Drop the auditor's replacement n's. An approximate corrected `-x All` rerun raises adult anchor calls to about 539 / 262. Severity: Methods defect; panel n's move about +10–15% in adults.
2. **HO2.** Keep the finding. Replace "56.5–58.3% weakened" with the same-population, selection-symmetric estimate: 62–71% weakened, median log2 −0.30 to −0.43, Σ O/E −0.28 to −0.37 at pooled count 10–25. All 9 animal pairs agree. Fig 7H's direction stands; its magnitude does not.
3. **HO3.** Confirmed as stated. Add that the paragraph names nf-core/hic and bwa-mem together, and that the merged `.hic` files carry only KR.

## Limitations

* The corrected-rerun numbers come from a re-implementation of FitHiC2's spline and BH, not from running FitHiC2. Small differences in spline evaluation would move individual calls but not the 1.6–1.8 M intra pairs below threshold.
* The selection-symmetric estimate uses single pixels, like the published 7H statistic. Under a null, the pooled-count selection still allows genotype-specific coverage bias at individual bins, which ICE O/E corrects.
* Replicate O/E uses one genome-wide trans expected per library, not one per chromosome pair.
* No advisor review of the final numbers beyond the planning consultation.
