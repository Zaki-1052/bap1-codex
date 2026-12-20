# Review - Opus Audit - Rederive Me3 Compartment - Verify - Overview

Source file: research/reviews/opus_audit/rederive_me3_compartment/verify/README.md
# Adversarial verification of unit rederive_me3_compartment

This is a delegated check for primary Opus's closing audit, written on December 19, 2026, between 19:37 and 20:10 UTC. The auditor's report is [../README.md](../README.md).

I tried to refute the auditor's three minor findings (F1, F2 and F3) and recomputed the main numbers with my own code. My code reuses no Opus or auditor code. The pieces are:
* my own 50 bp labels from the primary BED and FASTA files;
* my own fragment counter (packed-key `np.unique` deduplication);
* my own aggregation;
* a direct samtools recount of the BAM flags.

The advisor was rate-limited, so this verification had no second review.

## Verdicts

| Finding | Auditor severity | Verdict | Corrected effect |
|---|---|---|---|
| F1: `bam_fragments.py` keeps only the read-1 records with TLEN > 0 (half of all pairs) | minor | **confirmed**, with one added detail | Effects as stated. Detail: after deduplication the half file is **not** a uniform 50% sample (see below). |
| F2: the A/B matched values depend on the PC1 quintile convention and the stratum weights | minor (sensitivity) | **confirmed** | All quoted values reproduce. Under a PC1-sign split, RING1B B is −0.30 to −0.36, about twice the reported −0.18. |
| F3: the per-pair H3K27me3 values for 2025-04-01 depend on an arbitrary pairing within that date | minor (wording) | **confirmed**, and it reaches further | The same pairing choice also decides the "all four pairs" claim for the H3K27me3 domain-share loss. Swapping the pairs gives −0.44 and +0.04. |

## Inputs (absolute paths)

* FASTA: `/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa`. Gaps: `/data2/rs_256/workdir/Func_annotation_v2/mm10_gaps.bed`.
* Control peaks: `/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/{K27me3,K27ac,K4me3,ATAC,K119ub}_ctrl.bed`.
* DiffBind: `/data2/codex/repos/early-modality/data/PI/adult/K119ub_fullpeak_{up,down,invariant}.bed`.
* PC1: `/data2/codex/work/retained/contacts/pc1_bins.parquet`, column `adult_ctrl`.
* Fragments: listed in [libraries.tsv](libraries.tsv), 60 libraries:
  * adult H2AK119ub, 12 libraries;
  * adult H3K27me1, 8;
  * adult H3K27me3, 8, from `work/retained/opus/fragments_me3_adult/`;
  * RING1B, 8 half-pair files from `work/retained/opus/fragments/` and 8 full-pair files from `work/retained/polycomb/bam_fragments/`;
  * P12 H3K27me3, 8 half-pair and 8 full-pair files from the same two folders.

  Units: dates come from `public_metadata.tsv`. RING1B pairs come from `other_assays/manifests/RING1B_adult_pairs.tsv`.
* BAMs (F1 recount):
  * `/data2/rs_256/workdir/aligned.aug10/sorted/sorted_260430_index_9_Bap1Math1_adult_ctrl_RING1B_S39_L002_aligned_reads.bam`;
  * `.../sorted/P12/sorted_H3K27me3EarlyMut2_SRR37101605_aligned_reads.bam`;
  * `.../sorted/P12/index_28_early_mut_4_H2AK119ub_S46_L001_aligned_reads.bam`, an O2 input.
* Values I compared against, read only:
  * `/data2/codex/research/investigations/ub_composition/compartment/matched_contrasts.tsv`;
  * `.../other_assays/results/class_overlay_pair_effects.tsv`;
  * the auditor's `results/a_me3_up_vs_none_effects.tsv` and `results/b_spec_comparison_wide.tsv`.

## Method and scripts

Each script has its own log in [logs/](logs/), with UTC timestamps.

* [vlabels.py](vlabels.py) builds the per-bin labels.
  * **Class**, with readable meaning ≥ 50% non-N bases and no gap: quiet, me3_only, active, other or unreadable.
  * **DiffBind overlay**: up, then down, then invariant.
  * **Distance stratum** from the bin centre to the nearest merged H3K27ac interval. Strata are in peak, <5 kb, 5–20 kb, 20–100 kb, 100–500 kb and >500 kb.
  * **PC1 quintile** under two conventions: unweighted over the 25 kb bins (as Opus), and weighted by readable territory (as the auditor's primary).
  * Cut-points: unweighted −1.0603, −0.607, +0.3177, +1.18. Weighted −1.0137, −0.416, +0.5247, +1.2553. Both match the published cut-points.
  * [label_concordance.py](label_concordance.py) compares these labels with Opus's `labels_50bp.npz`. **All 49,254,916 bins agree on class and overlay.**
* [vcount.py](vcount.py) counts fragments per library: MAPQ ≥ 30, exact duplicates removed, assigned by the bin of the midpoint (left + span//2). It also writes an exact-midpoint version of part (a) with no 50 bp binning.
* [vcontrast.py](vcontrast.py) computes part (a) and part (b).
  * Part (b) estimator: in each (distance stratum × quintile) cell, d = Δlog2 share(me3_only) − Δlog2 share(quiet). Δ is the mean of log2((n+0.5)/total) over mutants minus the mean over controls within a unit, with zero counts kept.
  * Cells are combined by me3_only territory. A control-fragment weighting is also reported.
* [vsign.py](vsign.py) and [vsign_q.py](vsign_q.py) give two PC1-sign versions of A/B: sign only, and sign within quintile (the auditor's grid).
* [f1_bam_counts.py](f1_bam_counts.py), [f1_o2_input_check.py](f1_o2_input_check.py), [f1_class_bias.py](f1_class_bias.py) and [f1_dup_rates.py](f1_dup_rates.py) test F1.
* [f3_pairing.py](f3_pairing.py) tests F3.
* A failed first launch of the counter is kept in [logs/failed_first_launch/](logs/failed_first_launch/). A column-index error wrote every library to one file, so I killed my own four jobs and relaunched with a guard. Its stale output was renamed `stale_first_launch_empty_name.npz` in scratch.
* The first `vcontrast.py` run is kept as `logs/vcontrast_run1_ring1b_units_unmatched.log`. It used the wrong RING1B unit key when merging with the auditor's table. The numbers were unaffected; only the comparison was incomplete.

Scratch folder: `/data2/codex/work/scratch/opus_audit/rederive_me3_compartment_verify/` (`vlabels.npz`, `counts/*.npz`).

## Results

### Part (a): adult H3K27me3, active ∩ H2AK119ub-up versus active ∩ no call ([a_effects.tsv](results/a_effects.tsv), [a_compare.tsv](results/a_compare.tsv))

| Pair (numbered) | Up, verifier | Up, Opus | No call, verifier | No call, Opus | Exact midpoint: up / no call |
|---|---:|---:|---:|---:|---|
| Ctrl1/Mut1 (2024-01-03) | +1.0815 | +1.0815 | +0.3122 | +0.3122 | +1.083 / +0.320 |
| Ctrl2/Mut2 (2024-07-25) | +1.3317 | +1.3317 | +0.9439 | +0.9439 | +1.334 / +0.954 |
| Ctrl3/Mut3 (2025-04-01) | +1.1375 | +1.1375 | +0.2532 | +0.2532 | +1.142 / +0.252 |
| Ctrl4/Mut4 (2025-04-01) | +0.9912 | +0.9912 | +0.3968 | +0.3968 | +0.995 / +0.404 |
| Mean | +1.1355 | | +0.4765 | | |

* The largest difference from Opus's table is 3.2×10⁻⁵, which is Opus's 5-significant-figure rounding.
* Up exceeds no call in 4 of 4 pairs under both definitions.
* Cell counts per library: up 26,566–117,277 and no call 28,832–82,584 fragments ([a_library_shares.tsv](results/a_library_shares.tsv)).

### F3: pairing within 2025-04-01 ([f3_pairing.tsv](results/f3_pairing.tsv))

| Pairing | Active ∩ up | Active ∩ no call | me3_only (domain share) |
|---|---|---|---|
| Numbered (Ctrl3/Mut3, Ctrl4/Mut4) | +1.138, +0.991 | +0.253, +0.397 | −0.086, −0.316 |
| Swapped (Ctrl3/Mut4, Ctrl4/Mut3) | +1.187, +0.942 | +0.732, −0.082 | −0.444, **+0.042** |
| Date unit (2 v 2 geometric means) | +1.064 | +0.325 | −0.201 |

The auditor's F3 numbers reproduce exactly. The up > no call conclusion holds under every pairing.

The same arbitrariness also affects two other statements:
* OPUS_REPORT line 40 gives the domain-share loss per pair as "−0.25, −0.29, −0.09 and −0.32".
* hypotheses.md says H3K27me3 "leaves control H3K27me3-only domains in all four pairs".

Under the equally valid swapped pairing, one pair is +0.04. At the date level the loss is negative on all three dates (2025-04-01: −0.20).

### Part (b): domains minus quiet chromatin, matched on PC1 quintile and distance ([b_compare_opus_means.tsv](results/b_compare_opus_means.tsv), [b_compare_auditor_units.tsv](results/b_compare_auditor_units.tsv), [b_means.tsv](results/b_means.tsv))

Means, with the number of negative units in brackets:

| Assay (O3 input files) | Side | Opus reported | Verifier, Opus specification | Verifier, territory-weighted quintiles | Auditor blind primary |
|---|---|---:|---:|---:|---:|
| adult H2AK119ub (4 dates) | A | −0.1479 [4/4] | −0.1479 [4/4] | −0.1566 | −0.150 |
| | B | +0.2122 [0/4] | +0.2123 [0/4] | +0.1883 | +0.189 |
| | all | +0.0092 [1/4] | +0.0092 [1/4] | +0.0097 | +0.013 |
| RING1B, half-pair (4 pairs) | A | −0.5946 [3/4] | −0.5946 | −0.6159 | −0.618 |
| | B | −0.1755 [3/4] | −0.1755 | −0.2311 | −0.230 |
| | all | −0.4241 [3/4] | −0.4241 | −0.4242 | −0.424 |
| P12 H3K27me3, half-pair (2 dates) | A | −0.5565 | −0.5565 | −0.5419 | −0.540 |
| | B | −0.4969 | −0.4969 | −0.5064 | −0.506 |
| | all | −0.5369 [2/2] | −0.5369 | −0.5370 | −0.536 |
| adult H3K27me1 (2 dates) | all | −0.0457 | −0.0457 | −0.0443 | −0.046 |

Per unit:
* Under Opus's specification, my 36 unit values match the auditor's reconstruction of Opus to within 4.1×10⁻⁵.
* All 12 means match `matched_contrasts.tsv` to within 1.3×10⁻⁵.
* Under territory-weighted quintiles, my 36 unit values are within 0.0082 of the auditor's blind primary. The remaining gap comes from the auditor's finer 20–50/50–100 kb strata.

**F2 sensitivity, recomputed** (RING1B on half-pair files as in O3):

| Variant | H2AK119ub B | RING1B B | RING1B A | RING1B all |
|---|---:|---:|---:|---:|
| Opus (unweighted quintiles, territory weights) | +0.212 | −0.176 | −0.595 | −0.424 |
| Territory-weighted quintiles | +0.188 | −0.231 | −0.616 | −0.424 |
| Control-fragment weights (unweighted quintiles) | +0.207 | −0.195 | −0.595 | **−0.495** |
| PC1 sign within quintile cells (auditor's grid style) | +0.130 | −0.304 | −0.552 | −0.423 |
| PC1 sign only, with no quintile matching | +0.177 | −0.362 | −0.558 | −0.456 |

* Signs and negative-unit counts are the same in every variant.
* The auditor's grid ranges reproduce: H2AK119ub B by sign +0.109 to +0.134, mine +0.130; RING1B B by sign −0.29 to −0.38, mine −0.30 and −0.36.
* The ordering holds throughout: RING1B is more depleted in A than in B, and H2AK119ub is negative in A and positive in B.
* The B-side magnitudes are not stable. RING1B B ranges from −0.18 to −0.36 and H2AK119ub B from +0.13 to +0.21.

Also reproduced: adult H3K27me3 matched contrasts (not reported by Opus) with territory-weighted quintiles are A −0.445 (4/4), B −0.203 (3/4) and all −0.292 (4/4). The auditor reported −0.44, −0.20 and −0.29.

### F1: half-pair fragment files

1. **The mechanism, recounted from the BAMs** ([log](logs/f1_bam_counts.log), [O2 input](logs/f1_o2_input_check.log)). In every file, the row count equals the number of read-1 proper-pair records with TLEN > 0, which is half of all read-1 proper pairs:

   | BAM | read-1 proper pairs | TLEN > 0 | Half parquet rows | Full parquet rows |
   |---|---:|---:|---:|---:|
   | RING1B index 9 | 6,587,891 | 3,294,493 | 3,294,493 | 6,587,891 |
   | P12 H3K27me3 Mut2 | 7,251,962 | 3,622,492 | 3,622,492 | 7,251,962 |
   | P12 H2AK119ub Mut4 (O2 input, no full file) | 6,722,356 | 3,361,250 | 3,361,250 | — |

   No record had TLEN = 0. The O2 input is therefore also a half-pair file.
2. **Effect on the O3 matched contrasts, Opus specification** ([f1_full_minus_half.tsv](results/f1_full_minus_half.tsv)). Means, half → full:
   * RING1B A −0.5946 → −0.5797, B −0.1755 → −0.1725, all −0.4241 → −0.4152.
   * P12 H3K27me3 all −0.5369 → −0.5306.

   The largest per-unit change is 0.0369 (RING1B pair 1, A); 1 of 18 units changes by more than 0.03. No sign or negative-unit count changes. These numbers match the auditor's table to the fourth decimal.
3. **Added detail: after deduplication the half subset is not a uniform 50% sample** ([dup rates](logs/f1_dup_rates.log), [class shares](results/f1_class_share_half_vs_full.tsv)).
   * A fragment present in k identical copies survives the read-1-leftmost filter with probability 1 − 2⁻ᵏ. After deduplication, duplicated fragments are therefore over-represented.
   * RING1B duplicate fractions are high and differ between genotypes within a pair: half-pair files 0.32–0.73, full-pair files 0.43–0.82.
   * The unique half/full ratio is therefore 0.60–0.76 for RING1B, but 0.50–0.51 for P12 H3K27me3.
   * The me3_only share is higher in the RING1B half files by +0.026 to +0.047 log2 per library.
   * Much of this cancels in genotype contrasts. Class-level genotype effects move by at most 0.028 (RING1B), and by at most 0.007 for P12 H3K27me3 ([class effects](results/f1_class_effects_half_vs_full.tsv)).
4. **O2, not measured directly.** The O2 P12 H2AK119ub and H3K27ac half files have duplicate fractions that are matched within date: 0.06–0.09 on 2023-08-15 and 0.23–0.28 on 2024-12-06. These are close to the P12 H3K27me3 files from the same dates, where half versus full changed class effects by ≤0.007 and matched contrasts by ≤0.011. By analogy, I expect O2's P12 ratios to shift by about 0.01–0.02, small against +0.46 and −0.43. That is an inference, not a measurement. Regenerating full-pair P12 H2AK119ub and H3K27ac files and rerunning `temporal.py` would settle it.

## Recomputed key numbers (agreement)

| Key number | Auditor | Verifier | Agrees |
|---|---|---|---|
| (a) up per pair | +1.0815, +1.3317, +1.1375, +0.9912 | identical to 4 dp | yes |
| (a) no call per pair | +0.3122, +0.9439, +0.2532, +0.3968 | identical to 4 dp | yes |
| (a) 2025-04-01 date unit | +1.064 vs +0.325 | +1.0644 vs +0.3250 | yes |
| (b) H2AK119ub A / B / all (Opus specification) | −0.148 / +0.212 / +0.009 | −0.1479 / +0.2123 / +0.0092 | yes |
| (b) RING1B A / B / all (Opus specification) | −0.595 / −0.176 / −0.424 | −0.5946 / −0.1755 / −0.4241 | yes |
| (b) P12 H3K27me3 A / B / all | −0.556 / −0.497 / −0.537 | −0.5565 / −0.4969 / −0.5369 | yes |
| (b) RING1B B, territory-weighted quintiles | −0.230 | −0.2311 | yes |
| RING1B all, control-fragment weights | −0.48 to −0.50 | −0.495 | yes |
| F1 half/full row ratio | 0.497–0.502 | 0.5001, 0.4995 (directly from BAM flags) | yes |
| F1 effect on RING1B A / all | +0.015 / +0.009 | +0.0149 / +0.0089 | yes |
| Label concordance with Opus's npz | 0.999996 (auditor's own labels, without gap bins) | 1.000000 (mine include gap bins) | yes; this confirms N4 |

## What I could not check

* The effect of F1 on O2 was not measured. Only the input defect was confirmed (see F1, point 4).
* I did not replicate the auditor's full 24-specification grid. I covered the five variants in the F2 table.
* There is no uncertainty model. Units number 2–4 per assay.
* I did not check whether the RING1B genotypes are correct beyond the manifest mapping.

## Proposed corrections and register entries

* **F1 (keep the auditor's fix).** Regenerate `work/retained/opus/fragments/*` from every proper pair, using the pair-minimum MAPQ. Then rerun O2 (`temporal_order/code/temporal.py`) and O3 (`compartment_axis.py` and `compartment_matched.py`). Register text: "O3 RING1B and P12 H3K27me3, and O2 P12 H2AK119ub and H3K27ac, used half-pair fragment files (read-1 leftmost only). After deduplication these over-represent duplicated fragments. For O3 the matched means move by ≤0.015 and units by ≤0.037. O2 is not yet rerun."
* **F2.** Next to each A/B value, state "unweighted quintiles of 25 kb PC1 bins". Give RING1B B as "−0.18 (−0.18 to −0.36 across quintile and PC1-sign definitions)" and H2AK119ub B as "+0.21 (+0.13 to +0.21)". Note that RING1B all is −0.42 with territory weights and −0.50 with control-fragment weights.
* **F3, extended.**
  * OPUS_REPORT line 117: give the 2025-04-01 date-level values (+1.06 vs +0.33).
  * OPUS_REPORT line 40 and hypotheses.md: replace "in all four pairs" for the H3K27me3 domain-share loss with the date-level statement (3/3 dates negative; 2025-04-01 −0.20), because the per-pair values on that date depend on an arbitrary pairing (swapped: −0.44, +0.04).
