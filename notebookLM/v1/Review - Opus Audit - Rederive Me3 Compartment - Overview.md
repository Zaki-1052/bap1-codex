# Review - Opus Audit - Rederive Me3 Compartment - Overview

Source file: research/reviews/opus_audit/rederive_me3_compartment/README.md
# Blind re-derivation: adult H3K27me3 at H2AK119ub-gaining active sites, and compartment-matched domain contrasts

Delegated unit of the Opus closing audit. December 19, 2026.

The blind specification was [written first](SPECIFICATION.md). The [freeze record](FREEZE.md) holds sha256 checksums of every blind result (2026-12-19T19:24:13Z). Opus code and Opus compartment results were opened only after the freeze.

## Bottom line

1. **(a) reproduces exactly.** Adult H3K27me3, numbered pairs Ctrl*n*/Mut*n*. Active sites ∩ H2AK119ub-up versus active sites with no DiffBind call:

   | Pair | Up | No call |
   |---|---:|---:|
   | 1 | +1.0815 | +0.3122 |
   | 2 | +1.3317 | +0.9439 |
   | 3 | +1.1375 | +0.2532 |
   | 4 | +0.9912 | +0.3968 |
   | Mean | +1.1355 | +0.4765 |

   The reported values are +1.08/+0.31, +1.33/+0.94, +1.14/+0.25 and +0.99/+0.40 (means +1.14 vs +0.48). The largest difference from Opus's table is 3×10⁻⁵, which is rounding.
2. **(b) reproduces exactly under Opus's own specification.** I rebuilt the class labels and fragment counts independently from the primary inputs, then applied Opus's specification. All 36 per-unit values agree with Opus to within 1×10⁻⁴.
3. **My pre-declared alternative agrees within 0.03 in 32 of 36 unit values.** The four misses are RING1B, B side, in every pair (−0.039 to −0.066). All of the difference comes from one convention: how the PC1 quintile cut-points are placed.
4. **A real defect, small in effect here.** `research/code/opus/bam_fragments.py` keeps only about half of all proper pairs. The O3 RING1B and P12 H3K27me3 numbers use those half-pair files. Recounting with full-pair files moves the matched means by ≤0.015 and single units by ≤0.037.

## Inputs (absolute paths)

* Lab hard-masked mm10: `/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa`. Gaps: `/data2/rs_256/workdir/Func_annotation_v2/mm10_gaps.bed` (used only in one check).
* Control peaks, all in `/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/`: `K27me3_ctrl.bed`, `K27ac_ctrl.bed`, `K4me3_ctrl.bed`, `ATAC_ctrl.bed`, `K119ub_ctrl.bed`. The `_v3` H2AK119ub set gives 2.34% ub_other territory, not the README's 3.7%.
* DiffBind: `/data2/codex/repos/early-modality/data/PI/adult/K119ub_fullpeak_{up,down,invariant}.bed`.
* Genes: `/data2/codex/repos/mariner_hi-c/biomodal/downstream/modality/mm10/gencode.vM25.mouse.genes.annotation.bed.gz`. See note N3.
* PC1: `/data2/codex/work/retained/contacts/pc1_bins.parquet`, column `adult_ctrl`.
* Fragments:
  * adult H2AK119ub and H3K27me1: `/data2/codex/work/retained/fragments/SRR*.parquet`;
  * adult H3K27me3: `/data2/codex/work/retained/opus/fragments_me3_adult/` (byte-identical to the polycomb copies; [log](logs/me3_parquet_identity.log));
  * RING1B and P12 H3K27me3: `/data2/codex/work/retained/opus/fragments/`;
  * full-pair copies of RING1B and P12 H3K27me3: `/data2/codex/work/retained/polycomb/bam_fragments/`.
* Library identities and dates are in [libraries.tsv](libraries.tsv). They were checked against `/data2/codex/research/investigations/fragments/results/public_metadata.tsv` ([log](logs/count_fragments.log)).
* For comparison after the freeze only:
  * `/data2/codex/research/investigations/ub_composition/compartment/` (Opus counts, territory, matched_contrasts.tsv);
  * `.../other_assays/results/class_overlay_pair_effects.tsv`;
  * Opus code `compartment_axis.py`, `compartment_matched.py`, `other_assays/code/class_overlay.py` and `research/code/opus/bam_fragments.py`.

## Method

1. **Labels** ([build_labels.py](build_labels.py), [log](logs/build_labels.log)). 50 bp bins.
   * Readable means at least 50% non-N bases.
   * A bin is in a peak if it overlaps it by at least 1 bp.
   * Classes: bivalent = me3 & act; me3_only = me3 & !act; active = act & !me3; ub_other; flank (within 5 kb); quiet_genic; quiet_inter. Here act = control H3K27ac ∪ H3K4me3 ∪ ATAC.
   * DiffBind overlay priority is up > down > invariant. Nine bins touch two sets.
   * Distance is measured from the bin midpoint to the nearest K27ac_ctrl peak.
   * Concordance with Opus's `labels_50bp.npz` ([log](logs/territory_check.log)):
     * classes: 0.999996 of bins agree;
     * overlay: identical;
     * readable fraction: identical;
     * 183 bins differ, all of which touch `mm10_gaps.bed`.

   Territory shares: me3_only 3.07%, bivalent 0.14%, active 4.52%, ub_other 3.67%, flank 18.74%, quiet_genic 30.38%, quiet_inter 39.48%.
2. **Counting** ([count_fragments.py](count_fragments.py), [log](logs/count_fragments.log)).
   * MAPQ ≥ 30 first, then duplicates are collapsed on (ch, left, span).
   * Each fragment is placed by its midpoint bin, (left + span//2)//50.
   * Fragments with an unreadable midpoint are dropped from the denominator.
   * Counts are stored sparsely by (25 kb PC1 bin, class, overlay, fine distance bin, in-K27ac flag, whole-K27ac-peak label).
   * **Gate passed** ([log](logs/gate_classes.log)):
     * adult H2AK119ub date effects: active +0.3296, me3_only −0.1646, quiet_inter −0.1265, quiet_genic −0.2101 (published +0.330, −0.165, −0.126, −0.210);
     * adult H3K27me3 me3_only by pair: −0.2528, −0.2943, −0.0864, −0.3160 (identical to the published values).
3. **Part (a)** ([analysis.py](analysis.py)). Share = cell count / readable total. Effect = log2(mut/ctrl) per numbered pair.
4. **Part (b) blind primary** (declared in [SPECIFICATION.md](SPECIFICATION.md)).
   * Quintiles of `adult_ctrl` with cut-points weighted by readable 50 bp territory, excluding PC1 = 0.
   * Distance strata: 5–20, 20–50, 50–100, 100–500 and >500 kb.
   * Per stratum, d_s = log2 R(domain) − log2 R(quiet), where quiet = genic + intergenic and R is the mutant/control share (geometric means within date).
   * Strata are combined by a mean weighted by me3_only territory (bins) in the stratum.
   * A = quintiles 4–5, B = quintiles 1–2, pooled = all quintiles.
   * A stratum is dropped if any library has fewer than 10 fragments in either cell. None were dropped.
   * Units: H2AK119ub, 4 dates; H3K27me1, 2 dates; P12 H3K27me3, 2 dates; RING1B, pairs (1,2), (3,4), (5,6) and (9,10).
   * A 24-specification grid (quintile convention × distance strata × A/B by quintile or by PC1 sign × weights × estimator) is in [b_matched_contrasts_all_specs.tsv](results/b_matched_contrasts_all_specs.tsv).
5. **Post-freeze comparison** ([compare_opus.py](compare_opus.py), [log](logs/compare_opus.log)).
   * I re-implemented Opus's aggregation and ran it on Opus's own counts. The means match `matched_contrasts.tsv` to 1×10⁻¹⁶.
   * This gives Opus's per-unit values, which no Opus file stores.
   * I then ran Opus's specification on my labels and counts (the "replica") and switched one element at a time.

## Results

### (a) Adult H3K27me3, active ∩ ub-up versus active ∩ no call

Data: [effects](results/a_me3_up_vs_none_effects.tsv), [summary](results/a_me3_up_vs_none_summary.tsv), [cell counts](results/a_me3_cell_shares_by_library.tsv).

Pairing: Ctrl1/Mut1 2024-01-03, Ctrl2/Mut2 2024-07-25, Ctrl3/Mut3 and Ctrl4/Mut4 2025-04-01. All eight libraries are male.

| Definition | Up, per pair | No call, per pair | Means | Up > no call |
|---|---|---|---|---|
| **Active class (H3K27ac ∪ H3K4me3 ∪ ATAC, minus H3K27me3), bin-level: Opus's cell** | +1.082, +1.332, +1.138, +0.991 | +0.312, +0.944, +0.253, +0.397 | +1.136 vs +0.477 | 4/4 |
| Swapped 2025-04-01 pairing (Ctrl3/Mut4, Ctrl4/Mut3) | pairs 3–4: +1.187, +0.942 | pairs 3–4: +0.732, −0.082 | same means | 4/4 |
| Date units (2025-04-01 is 2 v 2) | +1.082, +1.332, +1.064 | +0.312, +0.944, +0.325 | | 3/3 |
| Literal reading, bins in K27ac_ctrl peaks (any class) | +1.160, +1.340, +1.187, +1.045 | +0.412, +1.010, +0.208, +0.484 | +1.183 vs +0.528 | 4/4 |
| Whole K27ac_ctrl peaks overlapping an up peak vs peaks with no call | +1.121, +1.308, +1.146, +1.022 | +0.389, +1.033, +0.171, +0.466 | +1.149 vs +0.515 | 4/4 |

Territory: 298,491 bins in active ∩ up and 645,513 in active ∩ none. Fragment counts per cell range from 26,566 to 117,277 per library.

### (b) Domains minus quiet chromatin, same PC1 quintile and distance stratum

Per-unit values ([wide table](results/b_spec_comparison_wide.tsv)). "Opus" is recomputed from Opus counts and agrees with the "replica" to below 1×10⁻⁴ in every row. The last column is my blind primary minus Opus; entries beyond 0.03 are marked with \*.

| Assay | Side | Unit | Opus | Blind primary | Δ |
|---|---|---|---:|---:|---:|
| adult H2AK119ub | A | 2023-09-27 / 2024-01-03 / 2024-07-25 / 2025-05-14 | −0.135 / −0.211 / −0.096 / −0.150 | −0.136 / −0.221 / −0.092 / −0.149 | ≤0.011 |
| | B | same | +0.264 / +0.150 / +0.190 / +0.244 | +0.236 / +0.135 / +0.170 / +0.215 | −0.015 to −0.029 |
| | pooled | same | +0.033 / −0.041 / +0.027 / +0.017 | +0.037 / −0.036 / +0.030 / +0.021 | ≤0.005 |
| RING1B | A | p1 / p2 / p3 (260810), p4 (260430) | +0.086 / −0.521 / −1.381 / −0.563 | +0.067 / −0.548 / −1.404 / −0.585 | −0.020 to −0.028 |
| | B | same | +0.406 / −0.146 / −0.818 / −0.145 | +0.367 / −0.209 / −0.884 / −0.191 | −0.039\* / −0.064\* / −0.066\* / −0.047\* |
| | pooled | same | +0.226 / −0.378 / −1.160 / −0.386 | +0.229 / −0.380 / −1.161 / −0.384 | ≤0.003 |
| P12 H3K27me3 | A | 2023-08-15 / 2024-12-06 | −0.175 / −0.938 | −0.153 / −0.926 | +0.022 / +0.012 |
| | B | same | −0.115 / −0.879 | −0.123 / −0.889 | −0.009 / −0.010 |
| | pooled | same | −0.159 / −0.915 | −0.158 / −0.914 | ≤0.001 |
| adult H3K27me1 | A | 2024-08-12 / 2024-10-25 | −0.138 / +0.111 | −0.141 / +0.119 | ≤0.008 |
| | B | same | −0.157 / −0.083 | −0.144 / −0.059 | +0.013 / +0.024 |
| | pooled | same | −0.128 / +0.036 | −0.125 / +0.033 | ≤0.003 |

Means, given as Opus / blind primary, with the number of negative units:

| Assay | A | B | Pooled |
|---|---|---|---|
| adult H2AK119ub | −0.148 / −0.150 (4/4) | +0.212 / +0.189 (0/4) | +0.009 / +0.013 (1/4) |
| RING1B | −0.595 / −0.618 (3/4) | −0.176 / −0.230 (3/4) | −0.424 / −0.424 (3/4) |
| P12 H3K27me3 | −0.556 / −0.540 | −0.497 / −0.506 | −0.537 / −0.536 (2/2) |
| adult H3K27me1, pooled only | | | −0.046 / −0.046 |

These match the register's text: H2AK119ub A −0.15 (4/4), B +0.21 (0/4), pooled +0.01; RING1B A −0.60, B −0.18, overall −0.42 (3/4); P12 H3K27me3 −0.54, A −0.56, B −0.50; H3K27me1 −0.05.

**Exact weighting, mine and Opus's.** Both weight each stratum by the me3_only territory (50 bp bins) in that (quintile, distance) cell.

Opus's specification differs from mine as follows:
* quintiles come from `pd.qcut` over all 95,394 25 kb PC1 bins (cut-points −1.060, −0.607, +0.318, +1.180), where mine are territory-weighted (−1.014, −0.416, +0.525, +1.255);
* its distance strata are 5–20, 20–100, 100–500 and >500 kb;
* it adds a pseudocount of 0.5;
* a library with a zero count in a cell is left out of the genotype mean rather than counted as zero;
* its denominator excludes bins with no PC1.

Domain bins within 5 kb of a control H3K27ac peak (6,957 bins, 0.84% of domain territory) have no quiet comparator and drop out of both versions.

**Where the difference comes from** (switching one element of the replica at a time):

| Change | Largest per-unit change |
|---|---:|
| Territory-weighted quintiles | 0.069, with the same 4/36 units beyond 0.03 |
| Splitting 20–100 kb | 0.006 |
| Zero-filling | <1×10⁻⁴ |
| No pseudocount with the thin-cell rule | 1×10⁻⁴ |

**Range over the 24-specification grid** ([log](logs/grid_signs.log)). The number of negative units is constant within each side in every specification. The one exception is pooled H2AK119ub, which is near zero and has 1–3 of 4 negative.

| Assay | A | B (quintiles) | B (PC1 sign) |
|---|---|---|---|
| adult H2AK119ub | −0.12 to −0.16 | +0.18 to +0.21 | +0.11 to +0.13 |
| RING1B | −0.55 to −0.62 | −0.17 to −0.27 | −0.29 to −0.38 |
| P12 H3K27me3 | −0.53 to −0.56 | −0.50 to −0.52 | |

The pooled RING1B value depends mainly on the weights, not on the quintile convention. Weighting by me3_only territory gives −0.42 to −0.43. Weighting by control domain fragments, or using the ratio-of-sums estimator, gives −0.48 to −0.50. Pooled H2AK119ub ranges from −0.02 to +0.01.

Not reported by Opus: adult H3K27me3 matched domains minus quiet is A −0.44 (4/4), B −0.20 (3/4), pooled −0.29 (4/4).

**Other O3 statements recomputed from blind counts with Opus's strata** ([extras log](logs/extras.log)):
* adult H2AK119ub quiet chromatin by PC1 quintile, B→A: −0.388, −0.254, −0.093, −0.043, −0.134 (each 4/4 dates negative);
* quiet chromatin in B: +0.286 at 5–20 kb and −0.297 beyond 500 kb.

All three statements reproduce the register.

## Findings

| ID | Severity | Finding | Reproduced? | Effect |
|---|---|---|---|---|
| F1 | minor (defect) | `research/code/opus/bam_fragments.py` uses `samtools view -f 66` and keeps read-1 records with `TLEN > 0`. That keeps only pairs whose read 1 is the leftmost mate, about 50% of proper pairs. The docstring's intent was "count each pair once", but `-f 66` already yields one read-1 record per pair. It also uses read-1 MAPQ instead of the pair minimum (documented in the script). Every RING1B and P12 parquet in `work/retained/opus/fragments/` is a ~50% subset of the full-pair file from the same BAM ([identity](results/full_vs_half_identity.tsv); all half keys are contained, n_half/n_full = 0.497–0.502 across 16 libraries). other_assays (O1 RING1B, Hox, signal-fraction scaling) used the full-pair files; O3 used the half files. | yes | Matched contrasts, full minus half ([table](results/full_vs_half_matched_opus_spec.tsv)): RING1B A −0.595 → −0.580, B −0.176 → −0.173, overall −0.424 → −0.415; P12 H3K27me3 overall −0.537 → −0.531. Per unit, the largest change is 0.037 (RING1B pair 1, A), with 1/18 beyond 0.03. No sign or n_neg changes. The effect on O2 (P12 H2AK119ub and H3K27ac from the same converter, listed in `jobs.txt`) was not quantified. Read-1 orientation is random in CUT&RUN, so the subsample should be near-unbiased but at half depth. |
| F2 | minor (sensitivity, not a defect) | The A/B matched values depend on where the quintile cut-points fall. Opus takes unweighted quintiles over 25 kb bins. Readable-territory weighting, or defining A/B by PC1 sign, changes B noticeably. Pooled values do not move with the quintile convention, but RING1B pooled goes from −0.42 to −0.50 when strata are weighted by control fragments rather than territory. | yes | RING1B B −0.18 → −0.23 (−0.17 to −0.38 across the grid). H2AK119ub B +0.21 → +0.19 (+0.11 to +0.21). H2AK119ub A −0.12 to −0.16. Signs and n_neg are constant. |
| F3 | minor (wording) | For the 2025-04-01 pairs, the report gives pair values "+1.14/+0.99 vs +0.25/+0.40". Pairing within that date is arbitrary. Swapping it gives +1.19/+0.94 vs +0.73/−0.08, and the date unit gives +1.06 vs +0.33. | yes | The conclusion (up > no call in every unit) is unchanged. The per-pair no-call values are not stable. |
| N1 | note | Part (a) reproduces exactly. Definition variants give the same 4/4 result: H3K27ac peaks only, +1.18 vs +0.53; whole peaks, +1.15 vs +0.51. "Active sites" in Opus's text means the three-mark class, as Opus's README states. The audit task's paraphrase "(control H3K27ac consensus peaks)" is narrower. | yes | none |
| N2 | note | Part (b) reproduces exactly under Opus's specification from independent labels and counts. Opus's pseudocount, zero handling and PC1-less denominator have no effect (<1×10⁻⁴). | yes | none |
| N3 | note | The README's "inside a GENCODE vM25 gene span" is the 21,673-record genes BED from the methylation pipeline. All GTF `gene` records would give genic 35.4% rather than 30.4% ([log](logs/gene_def_check.log)). This affects only the genic/intergenic split of quiet chromatin. | yes | none on the audited numbers |
| N4 | note | "Readable" also excludes 183 bins that touch assembly gaps while being at least 50% non-N, consistent with the README. | yes | none |

## Proposed corrections and register entries

* **F1.** Regenerate `work/retained/opus/fragments/*` with every proper pair (the polycomb `bam_fragments` files, or `pairs.cpp`). Alternatively, keep `-f 66` without the `TLEN > 0` filter, with left = POS−1 if TLEN > 0 else MPOS−1, and the minimum MAPQ of both mates. Then rerun O2 (temporal order) and O3 (compartment_axis). Until then, add to the register: "O3 RING1B and P12 H3K27me3 matched contrasts used half-pair fragment files; full pairs change the means by ≤0.015 (rederive_me3_compartment F1)."
* **F2.** State the quintile convention next to the A/B values. Report RING1B B as about −0.2 (−0.17 to −0.38 by A/B definition) and H2AK119ub B as +0.11 to +0.21. Pooled values are robust to the quintile convention. RING1B pooled is −0.42 with territory weights and −0.50 with control-fragment weights.
* **F3.** In OPUS_REPORT's key-numbers row, give the 2025-04-01 date-level values (+1.06 vs +0.33), or say that pairing within that date is a labelling choice.
* **N3.** README class table: "inside a GENCODE vM25 gene (21,673-gene annotation BED used by the methylation pipeline)".

## What I could not check

* I did not quantify the half-pair effect on O2 (temporal order, P12 H2AK119ub and H3K27ac) or on any other consumer of `work/retained/opus/fragments/`.
* I did not verify the genotype or identity of the RING1B BAMs beyond the converter mapping in `jobs2.txt` and key containment.
* Units are few: 2–4 per assay. The values are descriptive, with no uncertainty model.

## Reproduce

```bash
cd /data2/codex/research/reviews/opus_audit/rederive_me3_compartment
P=/data2/codex/work/environments/astra/bin/python
S=/data2/codex/work/scratch/opus_audit/rederive_me3_compartment
$P -B build_labels.py $S/labels.npz biomodal_bed   # ~1 min
$P -B territory_check.py; $P -B gene_def_check.py
$P -B count_fragments.py                           # ~9 min, 44 libraries
$P -B gate_classes.py
$P -B analysis.py                                  # blind (a) and (b); results frozen in FREEZE.md
$P -B compare_opus.py                              # post-freeze comparison with Opus
$P -B extras.py
$P -B full_pairs_check.py                          # F1
$P -B grid_signs.py
```

The first `build_labels.py` run used all GTF genes; its output is kept as `labels_allgenes.npz`. The first `count_fragments.py` run failed on a multiprocessing semaphore (read-only `/dev/shm`) and was rerun sequentially. Both are recorded in the logs.
