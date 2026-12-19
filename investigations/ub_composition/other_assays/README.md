# Class shares in RING1B, P12 H2AK119ub and H3K27me3 libraries

Delegated analysis for primary Opus (O1 follow-up). It applies the class-share method of
[../code/composition.py](../code/composition.py) and [../code/summarize.py](../code/summarize.py)
to three more assays. The adult control-defined 50 bp label array and the counting rule are unchanged.

**Status: complete (December 19, 2026, 12:45 UTC).** All 32 libraries counted; adult H3K27me3 realigned from public FASTQs.

## Bottom line

1. **RING1B does not leave H3K27me3 domains more than it leaves other bound sites.** In mutant
   libraries quiet chromatin gains share (+0.19) and the active, bivalent, H3K27me3-only, ub-down and
   Hox classes lose share; other-ub peaks and the ub-up overlay change little (+0.11, +0.06). The changes
   are ordered by how enriched each class is in controls, which is what a lower signal fraction produces. Relative to a
   uniform signal-to-noise scaling, the H3K27me3-only class is unchanged (log2 −0.05, signs 2 up, 2 down).
   The ub-down overlay and the Hox clusters fall beyond that scaling in all four pairs (−0.20 and −0.34).
   The ub-up overlay rises (+0.40, 4/4). The mean genotype difference is carried by two of four mutant
   libraries (mut3 and the single 260430 mutant); mut1 and mut2 sit inside the control range. Shares cannot tell lower global RING1B engagement from lower library quality.
2. **The adult H2AK119ub pattern is already present at P12 at smaller size.** At P12 the ub-up overlay
   gains +0.34 (adult +0.70), the ub-down overlay loses −0.14 (adult −0.51) and the Hox clusters lose
   −0.45 (adult −0.63). The H3K27me3-only class falls with quiet chromatin, as in adults
   (H3K27me3-only minus quiet −0.02; adult 0.00). The quiet loss at P12 is confined to genic quiet
   chromatin (−0.11, 4/4 negative); intergenic quiet is −0.02 with mixed signs.
3. **Adult H3K27me3 leaves its own domains and moves to sites that gain H2AK119ub, not into quiet
   chromatin.** The H3K27me3-only share falls in all four pairs (log2 −0.24; −5.1 percentage points of
   library share). Quiet chromatin rises little (+0.06, 3/4 pairs), while other-ub peaks (+0.37), the
   ub-up overlay (+0.56) and active sites (+0.64, a class depleted in H3K27me3 libraries) rise in all
   four pairs. Both nulls agree here: `me3_only − quiet` is −0.29 (4/4 negative, one pair at −0.01) and the signal-to-noise
   diagnostic is −0.21 (4/4). The diffuse spread into quiet chromatin that a pervasive, ESC-like
   redistribution would predict is not seen. At the Hox clusters adult H3K27me3 is unchanged on average
   (−0.07, mixed signs), although H2AK119ub (−0.63) and RING1B (−0.66) fall there.

## Read this before using the numbers: two null models disagree for H2AK119ub

A share is a fraction of one library. Two simple nulls predict different share changes.

* **Dilution.** Gains at some sites take share from everything else, background included. Every
  non-gaining class then falls by the same log2 amount, so `me3_only − quiet = 0`.
* **Signal-to-noise scaling.** Library background stays spread in proportion to territory, and only the
  signal fraction changes. Each class's excess share over territory then scales by one factor
  `k = R_quiet`. Enriched classes and quiet chromatin move in opposite directions. The diagnostic is
  `adj_c = log2(R_c / R_quiet)` with `R_c = (s_mut − t_c)/(s_ctrl − t_c)` ([code](code/snr_diagnostic.py)).

For the primary's adult H2AK119ub run the two nulls give opposite readings of the same data:
`me3_only − quiet` is **0.000** (6 pairs; the dilution null fits exactly), while `adj_me3_only` is
**−0.57** (all 6 pairs negative). The second treats H2AK119ub in quiet chromatin as background, which
is the open question. Under pure dilution by the observed mean factor (2^−0.164), the expected `R_c`
values reproduce the observed ones (me3_only 0.835 expected vs 0.844 observed; quiet 1.254 vs 1.253).
Only an absolute scale (spike-in or per-nucleus quantification) can separate the two. For RING1B the
dilution null is excluded by the data (quiet share rises while bound classes fall), so the
signal-to-noise diagnostic is the relevant one there.

## Data and identities

| Assay | Libraries | Units | Source | Identity check |
|---|---|---|---|---|
| Adult RING1B, crosslinked CUT&RUN | 4 ctrl, 4 mut | pairs = lab index 1/2, 3/4, 5/6 (prep 260810) and 9/10 (prep 260430); 2 prep dates | lab BAMs in `/data2/rs_256/workdir/aligned.aug10/sorted/`; fragment parquets from the polycomb delegate (`work/retained/polycomb/bam_fragments/Ring1B*.parquet`) | Ring1Bctrl4 parquet is row-for-row identical to an independent collate+pairs conversion of its BAM ([record](results/bam_pairs_records/Ring1Bctrl4_recheck.json)). No public metadata; sex and exact age unknown. |
| P12 H2AK119ub | 4 ctrl, 4 mut | numbered pairs; dates 2023-08-15 (pairs 1, 2, both female) and 2024-12-06 (pair 3 male, pair 4 female) | lab BAMs `sorted/P12/index_{7,8,9,10,25,26,27,28}_early_*_H2AK119ub_*.bam` converted with collate + `pairs` ([code](code/bam_pairs.py)) | Every read-1 MAPQ≥30 record in each BAM carries one SRR accession, matching the public name (index_7 ctrl_1 = SRR37101525 = H2AK119ubEarlyCtrl1, …, index_28 mut_4 = SRR37101518 = Mut4). Proper pairs per BAM (6.9–23.1 M) are below public spots (15.6–45.6 M). The BAM headers show FASTQ index numbers 27–34 renamed to BAM index numbers 7–10 and 25–28. [counts](results/counts_H2AK119ub_P12_samtools.tsv) (column `qname_prefixes`) · [conversion records](results/bam_pairs_records/) |
| Adult H3K27me3 | 4 ctrl, 4 mut, all male | numbered pairs; dates 2024-01-03 (P68), 2024-07-25 (P50), 2025-04-01 (P61, 2 pairs) | lab BAMs absent from the instance (only macOS `._` stubs and Bowtie 2 logs remain). Realigned from the public FASTQs with Astra's `align.py` recipe ([code](code/align_me3.py)) | Each realigned run matches one lab Bowtie 2 log: lab input pairs are 98.0–99.3% of public spots and the concordant-unique rate agrees within 0.8 points; every library's best match is the expected lab library ([table](results/me3_identity.tsv)). The 3% window was chosen after seeing the counts; treat this as supporting, not proof. |
| P12 H3K27me3 (extra, not requested) | 4 ctrl, 4 mut | numbered pairs, same dates and sexes as P12 H2AK119ub | polycomb delegate's parquets of the lab's SRR-named BAMs | file names carry the SRR accessions |

The class labels and the ub-up/ub-down/invariant overlay are defined from **adult** control peaks and
adult DiffBind calls for every assay, including P12. Comparisons between P12 and adult effects are
across cohorts and processing routes (P12 from lab BAMs, Bowtie 2.4.2; adult H2AK119ub and H3K27me3 from
Astra-style realignment, Bowtie 2.5.4). They are not a genotype-by-age interaction.

## Methods

* **Fragments.** Primary route: the `pairs.cpp` layout used for the reference adult H2AK119ub run
  (outer endpoints of both mates, minimum mate MAPQ, proper autosomal pairs). Counting reproduces the
  reference row for SRR37101563 exactly (all 14 count columns). Second route as requested:
  `samtools view -f 0x42 -F 0x904 -q 30`, fragment `[pos−1, pos−1+|TLEN|)` when TLEN > 0 and
  `[mpos−1, mpos−1+|TLEN|)` when TLEN < 0, so no pair is dropped by orientation (keeping only TLEN > 0
  would discard about half the pairs). The two routes gave **identical** MAPQ≥30 counts, unique counts
  and class shares in all 17 libraries checked (8 RING1B, 8 P12 H2AK119ub, adult H3K27me3 Ctrl1).
  The remaining adult H3K27me3 libraries were counted by the primary route only.
* **Counting.** MAPQ ≥ 30; duplicates collapsed on (chrom, left, span); midpoint bin
  `(left + span // 2) // 50`; class and overlay from the label array. Each table also has a
  `dup_` tally without duplicate collapsing.
* **Shares and effects.** Share = class count / readable total (seven readable classes). Effects are
  log2(mutant share / control share) within a unit: the **date** unit uses geometric means over same-date
  libraries, as in the reference summary; the **pair** unit uses numbered (or index-adjacent) pairs.
  Pairing within a date is a labelling choice; date units are the safer experimental unit.
* **Hox clusters.** GENCODE vM25 Hox gene spans ±10 kb (4 clusters, 502,800 readable bp; territory share
  0.000373), same readable denominator ([code](code/hox.py), [regions](results/hox_regions.tsv)).
* **Signal-to-noise diagnostic.** See above. Uniform territory background is an approximation: real
  CUT&RUN background favors accessible, GC-rich, mappable DNA. The diagnostic is read only for classes with
  control enrichment ≥ 1.5 over territory in every pair. Near 1 the excess is small relative to errors in the
  background assumption, and for depleted classes (e < 1) the sign of `adj` is inverted. Flagged here:
  RING1B other-ub peaks and flank; H3K27me3 active, flank and (in some pairs) ub-up; H2AK119ub flank and
  P12 active in one pair. Read raw ratios for those.

## Results

### 1. Adult RING1B (4 controls, 4 mutants; 2 prep dates)

Per-library enrichment over territory (share / territory share), unique fragments
([full table](results/library_enrichment.tsv)):

| Library | Prep | Unique fragments | quiet | active | bivalent | H3K27me3 only | ub-up | ub-down | Hox |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| ctrl1 | 260810 | 11,148,149 | 0.49 | 4.83 | 21.65 | 7.17 | 3.25 | 12.59 | 39.3 |
| ctrl2 | 260810 | 6,318,009 | 0.39 | 5.18 | 26.40 | 9.41 | 3.39 | 16.98 | 60.8 |
| ctrl3 | 260810 | 4,141,128 | 0.51 | 4.80 | 21.60 | 7.16 | 3.03 | 12.90 | 40.2 |
| ctrl4 | 260430 | 2,737,662 | 0.75 | 2.80 | 10.65 | 4.30 | 1.96 | 7.48 | 22.0 |
| mut1 | 260810 | 4,772,270 | 0.48 | 4.57 | 21.94 | 7.88 | 3.90 | 12.67 | 37.5 |
| mut2 | 260810 | 3,930,232 | 0.44 | 5.08 | 22.19 | 7.98 | 4.12 | 12.87 | 37.6 |
| mut3 | 260810 | 4,243,275 | 0.71 | 3.44 | 11.25 | 4.12 | 2.61 | 6.38 | 16.5 |
| mut4 | 260430 | 2,612,373 | 0.83 | 2.18 | 6.94 | 3.39 | 1.85 | 5.27 | 14.7 |

Two of three 260810 mutants lie inside the 260810 control range for H3K27me3-only enrichment
(7.9 and 8.0 against 7.2–9.4). The mean genotype difference comes from mut3 and the single 260430 pair.
Duplication differs about twofold within pairs (unique/MAPQ≥30: ctrl1 57%, mut1 22%; ctrl3 18%, mut3 41%).
With duplicates kept, the date effects change by ≤0.07 ([summary log](logs/summary.log)).

Raw log2 mutant/control share (date units: 260810 is 3 v 3, 260430 is 1 v 1; then the four pairs):

| | quiet | active | bivalent | H3K27me3 only | ub-up | ub-down | Hox |
|---|---:|---:|---:|---:|---:|---:|---:|
| date 260810 | +0.204 | −0.197 | −0.391 | −0.300 | +0.109 | −0.469 | −0.682 |
| date 260430 | +0.134 | −0.358 | −0.617 | −0.343 | −0.084 | −0.505 | −0.576 |
| pairs p1, p2, p3 (260810) | −0.06, +0.20, +0.47 | −0.08, −0.03, −0.48 | +0.02, −0.25, −0.94 | +0.14, −0.24, −0.80 | +0.26, +0.28, −0.22 | +0.01, −0.40, −1.02 | −0.07, −0.69, −1.29 |
| mean of 4 pairs | +0.186 | −0.237 | −0.448 | −0.311 | +0.060 | −0.478 | −0.655 |

The raw changes fall in the order of control enrichment (quiet up; ub-up and active least affected;
bivalent, ub-down and Hox most). Differences between bound classes in raw shares are therefore **not**
background-free: a uniform loss of signal fraction lowers more-enriched classes more.
`me3_only − quiet` is −0.50, but `active − quiet` is −0.42 and `me3_only − active` is −0.07.

Signal-to-noise diagnostic, `adj_c = log2(R_c / R_quiet)` per pair (p4 = 260430, then p1–p3 = 260810):

| | R_quiet | H3K27me3 only | active | bivalent | ub-up | ub-down | Hox |
|---|---|---|---|---|---|---|---|
| per pair | 0.70, 1.04, 0.91, 0.59 | +0.05, +0.11, −0.13, −0.23 | −0.09, −0.15, +0.10, +0.11 | −0.19, −0.03, −0.12, −0.26 | +0.34, +0.31, +0.53, +0.41 | −0.09, −0.04, −0.29, −0.39 | −0.10, −0.12, −0.57, −0.59 |
| mean | 0.81 | −0.05 | −0.01 | −0.15 | +0.40 | −0.20 | −0.34 |

Pair p1 has no signal-to-noise difference (R_quiet 1.04). In that pair the H3K27me3-only share rises
(+0.14 raw) and Hox falls slightly (−0.07 raw). The largest raw losses come with the largest loss of
signal fraction (p3, R_quiet 0.59). The other-ub-peak class (raw +0.11, adj +0.73) is flagged
(control enrichment 1.2–1.4) and its `adj` is not interpreted.

**Answer.** The share data do not show RING1B leaving H3K27me3 domains specifically. The strongly
enriched classes fall together with a rise in quiet chromatin. After a uniform signal-to-noise scaling, the
H3K27me3-only class is unchanged on average. The ub-down overlay (52% of its territory is
H3K27me3-only, [cross-tab](results/overlay_by_class_bp.tsv)) and the Hox clusters lose a further
13–21% of excess share, and the ub-up overlay gains about 32%, consistently in four pairs. A lower
mutant signal fraction could be technical or a global reduction in chromatin-bound RING1B; shares
cannot separate these. Comparisons of per-library normalized tracks at the most enriched
heterochromatic sites (Hox) could register a global signal-fraction loss as a heterochromatin-specific
loss, because those sites are the most enriched. We have not checked how the lab's RING1B figure was normalized.

### 2. P12 H2AK119ub (4 controls, 4 mutants; 2 dates)

| log2 mut/ctrl share | quiet inter | quiet genic | flank | other ub | active | bivalent | H3K27me3 only | ub-up | ub-down | Hox |
|---|---|---|---|---|---|---|---|---|---|---|
| pairs p1–p4 | −0.01, −0.13, +0.03, +0.01 | −0.07, −0.11, −0.17, −0.11 | +0.08, +0.13, +0.01, +0.03 | +0.13, +0.18, +0.18, +0.11 | +0.07, +0.46, +0.11, +0.13 | −0.18, +0.25, +0.26, +0.09 | −0.17, −0.16, +0.06, −0.06 | +0.26, +0.28, +0.49, +0.34 | −0.23, −0.06, −0.12, −0.15 | −0.48, −0.55, −0.36, −0.39 |
| P12 mean | −0.024 | −0.113 | +0.064 | +0.150 | +0.192 | +0.105 | −0.083 | +0.340 | −0.136 | −0.445 |
| adult reference mean (6 pairs) | −0.122 | −0.210 | +0.153 | +0.183 | +0.328 | −0.150 | −0.162 | +0.695 | −0.505 | −0.632 |

Contrasts (P12 mean, pairs; adult mean): `me3_only − quiet` −0.019 (−0.13, −0.04, +0.12, −0.02;
adult 0.000). `ub-down − quiet` −0.072 (adult −0.344). `Hox − quiet` −0.381 (adult −0.470).
`quiet_genic − quiet_inter` −0.089 (adult −0.088). Date units give the same means
([unit effects](results/unit_effects.tsv)).

**Answer.** The direction of every adult shift is already present at P12 except bivalent. Magnitudes
are about half (ub-up, active) to a quarter (ub-down) of adult, while Hox is about 70% of the adult
loss. The H3K27me3-only class moves with quiet chromatin at both ages, so neither age shows a domain
loss beyond dilution under that null. The genic-quiet loss relative to intergenic quiet is the same
size at both ages (−0.09). The labels are adult-defined; a P12 Polycomb domain set could differ.

### 3. Adult H3K27me3 (4 controls, 4 mutants, all male; 3 dates)

All eight realigned libraries match a lab Bowtie 2 log (see Data). Control enrichment of the
H3K27me3-only class is 9.7–13.0 and similar across dates; quiet chromatin is 0.44–0.56.

| log2 mut/ctrl share | quiet | flank | other ub | active | bivalent | H3K27me3 only | ub-up | ub-down | Hox |
|---|---|---|---|---|---|---|---|---|---|
| p1 2024-01-03 (P68) | +0.040 | +0.162 | +0.357 | +0.535 | −0.552 | −0.253 | +0.540 | −0.224 | +0.036 |
| p2 2024-07-25 (P50) | +0.162 | +0.004 | +0.451 | +1.001 | −0.013 | −0.294 | +0.521 | −0.198 | −0.222 |
| p3 2025-04-01 (P61) | −0.077 | +0.094 | +0.379 | +0.522 | −0.135 | −0.086 | +0.625 | −0.030 | +0.127 |
| p4 2025-04-01 (P61) | +0.094 | +0.097 | +0.285 | +0.507 | −0.438 | −0.316 | +0.534 | −0.327 | −0.223 |
| mean | +0.055 | +0.089 | +0.368 | +0.641 | −0.284 | −0.237 | +0.555 | −0.195 | −0.071 |
| change in share, percentage points | +1.35 | +1.33 | +1.76 | +0.95 | −0.27 | −5.12 | +2.48 | −1.32 | |

Quiet intergenic +0.060 and quiet genic +0.044 (no genic-specific loss, unlike H2AK119ub).
`me3_only − quiet`: −0.29, −0.46, −0.01, −0.41 (mean −0.292). Signal-to-noise diagnostic:
R_quiet 0.97, 0.91, 1.06, 0.91 (small signal-fraction differences); `adj_me3_only` −0.23, −0.18, −0.18,
−0.23 (mean −0.205); `adj_ov_down` mean −0.17 (4/4 negative); `adj_bivalent` mean −0.26 (3/4 negative).
Date units give the same picture (2025-04-01, 2 v 2: H3K27me3 only −0.201, quiet +0.008, ub-up +0.580).

Read the gains on the raw scale. The other-ub (control enrichment 1.5–1.7) and ub-up (1.4–1.8) classes
move away from territory in mutants, which a loss of signal fraction cannot produce. Active sites start
depleted (enrichment 0.35–0.42), so part of their rise could come from background, but quiet chromatin,
which a background change would move as well, barely moves.

**Answer.** H3K27me3 falls in its control domains under either null. The library share it loses
(5.1 points from the H3K27me3-only class) reappears about one quarter in quiet chromatin, one quarter
in 5 kb flanks and about half in other-ub peaks and active sites, which together occupy about 8% of the
readable genome. So H3K27me3 redistributes toward loci that gain H2AK119ub. This matches the lab's report that
some H2AK119ub gains acquire H3K27me3, here measured as a genome-wide share. It does not fit a dilution
of PRC2 activity into quiet chromatin. Shares cannot say whether total H3K27me3 per nucleus changed.

### 4. P12 H3K27me3 (extra)

| date | quiet | other ub | active | bivalent | H3K27me3 only | ub-up | ub-down | control H3K27me3-only enrichment | mutant |
|---|---:|---:|---:|---:|---:|---:|---:|---|---|
| 2023-08-15 (2 v 2) | +0.010 | +0.173 | +0.173 | +0.087 | −0.140 | +0.304 | −0.130 | 7.2, 8.6 | 6.4, 7.9 |
| 2024-12-06 (2 v 2) | +0.383 | +0.190 | +0.287 | −0.356 | −0.539 | +0.321 | −0.590 | 12.3, 13.1 | 7.9, 9.6 |

The dates differ about fourfold in the H3K27me3-only change, and the 2024 controls are more enriched
than any other library. Report by date; the pooled mean (−0.34) is not a stable summary. In the 2023 date,
H3K27me3 falls modestly in its own domains and rises at ub-up sites (+0.30), with quiet unchanged.
Hox: −0.15, −0.20 (2023 pairs), −0.82, −0.53 (2024 pairs).

## Figure

[PDF](figures/class_shares.pdf) · [PNG](figures/class_shares.png). Top row: raw log2 share ratios per
pair. Bottom row: `adj_c`. For the adult H2AK119ub panel the bottom row assumes the signal-to-noise
null, which the dilution null explains equally well (see above).

## Caveats

* Shares are within-library compositions. No statement here is about absolute amounts per nucleus.
* A lower signal fraction and a genuine pervasive spread into quiet chromatin produce the same share
  pattern. This applies to the RING1B and H3K27me3 rises in quiet chromatin.
* Units are few: RING1B has 2 prep dates (one with a single pair), P12 assays 2 dates, adult H3K27me3
  3 dates. Values are descriptive; no p-values are given. Index-adjacent or numbered pairing within a
  date is a labelling choice.
* The signal-to-noise diagnostic assumes territory-proportional background. The quiet anchor itself has
  control enrichment 0.39–0.83, so model error in the background profile can shift every `adj` value.
* All classes are from adult control peaks; P12 results test adult-defined chromatin.
* RING1B is crosslinked CUT&RUN with high and unequal duplication.

## Failed attempts and corrections

* The first `counts.py` summarized read-name prefixes by splitting at '.', which kept whole Illumina read
  names and wrote a 6 GB column for RING1B. Counts were unaffected. The table was compacted with
  [compact_prefixes.py](code/compact_prefixes.py) and the code fixed; the oversized file was deleted.
* The first identity criterion for the realigned H3K27me3 runs (closest concordant rate) did not
  discriminate (rates are similar across libraries); the second (closest input count below public spots)
  picked an undeposited library for Ctrl3. The final criterion combines a 3% input-count window with the
  concordant-unique rate. It was chosen after seeing the data.
* A first filesystem search used `-xdev` and a timeout and could have missed mounts; a second search without
  them also found no adult H3K27me3 BAMs or fragment files.

## Files

* Code: [align_me3.py](code/align_me3.py), [bam_pairs.py](code/bam_pairs.py), [counts.py](code/counts.py),
  [summarize_other.py](code/summarize_other.py), [snr_diagnostic.py](code/snr_diagnostic.py),
  [hox.py](code/hox.py), [key_numbers.py](code/key_numbers.py), [figure.py](code/figure.py),
  [verify_me3_identity.py](code/verify_me3_identity.py), [run_all.sh](code/run_all.sh).
* Manifests: [manifests/](manifests/).
* Counts: `results/counts_<assay>_<route>.tsv`. Shares: [library_shares.tsv](results/library_shares.tsv).
  Effects: [unit_effects.tsv](results/unit_effects.tsv), [mean_effects.tsv](results/mean_effects.tsv),
  [pair_table.tsv](results/pair_table.tsv), [key_numbers.tsv](results/key_numbers.tsv).
  Diagnostics: [snr_diagnostic.tsv](results/snr_diagnostic.tsv), [library_enrichment.tsv](results/library_enrichment.tsv),
  [territory_shares.tsv](results/territory_shares.tsv). Hox: [hox_library_shares.tsv](results/hox_library_shares.tsv),
  [hox_pair_effects.tsv](results/hox_pair_effects.tsv). Identity: [me3_identity.tsv](results/me3_identity.tsv),
  [align_records/](results/align_records/), [bam_pairs_records/](results/bam_pairs_records/).
* Logs: [logs/](logs/).
* Large files (scratch, regenerable by `code/run_all.sh all`): fragment parquets for P12 H2AK119ub and adult
  H3K27me3 in `/data2/codex/work/scratch/opus/other_assays/fragments/` (sha256 in the JSON records).
  The unsorted Bowtie 2 BAMs of the realigned H3K27me3 runs were deleted after fragment extraction; `align_me3.py` regenerates them.

## Reproduce

```bash
cd /data2/codex/research/investigations/ub_composition/other_assays
bash code/run_all.sh all        # alignment, conversion, counting, then summaries (about 2-3 h)
bash code/run_all.sh            # summaries only, from existing count tables
```

Software: Python 3.12 (`work/environments/astra`), samtools 1.22, fastp 1.0.1, Bowtie 2.5.4 (mariner_env),
Astra's `pairs` binary (sha256 20d1b95c…ee3862), laboratory hard-masked mm10 index.
