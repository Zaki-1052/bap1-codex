# Study - Ub Composition - Esc Control - Overview

<!-- research/investigations/ub_composition/esc_control/README.md -->
# ESC positive control for the H2AK119ub share test

Delegated analysis for primary Opus (question O1 in `../code/composition.py`). Written by an Opus 5.5 subagent on December 19, 2026. Advice from the stronger reviewer was requested once and returned "rate-limited", so **no Fable review was obtained**.

## Short answer

1. **Spike-calibrated, Bap1 loss raises H2AK119ub everywhere in E14 ESCs**, by about 2.7× and 3.3× overall in the two submission pairs. Polycomb domains rise least (×1.94, ×2.40), quiet chromatin more (×2.60, ×3.29) and H3K27ac sites most (×4.61, ×4.36). This reproduces the published pervasive increase with relative depletion of Polycomb targets.
2. **The uncalibrated share method does not show this as "quiet share rises".** The quiet share stays flat (log2 KO/WT −0.054 and +0.001). Even deep quiet chromatin, more than 25 kb from any WT peak, falls slightly (−0.158 and −0.053). The domain share falls by −0.480 and −0.451, while active sites (+0.771, +0.407) and flanks (+0.268, +0.157) gain share. The redistribution is visible only as a **scale-free contrast**. Domains minus quiet is **−0.427 and −0.452** for H2AK119ub. For H3K27me3, the second assay, it is −0.523 and −0.252.
3. **The calibrated and uncalibrated contrasts are identical by construction.** The code checks this to 10⁻¹². Calibration adds only the global multiplier. The share method therefore detects the ESC-type *differential* change between domains and quiet chromatin. It cannot see a *proportional* change, in which every class rises or falls by the same factor.
4. **The cerebellum has the active-site gain but not the domain-specific depletion.** The adult cerebellar H2AK119ub share contrast for domains minus quiet chromatin is −0.001 (per date: +0.036, −0.042, +0.013, −0.010). The 95% t interval over the 4 dates is [−0.053, +0.052], so contrasts more negative than about one-eighth of the ESC value are excluded. The active-minus-quiet contrast is positive in both systems: cerebellum +0.494 (date range +0.29 to +0.72), ESC +0.824 and +0.406. In calibrated ESC terms, the cerebellar pattern means that domains and quiet chromatin changed by **one common factor k**, active sites by about 1.41k and flanks by about 1.25k. If total H2AK119ub is unchanged (log2 total = 0, as the manuscript's western blot suggests), k = 0.89: domains and quiet chromatin each lose about 11% in absolute terms, active sites gain about 26% and flanks about 12%. Under an ESC-sized global increase (log2 k = 1.43–1.72), every class would rise, but domains would rise *as fast as* quiet chromatin. ESC does not behave this way: there domains lag by 26–27%. The share data alone cannot exclude a uniform proportional global increase. Only a per-nucleus total measurement can.

Two replicate pairs per genotype, both taken from one study, support only a **positive-control** statement. The method can detect the ESC-type redistribution when it is present. This analysis provides no biological inference about the ESCs beyond the published report.

![ESC positive control](figures/esc_positive_control.png)

[PDF](figures/esc_positive_control.pdf). In panel D the H3K36me2 row is not a neutral control. Conway et al. report coupled H3K36me2 and H3K27me3 changes. The input row is the technical reference: +0.075 in one pair.

## Data

| Item | Source |
|---|---|
| Libraries | The 14 E14 empty-vector profiles in [conway_ev_scales.tsv](../../polycomb/results/conway_ev_scales.tsv). For each genotype: H2AK119ub1 ×2, H3K27me3 ×2, H3K36me2 ×2 and one input. Rep1 comes from the first GEO submission and rep2 from the second. Each KO is paired with the WT of the same submission, as in Astra's `conway_ev_spike.tsv`. |
| Reads | Astra's sampled reads: 16 blocks × 125,000 pairs per run, trimmed, Bowtie 1.2.3 against unmasked mm10 plus dm6, species-exclusive unique pairs, autosomal midpoints. `/data2/codex/work/retained/polycomb/conway/full/aligned/*.parquet`. Method: [conway_record.md](../../polycomb/conway_record.md). The analysis did not realign anything. |
| Class definitions | WT **non-vector** peak files, which do not come from the compared libraries: H3K27me3 GSM4958808 (18,578 peaks), H3K27ac GSM4958814 (27,283) and H2AK119ub1 GSM4958805 (42,180). SHA-256 values were checked against [conway_peak_sources.tsv](../../polycomb/results/conway_peak_sources.tsv). Genes: GENCODE vM25 gene spans (`gencode.vM25.mouse.genes.annotation.bed.gz`). |
| Cerebellum | Primary's [date_effects.tsv](../results/date_effects.tsv), H2AK119ubLate rows, read-only. The copy used is in [cerebellum_date_effects_used.tsv](results/cerebellum_date_effects_used.tsv). |

## Method

* **Classes.** Every autosomal 50 bp bin receives one class, using the same priority rules as the cerebellar `composition.py`. The classes are me3_only (Polycomb domains), bivalent, active, ub_other, flank (≤5 kb of any peak class), quiet_genic and quiet_inter. **Difference from the cerebellum:** ESC "active" uses H3K27ac peaks only, because no H3K4me3 or ATAC data exist for these cells. Overlays split flanks into those within 5 kb of an H3K27me3 or H2AK119ub peak (`flank_pc`) and those near H3K27ac peaks only (`flank_act`). A further overlay defines `quiet_deep`, quiet bins with no WT peak within 25 kb.
* **Readable territory.** Three alternatives were tested. The primary `esc` mask excludes bins that are <50% non-N in full mm10, touch a gap or touch the ENCODE mm10 v2 blacklist. The `lab` mask is the exact cerebellar readable territory: <50% non-N in the lab hard-masked mm10, or a gap. The `gaps` mask drops the blacklist.
* **Fragments.** The primary set uses all retained fragments, matching Astra's spike counts. The `unique` set keeps unique endpoints, the cerebellar convention. Midpoint = left + (span − 1)//2, following Astra's convention.
* **Share.** share = n(class) / n(all readable classes).
* **Calibration.** rx = n × 10⁶ × fly(input) / [fly(IP) × mouse(input)]. This is Astra's `rx_factor`, with all mouse contigs for the input. A fly-only variant is also reported: n × 10⁶ / fly(IP), with no input term. Over the readable total, log2 KO/WT rx gives 1.434 and 1.716 for H2AK119ub, against Astra's 1.431 and 1.714 over all mouse contigs ([spike_scale_check.tsv](results/spike_scale_check.tsv)).
* **Effects.** log2 KO/WT per submission pair, then the mean of the two pairs. This mirrors the cerebellar mean over collection dates. The contrast A − B equals effect(A) − effect(B). It is invariant to any library-wide scale.
* **Uncertainty.** These are two sampled library pairs, not replicate animals or clones. The delete-one-chromosome range describes genomic stability. The delete-one-stratum jackknife SE describes technical sampling within the 16 read blocks. Neither estimates biological uncertainty.

## Results

Denominators and class territories (primary: all fragments, `esc` mask) are in [library_shares.tsv](results/library_shares.tsv). WT H2AK119ub rep1 has 1,457,168 readable fragments: 142,486 in domains, 868,010 quiet and 41,735 active. KO rep1 has 1,520,531: 106,591, 872,727 and 74,303. Territory: domains 45.5 Mb (2.0% of 2,311 Mb readable), active 66.1 Mb (2.9%), flanks 342 Mb (14.8%) and quiet 1,815 Mb (78.5%).

**H2AK119ub, log2 KO/WT (rep1, rep2)**

| Class | Share (no spike) | ChIP-Rx calibrated | Input-normalized share, mean of pairs |
|---|---:|---:|---:|
| Polycomb domains (me3_only) | −0.480, −0.451 | +0.954, +1.265 | −0.526 |
| Other WT H2AK119ub peaks | −0.252, −0.204 | +1.182, +1.512 | −0.276 |
| Flanks ≤5 kb | +0.268, +0.157 | +1.702, +1.873 | +0.180 |
|  · near Polycomb/H2AK119ub peaks | +0.098, +0.046 | +1.532, +1.762 | +0.025 |
|  · near H3K27ac only | +0.702, +0.443 | +2.136, +2.159 | +0.561 |
| Active (H3K27ac) | +0.771, +0.407 | +2.205, +2.123 | +0.543 |
| Quiet genic | −0.084, −0.039 | +1.350, +1.677 | −0.053 |
| Quiet intergenic | −0.032, +0.030 | +1.402, +1.746 | +0.017 |
| Quiet, >25 kb from any peak | −0.158, −0.053 | +1.276, +1.664 | −0.082 |
| All readable | 0 | +1.434, +1.716 | 0 |

The H3K27me3 libraries behave the same way ([pair_effects.tsv](results/pair_effects.tsv), [effect_summary.tsv](results/effect_summary.tsv)). Calibrated domain change is −0.123 and +0.227, quiet +0.400 and +0.478, active +2.005 and +2.049. The domain share changes by −0.582 and −0.355. The flank result agrees with the published description of spreading outside RING1B peaks: the near-Polycomb flank minus the domain is +0.58 and +0.50.

**Contrasts.** These hold on any scale ([contrasts.tsv](results/contrasts.tsv)). Brackets give the delete-one-chromosome range, followed by the stratum SE.

| Contrast | ESC H2AK119ub rep1 / rep2 | ESC H3K27me3 rep1 / rep2 | Cerebellum H2AK119ub (4 dates) |
|---|---:|---:|---:|
| Domains − quiet | −0.427 [−0.432, −0.417], 0.009 / −0.452 [−0.455, −0.448], 0.009 | −0.523 / −0.252 | −0.001, range −0.042 to +0.036 |
| Active − quiet | +0.824 / +0.406 | +1.605 / +1.570 | +0.494, range +0.29 to +0.72 |
| Flank − quiet | +0.322 / +0.157 | +0.549 / +0.532 | +0.325 |
| Quiet intergenic − genic | +0.052 / +0.069 | +0.031 / −0.015 | +0.084 |
| Input (one pair), domains − quiet | +0.075 | | |

**Cerebellar shares re-expressed under global scales.** Source: [cerebellum_mapping.tsv](results/cerebellum_mapping.tsv). The identity log2 calibrated(G) = log2 share(G) + log2 total is exact for each library.

| Scenario, log2 total | Domains | Quiet | Active | Flank |
|---|---:|---:|---:|---:|
| Constant total, 0 | −0.165 | −0.164 | +0.330 | +0.161 |
| Domains unchanged, +0.165 | 0.000 | +0.001 | +0.494 | +0.326 |
| ESC rep1 total, +1.434 | +1.269 | +1.270 | +1.764 | +1.595 |
| ESC rep2 total, +1.716 | +1.552 | +1.552 | +2.046 | +1.878 |

## Sensitivities and checks

* **Mask and fragment mode.** Across 3 masks × 2 modes, H2AK119ub domains minus quiet ranges from −0.422 to −0.454 in rep1 and from −0.448 to −0.473 in rep2. The closest cerebellar analog (unique fragments, `lab` mask) gives −0.454 and −0.472.
* **Cross-submission pairing** ([cross_pairs.tsv](results/cross_pairs.tsv)). The H2AK119ub domain-minus-quiet contrast stays between −0.35 and −0.53 in all four WT × KO pairings. Calibrated H3K27me3 changes are unusable across submissions: the domain change ranges from −1.38 to +1.48, because WT rep1 and rep2 differ 2.6-fold in fly fraction (102,142 vs 38,689 fly fragments). The H3K27me3 share contrast stays between −0.21 and −0.56. **Spike calibration depends on batch-matched pairing. The share contrast does not.**
* **Spike sampling.** The delete-one-block SE of the calibrated H2AK119ub total is 0.022 (rep1) and 0.031 (rep2), on 10,707/5,118 and 11,240/4,432 fly fragments (WT/KO) ([spike_block_se.tsv](results/spike_block_se.tsv)). The fly-only variant, without the input term, gives calibrated changes 0.31 log2 lower. Every H2AK119ub class remains positive, whereas the H3K27me3 domain change becomes −0.26 ([effect_summary.tsv](results/effect_summary.tsv)).
* **Classes defined from the compared libraries.** This tests the regression-to-the-mean bias that a control-defined class set could introduce in the cerebellum. Repeating everything with H3K27me3 and H2AK119ub peaks taken from the WT-EV rep1 library (`peakset_ev1`) or the rep2 library (`peakset_ev2`) gives H2AK119ub domain-minus-quiet values of −0.524 and −0.481 (ev1) and −0.499 and −0.470 (ev2). Self-selection adds between −0.025 and +0.011. Changing the peak set moves the contrast by up to about 0.1. For H3K27me3, with domains defined from the same library, self-selection adds about −0.07 to −0.08. Results: [results/peakset_ev1/](results/peakset_ev1/), [results/peakset_ev2/](results/peakset_ev2/).
* **Background.** The ESC ChIP libraries are dominated by input-like reads. The WT H2AK119ub deep-quiet share is 0.74 of the input's ([background_fraction.tsv](results/background_fraction.tsv)). Background dilutes every share contrast toward zero, so −0.44 is a *lower bound* on the ESC contrast in the signal itself. The cerebellar null therefore does not reflect weaker sensitivity, unless the cerebellar CUT&RUN libraries contain *more* class-indifferent background than these ChIP libraries. That was not measured, and CUT&RUN has no input.
* **Uniform change in IP efficiency** is the strongest technical alternative for a share pattern. A KO with lower efficiency would lose share in every enriched class, active sites included. In ESC, active sites gain share and the calibrated values rise. In the cerebellum, a mutant with higher efficiency would gain share in domains together with active sites. Domains instead fall with quiet chromatin. Neither pattern fits a uniform change in efficiency.
* **Implementation checks.** Each library's tallies sum exactly to Astra's autosomal and unique totals. Stratum counts match `read_meta` blocks, and the per-block fly counts sum to `fly_only`. An independent interval search reproduces the H3K27me3-painted counts in all 14 libraries for each peak set ([count_checks.tsv](results/count_checks.tsv)). The scale invariance of every contrast is asserted in code. The rerun after the peak-set refactor reproduced [contrasts.tsv](results/contrasts.tsv) byte for byte.

## Limitations

* Two library pairs per genotype from one study, with a single input per genotype. These are technical samples of sequencing archives, not independent clones or deletion events.
* The ESC and cerebellar classes are not identical. ESC uses MACS2 peaks from deep ChIP-seq and H3K27ac alone for "active". The cerebellum uses lab consensus CUT&RUN peaks and H3K27ac, H3K4me3 or ATAC. Cell type, assay (sonication ChIP vs CUT&RUN) and background structure differ. The comparison concerns how the readout behaves, not whether the biology should match.
* A uniform proportional change in all classes is invisible to shares. The cerebellar result excludes the ESC-type *differential* increase, not a global one. Excluding a global increase needs a per-nucleus total, such as the manuscript's western blot or a spike-in or E. coli carry-over calibration.
* H3K36me2 is not a neutral control in this system. It gives domains minus quiet of −0.24 in both pairs.

## Failed or changed steps

There were no failed computations. One refactor added the `--peaks` option. The non-vector rerun was regression-checked against the earlier output (`cmp`, identical). The stronger reviewer (advisor tool) was **rate-limited**, so no independent review was obtained.

## Rerun

```bash
cd /data2/codex/research/investigations/ub_composition/esc_control
export MPLCONFIGDIR=/data2/codex/work/cache/mpl PY=/data2/codex/work/environments/astra/bin/python
$PY code/esc_composition.py labels            # ~1 min; writes work/scratch/opus/esc_control/esc_labels_50bp.npz
$PY code/esc_composition.py counts            # ~15 s; esc_counts.npz plus results/*.tsv
$PY code/summarize_esc.py                     # shares, pairs, contrasts, mapping
$PY code/figure_esc.py
for p in ev1 ev2; do $PY code/esc_composition.py labels --peaks $p; $PY code/esc_composition.py counts --peaks $p; $PY code/summarize_esc.py --peaks $p; done
```

Code: [esc_composition.py](code/esc_composition.py) · [summarize_esc.py](code/summarize_esc.py) · [figure_esc.py](code/figure_esc.py). Logs: [logs/](logs/). Provenance: [label_provenance.json](results/label_provenance.json), [counts_provenance.json](results/counts_provenance.json) (SHA-256 of the labels and of every aligned parquet). Scratch products can be regenerated with the commands above: `work/scratch/opus/esc_control/esc_labels_50bp*.npz` and `esc_counts*.npz`, the latter holding library × mode × mask × chromosome × stratum × class.

## Proposed entry for research/memory/hypotheses.md (for primary to integrate)

**Positive control for the share-composition test in Bap1-KO ESCs.** *Prediction made before inspecting the outcome:* the share method would recover the published pervasive increase as a rise in quiet-chromatin share relative to Polycomb domains. *Test:* E14 EV WT and KO, 2 pairs, Astra's sampled reads, with classes from independent WT non-vector peaks; shares versus ChIP-Rx. *Outcome:* calibrated H2AK119ub rose 2.7–3.3×, with domains rising least. In shares, the quiet share stayed flat while domains fell −0.47 and active sites rose +0.59. The domains-minus-quiet contrast was −0.43 and −0.45 on every scale (H3K27me3 −0.52 and −0.25). The prediction was **partly supported**: the redistribution is detectable as the scale-free contrast, not as a rising quiet share. *Implication:* the cerebellar contrast of −0.001 [−0.053, +0.052] excludes ESC-type differential depletion of domains under the cerebellar class definitions. It cannot exclude a proportional global change. Evidence: this README.


---

# Study - Ub Composition - Verify - Overview

# Independent verification of the adult H2AK119ub composition result

**Verdict.** I wrote a separate implementation, without looking at the original code or results first. It reproduces every adult H2AK119ub date effect in `../results/date_effects.tsv` within 0.003 log2; the largest difference is 0.0028, in active. No date effect or date contrast reaches the 0.02 threshold. Library-level shares do exceed it for two classes, bivalent (mean 0.049) and active (0.025), because of class geometry. The genotype contrast cancels these differences, and they are fully explained below. The headline contrast replicates. The mean over dates of me3_only minus quiet is −0.0007 log2 here and −0.0006 in the original, with per-date differences of at most 0.0004.

When I applied the original's two 50 bp geometric rules to my code, it reproduced every class count in all 12 libraries exactly. The two rules are any-overlap bin painting and the rule that a bin is readable only if at least 50% of its bases are not N. Snapping alone removes the library-level share differences. The 50% readable rule alone accounts for every difference in fragments excluded as unreadable.

Verified by: subagent (Claude Opus 5.5) for the primary Opus investigator, December 19, 2026, 10:13–10:45 UTC.

## What was blind

* `verify_composition.py` was written and run before I opened `../code/*.py`, `../results/*`, `../logs/*` or the counts tables. Inputs were the fragment parquets, the peak BEDs, the gene and gap annotations and the lab FASTA, as specified in the assignment.
* `blind_freeze.txt` records the UTC time (10:22:04) and SHA-256 checksums of the blind script and its outputs, taken before I opened any original file. `sha256sum -c blind_freeze.txt` passes; its first line is a timestamp, which accounts for the one "improperly formatted" warning.
* Some knowledge was shared rather than independent. The class definitions, library-to-genotype map and collection dates come from the primary investigator's brief, which mirrors the original design. So does the fragment extraction upstream, since both implementations read the same `work/retained/fragments/*.parquet`. This check therefore verifies the computation and the geometry. It does not independently verify the choice of classes or the read processing.

## Method (blind implementation)

* **Fragments.** For each library: MAPQ ≥ 30, then deduplication on (ch, left, span), using a packed uint64 key. Midpoint = left + span//2, as a 0-based base. Raw, MAPQ ≥ 30 and unique counts are in `library_shares.tsv`.
* **Classes.** Exact base-level interval arithmetic on chr1–19, using elementary segments between all boundaries, with no bins. Each BED is first restricted to chr1–19 and merged.
  * A = K27ac ∪ K4me3 ∪ ATAC (control); M = K27me3 (control); Ub = K119ub (control).
  * me3_only = M − A; bivalent = M ∩ A; active = A − M; ub_other = Ub − (M ∪ A).
  * flank = (U ± 5,000 bp, clipped) − U, where U = M ∪ A ∪ Ub.
  * quiet_genic = GENCODE vM25 gene spans minus the above; quiet_inter = everything else.
* **Exclusion.** Assembly gaps ∪ runs of N or n ≥ 50 bp in `/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa`, removed last from every class. The FASTA has no lowercase n. N-runs ≥ 50 bp cover 1,094,541,142 bp, which with gaps gives 1,094,541,187 bp (44.4% of autosomal length). The partition plus the exclusion sums exactly to the autosomal length, 2,462,745,373 bp. Fragments whose midpoint falls on an excluded base are dropped from the denominator.
* **Statistic.** share = class count / sum of the seven classes. For each date, the statistic is mean log2(share) over mutants minus mean log2(share) over controls, followed by the equal-weight mean over the four dates. The overlays are the DiffBind adult `K119ub_fullpeak_up.bed` and `_down.bed`, which do not overlap each other. Their counts are expressed over the same seven-class denominator, both restricted to readable bases (`ub_up`) and over all fragments (`ub_up_any`, the original's convention).

## Blind results (`date_effects.tsv`)

| class | 2023-09-27 | 2024-01-03 | 2024-07-25 | 2025-05-14 | mean | original mean |
|---|---:|---:|---:|---:|---:|---:|
| me3_only | −0.102 | −0.245 | −0.161 | −0.150 | −0.164 | −0.165 |
| bivalent | −0.234 | −0.102 | −0.103 | −0.184 | −0.156 | −0.154 |
| active | +0.154 | +0.517 | +0.371 | +0.285 | +0.332 | +0.330 |
| ub_other | +0.250 | +0.241 | +0.151 | +0.150 | +0.198 | +0.199 |
| flank | +0.167 | +0.210 | +0.142 | +0.130 | +0.162 | +0.161 |
| quiet_genic | −0.189 | −0.230 | −0.221 | −0.199 | −0.210 | −0.210 |
| quiet_inter | −0.098 | −0.183 | −0.136 | −0.089 | −0.126 | −0.127 |
| quiet (genic + inter) | −0.138 | −0.203 | −0.174 | −0.139 | −0.164 | −0.164 |
| **me3_only − quiet** | +0.036 | −0.042 | +0.014 | −0.010 | **−0.0007** | −0.0006 |
| me3_only − active | −0.256 | −0.763 | −0.532 | −0.435 | −0.496 | −0.494 |
| overlay: DiffBind up | +0.718 | +0.800 | +0.651 | +0.676 | +0.711 | +0.711 |
| overlay: DiffBind down | −0.515 | −0.549 | −0.439 | −0.544 | −0.512 | −0.512 |

* **Label check.** The share in DiffBind up peaks rises and the share in down peaks falls on every date, so the SRR-to-genotype mapping agrees with the DiffBind direction.
* **Reference sensitivity** (`contrasts.tsv`; my observation, not a reproduction of an original claim). The near-zero me3_only − quiet = −0.0007 averages two contrasts of opposite sign. me3_only − quiet_inter is negative on all four dates (−0.004, −0.063, −0.025, −0.061; mean −0.038). me3_only − quiet_genic is positive on three of four (+0.087, −0.015, +0.060, +0.050; mean +0.045). Against intergenic quiet chromatin, me3_only loses slightly more share in mutants on every date, but the first date is only −0.004 and there are four dates. Against genic quiet chromatin it loses less. "No excess loss from Polycomb-only domains beyond quiet chromatin" therefore holds for the combined quiet reference. Its direction depends on which quiet subclass serves as the reference.
* **Sample sizes.** Dates contribute 1, 1, 2 and 2 libraries per genotype. The four date contrasts are the experimental units.

## Comparison with the original and the source of every discrepancy

* **Fragment counts.** Raw, MAPQ ≥ 30 and unique counts are identical in all 12 libraries. Genotype and date assignments are identical. My readable denominators are 0.04–0.11% larger.
* **Library-level shares** (`comparison_library_shares.tsv`, log2 of mine / original). The bivalent share is lower by 0.049 on average (maximum 0.051). Active is lower by 0.025 (maximum 0.028) and ub_other higher by 0.012. All other classes differ by less than 0.005. The readable-restricted overlays differ by at most 0.0053 (up) and 0.0057 (down); the means are −0.004 and −0.004. These differences cancel in the genotype contrast, because the same class geometry applies to every library.
* **Which definition causes them** (`verify_variants.py`, one change at a time; `comparison_*.tsv`):

| variant | bivalent share | active share | excluded fragments | identical class counts | max date-effect diff |
|---|---:|---:|---:|---:|---:|
| exact (blind) | −0.0485 | −0.0248 | differ, up to 30,412 | 0/12 | 0.0028 |
| snap peaks, genes and flank to the 50 bp grid | −0.0002 | −0.0002 | differ | 0/12 | 0.0004 |
| 50% readable bins plus gap-touching bins only | −0.0482 | −0.0246 | identical | 0/12 | 0.0028 |
| both rules | 0 | 0 | identical | **12/12** | **0** |

* **Explanation.** The original paints any 50 bp bin touched by a peak, so each class edge extends outward by up to 49 bp. For bivalent, a bin also counts when an H3K27me3 peak and an active peak fall in the same bin without overlapping at base level. Painting alone adds 4.5% to bivalent territory and 1.9% to active (`variant_class_bp.tsv`, snap vs exact). Together with the 50% readable rule the net differences are 4.1% (1,918,050 vs 1,842,560 bp) and 1.3%. The corresponding share differences are 3.4% for bivalent (2^0.0485) and 1.7% for active (2^0.0248).
* **Exclusion.** The original's bin rule (< 50% non-N in a 50 bp bin, or touching a gap) excludes 21.9 Mb more than exact N-runs ≥ 50 bp. Under it, every library's excluded fragment count matches the original exactly.
* **End-of-chromosome padding.** The remaining 427 bp in `bp_unreadable` comes from the original multiplying bin counts by 50 for the partial last bin of each chromosome.
* **Conclusion on discrepancies.** No date effect differs by more than 0.02 log2; the largest difference is 0.0028, in active. No discrepancy needed explanation beyond these two rules.

## Limits

* Both implementations measure shares of fragments within a library. A share falling can reflect redistribution of reads toward gained classes; it does not establish an absolute per-nucleus loss. A me3_only change equal to the quiet change is a statement about composition, not about absolute H2AK119ub.
* Four collection dates are the replication units. No interval or test is computed here.
* I verified only the H2AK119ubLate rows of the original tables. The original also contains H3K27ac, H3K4me3 and H3K27me1 libraries and a newer `crosstab.py`, which I did not check.

## Rerun

```bash
cd /data2/codex/research/investigations/ub_composition/verify
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MPLCONFIGDIR=/data2/codex/work/cache/mpl
PY=/data2/codex/work/environments/astra/bin/python
$PY -I verify_composition.py --out . --scratch /data2/codex/work/scratch/opus/verify   # ~5 min, blind result
$PY -I verify_variants.py --out .                                                       # ~20 min, four geometries
$PY -I compare.py | tee compare.log                                                     # comparison tables
```

Environment: astra Python 3.12, with numpy, pandas and pyarrow. Arrow threads are capped at 8. bioframe is not used; the interval arithmetic is implemented in numpy in `verify_composition.py` (`merge`, `contains` and `build_partition`) and checked by the exact partition-sum test. Logs: `run.log`, `variants.log` and `compare.log`.

## Original files compared (pinned)

The original folder was changing while I worked: `crosstab.py` and `crosstab_*` appeared at 10:14–10:15 UTC. My comparison refers to these versions.

```
fac2ef3075dc19c7280e13d81aef8591fe8decf8e320503105f5e1888e8fdb4f  results/date_effects.tsv          (mtime 10:05:45)
6de3254b38500482cffc1c03b6cb9a08c7a4f629a048ce48341534f87c12a585  results/library_shares.tsv        (10:05:45)
528e799b9058cbf30ca3fbde056ff1e9408986930862114f118262337ea2efea  results/counts_H2AK119ubLate.tsv  (10:05:28)
c4137a03f4a692212bbe96d672690550d1ba5956ad053a82b39704277904bb11  results/counts_H2AK119ubLate_territory.tsv
3b141e83360760c92a55e18aa0f7e32f249558a0aab769d58756125cd6c3ade9  code/composition.py               (10:03:08)
c7bac2da4b8ec8b8646a5bcd8b35ed8ca927b735a37087f134d94bb6364a2ede  code/summarize.py                 (10:05:42)
```

## Files

* `verify_composition.py`: blind implementation.
* `verify_variants.py`: one-rule-at-a-time variants, written after reading the original.
* `compare.py`: comparison tables.
* `library_shares.tsv`, `date_effects.tsv`, `contrasts.tsv`, `class_bp.tsv` and `set_bp.tsv`: blind outputs.
* `variant_*.tsv`: per-variant shares, effects and territory.
* `comparison_*.tsv`: differences from the original.
* `blind_freeze.txt`: blind-stage checksums.

## Proposed entry for the hypotheses register (for the primary investigator)

* **Question.** Does the adult H2AK119ub share result (me3_only loses share like quiet chromatin, while active, ub_other and flank gain) depend on the 50 bp binning or on implementation details?
* **Test.** A blind exact-interval reimplementation, followed by one-rule-at-a-time emulation of the original.
* **Outcome.** The original reproduces in every date effect within 0.003 log2. me3_only − quiet = −0.0007 (blind) vs −0.0006 (original). Applying both original 50 bp rules gives identical class counts in 12/12 libraries.
* **Caveat.** The direction of me3_only relative to the quiet subclasses depends on the reference. Against intergenic it is −0.038, negative on 4/4 dates. Against genic it is +0.045, positive on 3/4 dates.
