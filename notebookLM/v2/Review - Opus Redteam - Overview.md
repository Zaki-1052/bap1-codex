# Review - Opus Redteam - Overview

<!-- research/reviews/opus_redteam/README.md -->
# Adversarial review of three H2AK119ub composition claims

Opus 5.5 red-team subagent for the primary Opus investigator. December 19, 2026, 11:20–12:10 UTC. I tried to refute three claims in [investigations/ub_composition](../../investigations/ub_composition/README.md).

- Lab data, the investigator's files and the shared spike BAMs were read in place.
- Writes went only to this folder and to `work/scratch/opus/redteam/`.
- No messages were sent. The hypothesis register was not edited; proposed entries are at the end.

| Claim | Verdict | Main reason |
|---|---|---|
| 1. Lab percentile normalization lowers mutants by ~0.28 log2 because gained peaks dominate the mutant 99th percentile. Domain "loss" on the lab scale (−0.435) is matched in quiet chromatin (−0.436). The immunoblot supports the depth scale. | **Offset and mechanism survive, with a smaller non-circular share. "Matched" and the immunoblot clause are weakened.** | The gate reproduces the lab exactly: all 12 p99 = 8.49, offset −0.276. Excluding control-defined active, flank and ub_other bins removes 36–58% of the offset. Excluding DiffBind-up peaks (circular) removes 75–100%. "Matched" is the depth-scale −0.165 vs −0.163 plus a constant. An unquantified blot cannot resolve 17%. The E. coli carry-over points the other way (+0.23). |
| 2. On the depth scale the share rises at active elements, scaling with control H3K27ac. The gain is nucleosomal, peaks 1–2 kb from summits and is not an accessibility artifact. | **Survives. Cell autonomy is untestable with these elements.** | Scaling holds in every fragment-length class, width tertile and control-ub tertile, and in a digestion-matched library pair. It is strongest at acetylated elements with no accessible atlas CRE. 17,813 of 17,831 CRE-overlapping elements draw ≥50% of P63 accessibility from granule nuclei. H3K27me1 from other animals shows an element-body (not kilobase) gain that also scales with H3K27ac. |
| 3. Quiet chromatin carries a reproducible, H2AK119ub-specific megabase map, not explained by density, GC or readability. | **Survives genetic background, sex, mappability, digestion and copy number. The quoted density fraction and the loss-tail specificity are weakened.** | No congenic or segregating haplotype drives the map: dosage test null, r with mismatch map −0.02. Density alone explains 28–31%, as reported. A generic background proxy (H3K4me3 quiet density) raises this to 38–50%. Residuals still replicate (r 0.94–0.97). The loss tail sits in low-mappability clusters. One same-animal H3K27ac pair shares it. |

## Claim 1: the lab scale

**Method.** I read the 12 plotted tracks (`/data/rs_256/genomewide_plots/H2AK119ub{Ctrl,Mut}N.bw`) into 50 bp bins.

For a per-library statistic N, the offset that equalizing N places on mutants relative to equal readable-autosome totals T is:

> mean over dates of Δgenotype log2(T/N)

This is invariant to per-library factors, so the chained lab runs cancel.

- Code: [claim1_gate.py](code/claim1_gate.py), which uses the lab's own bin set (chr1–19 + chrX, union-nonzero, `manual.mask.ultimate.bed` removed), and [claim1_quantiles.py](code/claim1_quantiles.py), which uses readable autosomes.
- Results: [gate offsets](results/claim1_gate_offsets.tsv), [quantile offsets](results/claim1_implied_offsets.tsv) and [top-1% composition](results/claim1_top1pct_composition.tsv).

**Gate.** On the lab's bin set all 12 tracks have p99 exactly 8.49. The implied offset equals the lab offset on every date: −0.299, −0.435, −0.170 and −0.200, mean −0.276. Since the final run equalizes p99, the offset is fixed by the final track shapes. The chained provenance affects only the Methods "<10%" statement. On readable autosomes alone the p99s differ by ±2% and give −0.248.

**Which bins set the offset** (lab bin set, p99 equalized):

| Population for the 99th percentile | Offset |
|---|---:|
| all bins (lab) | −0.276 |
| excluding control active + flank (control labels only) | −0.178 |
| also excluding control ub_other (control labels only) | −0.116 |
| readable autosomes, excluding DiffBind-up ±1 kb (called from these libraries; an upper bound on removal) | −0.064 |
| readable autosomes, excluding DiffBind-up ±1 kb and control active + flank | −0.002 |
| control me3_only bins only | +0.126 |
| control ub_other bins only | −0.294 |

- **The mechanism is confirmed, but the non-circular part is smaller than the write-up implies.**
  - Control-defined classes account for 36–58% of the offset.
  - The rest comes from the upper tail of control-quiet chromatin, where mutants have new peaks. The quiet-only p99 gives −0.23, which disappears once DiffBind-up peaks are excluded.
  - Mutant top-1% bins are 45–60% DiffBind-up peaks, against 18–26% in controls. They are 15–21% control me3_only, against 28–41% in controls.
- **"About 0.28 for every mutant library" overstates uniformity.** The per-date offsets range from −0.17 to −0.44.
- **"Matched in quiet chromatin" carries no information beyond the depth scale.** A single per-library factor adds the same constant to every class. The lab-scale −0.435 against −0.436 is therefore just the depth-scale −0.165 against −0.163 plus the offset. That depth-scale equality depends on the comparator:
  - quiet intergenic −0.126 and quiet genic −0.210;
  - −0.33 to −0.38 extra loss at matched density;
  - +0.08 to +0.16 against the local ±250 kb surround.
- **Percentile scales have no privileged status.** In signal-rich classes, high-quantile (≥0.95) scales range from +0.13 (control me3_only cores) to about −0.42 (flank). I ignore low quantiles because unextended read coverage there is in read quanta. If Polycomb-domain cores were the invariant reference, mutants would move up, which is the opposite sign to the lab scale.
- **The blot clause is the weakest part.** The manuscript (bap1-paper.md lines 114 and 499; Figure S1C legend) shows one unquantified immunoblot, which cannot resolve a 17–21% difference.
  - "Total unchanged" maps onto the depth scale only if the non-H2AK119ub background fraction is equal between genotypes.
  - The lab scale could equal the true specific-signal scale with unchanged total only if mutant libraries carried less background, for example 30% in controls against about 15% in mutants. No measurement here supports such a difference.
- **The only orthogonal handle disagrees with the lab scale.** This is the primary's E. coli carry-over expansion ([date_differences.tsv](../../investigations/ub_composition/spike/results/expansion/date_differences.tsv)); I did not rerun it.
  - Mutant − control log2(mouse/E. coli) is −0.02, +0.32, +0.42 and +0.18 by date, mean +0.225.
  - Its per-date gap from the lab offset is +0.28, +0.75, +0.59 and +0.38 (mean +0.50, paired t ≈ 4.7 on 3 df, my arithmetic).
  - This assumes a constant carry-over and equal nuclei input per reaction within a date. Neither is verified. E. coli abundance varies about 100-fold between dates.
  - The same handle gives −0.30 for H3K27me1 on both of its dates.

## Claim 2: activity-scaled gain at control H3K27ac elements

**Method.**
- One pass over each adult parquet: [count_all.py](code/count_all.py).
- Unique fragments at MAPQ≥30 were counted in the 19,050 `base_ok` element bodies and in a 0–2 kb outer ring, split by fragment length into <120, 120–250 and >250 bp.
- Estimator: ratio of pooled sums per date, with readable totals taken within the same length class, averaged over dates. This avoids averaging per-element logs with a +0.5 pseudocount, as `level_strata.py` does.
- Code: [claim2_activity.py](code/claim2_activity.py), [claim2_pairs.py](code/claim2_pairs.py), [claim2_granule_access.py](code/claim2_granule_access.py) and [claim2_granule_share.py](code/claim2_granule_share.py). Log: [claim2_log.txt](results/claim2_log.txt).

| Test | Result (lowest → highest control-ac decile or quintile) | File |
|---|---|---|
| Ratio of sums, by control ac CPM decile | +0.14 → +0.51 (investigator's estimator: +0.06 → +0.44) | [decile effects](results/claim2_decile_effects.tsv) |
| By ac density, CPM per kb (CPM correlates with width, ρ 0.62) | +0.06 → +0.74; monotone on all 4 dates | same |
| Within fragment class (density deciles) | sub +0.03 → +0.68, mono +0.06 → +0.83, di +0.02 → +0.64; ring, mono +0.12 → +0.97 | same |
| Width tertile × density quintile | rises in every tertile (narrow +0.19 → +0.59, wide +0.06 → +0.64) | [width_density](results/claim2_width_density.tsv) |
| Control-ub tertile (selection dates) × density, held out | low ub +0.01 → +0.68; high ub +0.18 → +0.62 | [ub_level](results/claim2_ub_level_by_ac.tsv) |
| Digestion | Library subnucleosomal fraction ranges 0.19–0.56. On 2023-09-27 the control median fragment is 91 bp and the mutant's 131 bp. The digestion-matched pair Mut6/Ctrl6 (Δsub −0.006) shows the full gradient: top − bottom decile +0.69, mono +0.74. Same-date pairs with opposite Δsub give the same gain (0.32–0.34). Across dates, the overall gain follows Δsub (n = 4, descriptive). | [fragment length](results/claim2_fragment_length_by_library.tsv), [pairs](results/claim2_library_pairs.tsv) |
| Acetylated elements with no accessible atlas CRE | +0.22 → +1.03, the steepest of any group | [granule_access](results/claim2_granule_access.tsv) |
| Other marks, by ac density decile | H3K27me1 from other animals: body +0.05 → +0.34 (mono +0.06 → +0.41), ring about −0.05. H3K4me3 +0.09 → −0.07. H3K27ac +0.20 → −0.43. | decile effects |
| Granule share of P63 accessibility (abundance-weighted) | Granule nuclei give 90% of P63 atlas counts. Of 17,831 CRE-overlapping elements, only 18 have a granule share below 0.5 and 105 below 0.7. In the 0.7–0.85 band the gain still scales: +0.05 → +0.51. | [granule_share](results/claim2_granule_share.tsv) |

**Verdict: survives.**
- The gain and its scaling are not explained by accessibility, digestion, element width, the estimator or control H2AK119ub level.
- The steepest scaling is at acetylated elements without any accessible CRE. That argues against an accessibility artifact.
- An earlier version of this review read low-granule-CPM "non-recombined marker" elements as evidence against cell autonomy. That was wrong: weighted by abundance, they still draw most of their accessibility from granule nuclei. Cell autonomy cannot be tested with control H3K27ac elements, because nearly all of them are granule-dominated.

**H3K27me1 parallel.** H3K27me1 from other animals also gains share in element bodies in proportion to control H3K27ac. Two readings fit:
- a change in H3K27 state where acetylation falls, which is biological;
- a mark-specific technical shift.

A generic shift is not supported, because H3K4me3 and H3K27ac run the other way. The kilobase ring component is H2AK119ub-specific.

I did not re-derive "peaks 1–2 kb from summits"; ring > body is consistent with it.

## Claim 3: the megabase map

**Method.**
- Exact reproduction of the investigator's per-date 1 Mb maps: r = 1.000 on 2,343 bins.
- Mismatch rates per Mb from the 21 subsampled spike BAMs (about 0.07×, full mm10, base quality ≥30, 3 bp end trim): [mismatch_bins.py](code/mismatch_bins.py) and [haplotype_scan.py](code/haplotype_scan.py).
- Code for the remaining checks: [claim3_maps.py](code/claim3_maps.py), [haplotype_vs_map.py](code/haplotype_vs_map.py), [claim3_followup.py](code/claim3_followup.py), [claim3_length_maps.py](code/claim3_length_maps.py) and [claim3_ac_tail.py](code/claim3_ac_tail.py).
- Logs: [claim3_log.txt](results/claim3_log.txt) and [claim3_followup_log.txt](results/claim3_followup_log.txt).

**Genetic background.** Mismatch-rate blocks are consistent with segregating non-B6 haplotypes; the strain is unidentified. This needs independent verification (see below).
- **chr8 30–43 Mb** (the lab's "Math1cre_haplotype_block"): O/E 14–46 in all 10 mutant libraries and 16–34 in 8 of 11 control libraries. It is near 1 only in Ctrl5, Ctrl6 and H3K27me1 Ctrl3.
- **chr8 68–72 Mb**: block-median O/E 9–24 in all 10 mutant libraries and in 6 of 11 controls. It is therefore not specifically Cre-linked in this sample.
- **chr14 85–100 Mb**: recurs in the 2024-01-03 control libraries of three antibodies (ub Ctrl2, ac Ctrl1, me3 Ctrl1, probably one animal). It also appears in H3K27me1 Ctrl2, Mut1 and Mut2. This recurrence is an internal replication.
- **Other blocks** on chr1, 4, 5, 6, 7, 9, 10, 12 and 18 segregate in both genotypes ([blocks](results/haplotype_blocks_by_library.tsv), [O/E matrix](results/haplotype_oe_by_library.tsv.gz)).

None of this drives the map:
- **Cre-linked and Bap1 regions.** On the unexcluded quiet map, chr8 30–43 is +0.14 (z = 0.45 per-bin SD), chr8 64–72 is −0.21, and chr14 26–36 around Bap1 is +0.01.
- **Correlations without chr8 and chr14.** Dropping both chromosomes leaves the between-date r at 0.91–0.96.
- **Chromosome means** explain 7.7% of the map. The within-chromosome r between disjoint date pairs is 0.95–0.98.
- **Per-date haplotype dosage** (mutant − control O/E) does not predict a date's deviation from the other dates: Spearman −0.07 to +0.01. Where the dosage difference is 5 or more, deviations stay within ±0.07 ([haplotype_vs_map.tsv](results/haplotype_vs_map.tsv)).
- **Mismatch difference against the map**: r = −0.02.

**Sex.** Same-sex date pairs correlate most (0.964 and 0.959 against 0.910–0.946). After removing each date's amplitude, two female-minus-male difference maps can be formed from disjoint dates, and they correlate at 0.50 and 0.50. The only independent within-sex contrast (F1 − F2 against M1 − M2) gives −0.05. The other partition values (−0.27, −0.23) are algebraic mirrors of the sex result, not nulls ([sex partitions](results/claim3_sex_partitions.tsv)). A sex- or date-pair-associated component of SD about 0.10 therefore sits on a shared map of SD 0.31. With four dates this is suggestive only.

**Mappability and digestion.**
- Whole-bin maps from MAPQ≥30 and from any-MAPQ fragments correlate at r 0.993. The 20 strongest loss bins average −0.86 and −0.79 respectively.
- Sub- and mononucleosomal maps agree (r 0.98; held-out cross-class r 0.88–0.96) ([length-class maps](results/claim3_length_class_maps.tsv.gz)).
- Per-date map amplitude (1.24, 0.98, 0.79, 0.93) does not follow the date's active-class gain.
- All 20 strongest loss bins lie in the top 16% of bins by MAPQ<30 fraction (mean percentile 0.94).

**Copy number and cross-mark sharing** ([tails](results/claim3_tail_other_marks.tsv)).
- At the 100 strongest gain bins, H3K27me1 from other animals falls (excess −0.47 and −0.59) and H3K27ac falls on all three dates. Copy number would raise every mark.
- At the loss tail, independent-animal H3K27ac (2024-08-12, 2025-04-01) and same-animal H3K4me3 show no excess.
- The **2024-01-03 H3K27ac pair** was born the same day as the ub pair and probably comes from the same animals. It shows −0.54 excess at both the 20 and the 100 strongest loss bins. A preparation-level, antibody-independent contribution is therefore possible on at least one date.
- The global cross-mark r of −0.15 hides this. In the two least-mappable deciles, r(ub, ac) is +0.10 to +0.14.

**Density** ([background model](results/claim3_background_model.tsv)). Residuals replicate between disjoint date pairs at r 0.94–0.97 in every model.

| Model | R² |
|---|---:|
| Control ub quiet density alone (reproduces the investigator) | 0.28–0.31 |
| Plus H3K4me3 quiet density as a generic background proxy | 0.38–0.50 |
| Plus MAPQ<30 and readable fraction | 0.42–0.54 |
| Plus H3K27me1 and H3K27ac quiet density (chromatin-state covariates, not technical) | 0.49–0.59 |

The fraction relevant to signal-to-background is the 38–50%. "Not explained by density" holds in the sense that reproducible structure remains. An antibody-specific genotype difference in signal-to-background is not excluded, as the investigator also noted.

**Verdict.** Claim 3 survives. Three corrections:
1. Quote 38–50% for density plus a generic background proxy.
2. Note the low-mappability loss tail and the 2024-01-03 cross-mark sharing.
3. Note a minor replicating sex- or date-pair component.

## Proposed changes to the write-up

1. **Claim 1.**
   - Replace "the immunoblot supports the depth scale" with "the absolute scale is unidentified". Add that the E. coli carry-over, under a constant-carry-over assumption, favours a mutant total at or above depth (+0.23, CI −0.08 to +0.53).
   - Report that control-defined classes account for 36–58% of the offset; the rest comes from mutant-gained peaks in control-quiet chromatin.
   - Present "matched in quiet chromatin" as a depth-scale, comparator-dependent fact.
2. **Claim 2.**
   - Add the length-class, width, ub-level and digestion-matched results, and the no-CRE scaling.
   - State that cell autonomy is untestable with control H3K27ac elements.
   - Report the H3K27me1 element-body parallel with both readings.
3. **Claim 3.** Revise the density fraction, the loss-tail caveats and the sex component as above.
4. **Cre artifact list.** The lab's chr8 30–43 "Cre haplotype" segregates in controls too.
5. **Background.** The "C57BL/6" background carries several segregating non-B6 blocks. They matter for allele- or mappability-sensitive analyses.

## Proposed entries for the hypothesis register

These are for the primary to integrate. I did not edit `memory/hypotheses.md`.

- **RT1 (prediction made before inspection).** "If gained peaks drive the lab offset, removing them from the percentile population removes the offset."
  - Outcome: control-label exclusions give −0.178 and −0.116; DiffBind-up exclusion gives −0.064 and −0.002.
  - Supported, with the non-circular share at 36–58%.
- **RT2 (post hoc).** "The lab scale is not anchored by the blot."
  - Outcome: an unquantified blot. The E. coli handle gives +0.23 against the lab's −0.28.
  - Lab scale unsupported; absolute scale unidentified.
- **RT3 (prediction).** "A digestion or accessibility artifact would vanish in mononucleosomal fragments and in a digestion-matched pair."
  - Outcome: it persists in both (mono top − bottom +0.74; matched pair +0.69).
  - Artifact rejected.
- **RT4 (prediction).** "If the gain needs activity in deleted cells, low-granule-share elements will not scale."
  - Outcome: untestable. Only 18 of 17,831 elements fall below 0.5.
  - Inconclusive by design.
- **RT5 (prediction).** "A genotype-linked congenic interval would concentrate the 1 Mb map on chr8 or chr14 and track per-date haplotype dosage."
  - Outcome: no concentration; dosage Spearman −0.07 to +0.01.
  - Rejected.
  - Side observation: segregating non-B6 blocks on at least 12 autosomes, including chr8 30–43 in most controls.
- **RT6 (post hoc).** "The megabase loss tail is generic across antibodies."
  - Outcome: present only in the same-date 2024-01-03 H3K27ac pair; absent in independent-animal H3K27ac and same-animal H3K4me3.
  - Partly generic on one date.
- **RT7 (post hoc).** "The map is sex-specific."
  - Outcome: the shared map dominates; a sex- or date-pair component replicates at r 0.50.
  - Suggestive only.

## Limits of this review

- **Mismatch scan.** The BAMs are about 0.07× subsamples, and ub Ctrl1 and Mut3 are missing. The chr8 positive control shows adequate power for megabase blocks, not for short segments. Mismatch blocks are an indirect genotype call: there was no variant calling and no strain assignment. They should be confirmed independently, for example by calling variants at known 129/FVB SNPs on full-depth BAMs.
- **Units.** Map and decile analyses use collection dates as units (n = 4 for ub). Date-level correlations are descriptive.
- **E. coli.** I did not rerun the E. coli pipeline. Its use here depends on the primary's assumptions.

## Rerun

```
S=/data2/codex/work/scratch/opus/redteam; C=/data2/codex/research/reviews/opus_redteam/code; P=/data2/codex/work/environments/astra/bin/python
cd $S && bash $C/run_counts.sh && bash $C/run_mism.sh          # count_all.py over 37 parquets; mismatch_bins.py over spike mouse_sub BAMs
$P -I $C/claim1_gate.py; $P -I $C/claim1_quantiles.py
$P -I $C/claim2_activity.py; $P -I $C/claim2_pairs.py; $P -I $C/claim2_granule_access.py; $P -I $C/claim2_granule_share.py
$P -I $C/claim3_maps.py; $P -I $C/haplotype_scan.py; $P -I $C/haplotype_vs_map.py; $P -I $C/claim3_followup.py
$P -I $C/claim3_length_maps.py; $P -I $C/claim3_ac_tail.py
```

- The run scripts expect `bamlist.txt` and `srr_names.txt` in `$S`.
- H3K27me1 Mut2 and Mut3 were rerun after their BAMs finished writing.
- Environment: the astra prefix, with numpy 2.3.5, pandas 2.3.3, scipy 1.18.1 and pysam 0.24.1.
