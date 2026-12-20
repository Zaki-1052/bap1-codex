# Review - Opus Audit - Igg New - Verify - Overview

Source file: research/reviews/opus_audit/igg_new/verify/README.md
# Adversarial verification of audit unit igg_new

Verifier delegate of primary Opus, December 19, 2026, 20:19–20:45 UTC. I checked [the unit's report](../README.md) on Cole's IgG bigWigs (`repos/new/igv/IgGnegCtrl{1,2}.bw`). I tried to refute every finding rated major or minor, using my own code. I did not import the unit's scripts or read its result tables as inputs. All scripts are in [code/](code/) and all UTC-stamped logs in [logs/](logs/). They ran with `/data2/codex/work/environments/astra/bin/python -I` on at most 4 threads.

## Verdicts in brief

| Finding | Severity (unit) | Verdict | Correction |
|---|---|---|---|
| IGG1: Cole's IgG bigWigs are the O5 files | major | **confirmed** | None. It is preventive: no published text yet treats them as new evidence, but the [handoff](../../../../OPUS_HANDOFF.md) line 42 says "new IgG controls" and [pi_notes](../../../../memory/pi_notes.md) line 31 plans to "redo O5 with them". |
| IGG2: neither IgG track is a Bap1 mutant | minor | **confirmed** | Conclusion stands on the separate per-track tests. IgG2's P is 4e-5 with its single core stack removed, and 0.045 under the most conservative count, not <1e-5. The "two ratios agree, so not one of each" argument is not decisive. Withdraw it. |
| IGG4: O5 enrichment range and unmarked share inflated by pileups | minor | **partly confirmed** | The unmarked share was inflated. The class range was *compressed*, not inflated, by the pileups. The lab blacklist alone causes the change; capping adds almost nothing. The "288,899 bins" are blacklist plus Cre including unreadable bins. The blacklist covers 12,308 readable autosomal bins. |
| IGG5: the uncapped IgG megabase bound is spuriously low | minor | **confirmed** | Small fix: the control MAPQ≥30 enrichment in the chr14/chr7 windows runs 0.036–0.154, not 0.04–0.14. |
| IGG3, IGG6 (notes) | note | spot-checked | Atoh1 53.9/49.8× reproduces. The 1 Mb map correlation is near zero with or without masking (−0.03 masked, −0.01 unmasked). SD 0.11 and IgG1–IgG2 r 0.72 hold **only with blacklist masking**. Unmasked they are SD 0.36 and r 0.97, driven by pileups the two tracks share. |

No headline O4 or O5 conclusion changes.

## Inputs

- IgG tracks: `/data2/codex/repos/new/igv/IgGnegCtrl{1,2}.bw`; for identity, `/media/rs_256/pearson_corr/IgG_aligned_reads_ctrl.bw` and `/media/rs_256/anjali_tests/pearson_corr/IgG_aligned_reads_{ctrl,mut}.bw`.
- Class labels: `/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz` (O1 encoding: codes 0–6 readable classes, 7 unreadable).
- Masks: `/data2/rs_256/workdir/Func_annotation_v2/250123blacklist.bed` (255 intervals, 2.14 Mb); `repos/mariner_hi-c/tads/cre_artifact_blacklist.bed`; lab hard-masked mm10 `/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa`.
- Adult H2AK119ub fragments: `/data2/codex/work/retained/fragments/*.parquet` (12 libraries, MAPQ≥30, unique on ch/left/span, assigned by midpoint).
- Genotype calibration:
  - plotted adult lab tracks `/data/rs_256/genomewide_plots/{ATAC,H2AK119ub}{ctrl/Ctrl,mut/Mut}{1-6}.bw`;
  - P12 fragment files `/data2/codex/work/retained/opus/fragments/{H2AK119ub,H3K27ac,H3K27me3}Early{Ctrl,Mut}{1-4}.parquet` (independent animals, MAPQ≥30, unique).
- Megabase map: `investigations/ub_composition/specific/results/regional_maps_1mb_by_date.tsv.gz`.

## Method and results by finding

### IGG1: identity (confirmed)

[md5.log](md5.log) and [cmp.log](cmp.log):

| File | md5 | Identical to |
|---|---|---|
| IgGnegCtrl1.bw | `a803d4e2b49b59c43e864af04b767dc0` | both copies of `IgG_aligned_reads_ctrl.bw` |
| IgGnegCtrl2.bw | `84c59a53b55cc07c278adf44f003e015` | `anjali_tests/pearson_corr/IgG_aligned_reads_mut.bw` |

- `cmp` confirms both pairs byte for byte.
- `/media/rs_256/pearson_corr/` holds no `IgG_aligned_reads_mut.bw`. O5's code (`igg_background.py` line 23) reads both files from `anjali_tests/`.
- `anjali_tests/pearson_corr/IgG_aligned_ctrl.bw` (md5 `0fa067c2…`, 426 kB) is a different file. Neither the unit nor I examined it.

**Severity.** "Major" fits as a guard on interpretation. No reported number changes. The unit's statement is a preventive correction to planned wording, not to any claim already made.

### IGG2: Bap1 floxed core (confirmed; P-value qualification)

[bap1_check.py](code/bap1_check.py), [log](logs/bap1_check.log), [ratios](results/bap1_ratios_verify.tsv), [500 bp profile](results/bap1_profile_500bp.tsv). Core intervals: [an inline first run](logs/bap1_core_intervals.log), reproduced by script in [followup_checks.py](code/followup_checks.py). Identity commands are in [identity_commands.log](logs/identity_commands.log).

Definitions:
- Core: chr14:31,254,033–31,256,791 (2,704 of 2,758 bp non-N).
- Flanks: 31,243,400–31,253,400 and 31,257,400–31,267,400 (15,433 of 20,000 bp non-N).
- Ratio: signal per non-N bp, core over flanks.

**Ratios reproduce.** IgG1 1.520 and IgG2 2.561 (value·bp). I then counted events in three ways and ran my own exact binomial tests:

| Count definition | IgG1 core/flank | ratio [95% CI] | P(core ≥ obs \| R = 0.35) | IgG2 core/flank | ratio [95% CI] | P(R = 0.35) |
|---|---|---|---|---|---|---|
| value·bp / 300 (unit's conservative) | 9 / 34 | 1.51 [0.64, 3.22] | 6.7e-4 | 15 / 34 | 2.52 [1.27, 4.75] | 6.4e-8 |
| sum of run maxima | 16 / 51 | 1.79 [0.95, 3.19] | 1.0e-6 | 22 / 56 | 2.24 [1.30, 3.73] | 3.4e-10 |
| contiguous runs (most conservative) | 7 / 21 | 1.90 [0.68, 4.65] | 8.7e-4 | 5 / 24 | 1.19 [0.35, 3.18] | **0.024** |

The IgG2 core holds a staggered stack (values 5, 9, 7, 6 across 31,254,150–31,254,350), not a flat block of duplicates. It contributes 1,650 of the 4,532 value·bp in the IgG2 core, and IgG1 has no such stack. After the advisor review I removed only that stack (31,254,100–31,254,550, no N bases) and retested IgG2 ([followup_checks.py](code/followup_checks.py), [followup_pvalues.py](code/followup_pvalues.py), [log](logs/followup_checks.log), [log](logs/followup_pvalues.log)):

| IgG2, stack removed | Core / flank | Ratio [95% CI] | P(R = 0.35) | P(R = 0.5) | P(R = 1) |
|---|---|---|---|---|---|
| value·bp / 300 | 10 / 34 | 2.01 [0.89, 4.17] | 4.0e-5 | 6.2e-4 | 0.047 |
| sum of run maxima | 13 / 56 | 1.59 [0.80, 2.94] | 2.5e-5 | 7.0e-4 | 0.095 |
| runs | 4 / 24 | 1.14 [0.29, 3.32] | 0.045 | 0.12 | 0.49 |

**Is IgG above 1?** Neither ratio is clearly above 1. IgG1's interval includes 1 under every count, and so does IgG2's once the single stack is removed. The excess over 1 in IgG2 is that stack.

**Calibration** ([log](logs/bap1_check.log); pooled P12 counts in [followup_checks.log](logs/followup_checks.log)):

| Group | n | Core/flank ratio, median (range) | Mutant / control |
|---|---|---|---|
| Adult ATAC control | 6 | 0.43 (0.228–0.765) | |
| Adult ATAC mutant | 6 | 0.063 (0.018–0.231) | 0.15 (medians) |
| Adult H2AK119ub control | 6 | 0.65 (0.329–0.953) | |
| Adult H2AK119ub mutant | 6 | 0.090 (0.026–0.216) | 0.14 (medians) |
| P12 H2AK119ub control (fragments) | 4 | 0.57 (0.39–0.88); pooled 25/222 | |
| P12 H2AK119ub mutant (fragments) | 4 | 0.146 (0–0.25); pooled 5/192 | 0.23 [0.07, 0.62] |
| P12 H3K27ac control (fragments) | 4 | 0.33 (0.31–0.40); pooled 28/469 | |
| P12 H3K27ac mutant (fragments) | 4 | 0.086 (0–0.11); pooled 4/301 | 0.22 [0.06, 0.64] |
| P12 H3K27me3 control (fragments) | 4 | 1.30 (0.37–3.80, on 2–12 core fragments); pooled 23/148 | |
| P12 H3K27me3 mutant (fragments) | 4 | 0 (0–0.29); pooled 2/76 | 0.17 [0.02, 0.69] |

- The unit's "known mutants 0.02–0.23" is exact.
- The adult ATAC ranges touch: ATACctrl6 0.228 against ATACmut1 0.231.
- The P12 H3K27me3 rows show how noisy single libraries are at 2–12 core fragments.
- P12 mutant/control ratios (0.17–0.23 pooled) are not clearly different from the adult 0.14–0.15. Their intervals reach 0.62–0.69. The 0.35 threshold sits above all of these point estimates.

**Assessment.**
- *Individual tests carry the conclusion.*
  - IgG1: P(R = 0.35) ≤ 9e-4 under every count.
  - IgG2: 6.4e-8 under the unit's count, 4.0e-5 with the stack removed, and 0.045 under the most conservative count without the stack.
  - All of these test against a deletion-level ratio of 0.35. That threshold assumes an intact IgG core/flank ratio of about 1.5 or less: 0.35 divided by the observed 0.14–0.23 residual gives 1.5–2.5.
  - That assumption is reasonable. Both IgG ratios are compatible with 1. Control marks are below 1 here, because the left flank holds the active Bap1/Phf7 bidirectional promoter (TSS 31,251,4xx). IgG's mild open-chromatin bias (1.25–1.48× at active classes) would also pull an intact IgG ratio below 1, not above.
- *The pairwise argument is not decisive.* The unit argued that the two ratios agree, so one cannot be deleted and the other intact. The IgG1/IgG2 ratio-of-ratios, an approximate conditional binomial, is 0.60 [0.23, 1.46] (value/300), 0.80 [0.39, 1.59] (run maxima) and 1.60 [0.44, 6.39] (runs). A 4–7-fold difference is not excluded under every count. Drop that argument and rely on the individual tests.
- *Both deleted* would need intact IgG ratios of about 4–17 (observed ratio divided by 0.14–0.26). That is implausible for near-uniform background.
- **Verdict: confirmed.** The headline holds: neither track shows a Bap1-deletion signature, so O5's IgG "mut vs ctrl" is not a Bap1 contrast. Corrections to the evidence:
  - IgG2's P should be quoted as 4e-5 (stack removed), or ≤0.045 under the most conservative count, rather than "<1e-5";
  - the pairwise-agreement argument should be withdrawn;
  - "deletion would put IgG at 0.15–0.35 of intact" should read 0.14–0.23 (point estimates; P12 intervals to about 0.65).

### IGG4: class enrichment and masking (partly confirmed)

[classes_verify.py](code/classes_verify.py), [log](logs/classes_verify.log), [class_variants.tsv](results/class_variants.tsv).

I binned the bigWigs per base with `pyBigWig.values` ([cache_bins.py](code/cache_bins.py), [log](logs/cache_bins.log)). That is a third implementation, distinct from O5's `np.add.at` and the unit's cumulative integral.

**O5 reproduces.** Unmasked, IgG1 quiet-intergenic share 0.4019, unmarked share 0.6881, enrichment 0.942–1.371. b bound with control fragment shares 0.6616 (O5 0.662).

Effect of each mask separately (IgG1 / IgG2):

| Mask | Unmarked share | Unmarked enrichment | Class range |
|---|---|---|---|
| all readable (O5) | 0.688 / 0.693 | 0.985 / 0.992 | 0.942–1.371 / 0.946–1.246 |
| cap only (50 bp, 99.99th pct) | 0.678 / 0.683 | 0.971 / 0.978 | 0.969–1.438 / 0.967–1.307 |
| Cre only | 0.687 / 0.692 | 0.985 / 0.993 | 0.942–1.370 / 0.946–1.246 |
| lab blacklist only | 0.671 / 0.676 | 0.960 / 0.968 | 0.942–1.484 / 0.952–1.349 |
| blacklist + Cre | 0.669 / 0.674 | 0.960 / 0.968 | 0.941–1.484 / 0.952–1.349 |
| blacklist + Cre + cap | 0.669 / 0.675 | 0.960 / 0.968 | 0.942–1.477 / 0.952–1.340 |

- **Confirmed.** Masked unmarked share 66.9% and 67.4% on 69.7% of territory, and range 0.94–1.48.
- **Correction 1.** The pileups *compress* the class range. They raise quiet intergenic and lower every other class's relative enrichment. Masking widens the range (bivalent 1.37 → 1.48). The title "range … inflated" is wrong in direction; the unit's own effect line ("range widens") is right.
- **Correction 2.** The whole change comes from the lab blacklist: 12,308 readable autosomal 50 bp bins (0.6 Mb). They hold **7.7%** of each track's readable autosomal IgG signal, 5.9% of it in quiet intergenic bins ([followup_checks.log](logs/followup_checks.log)). Removing that and renormalising reproduces 0.4019 → 0.3716. Capping after masking changes the shares by <0.001. The 13 Mb Cre haplotype block (149,061 readable bins) changes them by <0.002.
- **Correction 3.** The unit README describes "the blacklist (288,899 bins, mostly quiet intergenic)". The unit's own log calls that number "excluded bins (Cre artifact + lab blacklist)" ([classes_maps.log](../logs/classes_maps.log) line 3). The lab blacklist alone spans 42,842 bins (2.14 Mb), and the Cre regions about 263,700 bins. My inference is that 288,899 is their union over all bins, readable or not. Either way, most of those bins are the Cre block, which has no effect.
- All of the unit's numbers for IGG4 reproduce. "Partly" refers to three things: the direction wording on the range, the attribution of the change to capping rather than to the blacklist alone, and the description of the bin count.

**Like-for-like b bound.** Fragment shares were recomputed under the same masks ([b_bounds_verify.tsv](results/b_bounds_verify.tsv), [fragment shares](results/ub_fragment_shares_masks.tsv)).
- With blacklist + Cre: 0.704–0.712 with the IgG shapes, against 0.670 with the territory shape.
- Per control library: 0.654–0.762 masked, 0.609–0.763 over all variants.
- The binding class is always quiet intergenic.
- With masking, the IgG shape gives a slightly *looser* bound than territory. "Not tighter" is confirmed.

### IGG5: megabase bound (confirmed)

[mb_bound_verify.py](code/mb_bound_verify.py), [log](logs/mb_bound_verify.log), [table](results/mb_bound_verify.tsv).

Method, following O4's definitions: 1,468 full 1 Mb windows at least 55% readable, Cre regions excluded. s_k = control MAPQ≥30 fragment enrichment over readable territory. g_k = IgG enrichment on the same bins.

Medians over the six control libraries:

| Shape | 1st pct | 5th pct |
|---|---|---|
| territory | 0.469 (O4 reproduces) | 0.602 |
| IgG uncapped | 0.403 / 0.393 | 0.616 / 0.613 |
| IgG, 10 kb sums capped at 99.9th pct | 0.471 / 0.466 | 0.609 / 0.607 |
| IgG, 50 bp capped at 99.99th pct | 0.455 / 0.466 | 0.606 / 0.602 |

- **Drivers.** After the five low-mappability minima, the lowest uncapped s/g windows are the named pileup megabases: chr8:128, chr9:37, chr17:64, chr12:13, chr9:16, chr8:68. There IgG is 2.36–5.29× territory, and 1.02–1.24× after capping.
- **Minima.** At chr14:3–6 Mb and chr7:59 Mb, control MAPQ≥30 ub enrichment is 0.036–0.154 (mutants 0.041–0.125), while IgG is 1.02–1.32×.
- **Not recomputed.** I did not reproduce the unit's added filter for mappability (control enrichment <0.3), which gave 0.49–0.50.
- **Verdict: confirmed.** O4's 40–60% admissible background stands.

### Notes spot-checked

**Atoh1** ([atoh1_check.py](code/atoh1_check.py), [log](logs/atoh1_check.log)). The sharpest 500 bp bin over the ±1 Mb flank, per total bp, reproduces: 53.9× (IgG1, 64,733,500) and 49.8× (IgG2, 64,734,000). Per non-N bp (the flank is 47% N) it is 28.7× and 26.5×.

ATAC reference by the same method:

| Track | Sharpest bin / flank |
|---|---|
| ATACctrl1 | 6.2× |
| ATACctrl2 | 13.2× |
| ATACmut1 | 23.0× |
| ATACmut2 | 79.2× |

The carrier call stays "consistent with, not proven", as the unit says.

**Megabase shape** ([mb_shape_masked.py](code/mb_shape_masked.py), [log](logs/mb_shape_masked.log), with a [failed first attempt](logs/mb_shape_masked_attempt1_failed.log) from a pandas name clash; [table](results/mb_shape_masked.tsv)):

| Quiet chromatin | SD log2, IgG1 | r(IgG1, IgG2) | r(IgG mean, ub map) | r(IgG2/IgG1, map) |
|---|---|---|---|---|
| all quiet bins | 0.364 | 0.974 | −0.011 | 0.0145 (O5 0.015) |
| minus blacklist + Cre (unit) | 0.112 | 0.716 | −0.028 | 0.022 |
| + 50 bp cap | 0.111 | 0.711 | −0.026 | 0.022 |

- The unit's "nearly flat, SD 0.11" holds only after blacklist masking.
- The no-correlation result with the map holds under every variant.

**Other IgG data (not pursued).** The lab logs also list two 2025 rabbit IgG libraries (`251021_Index_{5,6}_t{1,2}_Rabbit_IgG`). Their overall alignment rate is 43%, and I found no BAM for them in `/data/rs_256/workdir/aligned.aug10`. Tissue and species are unknown.

## Number checks

| Quantity | Reported | Recomputed | Agrees |
|---|---|---|---|
| md5 IgGnegCtrl1 / IgGnegCtrl2 | a803d4e2… / 84c59a53… | same, plus cmp | yes |
| Autosomal value·bp sums | 1.344e9 / 0.896e9 | 1,344,296,750 / 895,783,150 | yes |
| O5 quiet-intergenic share; b bound | 0.4019; 0.662 | 0.4019; 0.6616 | yes |
| Bap1 core/flank | 1.52 / 2.56 | 1.520 / 2.561 | yes |
| IgG1 P vs 0.35 | 7e-4 | 6.7e-4 (value/300); 8.7e-4 (runs); 1.0e-6 (run maxima) | yes |
| IgG2 P vs 0.35 | <1e-5 | 6.4e-8 (value/300); 4.0e-5 after removing the single core stack; 0.024 (runs); 0.045 (runs, stack removed) | no: depends on counting and one stack |
| Blacklist share of IgG signal | not reported (my draft said about 3%) | 7.65% / 7.68% (5.9% in quiet intergenic) | n/a |
| Known mutant ratios | 0.02–0.23 | 0.018–0.231 | yes |
| Masked enrichment; unmarked share | 0.94–1.48; 66.9–67.5% | 0.941–1.484; 66.9 / 67.4% | yes |
| Class bound like-for-like; per library | 0.69–0.71; 0.61–0.77 | 0.704–0.712 masked (0.686–0.693 capped unmasked); 0.609–0.763 | yes |
| Megabase bound 1st pct: uncapped / capped / territory | 0.39–0.40 / 0.46–0.47 / 0.47 | 0.393–0.403 / 0.466–0.471 / 0.469 | yes |
| 1 Mb IgG vs map Pearson | −0.03 | −0.028 masked; −0.011 unmasked | yes |
| 1 Mb SD; IgG1 vs IgG2 r | 0.11; 0.72 | 0.112; 0.716 masked (0.364; 0.974 unmasked) | yes, with masking |
| Atoh1 sharpest bin / flank | 53.9 / 49.8 | 53.9 / 49.8 per bp (28.7 / 26.5 per non-N bp) | yes |

## Limitations

- My checks reuse the same two files, so they verify calculations, not biology. The IgG provenance (tissue, age, animal, CDH1 genotype) is still unknown.
- I did not test sex (IGG3), the young_CDH1 log mapping, or the background-change variance models (IGG6, 0.28–0.44).
- The run-count binomial is deliberately conservative. It merges independent overlapping reads, and the bigWig's duplicate status is unknown.

## Proposed register text (for primary Opus)

> igg_new verification, 20:45 UTC.
> - **IGG1 confirmed.** md5 and cmp show Cole's IgGnegCtrl1/2 are the O5 tracks, so no new data arrived.
> - **IGG2 confirmed.** Bap1-floxed core/flank is 1.52 and 2.56, against 0.018–0.231 in 12 adult mutant tracks. Each track is above a deletion-level ratio of 0.35: IgG1 P ≤ 9e-4 under every count; IgG2 P = 4e-5 with its single core stack removed, 0.045 under the most conservative count. The "two ratios agree" argument is withdrawn; their ratio-of-ratios intervals allow a 4-fold difference.
> - **IGG4 partly confirmed.** Blacklist masking lowers the unmarked IgG share from 68.8% to 66.9–67.4% and *widens* the class range to 0.94–1.48. The lab blacklist alone accounts for it: 0.6 Mb readable, holding 7.7% of IgG signal. Capping and the Cre block do not.
> - **IGG5 confirmed.** Megabase bound, 1st percentile: 0.39–0.40 uncapped; 0.47 capped and with the territory shape.
> - No O4/O5 conclusion changes. The 1 Mb IgG shape is uncorrelated with the H2AK119ub map with or without masking. It is flat (SD 0.11) only after blacklist masking (0.36 without).
