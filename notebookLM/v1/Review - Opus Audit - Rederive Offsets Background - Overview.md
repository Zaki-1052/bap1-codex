# Review - Opus Audit - Rederive Offsets Background - Overview

Source file: research/reviews/opus_audit/rederive_offsets_background/README.md
# Blind re-derivation: lab-scale offsets, the background result and the Hox diagnostic

Audit unit `rederive_offsets_background`, delegate of primary Opus. Written December 19, 2026, 16:12–19:40 UTC (with a pause of several hours mid-run). Everything here comes after the outcomes it checks were seen. It is a defect and sensitivity check, not a prospective test.

## Verdict

All three reported results reproduce within 0.02 log2 from primary inputs, using code written without reading Opus's code or results. I found one input defect and two label or precision issues. None changes a headline claim.

| Item | Reported | Blind re-derivation | Agreement |
|---|---|---|---|
| (a) H2AK119ub date offsets | −0.299, −0.435, −0.172, −0.200; mean −0.276 | −0.2987, −0.4348, −0.1722, −0.2002; mean −0.2765 | exact (ratio of summed date totals) |
| (a) H3K27ac date offsets | −0.042, +0.345, +0.162; mean +0.155 | −0.0465, +0.3406, +0.1607; mean +0.1516 | ≤0.0045; float32 sums explain the difference (F2) |
| (a) H3K27me3 date offsets | +0.374 (2024-01-03), +0.164 (2024-07-25), +0.171; mean +0.236 | **+0.1588 (2024-01-03), +0.3788 (2024-07-25)**, +0.1715; mean +0.2364 | values ≤0.005 apart; the first two dates are **swapped** (F3) |
| (b) domain signal per background read | 0.0993 ctrl, 0.0991 mut, −0.004 log2 | 0.099346, 0.099105, −0.0035 | exact (6 digits) when pooled as the mean of library shares |
| (c) Hox adj, adult H2AK119ub | −1.16, 6/6 negative | −1.164, 6/6 | yes |
| (c) Hox adj, P12 H2AK119ub | −0.88, 4/4 | −0.878, 4/4 (half-pair input); −0.881 (full-pair input) | yes |
| (c) Hox adj, RING1B | −0.34, 4/4 | −0.345, 4/4; −0.343 full | yes |
| (c) Hox adj, P12 H3K27me3 | −0.27, 4/4 | −0.281, 4/4; −0.2715 full | yes (0.011; 0.0003 on full-pair input) |
| (c) Hox adj, adult H3K27me3 | −0.02, 2/4 | −0.016, 2/4 | yes |
| (c) raw Hox share change | adult ub −0.63, RING1B −0.66, adult me3 −0.07 | −0.632, −0.656, −0.071 | yes |

## Inputs (absolute paths)

- Plotted lab tracks: `/data/rs_256/genomewide_plots/H2AK119ub{Ctrl,Mut}{1-6}.bw` (January files, not `-ab` or `-badagreementwithpriordata`), `H3K27ac{Ctrl,Mut}{1-5}.bw`, `H3K27me3{ctrl,mut}{1-4}.bw`.
- Lab hard-masked FASTA: `/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa`. Gap BED: `/data2/rs_256/workdir/Func_annotation_v2/mm10_gaps.bed`.
- Control peaks: `/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/{K27me3,K27ac,K4me3,ATAC,K119ub}_ctrl.bed`. With `K119ub_ctrl.bed` (not `_v3`) the ub_other territory is 3.67%, matching the README's 3.7%.
- Genes and Hox: `/data2/codex/repos/mariner_hi-c/biomodal/downstream/modality/mm10/gencode.vM25.mouse.genes.annotation.bed.gz`.
- Fragments:
  - adult H2AK119ub and H3K27ac: `/data2/codex/work/retained/fragments/SRR*.parquet`;
  - adult H3K27me3: `/data2/codex/work/retained/opus/fragments_me3_adult/`;
  - P12 and RING1B: `/data2/codex/work/retained/opus/fragments/` (see F1);
  - after the freeze, for comparison only: the full-pair copies `/data2/codex/work/retained/polycomb/bam_fragments/` and `/data2/codex/work/scratch/opus/other_assays/fragments/`.
- Metadata: `/data2/codex/research/investigations/fragments/results/public_metadata.tsv`.
- Lab manual mask (variant only): `/data2/codex/repos/mariner_hi-c/lab/pipeline-scripts/media_normalization/manual.mask.ultimate.bed`.

## Method

1. **Bins and classes** ([build_bins.py](code/build_bins.py)). I built the 50 bp chr1–19 grid from the FASTA and peak BEDs.
   - A bin is readable if at least 50% of its bases are not N and it does not touch a gap.
   - The seven classes use any-overlap bin painting. Flanks extend 5 kb.
   - My labels agree **bin for bin (49,254,916/49,254,916)** with `labels_50bp.npz` ([log](logs/compare_labels.log)). Its codes run in reverse order: 7 = unreadable, 6 = me3_only, …, 0 = quiet_inter.
   - Territory shares: me3_only 3.07%, bivalent 0.14%, active 4.52%, ub_other 3.67%, flank 18.74%, quiet_genic 30.38%, quiet_inter 39.48% of 26,925,460 readable bins ([table](results/territory_ubctrl.tsv)).
2. **Track totals** ([track_totals.py](code/track_totals.py)). For each track, the per-50-bp-bin value (mean of per-base values) is summed over readable bins, and over all autosomal bins as a variant. Every bigWig interval in the tested tracks lies on the 50 bp grid ([check](logs/check_alignment.log)). Unreadable bins carry 1.2–1.6% of each track's signal.
3. **Track identity and dates** ([offsets.py](code/offsets.py), [identity_me3.py](code/identity_me3.py)).
   - Each plotted track's chr19 1 kb profile was correlated with every public fragment library of its mark, both raw and after subtracting each genotype's mean profile.
   - H2AK119ub and H3K27ac tracks match their public numbers.
   - **H3K27me3 tracks 1 and 2 are swapped** (F3).
4. **Fragment counts** ([count_shares.py](code/count_shares.py)). MAPQ ≥ 30; duplicates collapsed on (ch, left, span). Each fragment is assigned by its midpoint, `left + span//2`, to bin `//50`. The denominator is the seven readable classes. Shards ran as separate processes because the sandbox blocks multiprocessing semaphores ([failed first attempt](logs/track_totals_attempt1_failed.log)).
5. **(b)** [background.py](code/background.py). **(c)** [hox.py](code/hox.py). Post-freeze checks: [hox_full.py](code/hox_full.py), [half_fragments_check.py](code/half_fragments_check.py), [float32_check.py](code/float32_check.py), [offset_variants.py](code/offset_variants.py), [lab_binset_totals.py](code/lab_binset_totals.py).

The blind stage was frozen at 19:24:30 UTC with SHA-256 checksums ([blind_freeze.txt](blind_freeze.txt)), before I opened any Opus code or `ub_composition` results.

## Results

### (a) Date-paired lab-scale offsets

Track-to-date mapping, established from data:
- **H2AK119ub.** Plotted N = public N. Raw chr19 correlation with its own library is r 0.97–0.98; the next best is 0.89–0.93. This agrees with lab_trace. Dates: 2023-09-27 (1 v 1), 2024-01-03 (1 v 1), 2024-07-25 (2 v 2), 2025-05-14 (2 v 2).
- **H3K27ac.** Plotted N = public N. Genotype-centred residual correlation with its own library is r 0.79–0.92; the best alternative is ≤ 0.28. Dates: 2024-01-03 (1 v 1), 2024-08-12 (2 v 2), 2025-04-01 (2 v 2).
- **H3K27me3.** Plotted ctrl1/mut1 = public Ctrl2/Mut2 (2024-07-25, P50), and plotted ctrl2/mut2 = public Ctrl1/Mut1 (2024-01-03, P68). Genotype-centred residual r is 0.69–0.87 with the swapped partner, −0.23 to −0.28 with the same-numbered public library, and ≤ 0.17 with any other library. Raw r is 0.95–0.98 for the swapped partner, against 0.87–0.90 for the same-numbered library. Plotted 3 and 4 = public 3 and 4 (2025-04-01) ([log](logs/identity_me3.log)).

| Mark | Date | Offset, log2 Σmut/Σctrl (readable) | Geometric | All autosomal bins |
|---|---|---:|---:|---:|
| H2AK119ub | 2023-09-27 | −0.2987 | −0.2987 | −0.2980 |
| | 2024-01-03 | −0.4348 | −0.4348 | −0.4346 |
| | 2024-07-25 | −0.1722 | −0.1695 | −0.1725 |
| | 2025-05-14 | −0.2002 | −0.2001 | −0.2003 |
| | **mean of 4 dates** | **−0.2765** | −0.2758 | −0.2763 |
| H3K27ac | 2024-01-03 | −0.0465 | −0.0465 | −0.0482 |
| | 2024-08-12 | +0.3406 | +0.3340 | +0.3415 |
| | 2025-04-01 | +0.1607 | +0.1606 | +0.1610 |
| | **mean** | **+0.1516** | +0.1494 | +0.1514 |
| H3K27me3 | 2024-01-03 (plotted pair 2) | +0.1588 | +0.1588 | +0.1602 |
| | 2024-07-25 (plotted pair 1) | +0.3788 | +0.3788 | +0.3785 |
| | 2025-04-01 | +0.1715 | +0.1602 | +0.1718 |
| | **mean** | **+0.2364** | +0.2326 | +0.2368 |

Pooled over all libraries, without date pairing: H2AK119ub −0.249, H3K27ac +0.204, H3K27me3 +0.215. These match the reported pooled values +0.204 and +0.215 ([offsets.tsv](results/offsets.tsv), [variants](results/offset_variants.tsv)). The lab's own bin set (chr1–19 plus X, manual mask removed) moves the means by ≤ 0.006.

### (b) The background result

Let D = control H3K27me3-only domains (t_D = 0.030732 of readable territory), and U = unmarked chromatin, quiet_genic + quiet_inter (t_U = 0.698570). Shares are taken over the 12 adult libraries ([per library](results/background_libraries.tsv)).

- **The reported numbers are Y = s_D/b − t_D, with b = s_U/t_U.** That is the formula in the Opus code (`(s_me3 − b t_me3)/b`). The formula in the audit brief, (s_D − s_U t_D/t_U)/s_U, equals Y/t_U. It gives 0.1422 and 0.1419, with the same log2 change. This is a wording point and has no effect.
- **The exact reproduction depends on pooling** ([table](results/background_pooled.tsv)).
  - Arithmetic mean of the 6 library shares per genotype: ctrl 0.099346, mut 0.099105, −0.0035 log2. This is identical to `background_reference.tsv`.
  - Mean of library-level Y: −0.0041.
  - Date geometric means: −0.0048.
  - **Summed counts: +0.0589.** The deep Ctrl1 library dominates the control sum here.
- **Date-paired units** ([table](results/background_units.tsv)).
  - Per date: +0.051, −0.055, +0.018, −0.012. Mean +0.0007, SD 0.045, so SE about 0.022 over 4 dates.
  - Per pair: −0.17 to +0.21, mean +0.0016.
  - "Unchanged" holds as a central estimate. Its date-level uncertainty is about ±0.05.
- **Algebra** ([points](results/background_algebra_points.tsv), [grids](results/background_algebra_grid_mean_shares.tsv.gz)).
  - The exact identity is Δ = log2[(s_D,m − b_m t_D)/(s_D,c − b_c t_D)] + log2(b_c/b_m), as stated in the docstring of `background_reference.py`.
  - The register's "about −0.17 + log2(b_ctrl/b_mut)" replaces the first term by Δlog2 s_D = −0.1645. It drops log2[(1 − b_m t_D/s_D,m)/(1 − b_c t_D/s_D,c)], which is the background share inside domains. That share is 23.6% (ctrl) and 23.7% (mut) at the pure-background point.
  - At the pure-background point the error is −0.0008, so −0.004 is also the first-order value.
  - With equal background fractions, the exact change runs from −0.168 (b = 0.05) to −0.220 (b at the control bound, 0.699). The first-order value is −0.165.
  - Over b ∈ [0.1, bound] in both genotypes, the error spans −0.34 to +0.33. It is at most 0.17 when |log2(b_c/b_m)| ≤ 0.6.
  - At log2(b_c/b_m) ≈ 0, the exact change spans −0.27 to −0.12, against a total range of about ±3 driven by the ratio.
  - **Conclusion.** "Reduces to the unknown ratio of background fractions" is correct to first order and in substance. The exact change also depends weakly on the absolute background level, always in the direction of a slightly larger domain decrease.

### (c) Hox

My clusters, from GENCODE vM25 genes named Hox[a-d]N, padded 10 kb beyond the outermost gene:

| Cluster | Coordinates | Genes |
|---|---|---:|
| HoxA | chr6:52,145,589–52,270,879 | 11 |
| HoxB | chr11:96,184,315–96,378,255 | 10 (includes the 75 kb Hoxb13 gap) |
| HoxC | chr15:102,911,102–103,046,851 | 9 |
| HoxD | chr2:74,658,309–74,775,141 | 9 |

Readable territory is 10,056 bins (502,800 bp, share 0.000373), identical to `other_assays/results/hox_regions.tsv`. Without the HoxB gap, using the union of each gene ± 10 kb (477,250 bp), the means are −1.146, −0.861, −0.343, −0.282 and −0.013 ([summary](results/hox_summary.tsv)).

Per pair, adj = log2(R_hox/R_quiet) with R = (s_mut − t)/(s_ctrl − t) ([pairs](results/hox_pairs.tsv)):

| Assay | Pairs |
|---|---|
| adult H2AK119ub | −1.137, −1.293, −0.891, −1.181, −1.254, −1.230 |
| P12 H2AK119ub | −0.839, −1.221, −0.736, −0.714 |
| RING1B (1/2, 3/4, 5/6, 9/10) | −0.121, −0.576, −0.599, −0.083 |
| P12 H3K27me3 | −0.115, −0.228, −0.483, −0.296 |
| adult H3K27me3 | +0.087, −0.092, +0.053, −0.112 |

Robustness:
- **Re-pairing.** The pair mean is invariant to re-pairing within a date, because log R splits into a mutant term minus a control term. The count of negative pairs is unchanged under every re-pairing within same-date 2 v 2 (or RING1B 3 v 3) groups: 6/6, 4/4, 4/4, 4/4 and 2/4 ([table](results/hox_repairings.tsv)).
- **Date units.** Adult ub −1.176, P12 ub −0.874, RING1B −0.294 (prep 260430 −0.083, prep 260810 −0.506), P12 me3 −0.285, adult me3 −0.016 ([table](results/hox_dates.tsv)).
- **Interpretive note (not a defect).** For adult H2AK119ub, R_quiet = 1.16–1.37, so under this model the mutant excess over territory is inferred to *rise*. The −1.16 is measured against that rise. Under the dilution null, Hox minus quiet is −0.632 − (−0.162) = −0.47. Both nulls give a loss.

## Findings

**F1 (minor, reproduced): the `work/retained/opus/fragments/` parquets hold only about half of each library's proper pairs.**
- **Where.** `research/code/opus/bam_fragments.py` runs `samtools view -f 66` (read 1, proper pair), then awk `$9>0`.
- **Why it halves the data.** `-f 0x40` already counts each pair once. TLEN > 0 then also discards every pair whose read 1 is the right-hand mate. The docstring says this was meant to count each pair once.
- **Extent.** Raw and MAPQ ≥ 30 counts are 0.497–0.502 of the full-pair counts in all 24 libraries checked: 8 P12 H2AK119ub, 8 P12 H3K27me3 and 8 RING1B ([table](results/half_fragments_counts.tsv)). All 8 P12 H3K27ac parquets show the same ratio, 0.4995–0.5003 of Astra's autosomal proper-pair counts ([log](logs/half_fragments_ac.log)). RING1B unique counts fall less (0.60–0.76), because halving changes duplicate collapsing.
- **Is it biased?** Mate order is independent of genomic position, so the subset is unbiased in expectation. Class-share genotype effects on the half versus full inputs differ by ≤ 0.010 log2 on average and ≤ 0.039 per pair, the largest being RING1B bivalent ([table](results/half_fragments_effects.tsv)).
- **The reported Hox values are not affected.** They used the full-pair parquets. Rerun on those inputs, my code reproduces every Opus per-pair Hox value within 0.0003 ([log](logs/hox_full.log)).
- **Not quantified here.** Other consumers of the half parquets inherit about twice the counting variance; I did not rerun them. These include O2 temporal order (P12 H2AK119ub and H3K27ac), the compartment and summit analyses for RING1B and P12, and any panel built on them.
- **Fix.** Drop the `$9>0` filter and take the pair's leftmost coordinate (`min(POS, PNEXT)`, |TLEN|) and the minimum mate MAPQ, or use the polycomb or other_assays full-pair parquets. Then rerun those consumers.

**F2 (minor, reproduced): float32 accumulation in `p99_other_marks.py` perturbs the H3K27ac and H3K27me3 track totals.**
- The script sums a float32 (n_tracks × n_bins) matrix along bins.
- On chr1 for the 10 H3K27ac tracks, float32 against float64 sums differ by −0.39% to +0.59% per track ([log](logs/float32_check.log)). Genome-wide totals differ from mine by −0.34% to +0.34%.
- Reported date offsets therefore shift by up to 0.005 log2. The means move from +0.1516 to +0.155 (H3K27ac) and from +0.2364 to +0.236 (H3K27me3).
- The H2AK119ub offsets in the README come from `verify_lab_scale.py` (float64) and are exact. The float32 copies in `p99_other_marks_offsets.tsv` differ by ≤ 0.002.
- **Fix:** cast M to float64 before summing.

**F3 (minor, reproduced): the plotted H3K27me3 tracks 1 and 2 carry the other date.**
- `p99_other_marks.py` maps plotted track N to public N. For H3K27me3, plotted ctrl1/mut1 are public Ctrl2/Mut2 (2024-07-25) and plotted ctrl2/mut2 are public Ctrl1/Mut1 (2024-01-03). Two identity tests confirm this.
- Within-date pairing is preserved, so the offsets and their mean (+0.236) are correct numbers attached to swapped dates.
- **Correct labels:** 2024-01-03 → +0.159, 2024-07-25 → +0.379.
- `manifests/chromatin_tracks.tsv` lists these tracks with batch "all". Any analysis that dates plotted H3K27me3 tracks by their number would inherit the swap.

**F4 (note): the background quantity and pooling.**
- The audit brief's formula differs from the computed one by the constant t_U. The log2 change is unaffected.
- The −0.004 uses library shares averaged within genotype, ignoring date pairing. Date-paired estimates are +0.001, and summed counts give +0.059. "About zero" stands, with date-level SE about 0.02.

**F5 (note): the general background statement is first-order.**
- The exact change also carries the background share of domain reads, about 24%. With equal background fractions it gives −0.17 to −0.22 rather than −0.17.
- Over plausible unequal fractions the error is up to 0.17.
- The conclusion that background models alone cannot establish a domain-specific loss stands.

**F6 (note): Hox definition and nulls.**
- My coordinates and territory match exactly. The result is robust to dropping the HoxB gap, to re-pairing and to date units.
- Its magnitude depends on the null: −1.16 under signal-fraction scaling, −0.47 under dilution.

## What I could not check

- Whether the lab's published panels used these plotted tracks. Out of scope.
- The ATAC rows of `p99_other_marks_offsets.tsv`.
- The P12 H3K27me3 and RING1B pairings within date are lab-index conventions. I took them as given; the Hox means do not depend on them.
- The consumers of the half-pair parquets (F1), apart from Hox and class shares.

## Proposed corrections and register entries (for primary Opus)

1. **Register, O1 lab-scale offsets in other marks.** Replace "H3K27me3 +0.236 (+0.374, +0.164, +0.171)" with "+0.236 (2024-01-03 +0.159, 2024-07-25 +0.379, 2025-04-01 +0.171). Plotted H3K27me3 tracks 1/2 = public 2/1." Replace "H3K27ac +0.155 (−0.042, +0.345, +0.162)" with "+0.152 (−0.047, +0.341, +0.161), float64 sums". Fix `p99_other_marks.py` (float64; map plotted me3 tracks by fingerprint, not by number) and rerun.
2. **Register, O5 background revision.** State the quantity as (s_D − b t_D)/b with b = s_U/t_U. Add: "date-paired +0.001 (SE about 0.02); summed counts +0.06". Write the general form as exact, log2[(s_m − b_m t)/(s_c − b_c t)] + log2(b_c/b_m), and note that "−0.17 + log2(b_c/b_m)" is its first-order form, with error up to −0.055 at equal b.
3. **Upstream inputs.** Fix `research/code/opus/bam_fragments.py` (F1), regenerate `work/retained/opus/fragments/`, and rerun the P12 and RING1B consumers. Effects are expected to be small (≤ 0.01 log2 in mean class effects) but are unverified for derived statistics.
4. **Manifest.** Record the H3K27me3 plotted-track to public-library mapping and dates in `manifests/chromatin_tracks.tsv`.

## Rerun

```bash
cd /data2/codex/research/reviews/opus_audit/rederive_offsets_background
P=/data2/codex/work/environments/astra/bin/python; S=/data2/codex/work/scratch/opus_audit/rederive_offsets_background
$P -I code/build_bins.py --ub K119ub_ctrl.bed --out $S/bins_ubctrl.npz --territory results/territory_ubctrl.tsv
$P -I code/compare_labels.py $S/bins_ubctrl.npz /data2/codex/work/retained/opus/ub_composition/labels_50bp.npz
bash code/run_shards.sh tracks; bash code/run_shards.sh counts   # 4 processes each, ~8 and ~6 min
$P -I code/offsets.py --scratch $S --outdir results
$P -I code/identity_me3.py $S
$P -I code/background.py --outdir results
$P -I code/hox.py --outdir results
# post-freeze comparison checks
$P -I code/lab_binset_totals.py results/lab_binset_totals.tsv; $P -I code/offset_variants.py
$P -I code/check_alignment.py H3K27acCtrl1.bw H3K27acCtrl2.bw H3K27me3ctrl1.bw H2AK119ubCtrl1.bw
$P -I code/float32_check.py; $P -I code/half_fragments_check.py; $P -I code/hox_full.py
```

Each log in [logs/](logs/) starts with its command line and carries UTC timestamps. Software: astra Python 3.12 (numpy, pandas, pyarrow, pyBigWig, pysam).
