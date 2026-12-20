# Review - Opus Audit - Rederive Offsets Background - Verify - Overview

Source file: research/reviews/opus_audit/rederive_offsets_background/verify/README.md
# Adversarial verification of audit unit `rederive_offsets_background`

Verifier delegate of primary Opus. Written December 19, 2026, 19:35–19:58 UTC. All checks happened after the auditor's results were seen. They test the auditor's findings and key numbers; they are not prospective tests.

The advisor tool was rate-limited at the start of this session. No second-reviewer pass was obtained.

## Verdict

**F1, F2 and F3 (all minor) are confirmed.** Each was reproduced by a method different from the auditor's, and the corrected values agree with the auditor's. I recomputed 10 key numbers by my own code and all agree; one difference is in the sign of a quantity near zero (below). No finding changes a headline claim. Severity "minor" is appropriate for all three.

| Finding | Verdict | How I checked |
|---|---|---|
| F1 half-pair parquets | confirmed | samtools on the source BAMs, plus half vs full class effects for P12 H2AK119ub |
| F2 float32 sums | confirmed, cause pinned down | float32 emulation reproduces Opus's totals exactly; float64 matches an independent route exactly |
| F3 H3K27me3 tracks 1/2 swapped | confirmed | 50 bp fingerprint (zero-coverage consistency and √-scale correlation), all three marks |
| F4–F6 (notes) | reproduced | Same numbers from my own fragment counts |

## Inputs (absolute paths)

- Plotted tracks: `/data/rs_256/genomewide_plots/H2AK119ub{Ctrl,Mut}{1-6}.bw`, `H3K27ac{Ctrl,Mut}{1-5}.bw`, `H3K27me3{ctrl,mut}{1-4}.bw`.
- Opus outputs under test: `/data2/codex/research/investigations/ub_composition/results/p99_other_marks.tsv`, `p99_other_marks_offsets.tsv`, `hox_snr_check.tsv`. Code: `/data2/codex/research/investigations/ub_composition/code/p99_other_marks.py` and `/data2/codex/research/code/opus/bam_fragments.py`.
- Class labels: `/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz`. I used it as given; codes 0–7 are quiet_inter … me3_only, unreadable. My territory shares equal the auditor's independently built ones: t_D = 0.030732, t_U = 0.698570, 26,925,460 readable bins.
- Fragments:
  - adult H2AK119ub: `/data2/codex/work/retained/fragments/SRR371015{63..75}.parquet`;
  - adult H3K27me3: `/data2/codex/work/retained/opus/fragments_me3_adult/`;
  - half-pair P12: `/data2/codex/work/retained/opus/fragments/`;
  - full-pair P12: `/data2/codex/work/scratch/opus/other_assays/fragments/`.
- Source BAMs, from `jobs.txt`/`jobs2.txt` in the half-pair folder, e.g. `/data2/rs_256/workdir/aligned.aug10/sorted/P12/index_28_early_mut_4_H2AK119ub_S46_L001_aligned_reads.bam`.
- Metadata: `/data2/codex/research/investigations/fragments/results/public_metadata.tsv`. Genes: `/data2/codex/repos/mariner_hi-c/biomodal/downstream/modality/mm10/gencode.vM25.mouse.genes.annotation.bed.gz`.

## Finding checks

### F1 (minor): `bam_fragments.py` keeps about half the proper pairs. **Confirmed.**

- **Code.** `samtools view -f 66` keeps proper-pair read-1 records, which is already one record per pair. awk `$9>0` then keeps only pairs whose read 1 is the left mate.
- **BAM check** ([code](code/v_f1_halfpairs.py), [log](logs/v_f1_halfpairs.log)). On chr19 and chr18 of three source BAMs (P12 H2AK119ub Mut4, P12 H3K27ac Ctrl3, RING1B 260430 ctrl 9):
  - the parquet row count equals the TLEN > 0 count exactly in all 6 cases (ratio 1.0000);
  - TLEN > 0 is 0.4987–0.5007 of read-1 proper-pair records, and TLEN < 0 is the other half (e.g. chr19 Mut4: 88,693 kept, 89,032 dropped, 0 with TLEN = 0).
- **Whole libraries** ([log](logs/v_f1_effects.log)). Raw rows are 0.4993–0.5004 of the full-pair parquets in all 8 P12 H2AK119ub libraries; MAPQ ≥ 30 unique fragments are 0.5005–0.5060.
- **Effect.** P12 H2AK119ub mean class-share genotype effects differ between half and full inputs by at most 0.0023 log2, and by at most 0.017 for a single pair ([table](results/f1_p12ub_pair_effects.tsv)). This is consistent with the auditor's bounds (≤0.010 mean, ≤0.039 per pair over three assays).
- **Precision loss.** Real, but I did not quantify it for the downstream consumers (O2 temporal order, compartment and summit analyses). The defect is real, the loss is unbiased, and severity minor is right.
- **Detail.** About 0.8% of kept TLEN > 0 read-1 records are reverse-strand (e.g. 88,693 kept vs 87,968 forward). This does not affect the conclusion.

### F2 (minor): float32 accumulation in `p99_other_marks.py`. **Confirmed; mechanism identified.**

- **Copy of Opus's code** ([v_track_totals.py](code/v_track_totals.py), [logs](logs/)). Its binning and row sum, run in float32, reproduce Opus's `readable_total` **exactly** for all 30 tracks (`emu32_over_opus` = 1.0).
- **Independent route.** Each interval's value × 50 × the readable bins it spans, summed with `math.fsum`. This agrees exactly with the same emulation in float64 (`emu64_over_exact` = 1.0). No bigWig interval was off the 50 bp grid (0 of 415,945,457).
- **Why float32 errs here.** `M[:, :rd.size][:, rd]` returns an **F-contiguous** array (logged for every chromosome). `sum(axis=1)` then runs along a strided axis, so numpy accumulates naively rather than pairwise, and float32 rounding builds up.
- **Size.** Opus/exact totals are 0.9966–1.0034 (H3K27ac), 0.9987–1.0033 (H3K27me3) and 0.9984–1.0009 (H2AK119ub) ([totals](results/totals_H3K27ac.tsv)).
- **Corrected H3K27ac offsets:** −0.0465, +0.3406, +0.1607; mean **+0.1516**, against the reported +0.155 (Opus float32 −0.0416, +0.3455, +0.1619). The auditor's correction is right.
- **Other marks.** The H2AK119ub float32 copies in `p99_other_marks_offsets.tsv` differ from exact by ≤0.0018. The register's H2AK119ub values (−0.299, −0.435, −0.172, −0.200) equal the exact ones.

### F3 (minor): plotted H3K27me3 tracks 1 and 2 are public libraries 2 and 1. **Confirmed.**

**Method** ([code](code/v_f3_identity.py), [summary](logs/v_f3_identity_summary.log)). This differs from the auditor's 1 kb correlation. On chr19 at 50 bp, each plotted track was compared with each public fragment library. The sharpest fingerprint is `cov_zt`: the fraction of library-covered bins where the track is exactly 0. It is near zero only for the source library.

| Plotted track | Best match (cov_zt) | cov_zt for best / runner-up | √-r for best / runner-up |
|---|---|---|---|
| H3K27me3ctrl1 | public **Ctrl2** (2024-07-25) | 0.031 / 0.271 | 0.898 / 0.720 |
| H3K27me3ctrl2 | public **Ctrl1** (2024-01-03) | 0.031 / 0.356 | 0.865 / 0.656 |
| H3K27me3mut1 | public **Mut2** (2024-07-25) | 0.044 / 0.258 | 0.817 / 0.675 |
| H3K27me3mut2 | public **Mut1** (2024-01-03) | 0.028 / 0.335 | 0.865 / 0.608 |
| H3K27me3ctrl3/4, mut3/4 | same number | 0.009–0.011 / ≥0.176 | ≥0.911 / ≤0.728 |

- The result holds with all fragments and with MAPQ ≥ 30 deduplicated fragments.
- All 12 H2AK119ub and 10 H3K27ac plotted tracks match their same-numbered public library: cov_zt 0.003–0.040 against a runner-up of ≥0.093. This also confirms the pairing behind key number (a).
- Because ctrl and mut are both swapped, date pairing is preserved and only the date labels are wrong.
- **Corrected:** 2024-01-03 **+0.1588**, 2024-07-25 **+0.3788**, 2025-04-01 +0.1715 (mean +0.2364). Opus reported +0.374 at 2024-01-03 and +0.164 at 2024-07-25 ([offsets](results/offsets_verifier.tsv)).
- **Scope.** I searched `research/` for other uses of these tracks. The manifests that list them (`manifests/chromatin_tracks.tsv`, `results/core/individual_tracks.tsv` and three investigation copies) record batch "all" and assign no dates. Within the files searched, only `p99_other_marks_offsets.tsv` and the register sentence that quotes it carry the swap.

## Independent recomputation of key numbers

| Key number (auditor) | Verifier | Method | Agrees |
|---|---|---|---|
| H2AK119ub date offsets −0.2987, −0.4348, −0.1722, −0.2002; mean −0.2765 | −0.2987, −0.4348, −0.1722, −0.2002; mean −0.2765 | interval × readable-bin count, fsum ([table](results/offsets_verifier.tsv)) | yes, 4 d.p. |
| H3K27ac −0.0465, +0.3406, +0.1607; mean +0.1516 | identical | same | yes |
| H3K27me3 2024-01-03 +0.1588, 2024-07-25 +0.3788, +0.1715; mean +0.2364 | identical, dated by 50 bp fingerprint | same | yes |
| Domain signal per background read 0.099346 / 0.099105, −0.0035 | 0.099346 / 0.099105, −0.003506 | own fragment counts ([counts](results/counts_ub_adult.tsv), [log](logs/v_background_hox_ub_adult.log)) | yes, 6 d.p. |
| Summed-count pooling +0.059 | +0.058867 | same | yes |
| Date-paired mean +0.0007 (dates +0.051, −0.055, +0.018, −0.012) | **−0.0007** (+0.0508, −0.0545, +0.0164, −0.0156); SD 0.045, SE 0.022 | mean shares within date, then Y | see note |
| Exact change at equal b: −0.168 (b = 0.05) to −0.220 (b = 0.699) | −0.1675 to −0.2195; first-order −0.1645 | own algebra | yes |
| First-order error over b ∈ [0.1, bound]: −0.34 to +0.33; ≤0.17 when \|log2 ratio\| ≤ 0.6 | −0.340 to +0.333; 0.173 (bounds: ctrl 0.699, mut 0.625) | grid 200×200 | yes |
| Hox clusters, 502,800 readable bp, share 0.000373 | same coordinates; 10,056 bins; 0.0003735 | own extraction from GENCODE vM25 | yes |
| Hox adj, adult H2AK119ub −1.164 (6/6) | −1.1643 (6/6); per pair −1.137, −1.293, −0.891, −1.181, −1.254, −1.230; raw −0.632; dilution null −0.470 | own counts | yes, and equal to Opus per pair |
| Hox adj, adult H3K27me3 −0.016 (2/4); raw −0.071 | −0.0161 (2/4); raw −0.0706 | own counts | yes |
| Half-pair ratio 0.497–0.503 | 0.4987–0.5007 (BAM, 6 chromosome tests); 0.4993–0.5004 (8 P12 ub libraries) | samtools + parquets | yes |
| float32 total error (chr1, 10 H3K27ac tracks) −0.39% to +0.59% | genome-wide −0.34% to +0.34% for H3K27ac; float32 emulation reproduces Opus exactly | emulation | yes (cause confirmed) |

**Note on the date-paired background estimate.**
- The auditor pooled within dates by the geometric mean of library-level Y. I averaged shares within each date first. The two-pair dates give +0.018/+0.016 and −0.012/−0.016.
- The 4-date mean is therefore +0.0007 or −0.0007. Both are 0 within the date SE of 0.022.
- The register should say "about 0, SE about 0.02" rather than quote a sign.

## What I could not check

- **P12 H2AK119ub, RING1B and P12 H3K27me3 Hox values** (−0.88, −0.34, −0.27) were not recomputed. They need the full-pair parquets under `work/scratch/opus/other_assays/` and `work/retained/polycomb/`, and the pairing conventions.
- **Downstream consumers of the half-pair parquets** (O2, compartment and summit analyses) were not rerun, so the claim that they lose only precision is untested here.
- **Class labels.** I did not rebuild `labels_50bp.npz`. The auditor reports bin-for-bin agreement with an independent build, and the territory shares match.
- **Second reviewer.** The advisor was rate-limited, so no second-reviewer pass was obtained.

## Proposed register entries (for primary Opus)

1. **O1 "Percentile rule in other marks".**
   - Replace the offset sentence with: "H3K27ac +0.152 (2024-01-03 −0.047, 2024-08-12 +0.341, 2025-04-01 +0.161); H3K27me3 +0.236 (2024-01-03 +0.159, 2024-07-25 +0.379, 2025-04-01 +0.171). Exact float64 sums. Plotted H3K27me3 tracks 1/2 are public libraries 2/1, by 50 bp fingerprint."
   - In `p99_other_marks.py`: cast to float64 (or `np.ascontiguousarray` before summing) and map tracks by fingerprint.
2. **O5 background revision.**
   - Write the quantity as (s_D − b·t_D)/b.
   - Add: "date-paired ≈ 0 (±0.0007 depending on within-date pooling; SE about 0.02); summed counts +0.06".
   - Give the exact form log2[(s_D,m − b_m t_D)/(s_D,c − b_c t_D)] + log2(b_c/b_m), with "−0.17 + log2(b_c/b_m)" as its first-order version.
3. **F1.** Regenerate `work/retained/opus/fragments/` without the `$9>0` filter, or switch consumers to the full-pair parquets, then rerun O2 and the RING1B/P12 compartment and summit analyses. The expected changes are below 0.01 log2 in means.

## Rerun

```bash
cd /data2/codex/research/reviews/opus_audit/rederive_offsets_background/verify
P=/data2/codex/work/environments/astra/bin/python
$P -I code/v_f1_halfpairs.py                       # F1, ~10 s
$P -I code/v_f1_effects.py                         # F1 effect, ~3 min
for M in H2AK119ub H3K27ac H3K27me3; do $P -I code/v_f3_identity.py $M chr19 results/identity_${M}_chr19.tsv; done   # F3, ~1 min each
for M in H2AK119ub H3K27ac H3K27me3; do $P -I code/v_track_totals.py $M results/totals_${M}.tsv; done              # F2 + (a), 4-12 min each
$P -I code/v_offsets.py                            # (a) offsets
$P -I code/v_class_counts.py ub_adult results/counts_ub_adult.tsv; $P -I code/v_background_hox.py results/counts_ub_adult.tsv results/ub_adult     # (b), (c)
$P -I code/v_class_counts.py me3_adult results/counts_me3_adult.tsv; $P -I code/v_background_hox.py results/counts_me3_adult.tsv results/me3_adult
```

Each log starts with its command line and UTC start and end times. One F1-effect run was stopped by me at 19:43 UTC to stay within the 4-thread limit and was rerun in full ([log](logs/v_f1_effects.log)). Result checksums are in [logs/results_sha256.txt](logs/results_sha256.txt).
