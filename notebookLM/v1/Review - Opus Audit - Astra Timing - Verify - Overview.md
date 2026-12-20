# Review - Opus Audit - Astra Timing - Verify - Overview

Source file: research/reviews/opus_audit/astra_timing/verify/README.md
# Adversarial verification of audit unit astra_timing (W3-13)

Verifier delegate of primary Opus, December 19, 2026, 20:05–20:21 UTC. I checked the auditor's report in [../README.md](../README.md) against my own code. I did not reuse the auditor's count or estimate scripts. I edited no file outside this folder and `work/scratch/opus_audit/astra_timing_verify/`.

## Verdict in brief

| Finding | Severity (auditor) | Verdict | Short reason |
|---|---|---|---|
| AT1, numbers reproduce | note | confirmed | My recount and my own bigWig extraction give the same values, intervals and leave-one-out ranges. |
| AT2, interaction "explained by a constant fractional loss" | minor | **partly confirmed** | The sign reversal does follow from the control ratio's sign reversal. "Constant fraction" is not established, and the "predicted −0.98" is algebra rather than a test. Whether the fractional loss differs by age depends on the statistic and on the assumed background. |
| AT3, history contrast half present at P12 | minor | **confirmed** | Every statement reproduces, including the estimator dependence of the Zhao arm. Provenance for C2: Astra's `history_direct.tsv.gz` already holds the P12 and adult-minus-P12 rows; they are missing only from the history.md prose. |
| AT4, site-sampling uncertainty | minor | **partly confirmed** | The jackknife SE of 0.065 holds and is robust to grouping. The "1.6–1.9× too narrow" factor applies to the fragment interval; for Astra's headline track interval it is about 1.4×. Astra's table already has per-arm chromosome intervals. |
| AT5, AT6, AT7 | note | not attempted (AT5 partly) | AT7 was not attempted. For AT5 I recomputed only the flank-only and core/flank effects, which agree; I did not rerun the enrichment-covariate model. For AT6 I reproduced the Frank group sizes from Astra's `ac_class`, `clean` and `distal` labels, without re-deriving them from peak columns, and the weight supports. |

No finding is refuted and no sign changes. The corrections below are wording changes to the auditor's proposed register entry and corrections C1–C2.

## What I ran

| Step | Code | Log | Output |
|---|---|---|---|
| Recount of unique MAPQ≥30 fragment midpoints (core ±500 bp; far flank 2–10 kb) at 10,510 Frank sites and the 18,781 sites with non-zero `all_measured` weight. Dedup with `np.unique` on a packed (left, span) key. | [vcount.py](code/vcount.py) | [vcount.log](logs/vcount.log) | `results/counts.parquet`, [libraries.tsv](results/libraries.tsv) |
| Frank late/early from the lab bigWigs. This route does not use the fragment parquets: manifest primary `ac` tracks and Astra's fingerprint mapping. | [vtracks.py](code/vtracks.py) | [vtracks.log](logs/vtracks.log) | [track_library_values.tsv](results/track_library_values.tsv) |
| Effects (statsmodels OLS with collection, Welch, joint pooled model); κ with delta-method SE; κ leave-one-out; uniform-background sweep; history arms; chromosome and 10 Mb block jackknife | [vestimate.py](code/vestimate.py) | [vestimate.log](logs/vestimate.log) (run 3; the first attempt failed on `d.gt` resolving to a pandas method: [log](logs/vestimate_attempt1_failed.log); run 2 used full chromosome lengths for the uniform background and z intervals for κ, superseded: [log](logs/vestimate_run2_superseded.log)) | `results/*.tsv` |
| Cre-region exclusion and single-chromosome influence on the history contrast | [vcre.py](code/vcre.py) | [vcre.log](logs/vcre.log) | — |
| Leave-one-library-out ranges | [vloo.py](code/vloo.py) | [vloo.log](logs/vloo.log) | [loo.tsv](results/loo.tsv) |
| Feasibility cap of a uniform background: territory densities relative to readable-uniform | [vcap.py](code/vcap.py) | [vcap.log](logs/vcap.log) | [territory_density.tsv](results/territory_density.tsv) |

Rerun with `PY=/data2/codex/work/environments/astra/bin/python`, from this folder: `$PY code/vcount.py; $PY code/vtracks.py; $PY code/vestimate.py; $PY code/vcre.py; $PY code/vloo.py; $PY code/vcap.py`. Total run time is about 7 minutes with 3 threads.

## Key numbers recomputed independently

| Quantity | Reported | Recomputed | Agrees |
|---|---|---|---|
| Site × library counts (unique filter) | 844,722/844,722 identical to Astra | 189,180/189,180 Frank values and 338,058/338,058 weighted-history values identical to the auditor's counts. All 18 library totals equal Astra's `unique` column. | yes |
| Frank RoM, fragments, collection-adjusted | P12 +0.355 [0.177, 0.533]; adult −0.518 [−0.690, −0.345]; interaction −0.873 [−1.090, −0.655] | Identical to three decimals. A joint pooled-variance model gives −0.873 [−1.093, −0.652]. | yes |
| Frank RoM, lab bigWigs (no parquet) | +0.352; −0.508 (Welch [−0.740, −0.277]); −0.861 | +0.352 [0.175, 0.529]; −0.508 Welch [−0.740, −0.277]; −0.861 [−1.076, −0.646]. Covered-base and zero-filled means are identical. | yes |
| Genotype separation, all estimators | complete | Fragment RoM: min mutant − max control +0.127 at P12, max mutant − min control −0.124 in adults. Tracks +0.123 and −0.125. | yes |
| Leave one library out (RoM) | interaction −0.920 to −0.822; history adult −0.523 to −0.466 | Same ranges; the upper interval bounds stay ≤ −0.611 and ≤ −0.355 | yes |
| κ (RoM), P12 / adult | 0.306 / 0.179 | 0.306 ± 0.052 / 0.179 ± 0.031 (delta method) | yes |
| κ after far-flank subtraction | 0.219 / 0.245 | 0.219 / 0.245 | yes |
| Far-flank-only late/early effect (AT5) | P12 +0.226, adult −0.132, interaction −0.358 [−0.553, −0.163] | Identical | yes |
| Core/flank enrichment κ | 0.12 / 0.50 | 0.119 / 0.504 | yes |
| History direct (Frank − Zhao), RoM | P12 −0.239; adult −0.495 [−0.598, −0.391]; adult − P12 −0.255 [−0.360, −0.151] | Identical | yes |
| History, MoL_p1 | adult −0.452; P12 −0.231 | −0.452 [−0.532, −0.373]; −0.231 | yes |
| Chromosome jackknife SE, history adult | 0.065 | 0.0652 (P12 0.034, adult − P12 0.053) | yes |

## AT2: the κ ("constant fractional loss") reframing — partly confirmed

**What holds.** In controls the late/early log ratio is −1.160 at P12 and +2.893 in adults. Mutants are closer to zero at both ages, so any positive κ makes the genotype effect change sign. The sign reversal and the large interaction therefore do not on their own indicate an age-specific process. This agrees with Astra's own FINDINGS wording ("bringing the two site groups closer at each age"). Only the lead of `fragments/README.md` ("The shift changes sign with age") reads otherwise.

**What does not hold.**

1. **"Predicted −0.98 vs observed −0.87" is algebra, not a test.** The "common κ" is the mean of the two age-specific κ values. With c the control ratio and κ_P12, κ_adult the two estimates, observed minus predicted equals (κ_P12 − κ_adult)(|c_adult| − |c_P12|)/2, which is 0.127 × 1.733 / 2 = 0.110 (`kappa.tsv`, column `algebraic_gap`). The only informative comparison is κ_P12 against κ_adult.
2. **That comparison does not show a constant fraction. Its answer depends on the statistic** ([kappa.tsv](results/kappa.tsv)). Intervals are delta-method with a Satterthwaite t reference over the four genotype × age group variances (about 7–12 df). With 4–5 libraries per group these are coarse.

   | Statistic | κ P12 | κ adult | κ_P12 − κ_adult [t 95%] | z 95% (for comparison) |
   |---|---:|---:|---:|---:|
   | Fragment RoM | 0.306 | 0.179 | +0.127 [−0.012, +0.266] | [+0.008, +0.247] |
   | Track RoM (lab bigWigs) | 0.311 | 0.175 | +0.136 [−0.001, +0.272] | [+0.018, +0.253] |
   | Fragment MoL_p1 | 0.285 | 0.202 | +0.084 [−0.060, +0.227] | [−0.045, +0.212] |
   | Fragment RoM, far-flank subtracted | 0.219 | 0.245 | −0.026 [−0.159, +0.106] | [−0.144, +0.091] |
   | Core/far-flank enrichment ratio | 0.119 | 0.504 | **−0.386 [−0.583, −0.188]** | [−0.551, −0.220] |

   - Under RoM the point estimate says P12 loses the larger fraction. The difference is nominal: the z interval excludes zero and the t interval does not. All 18 leave-one-library-out values are positive (+0.099 to +0.170; [kappa_loo.tsv](results/kappa_loo.tsv)), which supports only the sign of the point estimate.
   - Under core/flank enrichment, adults lose a much larger fraction, and that interval excludes zero under either reference. This statistic has a small control separation in adults (0.765), which inflates κ.
   - The auditor's finding summary ("about 20–30% and not larger in adults") leaves out the enrichment row, which its own README reports.
3. **A uniform background does not remove the RoM age difference; only site-specific flank subtraction does.** I subtracted a uniform background of λ × (library unique fragments) × 1,001 / G per site, where G = 1,348,436,804 readable autosomal bp of the lab's masked reference (`masking/results/sequence.tsv`, length − N_historical). Results are in [kappa_background_sweep.tsv](results/kappa_background_sweep.tsv) and [territory_density.tsv](results/territory_density.tsv) ([vcap.py](code/vcap.py), [log](logs/vcap.log)).
   - **Cap on a uniform background.** It cannot exceed the density of the sparsest territory counted. Adult Early-site far flanks are 0.52–0.60 times the readable-uniform expectation in all ten adult libraries. That caps λ at 0.52, set by H3K27acLateCtrl2.
   - **Within the feasible range** (λ ≤ 0.5), κ_P12 − κ_adult stays between +0.088 and +0.127, and the t interval includes zero throughout. At λ = 0.5 it is +0.088 [−0.050, +0.225]. The difference stays positive but unresolved, and never reaches zero. Values at larger λ are in the table but are physically infeasible.
   - **The far flank is not uniform background in adults.** Adult Late-site far flanks are 1.92–2.62 times uniform, while Early-site flanks are 0.52–0.60 times. At P12 both are 1.07–1.36 times. Far-flank subtraction therefore removes regional H3K27ac signal around adult Late sites, which raises the control separation from 2.89 to 3.56.
   - My own counts reproduce the auditor's AT5 flank effects exactly: the flank late/early ratio carries a genotype effect of P12 +0.226 [+0.136, +0.317], adult −0.132 [−0.321, +0.058], interaction −0.358 [−0.553, −0.163] ([flank_effects.tsv](results/flank_effects.tsv)).
   - So the far-flank-subtracted κ difference (−0.026) is a local-contrast statistic, not a background correction. The auditor's description "after background subtraction" overstates it.

**Corrected effect.** The sign reversal of the genotype effect follows from the sign reversal of the control ratio, so it is not by itself evidence of an age-specific process. Under RoM, mutants retain 69% of the control late/early separation at P12 and 82% in adults. Whether the fractional loss differs between ages is not identified:

| Statistic or assumption | κ_P12 − κ_adult | Reading |
|---|---:|---|
| RoM, no background removed | +0.13 [−0.01, +0.27] | Nominal |
| RoM, uniform background up to its feasible cap (about 50% of reads) | +0.09 to +0.13 | Positive, unresolved |
| MoL | +0.08 | Unresolved |
| Far-flank subtraction (local contrast; removes regional signal at adult Late sites) | −0.03 | No difference |
| Core/flank enrichment | −0.39 [−0.58, −0.19] | Larger loss in adults |

Drop the "predicted −0.98" comparison and the words "constant" and "not larger in adults" from C1 and from the register entry. The auditor's narrower point stands: no estimator of the core signal makes the adult fractional loss significantly larger. The enrichment statistic is the exception.

## AT3: history contrast at P12 — confirmed

- **Recomputed (fragments, RoM, collection-adjusted).** P12 −0.239 [−0.273, −0.205]; adult −0.495 [−0.598, −0.391]; adult − P12 −0.255 [−0.360, −0.151]. The P12 value is 48% of the adult value. With MoL_p1 the values are −0.231, −0.452 and −0.222.
- **Zhao arm, adult − P12.** RoM +0.101 [+0.045, +0.156]; MoL_p1 −0.011 [−0.062, +0.040]. RoM detects growth with age and the mean of logs does not, so the estimator dependence is real. The Frank arm grows under both: RoM −0.155 [−0.213, −0.097], MoL −0.233 [−0.284, −0.181].
- **Already computed by Astra.** `investigations/nuclear/results/history_direct.tsv.gz` (linked as "Direct tests" in history.md) contains:
  - `all_measured / ac / ratio`: P12 −0.229 [−0.258, −0.200] and adult_minus_P12 −0.261 [−0.408, −0.114];
  - `average_log` rows: P12 −0.235, adult −0.459, adult_minus_P12 −0.224 [−0.354, −0.095].

  The history.md prose reports only the adult value for this specification. The omission is in the text, not a missing analysis. history.md's first table does report a P12 value for the unweighted quintile comparison (Zhao − Frank +0.092 at P12 against +0.196 adult), which shows the same "about half present at P12" pattern.

**Corrected effect.** None to the numbers. C2 should cite Astra's existing rows rather than present the P12 value as new. Proposed prose: "P12 −0.229 [−0.258, −0.200]; adult minus P12 −0.261 [−0.408, −0.114] (history_direct.tsv.gz)". The Zhao arm's age change holds under RoM (+0.10, CI excludes zero) and is absent under the mean of logs (−0.01).

## AT4: site-sampling uncertainty — partly confirmed

- **Chromosome jackknife reproduced** ([history_jackknife_summary.tsv](results/history_jackknife_summary.tsv)): direct-contrast SE 0.0652 in adults, 0.0344 at P12 and 0.0534 for adult − P12.
- **Robust to grouping.** A delete-one-block jackknife over 253 blocks of 10 Mb gives 0.059, 0.032 and 0.049.
- **No single chromosome drives it.** chr6 is the most influential chromosome. Dropping it moves the adult value from −0.495 to −0.456, and the SE without chr6 is 0.053.
- **Not a Cre artifact.** No weighted site lies within 10 kb of the three Cre artifact regions.
- **Why the direct SE is larger than either arm's.** The two arms are anti-correlated across chromosome deletions (r = −0.62), so the direct-contrast SE exceeds the per-arm SEs (Frank 0.031, Zhao 0.042).
- **Combined interval reproduced.** sqrt(0.042² + 0.065²) = 0.077, × t(6) = ±0.19, giving [−0.684, −0.306].

**Qualifications.**

1. Astra's `history_chromosomes.tsv.gz` already has chromosome-jackknife intervals per arm for H3K27ac: Frank adult −0.217 [−0.282, −0.152], Zhao adult +0.273 [+0.188, +0.358]. What is missing is the interval for the direct difference, which is wider than either arm because of the negative correlation. The auditor's "not for this H3K27ac interval" is correct only for the direct difference.
2. The "1.6–1.9× too narrow" factor applies to the collection-adjusted fragment interval, which has library SE 0.042. Astra's headline interval [−0.637, −0.344] is a track Welch interval with SE 0.063. Combining it with the jackknife gives about ±0.21 (t with about 7.5 df), [−0.70, −0.28]. That is about 1.4 times the headline half-width, not 1.6–1.9.
3. Two caveats on the combined SE:
   - Adding the two variances partly double-counts Poisson counting noise, which both the library SE and the fixed-library jackknife contain, so the combined SE is somewhat conservative.
   - It still leaves out the uncertainty of fitting the overlap weights, which were held fixed.

**Corrected effect.** Report the direct-difference jackknife SE (0.065; 0.059 by 10 Mb blocks). The combined adult interval is about [−0.70, −0.28] around the track estimate, or [−0.68, −0.31] around the fragment estimate. It still excludes zero.

## Limitations of this verification

- My recount uses the same fragment parquets as the auditor and Astra. Only the bigWig route is independent of them, and it covers the Frank contrast only, not the history contrast.
- I did not refit the `all_measured` overlap weights, re-derive the Zhao/Frank conditional fifths, or recheck AT5 (enrichment covariate) and AT7 (track pseudocount).
- The κ intervals are delta-method intervals with a Satterthwaite t reference and 4–5 libraries per group, so they are coarse. The auditor's percentile bootstrap (RoM [+0.016, +0.224]) is narrower, as expected with n = 4–5.
- The uniform-background sweep assumes background proportional to readable territory. Mappability and open-chromatin bias are ignored.

## Proposed replacement text for the auditor's register entry (for primary Opus)

> *W3-13 astra_timing, verified 20:21 UTC.*
> - Counts, groups, per-age Frank effects (+0.355/−0.518), the interaction (−0.873) and the history contrast (−0.495 fragments, −0.490 tracks) reproduce. The Frank contrast also reproduces from the lab bigWigs without the fragment files; the history contrast was rechecked only from the fragments.
> - Neither the estimator nor any single library changes a sign.
> - The genotype effect changes sign because the control late/early ratio changes sign. Mutants keep about 70–80% of the control separation at each age.
> - Whether that fraction differs by age depends on the statistic and the assumed background:
>   - RoM: nominally larger loss at P12 (+0.13 [−0.01, +0.27] by t). It stays +0.09 to +0.13 under any feasible uniform background (at most about 50% of reads, capped by adult Early-site flank density).
>   - Far-flank subtraction, which removes regional signal around adult Late sites (flanks 1.9–2.6× uniform): equal.
>   - Core/flank enrichment: larger loss in adults (−0.39 [−0.58, −0.19]).
> - The "predicted −0.98" under a common κ is algebraic, not a test.
> - The history contrast is half present at P12 (−0.229 tracks, already in history_direct.tsv.gz).
> - Its direct-difference chromosome-jackknife SE (0.065) exceeds the library SE. The combined adult interval is about [−0.70, −0.28].
