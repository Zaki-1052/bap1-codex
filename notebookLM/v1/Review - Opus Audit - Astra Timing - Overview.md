# Review - Opus Audit - Astra Timing - Overview

Source file: research/reviews/opus_audit/astra_timing/README.md
# Audit W3-13: Astra development-timing H3K27ac contrasts

Opus audit delegate, December 19, 2026, 19:35–20:10 UTC. Scope set by the [coverage matrix](../coverage_matrix/README.md) (row A4, item W3-13). I recomputed the numbers from the fragment files with my own code, compared two estimators, ran library-level resampling and leave-one-out checks, and re-derived the site groups. I edited no file outside this folder.

## Verdict

**Both claims reproduce exactly. Neither the estimator nor any single library decides the result.**

- Frank late/early contrast from fragments:
  - P12 +0.355 [+0.177, +0.533].
  - Adult −0.518 [−0.690, −0.345].
  - Interaction −0.873 [−1.090, −0.655].
  - The lab tracks give +0.352, −0.508 and −0.861.
- Frank-minus-Zhao history contrast in adults:
  - −0.495 [−0.598, −0.391] from fragments (collection-adjusted).
  - −0.490 [−0.637, −0.344] from tracks (Welch).

Four findings qualify the interpretation. None of them reverses a sign.

1. **The interaction does not show an age-specific process (minor, interpretive).** The control late/early log ratio changes sign between ages: −1.16 at P12 and +2.89 in adults. Any constant fractional loss of separation in mutants therefore gives opposite-signed effects at the two ages and a large interaction.
   - The fraction lost, κ, is 0.31 [0.21, 0.38] at P12 and 0.18 [0.12, 0.23] in adults (ratio of means).
   - After subtracting background from the 2–10 kb flank, κ is 0.22 and 0.245, a difference of −0.03 [−0.13, +0.08].
   - The relative loss of separation is therefore not larger in adults.
2. **The history intervals leave out site-sampling uncertainty (minor).** The chromosome-jackknife SE is larger than the library SE: 0.065 against 0.042 in adults, 0.034 against 0.013 at P12. Combining both gives an approximate adult interval of [−0.69, −0.30], which still excludes zero. For the Frank contrast, site uncertainty is small.
3. **About half of the "adult" history contrast is already present at P12 (minor).**
   - P12 −0.239, adult −0.495, adult minus P12 −0.255 [−0.360, −0.151].
   - The Zhao arm's age course depends on the estimator. With the ratio of means it rises from +0.17 at P12 to +0.28 in adults. With the mean of logs it stays flat, +0.19 and +0.18.
4. **Mutant libraries show lower H3K27ac enrichment at DHS sites at both ages (note; competing explanation not excluded).**
   - Enrichment change (log2): −0.10 at P12 [−0.21, +0.01] and −0.14 in adults [−0.22, −0.06]. At sites acetylated at both ages: −0.105 and −0.101, both intervals excluding zero.
   - Adding each library's enrichment as a covariate shrinks the P12 effect from 0.355 to 0.239 and the adult effect from −0.518 to −0.310. The enrichment coefficients take the opposite signs that compression predicts.
   - Genotype and enrichment are collinear with 4–5 libraries per group, and enrichment may itself be part of the phenotype. Subtracting local background does not remove the effect.

## Claims audited

| Claim | Source | Original estimator and interval |
|---|---|---|
| Late/early H3K27ac at Frank et al. sites: +0.352 at P12 and −0.508 in adults; interaction −0.861 | [development/README.md](../../../investigations/development/README.md), [hypotheses.md](../../../memory/hypotheses.md) 14:00 UTC, [FINDINGS.md](../../../FINDINGS.md) line 168 | Lab percentile-normalized tracks, log2 of the ratio of mean signal per library. P12 adjusted for collection; adult Welch. |
| Same contrast from raw fragments: +0.355, −0.518, interaction −0.873 [−1.090, −0.655] | [fragments/README.md](../../../investigations/fragments/README.md), [ac_interactions.tsv](../../../investigations/fragments/results/ac_interactions.tsv) row `unique/core_ratio/collection` | Unique MAPQ≥30 deduplicated fragment midpoints within ±500 bp; ratio of means; collection-adjusted OLS; Welch df for the interaction |
| History contrast in adult H3K27ac, Frank minus Zhao after overlap weighting: −0.490 [−0.637, −0.344] | [nuclear/history.md](../../../investigations/nuclear/history.md), [history_direct.tsv.gz](../../../investigations/nuclear/results/history_direct.tsv.gz) row `all_measured/ac/ratio/adult` | Tracks, weighted ratio of means, unadjusted Welch. Fragment version −0.495 [−0.598, −0.391] in [fragments/README.md](../../../investigations/fragments/README.md). |

## Inputs

All inputs are read-only. Each fragment parquet's SHA-256 was checked against Astra's JSON record before counting.

- **P12 H3K27ac, 4 v 4.** Collections 2023-08-15 and 2024-12-06. Fragment files `work/retained/fragments/original/H3K27acEarly{Ctrl,Mut}{1-4}.parquet`, made by Astra's `pairs.cpp` from the lab BAMs.
- **Adult H3K27ac, 5 v 5.** Collections 2024-01-03 (1 v 1), 2024-08-12 (2 v 2) and 2025-04-01 (2 v 2). Fragment files `work/retained/fragments/SRR371015{52..59,61,62}.parquet`, Astra's realignment of PRJNA1418631 to the lab mm10 index.
- **P12 second extraction.** `work/retained/opus/fragments/H3K27acEarly*.parquet`, made by Opus's `bam_fragments.py`. It keeps only read-1 records with TLEN>0, about half the pairs.
- **Sites.**
  - Frank et al.: `work/retained/development/frank/anchors.parquet`.
  - Lineage atlas: `work/retained/lineage/loci/anchors.parquet` and `investigations/nuclear/results/normal_lineage_scores.tsv.gz` (36,419 sites).
- **Weights.** `investigations/nuclear/results/history_weights.parquet`, models `all_measured` and `raw`, taken as given; the overlap-weight fits were not refitted.
- **Tracks.** Primary `ac` entries in `manifests/chromatin_tracks.tsv`. Track identities come from Astra's fingerprint mapping (`fragments/results/H3K27ac{Early,Late}_mapping.tsv`).

## What I checked and found

### 1. The counts reproduce exactly

[count.py](code/count.py) is my own implementation of midpoint counting. It counts each fragment once at `left + (span−1)//2` within [c−500, c+500], with two filters:

- **all:** every proper autosomal pair;
- **unique:** pairs with MAPQ ≥ 30, then one fragment per (chromosome, left, span).

[check_counts.py](code/check_counts.py) compares these counts with Astra's retained per-site counts.

- **All 844,722 site × library values are identical in both filters** (46,929 sites × 18 libraries). Library totals match Astra's records: [check_vs_astra_counts.tsv](results/counts/check_vs_astra_counts.tsv).
- The second, half-pair extraction of the P12 BAMs gives per-library late/early log ratios within 0.010 of the full counts. The site Spearman correlation is 0.92–0.97: [check_p12_second_extraction.tsv](results/counts/check_p12_second_extraction.tsv).

Logs: [count.log](logs/count.log), [check_counts.log](logs/check_counts.log). The [first count run](logs/count_attempt1_failed.log) failed on an assertion that assumed the wrong sort order of age labels. No counts were produced before the fix.

### 2. The group definitions match their descriptions

[groups.py](code/groups.py), results in [group_checks.tsv](results/groups/group_checks.tsv).

- **Frank Early and Late classes.** Re-derived from the per-replicate H3K27ac peak columns. Early means a P7 peak over the center in both P7 replicates and neither P60 replicate; Late is the reverse. The re-derived classes are identical to `ac_class`. With "clean" (outside the Cre and artifact masks) and "distal" (more than 2 kb from any annotated TSS and outside CpG islands; also identical) this gives **4,986 Early and 5,524 Late**.
  - Requiring both replicates is strict. Requiring one replicate would give 12,796 and 10,216 sites. That alternative was not run because it falls outside the claim.
- **History groups.**
  - `mid_bin` equals the decile of Zhao d8 signal for all 36,419 sites.
  - Recomputing the conditional top and bottom fifths reproduces Astra's groups exactly: Frank given Zhao 7,298 high and 7,219 low; Zhao given Frank 7,300 and 7,219. Frank is ranked within the Zhao decile inside each d8 decile, and Zhao within the Frank decile.
  - The support of the `raw` and `all_measured` weights equals these groups.
  - Effective sizes of the `all_measured` weights: 3,034 and 2,888 (Frank); 2,715 and 2,537 (Zhao). Both pairs match Astra's history_matched table.
- **Pseudocount and strata, raw model only.** I varied the Zhao score pseudocount (0.01, 0.05, 0.25), the Frank score pseudocount (0.05, 0.10, 0.25) and the number of conditioning strata (5, 10, 20). Across the 27 definitions the adult Frank-minus-Zhao fragment effect ranges from −0.589 to −0.658, and every interval excludes zero. Between 75% and 100% of the primary high group stays high. See [group_sensitivity_raw.tsv](results/groups/group_sensitivity_raw.tsv). The `all_measured` weights could not be refitted here.

### 3. Ratio of means against mean of logs

[estimate.py](code/estimate.py). Effects are log2 mutant minus control, from unique fragments, with collection adjustment. In these balanced designs the collection-adjusted and unadjusted point estimates are equal. Full table: [effects.tsv](results/estimates/effects.tsv); per-library values: [library_values.tsv](results/estimates/library_values.tsv).

Estimators:

- **RoM:** ratio of means, Astra's estimator.
- **MoL_p1 and MoL_p0.5:** mean of log2(count + 1) and log2(count + 0.5).
- **MoL_cpm0.1:** mean of log2(CPM + 0.1), a pseudocount scaled to library depth.
- **RoM_trim10:** ratio of 10%-trimmed means.

| Frank late/early | P12 | Adult | Interaction [95% CI] |
|---|---:|---:|---:|
| RoM (Astra) | +0.355 | −0.518 | −0.873 [−1.090, −0.655] |
| RoM_trim10 | +0.319 | −0.523 | −0.842 [−1.076, −0.608] |
| MoL_p1 | +0.315 | −0.513 | −0.828 [−1.020, −0.636] |
| MoL_p0.5 | +0.305 | −0.562 | −0.866 [−1.080, −0.652] |
| MoL_cpm0.1 | +0.275 | −0.531 | −0.805 [−1.019, −0.592] |

- Under every estimator, all mutants are above all controls at P12 and below all controls in adults. The margin is smallest for MoL_cpm0.1: +0.018 at P12 and −0.015 in adults.
- Counting all proper pairs instead of unique ones changes no estimate by more than 0.02.

| History contrast, Frank minus Zhao (`all_measured`) | P12 | Adult [95% CI] | Adult minus P12 |
|---|---:|---:|---:|
| RoM (Astra) | −0.239 | −0.495 [−0.598, −0.391] | −0.255 [−0.360, −0.151] |
| MoL_p1 | −0.231 | −0.452 [−0.532, −0.373] | −0.222 |
| MoL_p0.5 | −0.250 | −0.463 [−0.546, −0.380] | −0.213 |
| MoL_cpm0.1 | −0.248 | −0.451 [−0.532, −0.369] | −0.202 |

Unweighted (`raw`) model: RoM gives an adult effect of −0.635; the mean-of-logs estimators give −0.708 to −0.726.

Each history arm separately (RoM / MoL_p1), P12 → adult:

- **Frank arm:** −0.065 → −0.220 / −0.038 → −0.270.
- **Zhao arm:** +0.174 → +0.275 / +0.193 → +0.182.

The Frank arm emerges with age under both estimators. Whether the Zhao arm grows with age depends on the estimator.

**From the lab tracks** ([tracks.py](code/tracks.py), [track_effects.tsv](results/tracks/track_effects.tsv)):

- RoM reproduces Astra's track numbers to the third decimal: P12 +0.352 [+0.175, +0.529], adult −0.508 [−0.740, −0.277] (Welch), history −0.490 [−0.637, −0.344].
- MoL with a pseudocount of 0.25 track units, Astra's choice, gives Frank −0.525 in adults and history −0.459.
- MoL with a pseudocount of 1 track unit gives the largest estimator dependence anywhere: adult −0.388 and interaction −0.637, about 25% smaller. A pseudocount of 1 is large relative to typical early-site track values (about 5–12). All intervals still exclude zero.

### 4. Library bootstrap

[library_bootstrap.tsv](results/estimates/library_bootstrap.tsv). 20,000 resamples, seed 20261219.

**Scheme A** resamples libraries within age × genotype and uses the unadjusted difference.

- Frank RoM interaction: SD 0.104, percentile interval [−1.069, −0.659]. All resamples are negative. The age-specific effects keep their signs in 100% of resamples.
- History adult RoM: SD 0.055, interval [−0.609, −0.392], 100% negative.
- The mean-of-logs estimators behave the same way.
- With 4–5 libraries per group, a bootstrap understates the variance by about (n−1)/n and is coarse. It agrees with the t-based intervals.

**Scheme B** resamples within collection × genotype. Cells hold one or two libraries, so this scheme is nearly degenerate and too narrow; for example, its history adult SD is 0.011. Use scheme A.

### 5. Leave one library or one collection out

[leave_one_out.tsv](results/estimates/leave_one_out.tsv).

**Frank RoM**, dropping each of the 18 libraries:

- P12 ranges from +0.315 to +0.402.
- Adult ranges from −0.564 to −0.467.
- Interaction ranges from −0.920 to −0.822.
- None of the 270 drop × estimator × term intervals includes zero.

**History RoM**, dropping each library:

- Adult ranges from −0.523 to −0.466.
- Interaction ranges from −0.284 to −0.227.
- None of the 216 intervals includes zero.

**Dropping a whole collection** leaves the point estimates stable:

- Frank P12 +0.340 to +0.371; adult −0.564 to −0.463.
- When a P12 collection is dropped, the P12 interval widens across zero because one collection with df = 1 remains. That is lost power, not instability.

**No single library or collection drives either conclusion.**

### 6. Site-sampling uncertainty

[site_resampling.tsv](results/estimates/site_resampling.tsv). Libraries were held fixed. Two resampling schemes:

- **Site bootstrap:** resample sites within each group, B = 2,000.
- **Chromosome jackknife:** drop one autosome at a time.

| Contrast (RoM, collection) | Library SE | Site bootstrap SD | Chromosome jackknife SE |
|---|---:|---:|---:|
| Frank late/early, interaction | 0.099 | 0.015 | 0.029 |
| History, P12 | 0.013 | 0.018 | 0.034 |
| History, adult | 0.042 | 0.030 | 0.065 |
| History, adult minus P12 | 0.044 | 0.027 | 0.053 |

The Frank contrast is limited by libraries. The history contrast is not. Its reported intervals, from tracks or fragments, treat the selected sites as fixed. If the claim is meant to extend to similar regulatory sites, the uncertainty is about 1.6–1.9 times larger. That gives approximately −0.495 ± 0.19 in adults, which still excludes zero. Astra's README already reports chromosome influence for the DNA contrasts ([history_chromosomes.tsv.gz](../../../investigations/nuclear/results/history_chromosomes.tsv.gz)) but not for this H3K27ac interval.

### 7. Competing explanation: compression and global enrichment

**Compression.** [compression.py](code/compression.py), [compression.tsv](results/compression.tsv). Suppose mutants keep a fraction 1 − κ of the control late/early separation at both ages. The genotype effects would then be +κ·1.16 at P12 and −κ·2.89 in adults, and the interaction −κ·4.05, with no age-specific process.

| Estimator | κ at P12 [boot 95%] | κ in adults | κ difference, P12 − adult | Interaction observed / predicted by a common κ |
|---|---:|---:|---:|---:|
| RoM | 0.306 [0.211, 0.384] | 0.179 [0.121, 0.230] | +0.127 [+0.016, +0.224] | −0.873 / −0.983 |
| MoL_p1 | 0.285 | 0.202 | +0.084 [−0.034, +0.192] | −0.828 / −0.888 |
| MoL_cpm0.1 | 0.251 | 0.208 | +0.043 [−0.097, +0.174] | −0.805 / −0.837 |
| RoM after 2–10 kb flank background subtraction | 0.219 [0.134, 0.295] | 0.245 [0.181, 0.302] | −0.026 [−0.131, +0.075] | −1.285 / −1.263 |

Under every estimator, the interaction has the size that a fractional loss of separation predicts. That loss is about 20–30% and does not grow with age; under RoM it is, if anything, smaller in adults. The sign change and the interaction are mostly what follows from the controls' sign change. This matches Astra's own phrasing in [FINDINGS.md](../../../FINDINGS.md) ("bringing the two site groups closer at each age"). It does not match [fragments/README.md](../../../investigations/fragments/README.md), which leads with "The shift changes sign with age" and presents the interaction as a direct difference between effects. One exception: the local-enrichment statistic (core/flank ratio) gives κ = 0.12 at P12 and 0.50 in adults. The flanks themselves carry a genotype effect (see below), so that statistic is harder to interpret.

The history contrast is not a compression artifact.

- In adults the Zhao arm moves away from zero: control +0.19, mutant +0.47 (RoM).
- At P12 the Frank arm moves away from zero: control −0.285, mutant −0.350.

**Global enrichment.** [background.py](code/background.py), [background_effects.tsv](results/background/background_effects.tsv), [per library](results/background/background_library_values.tsv). Enrichment is the core count divided by the far-flank count at 2–10 kb (scaled to 1,001 bp).

- **Mutants have lower enrichment at both ages.** All 84,977 clean distal Frank sites: −0.098 [−0.205, +0.009] at P12 and −0.139 [−0.223, −0.055] in adults. The 9,817 sites acetylated at both P7 and P60 ("Both" class): −0.105 [−0.192, −0.018] and −0.101 [−0.186, −0.015].
- **A per-library enrichment covariate absorbs a third or more of the effect.** P12 falls from +0.355 to +0.239 [+0.020, +0.458] (df 4). Adult falls from −0.518 to −0.310 [−0.572, −0.048] (df 5). The coefficients are −1.18 at P12 and +1.50 in adults, the opposite signs that a compression mechanism predicts. With 8–10 libraries, genotype and enrichment are collinear. Enrichment may also be a consequence of the biology: the lab reports H3K27ac loss at active enhancers, and the Opus offset audit found a mutant H3K27ac percentile offset.
- **Local background does not explain the effect.** After subtracting each site's flank background: P12 +0.413, adult −0.872, interaction −1.285 [−1.522, −1.048]. This agrees with Astra's track-based `subtract_background` (−1.30).
- **The effect is regional.** The 2–10 kb flanks alone show it: P12 +0.226, adult −0.132, interaction −0.358 [−0.553, −0.163].

A global loss of H3K27ac enrichment in mutants is a partial competing explanation that these data cannot exclude. It cannot account for the whole effect, which survives subtraction of local background.

## Limitations

- Re-derivation covered the counts, the groups and the raw-model rankings. The overlap weights (`all_measured`) and the normal reference scores (the Frank realignment and the Zhao d4/d8/d14 tables) were taken as given.
- Adult H3K27ac fragments come from a single source: Astra's public realignment. Their identity rests on Astra's fingerprint mapping. The [reference-mask sensitivity](../../../investigations/masking/paired.md) was not repeated.
- P12 and adult samples come from different animals and collections. Every age contrast is a between-cohort comparison.
- Bootstraps with 4–5 libraries per group are coarse. The κ intervals come from scheme A and inherit that limitation.
- The enrichment-adjusted estimates have 4–5 residual df and a covariate that may lie on the causal path. Treat them as a sensitivity bound, not a corrected estimate.

## Proposed corrections and register entries (for primary Opus)

**C1 (minor, interpretive).** [fragments/README.md](../../../investigations/fragments/README.md) headline and [development/README.md](../../../investigations/development/README.md) table text.

- Replace the lead "The shift changes sign with age" and the emphasis on the interaction with: "Mutants retain about 70–80% of the control separation between late and early sites at both ages (κ ≈ 0.18–0.31, depending on the estimator; 0.22 and 0.25 after background subtraction). Because the control ratio changes sign between P12 and adult, the genotype effect changes sign too. The interaction (−0.873) is about what a constant fractional loss of separation predicts (−0.98), so it is not evidence of an age-specific process."
- Keep the per-age effects. They are robust.

**C2 (minor).** [nuclear/history.md](../../../investigations/nuclear/history.md), "More stringent comparisons".

- Report the P12 value next to the adult −0.490: "P12 −0.229 (tracks), −0.239 (fragments); adult minus P12 −0.261 / −0.255 [−0.360, −0.151]."
- Note that the Zhao arm's growth with age depends on the estimator (RoM +0.17 → +0.28; mean of logs +0.19 → +0.18).
- Add site-sampling uncertainty: chromosome-jackknife SE 0.065 in adults, approximate combined interval [−0.69, −0.30].

**C3 (note).** [development/README.md](../../../investigations/development/README.md), "Signal range and background".

- Add: mutant H3K27ac enrichment at DHS sites is lower at both ages by about 0.10–0.14 log2.
- Adding enrichment as a covariate shrinks the per-age effects by 33–40%, with the opposite-signed coefficients that compression predicts. This partial alternative is not excluded.
- Local background subtraction does not remove the effect. The effect extends into the 2–10 kb flanks.

**Proposed central-register entry (hypotheses.md, Opus audit section):**

> *W3-13 astra_timing (20:10 UTC).*
> - Recount: 844,722/844,722 site-library counts identical to Astra's.
> - Groups: Frank 4,986/5,524 and history 7,298/7,219 and 7,300/7,219 re-derived exactly.
> - Frank late/early: P12 +0.355, adult −0.518, interaction −0.873 reproduced; tracks give +0.352/−0.508/−0.861.
> - Estimators: mean of logs gives interactions of −0.805 to −0.866; complete separation under all five estimators; no single library or collection drives the result; library bootstrap intervals agree.
> - Interpretation revised: the interaction equals what a constant ~20–30% loss of separation predicts given the sign flip of the control ratio (κ P12 0.31, adult 0.18; 0.22/0.25 after flank background subtraction). It is not evidence of age-specific biology.
> - History: −0.495 (fragments), −0.490 (tracks); mean of logs −0.45 to −0.46. About half is present at P12 (−0.239). Site-sampling SE (0.065) exceeds library SE (0.042).
> - Mutant H3K27ac enrichment is 0.10–0.14 log2 lower at both ages; it is a partial competing explanation for the Frank contrast that cannot be excluded.

## Rerun

Use the astra Python environment, at most 3 threads. Run time is about 20 minutes, mostly `estimate.py`.

```bash
cd /data2/codex/research/reviews/opus_audit/astra_timing
PY=/data2/codex/work/environments/astra/bin/python
$PY code/count.py results/counts            # about 1.5 min, writes counts and library totals
$PY code/check_counts.py results/counts     # comparison with Astra's counts and the second P12 extraction
$PY code/estimate.py results/counts results/estimates   # about 12 min
$PY code/tracks.py results/counts results/tracks        # about 4 min (bigWig window means)
$PY code/groups.py results/counts results/groups
$PY code/background.py results/counts results/background  # about 3 min
$PY code/compression.py results
```

`background.py` caches its window counts in `results/background/frank_windows.npz`. The copy from this run was moved to `work/scratch/opus_audit/astra_timing/frank_windows.npz` to keep the research folder small, so a rerun recounts.

Logs with UTC start lines: [count](logs/count.log), [check_counts](logs/check_counts.log), [estimate](logs/estimate.log), [tracks](logs/tracks.log), [groups](logs/groups.log), [background](logs/background.log), [compression](logs/compression.log). Failed first attempts are kept: [count](logs/count_attempt1_failed.log) (assertion on group order) and [estimate](logs/estimate_attempt1_failed.log) (`libs.gt` resolved to a pandas method). Neither produced results.
