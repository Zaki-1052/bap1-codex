# Review - Opus Audit - Me3 Matching - Verify - Overview

# Verification of audit unit me3_matching

Adversarial check of the auditor's report in [../README.md](../README.md), done for primary Opus on 2026-12-19 (UTC). This folder holds my code, logs and results. My scratch files are in `/data2/codex/work/scratch/opus_audit/me3_matching_verify/`. I edited no other file. The advisor tool was rate-limited when I tried to consult it, so this verification had no outside review.

## Bottom line

- **The reproduction is confirmed.** I recounted the 8 adult H3K27me3 libraries from the fragment parquets, using my own units and code. The four pairs give the same share changes: active ub-up bins 1.0815, 1.3317, 1.1375, 0.9912; no-call bins 0.3122, 0.9439, 0.2532, 0.3968. The excess is 0.769, 0.388, 0.884, 0.594 (mean 0.659). The element-level values and the low-acetylation class values also reproduce exactly.
- **M1 (major) is partly confirmed.** The excess does shrink after adjustment, and it stays positive in 4/4 pairs under every specification of the full active population.
  - **Against no-call bins.** Adjusted values from my methods are 0.17 to 0.45. The auditor's are 0.13 to 0.41.
  - **Against tested-unchanged peaks.** My values are 0.37 to 0.58. The auditor's are 0.36 to 0.63.
  - **Three statements need correction:**
    - (a) The lowest value (entropy balancing vs none, 0.13) reproduces only with entropy balancing (my implementation: 0.165). It rests on about 200 effective comparator segments that themselves gain H2AK119ub.
    - (b) "Acetylation is the main driver" holds against tested-unchanged (invariant) peaks. Against no-call bins, the non-acetylation covariates together remove about as much: 0.446 for the auditor, 0.449 for me, against 0.437 to 0.440 for acetylation alone.
    - (c) The "about zero" result in H3K27ac-peak bins only (−0.001, 2/4 pairs) belongs to entropy balancing alone. Stratification on the same segments gives +0.31, positive in 4/4 pairs (0.35, 0.21, 0.47, 0.22).
- **M2 (major) is partly confirmed.** At balanced H2AK119ub change, H3K27ac loss still goes with H3K27me3 gain in 4/4 pairs. Inside tested-unchanged H2AK119ub peaks I get +0.32 to +0.35; the auditor got +0.40. The pooled size is smaller than reported: +0.47 to +0.56 by my methods, against the auditor's +0.69. Inside ub-up bins I get +0.45 to +0.53, against +0.99. "Balancing on ub change leaves the acetylation contrast intact" overstates it: the pooled converse shrinks 23–35% in my analyses (raw 0.73). The two associations are more symmetric than the report says, so "comparable per unit" still holds. The GLM ub coefficients reproduce closely. My ac coefficients are smaller (mean −0.47 against −0.58; pair 2 −0.28 against −0.50).
- **M3 (minor) is confirmed.** The code defines "active" as a control H3K27ac, H3K4me3 or ATAC peak outside control H3K27me3 peaks. "None" means outside every DiffBind H2AK119ub full peak. The unit is 50 bp bin territory.

## Inputs (read-only)

- **Adult H3K27me3 (outcome).**
  - Files: `/data2/codex/work/retained/opus/fragments_me3_adult/SRR3710154{3,4,5,6,7,8}.parquet` and `SRR3710155{0,1}.parquet`.
  - Pairs follow the public number. Dates: 1 = 2024-01-03, 2 = 2024-07-25, 3 and 4 = 2025-04-01.
- **Adult covariate libraries.** H3K27ac (10) and H2AK119ub (12) from `/data2/codex/work/retained/fragments/SRR*.parquet`.
- **P12 baseline.** Control H3K27me3 (4) from `/data2/codex/work/retained/opus/fragments/H3K27me3EarlyCtrl{1-4}.parquet`.
- **Manifest.** I built [results/v_libraries.tsv](results/v_libraries.tsv) from `/data2/codex/research/investigations/fragments/results/public_metadata.tsv`, not from the auditor's manifest. Its log is [logs/v_manifest.log](logs/v_manifest.log).
- **Class and overlay labels.** `/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz`.
- **Code checked for definitions.**
  - `/data2/codex/research/investigations/ub_composition/code/composition.py`: lines 113 and 129 define active; lines 139–145 define the overlay.
  - `/data2/codex/research/investigations/ub_composition/other_assays/code/class_overlay.py`.
- **For the cross-check only.** The auditor's scratch segments, counts and covariates in `/data2/codex/work/scratch/opus_audit/me3_matching/`, read-only.

## How my method differs from the auditor's

1. **Units** ([code/v_units_counts.py](code/v_units_counts.py)).
   - Active units are maximal runs of active-class bins with one DiffBind overlay code. Unlike the auditor's segments, they are not split on the H3K27ac-peak bit. There are 10,961 up runs (14.92 Mb), 39,095 none (32.28 Mb) and 9,346 invariant (11.87 Mb).
   - Every other readable bin is pooled into one cell per class and overlay.
2. **Counts.** O1 rules: MAPQ ≥ 30, exact (ch, left, span) duplicates dropped with pandas, midpoint 50 bp bin, readable denominator. All 34 libraries were counted from the parquets ([logs/v_count_all.log](logs/v_count_all.log)).
3. **Covariates** ([code/v_analysis.py](code/v_analysis.py)). For each pair they are held out by collection date:
   - adult H3K27ac level and change;
   - adult H2AK119ub level and change;
   - adult control H3K27me3 from other dates;
   - P12 control H3K27me3;
   - log2 width.

   The pseudocount is 1 fragment at the mean depth; the auditor used 0.5 at the median depth. H3K4me3 and the peak-composition fractions are not used.
4. **Adjustment.** Two methods differ from the auditor's:
   - subclassification ATT on quantiles of treated territory, as a ratio of sums;
   - binomial GLMs with natural cubic splines (df 4), offset log(N_M/N_C), chromosome-clustered SEs.

   I also reimplemented entropy balancing on means and squares ([code/v_crosscheck.py](code/v_crosscheck.py)).
5. **Separating units from method** ([code/v_crosscheck.py](code/v_crosscheck.py)).
   - Part (a) applies my stratification to the auditor's own segments, counts and covariates.
   - Part (b) applies my entropy balancing to my units.
6. **Extra checks** ([code/v_extra.py](code/v_extra.py)): element-level excess, the H3K27ac-peak-only restriction (auditor segments, my stratification) and split-half reliability. The first run failed on a pandas name clash (`g.any`). Its log is kept as [logs/v_extra_attempt1_failed.log](logs/v_extra_attempt1_failed.log).

The replication unit is the pair. There are three dates, and pairs 3 and 4 share one.

## Results

### Reproduction (M4)

[results/v_raw.tsv](results/v_raw.tsv) · [results/v_extra.tsv](results/v_extra.tsv) · [results/v_classes.tsv](results/v_classes.tsv)

| pair | E up | E none | E invariant | up − none | up − invariant | element level |
|---|---|---|---|---|---|---|
| 1 | 1.0815 | 0.3122 | 0.0999 | 0.7693 | 0.9816 | 0.7693 |
| 2 | 1.3317 | 0.9439 | 0.7425 | 0.3878 | 0.5892 | 0.3826 |
| 3 | 1.1375 | 0.2532 | 0.2188 | 0.8843 | 0.9187 | 0.8824 |
| 4 | 0.9912 | 0.3968 | 0.2212 | 0.5944 | 0.7700 | 0.5954 |

Readable totals of the eight libraries: Ctrl1–4 5,312,075, 8,265,489, 14,579,110 and 7,935,442; Mut1–4 5,564,148, 5,951,011, 12,365,965 and 7,973,432. The element-level counts are 10,958 up elements and 35,982 no-call elements, the same as the auditor's.

The Cre-artifact exclusion cannot be tested. No active-class bin lies in chr8:30–43 Mb; that region carries only quiet and unreadable labels in `labels_50bp.npz`.

### M1: adjusted excess of active ub-up bins

Values are log2, for pairs 1–4, then the mean. Every row is 4/4 positive unless stated.

| specification | p1 | p2 | p3 | p4 | mean | notes |
|---|---|---|---|---|---|---|
| raw vs none | 0.769 | 0.388 | 0.884 | 0.594 | 0.659 | |
| GLM, splines (ac level and change, ub level, width, two H3K27me3 baselines) | 0.406 | 0.301 | 0.512 | 0.360 | 0.395 | auditor 0.414; SE 0.026–0.029 |
| GLM, splines without acetylation | 0.772 | 0.410 | 0.790 | 0.584 | 0.639 | acetylation carries the GLM reduction |
| strata: ac change quintiles only | 0.465 | 0.303 | 0.631 | 0.362 | 0.440 | auditor ebal ac-change-only 0.432 |
| strata: non-acetylation covariates only | 0.488 | 0.355 | 0.568 | 0.387 | 0.449 | auditor ebal all-but-acetylation 0.446 |
| strata: 5×3×3×3×3 (ac change, ac level, ub level, width, P12 H3K27me3) | 0.369 | 0.309 | 0.526 | 0.319 | 0.381 | 73% of treated territory kept; comparator ub change 0.29 (treated 0.78) |
| same strata on the auditor's segments | 0.368 | 0.319 | 0.529 | 0.348 | 0.391 | |
| entropy balancing, my implementation | 0.110 | 0.190 | 0.240 | 0.120 | 0.165 | ESS 201–212; comparator ub change 0.26–0.32; auditor 0.131 |
| raw vs invariant | 0.982 | 0.589 | 0.919 | 0.770 | 0.815 | |
| strata 5×3×3×3×3 vs invariant | 0.679 | 0.361 | 0.641 | 0.475 | 0.539 | 90% kept |
| strata, non-acetylation only, vs invariant | 0.915 | 0.492 | 0.894 | 0.714 | 0.754 | non-acetylation covariates do little against invariant |
| entropy balancing vs invariant, mine | 0.424 | 0.243 | 0.461 | 0.361 | 0.372 | auditor 0.357 |
| H3K27ac-peak bins, vs none, strata 5×3×3×3×3 | 0.349 | 0.211 | 0.467 | 0.218 | 0.311 | 70% kept; auditor ebal −0.001 (2/4) |
| H3K27ac-peak bins, vs invariant, strata 5×3×3×3×3 | 0.613 | 0.254 | 0.580 | 0.372 | 0.455 | auditor ebal 0.312 |

Sources: [results/v_strat.tsv](results/v_strat.tsv) · [results/v_glm.tsv](results/v_glm.tsv) · [results/v_crosscheck.tsv](results/v_crosscheck.tsv) · [results/v_extra.tsv](results/v_extra.tsv) · logs [v_analysis](logs/v_analysis.log), [v_crosscheck](logs/v_crosscheck.log), [v_extra](logs/v_extra.log).

**Reading.**

- **Direction and rough size are confirmed.** The excess shrinks by about 30–75% against no-call bins and about 30–55% against invariant peaks. It stays positive in every pair.
- **The spread comes from the method, not the units.** Entropy balancing on means and squares gives the lowest values against no-call bins with either implementation and either unit set. Stratification on the same covariates gives roughly 2.5 times more.
- **The lowest values are fragile.** Entropy balancing puts all weight on about 200 no-call segments with a held-out ub change of 0.26–0.32. Stratification shows the same drift (0.29) and still gives 0.38. Treat 0.13–0.17 as a fragile lower bound, not a central estimate.
- **The driver depends on the comparator.** Against invariant peaks, acetylation change does most of the work: non-acetylation covariates alone give 0.74–0.75, acetylation alone 0.43–0.51. Against no-call bins, the non-acetylation covariates jointly remove about as much as acetylation (0.45 against 0.44). No-call bins differ strongly in control H2AK119ub (SMD +1.47) and width.
- **In the claim's literal population the excess is not about zero.** Restricted to H3K27ac-peak bins, stratification gives +0.31 against no-call bins and +0.46 against invariant peaks, 4/4 positive. The auditor's −0.001 depends on entropy balancing with an ESS of 161.

### M2: the converse

Treated bins have held-out H3K27ac change ≤ −0.5 log2; comparators have |change| ≤ 0.2. Each row is balanced on held-out ub change.

| group | raw (mean) | my strata, ub change quintiles × ub level × ac level × width (p1..p4; mean) | my ebal | strata on auditor segments | auditor ebal |
|---|---|---|---|---|---|
| all active | 0.729 | 0.743, 0.218, 0.614, 0.473 (0.512) | 0.562 | 0.470–0.531 | 0.692 |
| invariant ub peaks | 0.378 | 0.353, 0.221, 0.454, 0.382 (0.353) | 0.331 | 0.322–0.348 | 0.402 |
| no-call | 0.378 | 0.514, 0.008, 0.389, 0.373 (0.321) | – | – | 0.357 |
| ub-up | 0.679 | 0.810, 0.306, 0.516, 0.471 (0.526) | – | – | 0.99 (ESS 92) |

- **Balance on ub change.** In the invariant group, treated and comparator ub change are 0.069 and 0.058. In the all-active strata they are 0.60 and 0.55. Treated ac change is −0.89 to −1.13 log2; comparator ac change is about 0.
- **GLM with both changes as linear terms** (spline covariates), per log2 unit:

  | term | p1 | p2 | p3 | p4 | auditor |
  |---|---|---|---|---|---|
  | ub change | 0.497 | 0.212 | 0.616 | 0.450 | 0.51, 0.19, 0.61, 0.43 |
  | ac change | −0.623 | −0.276 | −0.540 | −0.431 | −0.69, −0.50, −0.64, −0.50 |

  Adding ac change cuts the ub coefficient by 41%, from a mean of 0.751 to 0.444. Adding ub change cuts the ac coefficient by 23%, from −0.609 to −0.467.
- **Reliability on my units.** Split-half reliability of ac change is 0.757 unweighted and 0.876 territory-weighted. For ub change it is 0.671 and 0.793. The ordering is the same as the auditor's. Measurement error alone could produce part of the asymmetry in the coefficient cuts.

**Reading.**

- **The converse association is confirmed.** It is 4/4 positive in the pooled active population and inside invariant peaks, the cleanest stratum.
- **Its size is method-dependent.** The pooled balanced excess is 0.47–0.56 by my methods and 0.69 by the auditor's entropy balancing. Within ub-up bins it is 0.45–0.53, against the auditor's 0.99.
- **Within no-call bins, pair 2 is about zero.** It is −0.05 to +0.02, so that row is 3/4, not 4/4.
- **The asymmetric framing is overstated.** The pooled converse shrinks 23–35% when ub change is balanced. Under the same methods the ub-up contrast shrinks 32–75% (none) or 29–55% (invariant). The two associations are of similar size per log2 unit (ac ≈ 0.41–0.48 per log2 of loss; ub 0.44–0.53). That supports describing them as comparable and partly separable, as the auditor recommends, but not as one surviving intact while the other does not.

### M3: definitions

- **Active.** `composition.py` line 113 sets `active = m["ac"] | m["k4"] | m["atac"]`, and line 129 sets `lab[active & ~m["me3"]] = CODE["active"]`. So "active" is the union of control H3K27ac, H3K4me3 and ATAC peaks minus H3K27me3 peaks, not H3K27ac consensus peaks alone.
- **None.** Lines 139–145 paint overlay codes from the DiffBind `K119ub_fullpeak_{invariant,down,up}.bed` files, in that order. Overlay 0 is therefore "outside every DiffBind-tested peak", not "tested and unchanged".
- **Unit.** `class_overlay.py` sums fragments by midpoint bin, so the unit is territory. The element-level aggregation reproduces exactly, so the choice of unit does not change the raw numbers.
- **H3K27ac-peak bins only.** The raw excess is 0.776, 0.345, 0.994 and 0.571, matching the auditor.

### M5 (note): low-acetylation classes

Ub-up minus none, per pair:

| class | p1 | p2 | p3 | p4 |
|---|---|---|---|---|
| quiet intergenic | 1.021 | 0.971 | 1.143 | 0.897 |
| quiet genic | 0.990 | 0.922 | 1.061 | 0.832 |
| other control ub peaks | 0.697 | 0.699 | 0.766 | 0.675 |

These reproduce exactly. Control H3K27ac enrichment is 3.82 log2 for active ub-up bins, against 0.22, 0.94 and 0.35 for these three classes. That is 12.2-, 7.4- and 11.1-fold less, confirming "7–12-fold".

Against tested-unchanged peaks in the same class, the excess is still large:

| class | p1 | p2 | p3 | p4 |
|---|---|---|---|---|
| quiet intergenic | 0.88 | 0.58 | 0.68 | 0.75 |
| quiet genic | 1.08 | 0.86 | 0.81 | 0.82 |
| other control ub peaks | 0.78 | 0.61 | 0.74 | 0.69 |

The aggregate held-out ac change in these classes is −0.20, −0.20 and −0.09 log2. At the per-unit converse slope (about 0.5 log2 H3K27me3 per log2 ac), that would predict at most about +0.1. This supports an H2AK119ub-associated gain that acetylation loss cannot carry.

## Verdicts

| id | severity (auditor) | verdict | corrected effect |
|---|---|---|---|
| M1 | major | partly confirmed | Excess vs no-call after adjustment is 0.17–0.45 (GLM 0.40, strata 0.38–0.45, ebal 0.17); vs invariant 0.37–0.58. 4/4 positive in all full-population specifications. The ebal minimum (0.13/0.17) is a fragile lower bound. Acetylation dominates only against invariant peaks; against no-call bins the other covariates jointly remove as much. In H3K27ac-peak bins, stratification gives +0.31 (4/4) vs no-call and +0.46 vs invariant, not "about zero". |
| M2 | major | partly confirmed | Converse at balanced ub change is +0.47 to +0.56 pooled (auditor 0.69), +0.32 to +0.35 inside invariant peaks (auditor 0.40), +0.45 to +0.53 inside ub-up bins (auditor 0.99), +0.26 to +0.32 inside no-call bins with pair 2 about zero. It shrinks 23–35% when balanced on ub change, so "intact" is wrong. GLM ac coefficient mean −0.47 (auditor −0.58). The ub coefficient reproduces. |
| M3 | minor | confirmed | As stated. |
| M4 | note | confirmed | Exact. |
| M5 | note | confirmed | Exact. It also holds against the invariant comparator (+0.58 to +1.08). |

## What I could not check

- **Order and causation.** Same limit as the auditor: H3K27ac loss may mediate an H2AK119ub effect, or the reverse.
- **H3K4me3 and composition covariates.** I did not use them in my own models. They enter the auditor's models. My stratification on the auditor's segments, which reproduced my own estimates, also omitted them.
- **ATAC change.** No per-fragment adult ATAC files exist.
- **Pair 2 mutant library.** SRR37101545 keeps 6.03 M unique of 10.26 M MAPQ ≥ 30 fragments. Its quality was not investigated. That pair gives the smallest values in every contrast and about zero in the no-call converse.
- **Statistical inference.** There are three dates and four pairs. I report direction counts and within-pair chromosome-clustered SEs only.

## Proposed corrections to the auditor's proposed text

- **Literal population.** Replace "Restricted to H3K27ac-peak bins against no-call bins, the balanced estimate is about zero but too imprecise to interpret" with "Restricted to H3K27ac-peak bins, the adjusted excess depends on the method: −0.00 by entropy balancing (ESS 161, 2/4 positive) and +0.31 by stratification (4/4) against no-call bins; +0.31 to +0.46 against tested-unchanged peaks."
- **Adjusted range.** Give the excess vs no-call as "+0.17 to +0.45 (stratification and GLM +0.38 to +0.45; entropy balancing +0.13 to +0.17, driven by about 200 comparator segments that also gain H2AK119ub)".
- **Converse.** Replace "+0.69 log2 for a mean −1.16 log2 acetylation loss" with "+0.47 to +0.69 depending on the balancing method (4/4 pairs); +0.32 to +0.40 inside unchanged H2AK119ub peaks".
- **Asymmetry claim.** Drop "Balancing on ub change leaves the acetylation contrast intact". Write instead that each association shrinks when the other change is balanced: 23–35% for acetylation and 30–75% for H2AK119ub, depending on comparator and method.
- **Driver claim.** Qualify "Acetylation is the main covariate driving this" as "against tested-unchanged peaks". Against no-call bins, control H2AK119ub level, width and starting H3K27me3 together account for about as much.
- **Primary comparator.** Keep the auditor's recommendation to use tested-unchanged peaks and the low-acetylation classes. Both are robust in my checks.

## Reproduce

Run from `/data2/codex/research/reviews/opus_audit/me3_matching/verify` with `/data2/codex/work/environments/astra/bin/python`:

```
python code/v_manifest.py                      # results/v_libraries.tsv
python code/v_units_counts.py units            # scratch units.parquet, bin2unit.npz
tail -n +2 results/v_libraries.tsv | awk -F'\t' '{print $1"\t"$9}' > /data2/codex/work/scratch/opus_audit/me3_matching_verify/libs.txt
bash code/v_count_all.sh                       # 34 libraries, 4 parallel single-thread processes
cd code && python v_analysis.py && python v_crosscheck.py && python v_extra.py
```

Logs with UTC timestamps and exit codes are in [logs/](logs/). The key-number comparison is in [results/v_keynumbers.tsv](results/v_keynumbers.tsv).
