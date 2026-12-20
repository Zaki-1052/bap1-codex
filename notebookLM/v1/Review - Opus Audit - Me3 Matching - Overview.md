# Review - Opus Audit - Me3 Matching - Overview

# me3_matching: does the extra H3K27me3 gain at H2AK119ub-gaining active sites survive matching?

Delegate audit for primary Opus. Unit `me3_matching`. Written 2026-12-19 (UTC). This folder holds code, logs and results only. No other file was edited.

## Bottom line

1. **Reproduced exactly.** Per pair, active bins inside DiffBind H2AK119ub-up peaks gain +1.08, +1.33, +1.14 and +0.99 log2 H3K27me3 share (mean 1.135). Active bins outside any DiffBind H2AK119ub peak gain +0.31, +0.94, +0.25 and +0.40 (mean 0.477). Fragment counts in every class × overlay cell match `class_overlay_counts.tsv` (maximum difference 0). The excess (up minus none) is +0.77, +0.39, +0.88 and +0.59 (mean **0.659**).
2. **The excess mostly survives in direction but not in size (major).** The two groups differ strongly in held-out acetylation loss (standardized mean difference −0.75), control H3K27ac (+0.52), control H2AK119ub (+1.47), width (+0.62) and starting H3K27me3 (+0.42). Adjusted, the excess is smaller:

   | Method (active bins, 14.9 Mb up vs 32.3 Mb no-call) | Excess vs none | Pairs positive |
   |---|---|---|
   | Raw | +0.66 | 4/4 |
   | Binomial GLM, overlay indicator plus covariates | +0.41 | 4/4 |
   | Coarsened exact matching (80% of treated territory kept) | +0.36 | 4/4 |
   | Entropy balancing (comparator effective n about 235 of 40,620 segments) | +0.13 | 4/4 |
   | Entropy balancing, H3K27ac-peak bins only (the claim's literal population) | −0.00 (−0.03, +0.08, +0.03, −0.08) | 2/4; uninformative: ESS 161, jackknife SE 0.12–0.21 |

   - **Against no-call bins:** a 37–80% reduction.
   - **Against active bins in tested but unchanged H2AK119ub peaks (invariant):** the raw excess of +0.82 becomes +0.36 to +0.63 across methods (entropy balancing +0.42, +0.22, +0.45, +0.34; coarsened exact matching +0.63, which leaves P12 H3K27me3 imbalanced). Positive in 4/4 pairs.
   - **Acetylation alone:** balancing on held-out H3K27ac level and change removes 34–46% of the excess.
   - **Per unit of ub change:** raw, the excess is about 1.0 log2 H3K27me3 per log2 H2AK119ub for both comparators (0.66/0.64 and 0.82/0.80). Adjusted, it is 0.30 (vs none, after allowing for the comparator's own ub gain), 0.53 (vs invariant) and 0.43 (GLM). That is a 50–70% reduction even after the comparator-drift caveat in section 3.
3. **The converse holds and is robust to matching on H2AK119ub change.** Active bins losing H3K27ac (held-out Δac ≤ −0.5, mean −1.16) were compared with bins with stable H3K27ac (|Δac| ≤ 0.2). Comparator territory was entropy-balanced on held-out ub change, ub level, ac level, width, starting H3K27me3 and composition.
   - The H3K27me3 excess is +0.72 raw and +0.69 balanced (+0.89, +0.50, +0.78, +0.60, 4/4 pairs). It also holds within tested-unchanged peaks (+0.40, where ub change is only +0.07), within no-call bins (+0.36) and within ub-up bins (+0.99; comparator ESS only 92). All are 4/4 pairs. See section 5b.
   - Balancing on ub change leaves the acetylation contrast intact. Balancing on acetylation (with the other covariates) removes 46–80% of the ub-up contrast.
   - **GLM with both changes, per unit:** ac change −0.69, −0.50, −0.64, −0.50 log2 per log2; ub change +0.51, +0.19, +0.61, +0.43. Per unit, the two effects are comparable.
   - **Reliability:** ac change r = 0.68 unweighted and 0.85 territory-weighted; ub change r = 0.62 and 0.77. Ac change is measured somewhat more reliably, so a per-SD ranking of the two is not secure.
4. **H2AK119ub gain still has its own association.**
   - Among active bins with stable H3K27ac (|Δ| ≤ 0.2), ub-up bins gain +0.46 more than invariant bins and +0.39 more than no-call bins (4/4 pairs).
   - Outside active sites there is little acetylation to lose. There, ub-up bins gain about +0.7 to +1.0 log2 more H3K27me3 share than bins without a call (4/4 pairs). This holds in quiet intergenic and genic chromatin and in other control ub peaks.
5. **Recommended wording.** Report two partly separable associations: H3K27me3 gain with H2AK119ub gain, and H3K27me3 gain with H3K27ac loss. Do not present the +1.14 vs +0.48 contrast as an H2AK119ub-specific effect. These data cannot order the two changes or establish recruitment.

## Question

The claim is OPUS_REPORT.md finding 3 and the hypotheses.md O1 entry "other_assays final report". Within the same adult H3K27me3 libraries (4 pairs, 3 collection dates), control active sites that gain H2AK119ub gain more H3K27me3 share (+1.14 log2) than control active sites with no H2AK119ub call (+0.48), 4/4 pairs. The claim describes this as consistent with H2AK119ub-dependent PRC2 recruitment.

The concern is that these sites are also the most acetylated and lose the most H3K27ac, and they differ in width, starting H3K27me3, control H2AK119ub and DiffBind power. Any of these could carry the H3K27me3 gain.

## Inputs (all read-only)

- **Adult H3K27me3 fragments (outcome).** `/data2/codex/work/retained/opus/fragments_me3_adult/SRR3710154{3,4,5,6,7,8}.parquet` and `SRR3710155{0,1}.parquet`.
  - Pairs follow `/data2/codex/research/investigations/ub_composition/other_assays/manifests/H3K27me3_adult_pairs.tsv`: p1 2024-01-03, p2 2024-07-25, p3 and p4 2025-04-01. That manifest points to `/data2/codex/work/retained/polycomb/fragments/`; the files are byte-identical by md5 for SRR37101551, checked.
- **Adult H2AK119ub (12), H3K27ac (10) and H3K4me3 (7) fragments.** `/data2/codex/work/retained/fragments/SRR*.parquet`. Labels, dates and sex come from `/data2/codex/research/investigations/fragments/results/public_metadata.tsv`.
- **P12 H3K27me3, H2AK119ub and H3K27ac fragments.** `/data2/codex/work/retained/opus/fragments/{H3K27me3,H2AK119ub,H3K27ac}Early{Ctrl,Mut}{1-4}.parquet`. Only the P12 control H3K27me3 libraries are used.
- **Class and overlay labels.** `/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz`.
- **Control peaks.** `/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/{K27ac,K4me3,ATAC,K27me3,K119ub}_ctrl.bed`.
- **DiffBind sets.** `/data2/codex/repos/early-modality/data/PI/adult/K119ub_fullpeak_{up,down,invariant}.bed`, already in the overlay codes.
- **Original computation.** `/data2/codex/research/investigations/ub_composition/other_assays/code/class_overlay.py` with `results/class_overlay_counts.tsv` and `results/class_overlay_pair_effects.tsv`.

Library list: [manifests/libraries.tsv](manifests/libraries.tsv). Per-library fragment totals: [results/library_counts.tsv](results/library_counts.tsv).

## Method

1. **Segments.** [code/build_segments.py](code/build_segments.py) partitions readable autosomal 50 bp bins into maximal runs with the same O1 class label, DiffBind overlay code and control-H3K27ac-peak bit.
   - This gives 2,707,764 segments. Among active bins there are 11,545 ub-up segments (14.9 Mb), 40,620 with no DiffBind ub overlap (32.3 Mb) and 9,720 ub-invariant segments (11.9 Mb).
   - The script asserts that repainting the control BEDs reproduces the stored active class exactly.
2. **Counting.** [code/count_libs.py](code/count_libs.py) applies the O1 rules: MAPQ ≥ 30, exact duplicates on (ch, left, span) removed, midpoint bin, readable denominator. Counts are made per segment for 61 libraries.
3. **Reproduction.** [code/reproduce.py](code/reproduce.py) sums the counts back to class × overlay cells and compares them with the original tables.
4. **Covariates, per pair and held out by collection date.** For each H3K27me3 pair, every covariate library comes from dates other than that pair's date. ([code/analysis.py](code/analysis.py), `covariates()`.)
   - **H3K27ac.** Control density (log2 mean CPM over territory) and log2 mutant/control change, from adult H3K27ac. Pair 1 excludes 2024-01-03, pairs 3 and 4 exclude 2025-04-01, pair 2 uses all.
   - **H2AK119ub.** The same two quantities from adult H2AK119ub. Pair 1 excludes 2024-01-03, pair 2 excludes 2024-07-25, pairs 3 and 4 use all.
   - **H3K4me3.** Control density from adult H3K4me3, same date rule.
   - **Starting H3K27me3.** Adult control density from the other dates' control libraries only, never the evaluated pair's own control. P12 control density comes from other animals.
   - **Size and composition.** Width (log2 bp) and the fraction of bins in control H3K27ac, H3K4me3 and ATAC peaks.
   - The pair's own control H3K27me3 density is kept only as a balance diagnostic.
5. **Outcome.** For a weighted group g, E_g = log2[(Σ w_i M_i / N_M) / (Σ w_i C_i / N_C)]. This is O1's share ratio. The excess E_up − E_comparator cancels the library-closure term.
6. **Matching (ATT, comparator territory re-weighted to the ub-up territory).** No outcome library is used to build the weights.
   - **(a) Entropy balancing** on territory-weighted means of 10 covariates, plus squares of 6.
   - **(b) Coarsened exact matching** on tertiles of ac level, ac change, ub level, held-out H3K27me3 and width.
   - Balance (standardized mean differences), effective n and retained treated territory are reported. The chromosome jackknife refits the weights.
   - [code/decompose.py](code/decompose.py) adds one covariate group at a time and drops one group at a time. It also reports the re-weighted comparator's held-out ub change.
7. **Binomial GLMs per pair** ([code/models.py](code/models.py)). The response is the mutant count out of mutant + control. The offset is log(N_M/N_C). The coefficient is a change in log share ratio, reported in log2. Standard errors are clustered by chromosome.
8. **Converse and discriminating checks** ([code/models.py](code/models.py)):
   - a quintile grid of ub change × ac change;
   - fixed ac-change bins inside the none, invariant and up groups;
   - ub-up bins in other classes, with their held-out ac level and change;
   - an element-level repeat (whole active elements);
   - split-half reliability of both changes.
9. **Covariate-source sensitivity** ([code/sensitivity.py](code/sensitivity.py)). Covariates from all libraries, and held-out covariates plus the pair's own control H3K27me3.
10. **Summary table.** [results/summary.tsv](results/summary.tsv), written by [code/summarize.py](code/summarize.py).

The replication unit is the pair. There are three dates, and pairs 3 and 4 share one. The chromosome-jackknife standard errors are within-pair precision only. No site-level p-values are reported.

## Results

### 1. Reproduction

[results/reproduce_pair_effects.tsv](results/reproduce_pair_effects.tsv) · [log](logs/reproduce.log)

All 28 class × overlay counts in all 8 libraries match `class_overlay_counts.tsv`, with a maximum difference of 0. The effects match `class_overlay_pair_effects.tsv` to within 5e-5, the rounding of that file.

| pair (date) | active up | active none | active invariant | up − none | up − invariant |
|---|---|---|---|---|---|
| 1 (2024-01-03) | 1.082 | 0.312 | 0.100 | 0.769 | 0.982 |
| 2 (2024-07-25) | 1.332 | 0.944 | 0.743 | 0.388 | 0.589 |
| 3 (2025-04-01) | 1.138 | 0.253 | 0.219 | 0.884 | 0.919 |
| 4 (2025-04-01) | 0.991 | 0.397 | 0.221 | 0.594 | 0.770 |
| mean | 1.135 | 0.477 | 0.321 | 0.659 | 0.815 |

Whole active elements give the same excess: 0.769, 0.383, 0.882, 0.595 (10,958 elements with any ub-up bin vs 35,982 with no DiffBind bin). See [results/element_level.tsv](results/element_level.tsv).

**Definitions that differ from the claim's wording:**

- **"Active" is broader than H3K27ac peaks.** It is any control H3K27ac, H3K4me3 or ATAC consensus peak bin outside control H3K27me3 peaks. Restricting to bins inside control H3K27ac peaks gives a raw excess of 0.776, 0.345, 0.994 and 0.571, so the size is similar.
- **"No H2AK119ub call" means outside every DiffBind H2AK119ub consensus peak.** It does not mean "tested and unchanged". The tested-unchanged comparator (invariant) gives a larger raw excess (0.815).
- **The unit is territory.** Fragments in 50 bp bins are summed, not counted per site.

### 2. Imbalance before matching

Standardized mean differences, territory weighted, mean of 4 pairs. Source: [results/balance.tsv](results/balance.tsv).

| covariate (held out) | up vs none, before | after ebal | after CEM | up vs invariant, before | after ebal | after CEM |
|---|---|---|---|---|---|---|
| ac change | −0.75 | 0.00 | −0.12 | −0.80 | 0.00 | −0.19 |
| control H3K27ac | +0.52 | 0.00 | +0.07 | +0.39 | 0.00 | +0.09 |
| control H2AK119ub | +1.47 | 0.00 | +0.31 | −0.29 | 0.00 | −0.10 |
| width | +0.62 | 0.00 | +0.23 | −0.01 | 0.00 | +0.01 |
| adult control H3K27me3 (other dates) | +0.42 | 0.00 | +0.05 | −0.12 | 0.00 | +0.01 |
| P12 control H3K27me3 | +0.26 | 0.00 | −0.01 | −0.66 | 0.00 | −0.56 |
| own-pair control H3K27me3 (diagnostic) | +0.37 | +0.02 | +0.09 | −0.14 | +0.11 | +0.01 |
| ub change (the "treatment", not balanced) | +1.45 | +0.99 | +1.06 | +1.80 | +1.53 | +1.59 |

### 3. Adjusted excess

Values are log2 for pairs 1–4, then the mean. All rows have 4/4 pairs positive unless stated.

| specification | p1 | p2 | p3 | p4 | mean | notes |
|---|---|---|---|---|---|---|
| up vs none, raw | 0.769 | 0.388 | 0.884 | 0.594 | 0.659 | |
| up vs none, GLM indicator + 10 covariates | 0.437 | 0.284 | 0.557 | 0.377 | 0.414 | per unit of indicator |
| up vs none, CEM | 0.276 | 0.306 | 0.492 | 0.360 | 0.358 | 80% of treated territory kept; ESS 788 |
| up vs none, entropy balancing | 0.121 | 0.117 | 0.187 | 0.100 | 0.131 | ESS 235/40,620; jackknife SE 0.08–0.14; weighted comparator ub change rises from 0.11 to 0.32 (treated 0.76) |
| up vs invariant, raw | 0.982 | 0.589 | 0.919 | 0.770 | 0.815 | |
| up vs invariant, CEM | 0.810 | 0.456 | 0.684 | 0.574 | 0.631 | 97% kept; P12 H3K27me3 still imbalanced (−0.56) |
| up vs invariant, entropy balancing | 0.419 | 0.223 | 0.448 | 0.338 | 0.357 | ESS 539/9,720; jackknife SE 0.04–0.17; comparator ub change 0.08 |
| H3K27ac-peak bins only, up vs none, entropy balancing | −0.034 | 0.080 | 0.030 | −0.078 | −0.001 | 2/4 positive; ESS 161 |
| H3K27ac-peak bins only, up vs invariant, entropy balancing | 0.388 | 0.168 | 0.392 | 0.299 | 0.312 | |

Source: [results/matched_excess.tsv](results/matched_excess.tsv) · [summary](results/summary.tsv) · [log](logs/analysis.log).

The strongest reduction is entropy balancing against no-call bins, and it is partly an artifact of that comparator. Balancing no-call bins on acetylation loss and control H2AK119ub selects about 235 effective no-call segments that themselves gain H2AK119ub. Their held-out ub change is 0.32 log2, against 0.11 unweighted. Part of the contrast being estimated is therefore removed.

Scaled by the remaining ub-change contrast, the adjusted excess is:
- about 0.30 log2 H3K27me3 per log2 H2AK119ub (vs none);
- about 0.53 (vs invariant);
- 0.43 in the GLM with both changes.

For comparison, the raw contrast is about 1.0 log2 per log2 for both comparators (0.659/0.64 and 0.815/0.80 of ub-change difference). Even after allowing for the comparator's ub drift, adjustment removes 50–70% of the per-unit association.

Covariate sources hardly matter. Using all libraries gives 0.128 (none) and 0.330 (invariant); adding the pair's own control H3K27me3 gives 0.153 and 0.444. See [results/sensitivity_covariate_sources.tsv](results/sensitivity_covariate_sources.tsv) and [log](logs/sensitivity.log).

**Entropy-balancing convergence.** BFGS reported non-convergence (precision loss) in 10 of the 16 main fits. In every fit, including the decomposition, sensitivity and converse fits, the achieved balance gap is ≤ 1.1e-8 SD on every balanced moment (`max_std_gap` in the result tables). The weights do balance.

### 4. Which covariates remove the excess

Entropy-balancing decomposition, mean of 4 pairs. Source: [results/decomposition.tsv](results/decomposition.tsv) · [log](logs/decompose.log).

- **Against invariant (raw 0.815).**
  - Balancing H3K27ac level and change alone gives 0.443, a 46% reduction.
  - ac change alone gives 0.430.
  - ac level alone gives 0.781.
  - Each of ub level, H3K27me3 baseline, size and composition alone gives 0.72–0.81.
  - All covariates except acetylation give 0.743.
  - **Acetylation change carries the reduction.**
- **Against none (raw 0.659).**
  - Acetylation alone gives 0.437.
  - ub level alone gives 0.710, size alone 0.629, H3K27me3 baseline alone 0.728.
  - All together give 0.131. The step from about 0.44 to 0.13 needs acetylation, ub level and size together, and it coincides with the comparator's rising ub change described in section 3.

### 5. Converse: H3K27ac loss at fixed H2AK119ub change

Sources: [results/glm_coefficients.tsv](results/glm_coefficients.tsv) · [results/grid_ub_x_ac.tsv](results/grid_ub_x_ac.tsv) · [results/within_strata_contrasts.tsv](results/within_strata_contrasts.tsv) · [results/mirror_ac_change.tsv](results/mirror_ac_change.tsv) · [results/change_reliability.tsv](results/change_reliability.tsv).

- **GLM, all 63,133 active segments, both changes plus 8 other covariates.** Values are log2 H3K27me3 share ratio per log2 unit of change; per-SD values are in the summary.

  | term | p1 | p2 | p3 | p4 |
  |---|---|---|---|---|
  | ac change | −0.69 | −0.50 | −0.64 | −0.50 |
  | ub change | +0.51 | +0.19 | +0.61 | +0.43 |

  Without ac change in the model, the ub-change coefficient is +0.95, +0.49, +1.03 and +0.75. Adding ac change cuts it by about 45%.
- **Grid of ub-change quintile × ac-change quintile (active territory).** H3K27me3 gain rises monotonically along both axes. Within every ub quintile and every pair, the ac-loss quintile exceeds the ac-gain quintile by 0.52–1.58 log2. Within every ac quintile, the ub-gain quintile exceeds the ub-loss quintile by 0.44–1.45.

  The grid does not hold ub change fixed. Within ub quintile 5, the ub-up fraction of territory falls from 0.70 at ac quintile 1 to 0.32 at ac quintile 5. Section 5b gives the properly balanced converse test.

  Mean over pairs, rows from ub loss (1) to ub gain (5), columns from ac loss (1) to ac gain (5):

  |  | ac1 | ac2 | ac3 | ac4 | ac5 |
  |---|---|---|---|---|---|
  | ub1 | 0.59 | 0.33 | 0.27 | 0.23 | −0.04 |
  | ub3 | 1.02 | 0.72 | 0.57 | 0.49 | 0.17 |
  | ub5 | 1.71 | 1.21 | 1.06 | 0.87 | 0.55 |

- **Fixed ac bins.**
  - **H3K27ac loss without H2AK119ub gain.** Within invariant bins (ub change +0.07 vs −0.04), ac ≤ −0.5 minus stable ac gives +0.38, +0.21, +0.46, +0.42.
  - **H2AK119ub gain without H3K27ac change.** Within stable-ac bins, up minus invariant gives +0.41, +0.39, +0.57, +0.46, and up minus none gives +0.33, +0.24, +0.64, +0.38.
  - Within no-call bins, ac-loss bins also gain ub (+0.51), so that mirror is confounded.
- **Measurement reliability.** Split-half correlations come from disjoint collection dates. Ub change: 0.62 unweighted, 0.77 territory-weighted, 0.83 for segments ≥ 1 kb. Ac change: 0.68, 0.85 and 0.93 respectively. Ac change is the more reliably measured quantity, especially on the count-weighted scale the GLM effectively uses. That favours ac change in any per-SD comparison, so I describe the two effects only as comparable. Covariate noise also leaves residual confounding in every adjusted estimate.

### 5b. Symmetric converse balance

[code/converse_balance.py](code/converse_balance.py) · [results/converse_balance.tsv](results/converse_balance.tsv) · [log](logs/converse_balance.log)

- **Treated:** active segments with held-out Δac ≤ −0.5 log2.
- **Comparator:** active segments with |Δac| ≤ 0.2.
- **Balanced on** (territory-weighted means, plus squares): held-out ub change, control ub, control ac, width, held-out adult and P12 control H3K27me3, H3K4me3 and composition. Everything is balanced except ac change.
- The chromosome jackknife refits the weights.

| group | treated (segments, Mb) | raw excess (mean) | balanced excess p1, p2, p3, p4 (mean) | jackknife SE | comparator ESS | ub change treated = balanced comparator |
|---|---|---|---|---|---|---|
| all active | 17,130, 16.6 | +0.72 | +0.89, +0.50, +0.78, +0.60 (+0.69) | 0.06–0.10 | 368 | +0.64 (comparator raw +0.11) |
| invariant ub peaks | 1,772, 2.2 | +0.37 | +0.33, +0.37, +0.50, +0.41 (+0.40) | 0.04–0.07 | 658 | +0.07 |
| no ub call | 9,575, 6.4 | +0.36 | +0.44, +0.26, +0.38, +0.35 (+0.36) | 0.05–0.12 | 876 | +0.51 |
| ub-up | 5,700, 7.9 | +0.69 | +1.27, +0.75, +1.09, +0.84 (+0.99) | 0.07–0.14 | 92 | +0.93 |

The mean held-out Δac of the treated group is −0.90 to −1.28 log2. The balanced comparator's Δac is about 0.

The H3K27ac-loss association with H3K27me3 gain does not shrink when ub change is balanced. It is positive in every pair and every group. By contrast, the ub-up association loses 46% (invariant) to 80% (none) when acetylation is balanced.

Per unit, the two are comparable:
- ac loss: about 0.6 log2 H3K27me3 per log2 ac (0.69/1.16);
- ub gain: about 0.53 (vs invariant) and 0.43 (GLM).

Neither ranking is secure, given the different reliability of the two measures and the possibility that one change lies downstream of the other.

### 6. Discriminating check: ub-up bins with little acetylation

Source: [results/ubup_by_class.tsv](results/ubup_by_class.tsv).

| class, ub-up bins | H3K27me3 share change (mean) | up − none in same class (p1..p4) | held-out ac change (aggregate) | control H3K27ac enrichment (log2) | ub change (aggregate) |
|---|---|---|---|---|---|
| active | 1.14 | 0.77, 0.39, 0.88, 0.59 | −0.64 | 3.82 | +0.73 |
| quiet intergenic | 1.05 | 1.02, 0.97, 1.14, 0.90 | −0.20 | 0.21 | +0.93 |
| quiet genic | 0.98 | 0.99, 0.92, 1.06, 0.83 | −0.20 | 0.94 | +0.82 |
| other control ub peaks | 0.90 | 0.70, 0.70, 0.77, 0.68 | −0.09 | 0.35 | +0.61 |

These bins have about 7–12-fold less control H3K27ac than active ub-up bins and little ac change. They still gain H3K27me3 share about as much as active ub-up bins. An H2AK119ub-associated H3K27me3 gain therefore exists where acetylation loss cannot carry it. Within active sites, part of the larger raw excess comes with acetylation loss.

## What I could not check

- **Order and causation.** H3K27ac loss could lie downstream of H2AK119ub gain. If so, adjusting for it removes part of a real H2AK119ub effect, and the adjusted values are lower bounds. The reverse ordering is also possible, and so is a common cause. Two ages and these designs cannot distinguish them.
- **ATAC.** No per-fragment adult ATAC files are available, only centre counts and bigwigs. Accessibility change was not used as a covariate; control ATAC-peak composition was.
- **Group definition.** The DiffBind up, invariant and down sets used all 12 adult H2AK119ub libraries, including the two dates shared with H3K27me3 pairs 1 and 2. Only the continuous covariates are held out.
- **Residual confounding.** Covariates are noisy (split-half r 0.62–0.68 per segment). Entropy balancing against no-call bins depends on about 235 effective segments.
- **Pair 2.** Mutant library SRR37101545 has 10.26 M MAPQ≥30 fragments but 6.03 M unique. It shows high share gains in every active group (none +0.94), and its excesses are the smallest. I did not investigate further.
- **Absolute scale.** These are shares only. The up-minus-comparator contrasts cancel the closure term but say nothing per nucleus.

## Proposed corrections

**Major.** Finding 3 and its hypotheses.md entry "other_assays final report": the +1.14 vs +0.48 contrast is reproduced exactly, but about half of it travels with concurrent H3K27ac loss and level. Proposed replacement text:

> Within the same adult H3K27me3 libraries (4 pairs, 3 dates), active bins (control H3K27ac, H3K4me3 or ATAC peaks without H3K27me3) inside DiffBind H2AK119ub-up peaks gain more H3K27me3 share than active bins outside any H2AK119ub peak (+1.14 vs +0.48 log2, 4/4 pairs).
>
> These bins also lose more H3K27ac and start more acetylated. Balancing held-out acetylation level and change, width, starting H3K27me3, control H2AK119ub and promoter composition leaves an excess of +0.13 to +0.41 against no-call bins and +0.36 to +0.63 against tested-unchanged H2AK119ub peaks. These are 4/4 pairs positive. Restricted to H3K27ac-peak bins against no-call bins, the balanced estimate is about zero but too imprecise to interpret.
>
> At balanced H2AK119ub change, H3K27ac loss goes with H3K27me3 gain of comparable size per log2 unit (+0.69 log2 for a mean −1.16 log2 acetylation loss, 4/4 pairs). This holds even within unchanged H2AK119ub peaks (+0.40).
>
> H2AK119ub-up bins with little acetylation (quiet chromatin, other H2AK119ub peaks) gain about +0.7 to +1.0 log2 more than unmarked bins.
>
> The data therefore show two partly separable associations. They are compatible with H2AK119ub-dependent PRC2 recruitment and with PRC2 access after acetylation loss, and cannot order them.

**Minor.** "Control H3K27ac consensus peaks" should read "control H3K27ac, H3K4me3 or ATAC peaks outside H3K27me3 peaks". "Active sites with no H2AK119ub call" should read "active bins outside any DiffBind H2AK119ub peak".

**Note.** The tested-unchanged comparator (invariant) gives a larger raw excess (+0.82) and a more robust adjusted excess (+0.36 to +0.63) than the no-call comparator. It is the better comparator for DiffBind power.

**Proposed register entry for hypotheses.md:** "O1 audit (me3_matching): the H3K27me3 excess at active H2AK119ub-up bins (raw +0.66 vs no-call) shrinks to +0.13–0.41 after held-out covariate balance (+0.36–0.63 vs invariant), 4/4 pairs positive. In H3K27ac-peak bins vs no-call it is about 0 but uninformative (ESS 161). Per log2 ub, it falls from about 1.0 to 0.3–0.5. At balanced ub change, acetylation loss carries an unchanged excess (+0.69, 4/4; +0.40 within invariant peaks). Ub-up bins without acetylation gain about +0.7 to +1.0 over unmarked bins. Two partly separable associations of comparable per-unit size; no order. Evidence: research/reviews/opus_audit/me3_matching/."

## Reproduce

Run from `/data2/codex/research/reviews/opus_audit/me3_matching`, using `/data2/codex/work/environments/astra/bin/python`:

```
python code/make_manifest.py                      # manifests/libraries.tsv
python code/make_shards.py                        # manifests/shard0-3.tsv
python code/build_segments.py                     # writes /data2/codex/work/scratch/opus_audit/me3_matching/{binseg.npz,segments.parquet}
python code/count_libs.py manifests/shardN.tsv /data2/codex/work/scratch/opus_audit/me3_matching/counts 1   # N = 0..3, run in parallel
python code/collect_counts.py                     # results/library_counts.tsv
python code/reproduce.py
cd code && python analysis.py && python models.py && python decompose.py && python sensitivity.py && python converse_balance.py && cd .. && python code/summarize.py
```

`make_shards.py` and `collect_counts.py` were first run as inline snippets. They were saved as scripts afterwards and rerun; their outputs are md5-identical ([logs/housekeeping_scripts.log](logs/housekeeping_scripts.log)).

Logs with UTC start and end times are in [logs/](logs/). `analysis_attempt1_failed.log` records a JSON-serialization crash that occurred before any result was written. `count_me3_adult.log` records a multiprocessing failure: the sandbox has no writable /dev/shm, so counting runs as 4 sequential shard processes.
