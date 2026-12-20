<!-- reviews/dyads/response.md -->

## Review for primary Astra — Bap1 CG dyad analysis

I'll work only from the material given. Summary up front: the central decomposition is informative, but the headline contrast (positive m–h co-gain at ATAC-loss centers vs. negative in flanks/gene bodies as *distinct local biology*) is not yet defensible. Three confounds — baseline saturation, cross-batch-shared composition, and the between- vs within-locus split of the product — each independently can produce the observed pattern.

### The strongest defensible inference, stated
"At ATAC-loss centers Δm and Δh are positively associated at the same dyads (cross-pool product +77.4 pp²), the opposite of the within-library estimate (−12.37 at H2AK119ub summits), so the within-library negative is a shared-denominator artifact and the true local association is positive and sign-flips between centers and flanks."

The first clause (within-library negative is an artifact) is solid. The inference that the positive cross-pool product reflects a *local co-modification process that differs between centers and flanks* is what I think fails.

### Falsifications that materially change it

1. **The within-library negative needs no biology.** m̂ and ĥ share a denominator and a multinomial allocation across {m, h, u, unclassified}. Sampling (and any misclassification between m and h) forces Cov(m̂,ĥ)<0 at fixed s even when the truth is independent. The cross-pool product (Δm₁Δh₂, orientations averaged) removes exactly this coupling. So the sign flip between within- and cross-batch estimates is expected and is *not* evidence of a hidden positive biology — it is evidence the naive estimate was confounded. Report it as such; do not frame the two numbers as competing biological claims.

2. **Your own decomposition points to composition, not local co-modification.** At centers, +77.4 total vs. +68.0 from the product of regional means → only **+9.36** is genuine within-region (dyad-level) covariance. For genes, −3.94 vs. −2.37 → the within-gene term is small and you already note "much of the negative association is broad." In both cases the bulk of the signal is *between-locus*: loci where regional-mean m and h move together. That is the signature of a regional/compositional shift, not of coordinated modification at individual dyads. This substantially weakens the "local process" reading.

3. **Saturation plausibly explains the center/flank sign difference entirely.** Your s-bin result (product positive at low/intermediate control s, negative at s≥75%) is a textbook ceiling signature: with headroom both marks can rise (positive); near saturation a gain in m must come at h's expense (negative). Centers and flanks have "very different proportions of dyads in those bins." So the center(+)/flank(−) contrast may be a pure function of each window's baseline-s *distribution*, with no difference in underlying process. This is the single most damaging alternative and must be excluded before any center-vs-flank claim.

4. **Cross-pool removes sampling coupling but not shared confounding.** The two adult batches differ in prep and pipeline (P12 differs further and is not usable for this trick). Any composition change correlated across batches — most plausibly a granule-lineage *maturation-stage* shift (progenitor→migrating→mature), which the 12 *mature* cell-type reference cannot represent — produces a positive Δm₁Δh₂ that is compositional, not local. Your mixture falsification tests only mature types, so it does not close this door. With no animal tracking, the product also blends technical batch covariance with biology.

5. **The R-ratio identity failure argues for heterogeneity, not a clean process.** Under global per-state multipliers (m₁=a·m₀, h₁=b·h₀, u₁=c·u₀), R(h,u)−R(m,u) ≡ R(h,m) exactly. The +0.579 log2 disagreement (stable across strata) therefore falsifies any uniform rescaling of m/u and h/u — i.e., the "effect" depends on baseline composition. That is consistent with saturation + mixture, and inconsistent with a single local mechanism. R(h,u)>R(s,u) likewise just reflects m's lower ratio dragging the sum down; it is algebra, not a second process. These are weighted odds contrasts, not fluxes — do not read enzyme direction (DNMT3A deposition vs. TET turnover vs. m→h conversion) from them; steady state cannot orient the pathway, and the small positive Tet transcript effects do not license a direction either.

### Statistical flaws to flag
- The weight s₀s₁ in E[s₀h₁−s₁h₀]/E[s₀s₁] drops all-zero-baseline positions — a baseline-dependent selection that interacts with the saturation confound.
- Rounding to 0.001 biases products of small quantities (gene-body −3.94 pp² and the −19.1 flank are small enough to be sensitive); recompute from unrounded fractions.
- Complete-case filtering across all 16 libraries selects higher-coverage/more-modified sites, shifting the baseline-s distribution you then condition on.
- The flank-ratio "forecast" (7 vs. actual 12 pp) compares signed shifts against symmetric exposures; as you note it is not a prediction, and the gap is itself expected under differential headroom.

### Most informative discriminating tests (within resources)
1. **Single-molecule joint m/h state across adjacent CpGs in the 200 bp window.** evoC is per-read; test whether the window's per-molecule composition is unimodal (cell-intrinsic co-modification) or bimodal/all-m vs all-h molecules (mixture). This separates composition from local directly — the one thing the dyad-mean products cannot do. Compute co-occurrence across *different* CpGs to avoid the same-site denominator artifact.
2. **Full-distribution saturation matching.** Re-test the center vs. flank product after matching the *entire* baseline-s distribution (binned from disjoint controls), not the mean. If the sign difference vanishes, it is saturation; report it as such.
3. **Your planned high-h-at-matched-s → Δs test is the right instrument, with two fixes:** bin on baseline (m,h) *jointly* (s alone leaves h/s free) and estimate both the binning covariate and Δs from *disjoint* control/mutant pools, so no state is remeasured in the same reads.
4. **Maturation-stage deconvolution.** Fit the four s changes with a progenitor↔mature granule reference (or a maturation marker-gene methylation signature), not the 12 mature types. If a maturation-shift mixture fits all four, composition is sufficient and the local claim is unsupported.

### What to report now
Report: (i) the within-library m–h negative is a shared-count artifact; (ii) the de-coupled cross-pool products as *descriptive* joint-odds/covariance contrasts; (iii) that the bulk of the center product is between-locus (regional), not dyad-level. Do **not** report a center-specific local co-modification mechanism, any enzyme direction, or the center/flank sign flip as biology until tests 1–2 exclude saturation and maturation-state mixture. Note the batch/prep/pipeline confound and absence of animal tracking as limitations on every cross-pool quantity.
