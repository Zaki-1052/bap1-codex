<!-- reviews/sequence/response.md -->

## Overview for Astra

The two claims rest on associations that are mostly determined by baseline T level and by how the enzyme "scores" are defined. Your own conditioning analyses already show where the signal dies. Below I separate what is mechanistically informative from what is near-tautological, give the one rival that reproduces everything without any change in enzyme targeting, and rank the checks.

## Claim 1 (DNMT3A substrate preference)

**The headline slope difference is a post-selection, baseline-T artifact, and you have already demonstrated this.** The +1.24 [0.95,1.53] jackknife interval does not price in "emerged after screening many groups" — chromosome jackknife resamples the estimation noise, not the group-selection search, so the interval is optimistically narrow. The honest estimates are the ones that survive conditioning:

- Within-window T-bin matching: **+.56 vs +.53** (difference ≈ 0).
- Eligible dyads, no bins: +.57 vs +.34 — the gap is already half gone before any binning.
- Cross-sex symmetrized estimator, linear-T-adjusted: contrast **−.09 [−.32,+.13]**, i.e. consistent with zero; raising depth to 8 gives +.83 vs +.78.
- Cross-fold prediction: all six sequence predictors add **0.6–1.4%** of the cross-sex within-window ΔT covariance after quadratic T.

So ~all of the loss-vs-gain DNMT3A contrast is explained by local baseline methylation level (which is itself correlated with GC, CpG density, and therefore with the DNMT3A score). The 1.4% ceiling is the strongest single number in the whole claim: it is the fraction of signal attributable to sequence preference per se, and it is near noise.

**ΔT cannot separate addition from retention in principle.** ΔT = mutant − control is a steady-state difference; steady state is addition minus removal. A positive slope on a DNMT3A substrate score is equally consistent with (a) more de novo deposition and (b) slower removal at sites DNMT3A would normally keep methylated. Nothing in a single-timepoint methylome breaks that tie.

**What *is* informative:**
- **Sign reversal vs the cortical Dnmt3a cKO.** The A-product falsification gives **+.190 / +.061** in Bap1 but **−.176 / −.184** in the Li Dnmt3a cKO at the *same* window groups. A genuine writer loss produces the opposite directional signature. This is the most useful fact you have: Bap1's T excess at H3K27ac-loss, DNMT3A-preferred sites does **not** look like a DNMT3A perturbation — if anything it is the mirror image, which points toward retention/passive accumulation rather than increased targeted addition. Report the sign contrast prominently; it is harder to explain away than any slope.
- **Register specificity.** Flank-shift of 21 bp collapses the A-product to −.003/−.020. A smooth GC/CpG-density confound would not vanish under a 21-bp phase shift, so the effect is CpG-flank-local, not a broad composition gradient. Modest but real.
- **State specificity consistent with Bap1 biology.** Bap1 is a PR-DUB subunit; H2AK119ub is directly downstream. H2AK119ub-gain windows give near-null A-product (+.010 [−.001,.021]) while H3K27ac-loss gives +.190. The effect lives in the acetylation-loss / low-ATAC compartment, not the ub compartment.

**Near-tautological / merely statistical:** the +1.24 unadjusted difference; the two partial TET slopes (completion and appearance correlate 0.98 — not separately identified, do not interpret them as you note); the quadratic-T estimator whose quadratic terms were "chosen after first reversal" (another researcher-degree-of-freedom; its own contrast is null anyway).

**A statistical caution on the symmetrized estimator.** X_f′X_m is not guaranteed PSD; your "positive definite after standardization, κ≤10,000" gate discards exactly the folds where it is worst-conditioned, and the reported CIs do not reflect the instability of the near-indefinite neighbors you dropped. The higher-degree moments going indefinite is the same disease. Treat the cross-sex estimator as a robustness anchor, not a primary.

## Claim 2 (TET score vs 5hmCG at losing regions)

**The negative slope is close to tautological given how the TET score is built.** The composite "requires further oxidation beyond 5hmC" and tracks completion/appearance at r≈0.98. So "high TET score" ≈ "high throughput to full demethylation," which mechanically depletes steady-state 5hmC because 5hmC is an intermediate carried through, not an endpoint. A negative TET-score-on-H slope at loss sites is therefore partly definitional: the score measures the rate of passing *through* H, and more pass-through means lower standing H. You cannot read the −3.62 as evidence about enzyme activity change when the predictor is a throughput measure and the outcome is an intermediate pool.

**Compositional coupling is the second near-tautology.** H ⊂ T. At high-TET positions, ΔH = −8.18 sits inside ΔT = −15.70 with "share barely shifting." If the H share is ~constant, ΔH is largely ΔT re-expressed; it is not independent evidence. The only non-compositional quantity is the share, and it is where you report almost no signal.

**Why the sign can invert within a window without any TET change:**
- 5hmC is bidirectionally coupled — simultaneously produced from 5mC and consumed toward demethylation. Steady-state H is low both where TET is slow (little made) and where TET is fast (quickly consumed). The slope sign does not identify flux direction.
- Measurement error at 15–25× with 4 pools: regression-to-mean and floor compression at low H manufacture negative slopes between a noisy predictor-correlate and a bounded outcome.
- TET score, DNMT3A score, and GC covary; a within-window slope on one is contaminated by the others unless jointly adjusted (you adjust elsewhere but not cleanly here).

**Persistence vs depletion is not identifiable from these data.** Two steady-state timepoints (He 7/79 wk) and consistent-sign nanopore do not give turnover; they give two more steady states. Depletion (less produced) and persistence (produced, not cleared) both yield low standing H. Distinguishing them needs flux: metabolic labeling, replication-coupled timing, or strand/hemi-methylation dynamics — none of which bulk evoC/WGBS steady state provides. The inter-strand nanopore relationship is the closest thing to a flux handle, but with the quality bias under investigation it cannot carry the claim.

## The persuasive rival (no enzyme-targeting change)

A shift in the **chromatin-state landscape of a nonrandomly-sequenced compartment**, read out through **mixed bulk nuclei of altered composition**, reproduces every observation with normal per-molecule DNMT3A/TET kinetics:

Bap1 loss raises H2AK119ub and collapses H3K27ac/accessibility (its direct PR-DUB function). Enhancers that decommission passively methylate up. The regions that change state are sequence-biased (GC, CpG density), and the enzyme scores are sequence-derived, so an association between ΔT and DNMT3A/TET scores appears **through sequence-correlated state**, not through any change in how the enzymes read substrate. The A-product rejects a single per-window odds multiplier precisely because state change is site-heterogeneous within a window. Critically, this rival predicts exactly what you see: collapse of the slope under state+T matching, ~1% prediction gain from sequence, the H2AK119ub/H3K27ac compartment split, and — because it is not a writer perturbation — the **opposite** A-product sign from the cortical Dnmt3a cKO. Add bulk cell-type composition drift and the loss-vs-gain asymmetry (normal loss T −30.5→−22.3, normal gain +30→+28; adult effect +7.85 loss vs +1.38 gain narrowing to ~1.45 after matching developmental H3K27ac and external WGBS/TAB) follows without any kinetic claim.

This rival is not refuted by anything in the prompt. The narrowing to ~1.45 after matching developmental and external series is itself evidence for it.

## Ranked discriminating checks

1. **Matched state + sequence neighborhoods** (your (c)) — most discriminating, lowest cost. Match on control T, H3K27ac/ATAC/H2AK119ub level, GC, CpG density jointly; test whether any enzyme slope survives. Your +.56/+.53 bin result says it likely will not. *Failure modes:* only as good as measured covariates — residual cell-composition confound survives; sparse joint bins (you already require ≥2 dyads); over-matching strips real signal, so a null is weaker than a survival.

2. **Cortical Dnmt3a signature projection onto identical loci** (your (a)) — strong external anchor; the A-product sign flip is already a preview. Project the per-locus Dnmt3a-cKO ΔT onto Bap1 ΔT at shared CpGs; a null or negative projection kills "DNMT3A addition." *Failure modes:* P39 cortex vs adult cerebellum, lineage and platform (WGBS vs evoC) differences — a null is confoundable with tissue, so a *positive* projection would be more informative than a null.

3. **Empirical saturation curves** (your (b)) — directly targets addition-vs-retention and the TET tautology; fit ΔT (and ΔH) against baseline T per state. *Failure modes:* at 15–25× with 4 pools, measurement error creates spurious curvature (ceiling/floor, regression to mean); you likely cannot fit saturation shape reliably — treat curvature claims with heavy skepticism.

4. **Cohort controls** (your (d)) — robustness, not mechanism. Good for age/batch artifact; does not discriminate the rival.

## What additional computation cannot resolve

- **Flux / turnover**: addition vs retention (Claim 1) and production vs consumption of 5hmC (Claim 2) are not identifiable from steady-state methylomes, under any reanalysis. Requires labeling, replication-coupled, or validated strand-resolved dynamics.
- **Per-molecule enzyme kinetics in these cells**: cannot be inferred from in-vitro substrate scores — you state there are no direct measurements, and the scores carry their own sequence confound into the outcome.
- **Composition of mixed bulk nuclei**: the central rival cannot be excluded without single-nucleus data; matching only bounds it.

Bottom line: Claim 1's mechanistic content reduces to the A-product **sign contrast** with the cortical cKO plus register and state specificity — report those and drop the +1.24. Claim 2 is, as framed, largely definitional and compositional; it supports a normal substrate association at most and cannot speak to impaired TET or to persistence-vs-depletion with the data in hand.
