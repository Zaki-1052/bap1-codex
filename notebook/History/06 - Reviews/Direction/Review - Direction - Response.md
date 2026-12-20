<!-- reviews/direction/response.md -->

# Independent review — strand-polarized methylation and Bap1 in granule-lineage cerebellum

## 1. What your estimand actually is, mathematically

Before anything else: every quantity you report — aggregate single-strand WGBS/nanopore `T_plus − T_minus`, the `A`-coefficient slope, the Both/Opposed contrasts — is, at a CpG dyad, a **net-oriented-hemimethylation** statistic and nothing more. Partition molecules at a dyad into π_FF (both strands modified), π_H+ (+ only), π_H− (− only), π_UU (neither). Then

- T_plus = π_FF + π_H+, T_minus = π_FF + π_H−, so **T_plus − T_minus = π_H+ − π_H−**.

This is exact for independent-strand aggregates too (it's a difference of population strand means). Three consequences that bear directly on your questions:

1. **A symmetric change in hemimethylation is invisible.** If a genotype raises total hemi π_H+ + π_H− but leaves π_H+ = π_H−, your signal is unchanged. So "a change in hemi abundance regardless of orientation" cannot by itself produce the attenuation — *unless* it changes the imbalance. Your worry is partly answered by the arithmetic.

2. Conversely, attenuation of π_H+ − π_H− is ambiguous between **(a)** the same orientation ratio with less total hemi (e.g., more complete maintenance/saturation) and **(b)** the same total hemi with weaker orientation (the "strand-polarized developmental signature" you want). `T_plus − T_minus` alone cannot separate these.

3. The decomposition that *does* separate them is already in your snmC data as discordant-pair counts. Define the **orientation index** O = (favored-only − opposite-only)/(favored-only + opposite-only) and the **hemi fraction** H = (favored-only + opposite-only)/total. For normal gains you have O = (2578−1250)/3828 = **+0.347**; losses O = (249−330)/579 = **−0.140**. These are abundance-free. *Report the genotype effect as a change in O at matched H, not as points of T.* If O is preserved between genotypes while H falls, Bap1 is acting on maintenance/saturation, not on a polarized establishment program; if O itself collapses, your preferred interpretation survives its sharpest internal test. This single reparameterization is, in my view, the most informative thing you can compute with data you already hold.

## 2. The normal signature is real and predictive — within stated limits

I find the *normal* oriented-hemi signature genuinely inferable, because it survives triangulation that no single artifact spans:

- Sign reversal gain vs loss (nanopore +4.21 vs −2.94; 7-wk WGBS +7.7 vs −1.2; snmC +8.99 vs −1.96). A monotone sequence-correlated coverage/conversion bias cannot flip sign between two classes selected on direction of age change; that cancels in the gain−loss contrast (~+7 points consistently).
- The 21-bp shifted-flank placebo sits at −0.025 to −0.58 — i.e., the effect is specific to CpG-proximal composition, not generic "any-sequence" mappability.
- The snmC discordant counts give an orientation odds ratio of (2578/1250)/(249/330) = **2.73**. This is a count of molecular hemi states, essentially immune to the mean-shift and failure-allocation problems that plague the aggregate `T_plus − T_minus`.
- In-vitro DNMT3A 8-mer preference predicts the sign on reserved chromosomes and across chemistries.

That is a credible claim that **a sequence-correlated, oriented hemimethylation pattern exists in these postmitotic populations, with orientation matching DNMT3A's in-vitro preference.** I would stop the interpretation exactly there. Three hard limits:

- **It is steady-state, not kinetic.** A net-oriented-hemi stationary distribution is equally consistent with slow ongoing de novo activity, with frozen developmental hemi laid down in the proliferative window and never resolved, or with slow TET-driven erosion. You cannot read a *rate* off it, so "DNMT3A activity" is not licensed — you already said this, and the math backs you.
- **Attribution is non-unique.** You state A and TM scores correlate with other motifs. The shifted-flank control removes *position*-shifted composition but not *co-located* features (CpG density, a TF motif, local GC that also drives DNMT3B/mappability). The fix is multivariable partialling, not a shift control (below).
- The 79-wk collapse to +1.1 is itself the loudest signal in the whole dossier and reframes everything downstream (Section 4).

Your extremal-failure worry for Experiment 1 is not resolved by Experiment 1. If ~10% of calls fail per strand and you reallocate them to extremes, you can move a strand mean by ~10 points — larger than +4.21. So nanopore alone *cannot* exclude the artifact; it is the snmC discordant counts and the cross-assay convergence that carry the normal claim, not the nanopore means. Say this explicitly when you write it up.

## 3. The genotype attenuation is the weakest link, and the numbers show why

The normal signature and the Bap1 result are not on the same evidential footing, and the manuscript framing ("most novel observation") inverts the risk. The entire genotype contrast rests on:

- one low-coverage bulk pilot (both strands on **2.6–5.3%** of dyads in three samples, **0.3%** in the fourth — that fourth library is non-informative and should be dropped, not averaged);
- heavy imputation. Your `2·s·(observed T − batch mean)` estimator assumes the unobserved strand equals the genotype/batch mean, so a single observed strand's deviation is doubled and signed. If which strand is observed is itself score- and level-correlated (you state it is), this estimator *manufactures* oriented differences from selection-on-deviation. The tell is your own flank control: **−0.58** on the paired set — roughly 40% of the −1.46 imputed estimate is reproduced by sequence that should be inert. The large-n flank (−0.03) is clean, but the two disagree, which means the paired estimate is the one carrying artifact.
- baseline dependence: swapping the reference level moves the estimate from −1.46 to −1.02/−1.11/−1.13. A result that drifts ~25–30% with the choice of nuisance baseline is not yet a measurement.
- no same-molecule / single-nucleus genotype data at all. Your cleanest instrument (snmC-style O and H) exists only for normal tissue. The genotype claim has never touched it.

**Two confounds are, by arithmetic, large enough to be the whole effect:**

**Cell mixture.** Bulk asymmetry a = Σ f_c·a_c. With granule a_g ≈ +10.3 and glia/others ≈ +2, da/df_g ≈ +8.3 points per unit granule fraction. A granule-fraction drop of just **Δf_g ≈ −0.1→−0.2** (plausible under Bap1-driven granule loss/gliosis) yields −0.8 to −1.7 points — i.e., the entire −1.5 to −1.8 attenuation, with zero cell-intrinsic change. This is the first-order threat and it is quantifiable: an independent granule-fraction estimate (nuclei counts / NeuN / methylation-marker deconvolution) that is stable to within a couple percent would bound the mixture contribution to <0.2 points and rescue the claim; anything larger does not.

**Scale/saturation.** Everything is in percentage points. At gains, control T is high and one strand may be near ceiling, which compresses measurable point-asymmetry nonlinearly in T. The mutant sits at a different T, so a constant latent odds asymmetry reads as a different number of points. You already built the right tool — the log2 odds statistic you used for age (−0.481, shift control −0.025). **Port it verbatim to genotype.** If the −1.79 points collapses toward zero as an odds multiplier, it was scale; if it persists, it is real. This is the cheapest decisive check you have.

## 4. The age result makes "distinct Bap1 program" the hypothesis to beat, not the default

Normal gain asymmetry decays 7-wk +7.7 → 79-wk +1.1, a drop of ~6.6 points, and your log2-odds test shows this is a genuine non-constant-per-site change, not a fixed offset. The genotype attenuation (~1.5–1.8 on the comparable axis) is **a quarter of the normal lifetime decay.** The parsimonious alternative is therefore not noise — it is that Bap1-mutant tissue is simply *further along the normal age/maturation axis* (accelerated erosion, or delayed establishment), which is exactly what a maturation defect in a granule lineage would look like, and exactly what you'd expect if mixture shifts toward later-maturing or non-granule states.

The discriminating computation: estimate the per-site age slope s_i from (79-wk − 7-wk) in He, and the per-site genotype effect g_i from the pilot, then regress g_i = β·s_i + γ·(chromatin-change indicator) + ε. If g is collinear with s (β≠0, γ≈0), it is acceleration along the existing axis and the "distinct signature" claim fails. If γ≠0 after age adjustment — i.e., attenuation concentrates where H3K4me3+RING1B are gained and H3K27ac is lost, beyond what age predicts — you have a Bap1-specific, chromatin-localized effect. Your note that the pseudo-genotype contrast in He reference mice is +0.02/−0.17 (vs −1.54 in pilot) is a good placebo for the *imputation*, but it does not address age-collinearity, because both He ages are normal.

## 5. Shortest discriminating program, in priority order

1. **Odds-scale genotype contrast.** Recompute §4's attenuation with your existing log2-odds machinery. One afternoon; removes saturation as an explanation or doesn't.
2. **Orientation index O at matched hemi fraction H.** Reparameterize the genotype effect as ΔO (abundance-free) with H as covariate, in whatever single-molecule/same-nucleus data you can muster. Directly answers "polarized signature vs hemi-abundance/maintenance." Requires getting the pilot (or new material) to single-molecule resolution — the current bulk pilot cannot deliver O.
3. **mCpH.** Non-palindromic, maintenance-free, and the canonical neuronal DNMT3A substrate. If the oriented-CpG signal is DNMT3A-aligned, mCpH strand/sequence dependence should mirror it and show the same genotype attenuation — with none of the dyad-maintenance/saturation ambiguity. You already have CpH in the WGBS/snmC. This is the strongest *orthogonal* support available without new chemistry.
4. **Mixture bound.** Independent granule-fraction estimate + deconvolution against the snmC per-class profiles (granule +10.3, MLI +6.4/+7.8, others <+3). Convert any observed fraction shift into its predicted point-attenuation and subtract. Non-optional given §3's lever.
5. **Age-collinearity + chromatin-enrichment regression** (§4). Decides acceleration vs distinct program.
6. **Dnmt3a perturbation, read correctly.** Predict collapse of the A-coefficient *specifically* (B, TM, and flank coefficients unchanged), on the odds scale, and test whether per-site Dnmt3a effects correlate with per-site Bap1 effects. Caveat the cortex/P39 vs cerebellum/adult and cell-type mismatch — this anchors the mechanism for the *axis*, not for the Bap1 result, and Dnmt3a loss will itself induce floor effects that mandate the odds scale.
7. **Multivariable partialling** for attribution: put DNMT3A, DNMT3B, DNMT1, TET, GC/CpG-density, and mappability in one model; report the A-specific component. The 21-bp shift does not do this job.

## 6. Over-interpretation flags for the write-up

- Do not let "most novel observation" carry the paper on the pilot. State plainly that the normal oriented-hemi signature is well-triangulated and the genotype attenuation is a provisional, mixture- and age-confounded, imputation-dependent pilot result.
- Do not describe the effect as "DNMT3A activity," "recruitment," or "maintenance" — you have a steady-state, sequence-correlated, net-oriented-hemi statistic with no kinetics, no co-occupancy, and non-unique attribution. "DNMT3A-aligned asymmetry" is the ceiling.
- Drop the 0.3%-coverage library from any averaged estimate; report it separately if at all.
- Where you quote −1.79 [−2.91,−0.68], carry the flank-control (−0.58 paired) in the same sentence so the reader sees the artifact floor.
- Given §4, avoid implying the Bap1 change is qualitatively different from normal aging until the collinearity regression says so.

The core asset here is that `T_plus − T_minus` is exactly π_H+ − π_H−; build the genotype analysis on O and H and on the odds scale, bound mixture, and settle age-collinearity, and you will know whether there is a cell-intrinsic, Bap1-specific loss of strand polarization or an accelerated/mixture-driven slide along a trajectory you've already measured in normal tissue.
