# Review - Synthesis Activity - Overview

<!-- research/reviews/synthesis_activity/README.md -->
# Starting activity does not account for the acetylation response

**Sites active later in a normal granule-cell reference lose less H3K27ac read share after Bap1 deletion than sites active earlier, despite having the higher signal in adult controls.** In adult Bap1 mutants, this widens the gap. At other sites the gap shrinks. No single rule that flattens the measured control signal at every site can account for the wider gap.

I agree with [Fable](../FABLE_REVIEW.md#record-1-activity-falls-in-proportion-so-contrasts-shrink) that a reversal between ages can occur without a change of mechanism. I would separate two claims. The **H2AK119ub shift toward stronger regulatory sites** is consistent across ages and site definitions here. **A common flattening of H3K27ac based only on measured control activity** fails even within one age. This changes the interpretation of an [earlier observation by Astra](../../investigations/nuclear/history.md), which [Opus independently reproduced](../opus_audit/astra_timing/README.md). This is an exploratory test in those same samples.

![Normal profiles, control limits, genotype differences and activity dependence](figures/history.png)

[Vector figure](figures/history.pdf) · [Numerical sources](methods.md#figure-data) · [Decision before new calculations](decision.md) · [Full methods and replay](methods.md)

## Which elements are relatively spared?

The comparison starts with 36,419 distal sites from a [normal accessibility atlas](https://pmc.ncbi.nlm.nih.gov/articles/PMC7611596/) active at P14 in [Zhao and colleagues’ reference](https://doi.org/10.1038/s41556-026-02043-2). The investigators labeled developing granule cells at P6. Their sorted nuclei show two contrasting histories at the selected sites. One group has more acetylation around P20 than P10, the other more around P10 than P20. These are relative rankings within similar reference P14 activity and P7-to-P60 changes from a [whole-cerebellum study](https://pmc.ncbi.nlm.nih.gov/articles/PMC4414887/). Earlier and later describe the **reference profiles**, not individual neurons or exclusive activity windows.

I reused [Astra’s weights](../../investigations/nuclear/results/history_weights.parquet) to balance the measured P7 and P60 profiles, P14 level, sequence, other reference ages and granule and non-granule accessibility. The later and earlier groups have 7,300 and 7,219 positions, effective sizes 2,715 and 2,537. Their weighted normal signals at P10, P14 and P20 are respectively 0.344, 0.419, 0.567 versus 0.552, 0.417, 0.376 in the reference study’s units. The [reference construction](../../investigations/nuclear/history_methods.md) and [balances](results/specificity_balance.tsv) explain what these labels mean. The two normal rankings correlate strongly, and measurement error in either can influence their conditional comparison.

At these sites, the [adult 1,001 bp measurements](results/amounts.tsv) give the following log₂ changes in share of autosomal CUT&RUN fragments. The direct differences compare later versus earlier within each library, then mutants versus controls with collection adjustment. The two marks have separate library series.

| Mark | Later | Earlier | Difference with 95% library interval |
|---|---:|---:|---:|
| H3K27ac, 5 per genotype | −0.252 | −0.527 | **+0.275 [0.220, 0.330]** |
| H2AK119ub, 6 per genotype | +0.340 | +0.364 | −0.024 [−0.043, −0.004] |

The central H2AK119ub changes are close, with a small resolved difference. The two groups start at different H2AK119ub levels. Balancing normal study chromatin and DNA in separate controls makes the withheld central H2AK119ub baseline ratios almost equal (within 0.004 log₂) and gives a H2AK119ub response difference of −0.042 to −0.036. The H3K27ac separation still grows by +0.142 to +0.232 log₂ in the same weighting comparisons. At 1–3 kb the H2AK119ub response differs by −0.017 to −0.014. These are four **overlapping** sensitivity splits. [All control splits](results/held_controls.tsv) · [Original split design](../../investigations/nuclear/temporal_split.py).

This comparison suggests differential susceptibility among active elements. It cannot imply equal ubiquitin dose, a difference in the biochemical effect of acetylation, or a direction of recruitment. Global calibration could change the sign of a class effect while leaving every within-library ratio intact.

## Why an arbitrary flattening fails

A uniform percentage loss would leave a ratio unchanged. I allowed stronger sites to lose a larger fraction than weaker sites, by any amount, provided the transformation preserves their order or ties them. This includes a power curve with exponent between zero and one, a constant added background and their combinations. For each observed control library I found the largest later-to-earlier ratio achievable by any such curve, acting **one locus at a time**. This is more permissive than estimating a single common slope. It addresses a complication of raw group means. A nonlinear response can increase the ratio of two groups if their distributions overlap in a particular way.

* The adult control log₂ ratio averaged **0.190**. The mean of the five individually optimized upper bounds was **0.195**. Mutants averaged **0.465**. The largest allowed value across all controls was 0.260, below the smallest mutant, 0.372. The mean excess above the upper bounds was +0.270 [0.219, 0.320 by library] or [0.187, 0.352 by chromosome omission]. These intervals represent different uncertainties. [Libraries](results/history_libraries.tsv) · [Model intervals](results/history_intervals.tsv) · [Genomic sensitivity](results/history_genomic.tsv) · [Proof and implementation](methods.md#what-the-curve-bound-means).
* At P12, the same contrast moves from −0.136 to +0.038. The excess over the mean limit is only +0.037 [−0.041, +0.115 by chromosome omission] and vanishes once enough nearby signal is subtracted. **The adult result is more reliable.**
* The result concerns the measured profiles. Sequencing error separates the measured control from the true, unobserved mean for the same locus. Different cell contributions can change site order in bulk even when the response inside one cell type is simple. No bound here rules out these explanations. A [separate numerical check](logs/check.log) gave two of 72 absolute contrasts at least as large after label exchanges within collection. That diagnostic tests no genotype association with the fixed external groups. It does not test a molecular mechanism or account for the exploratory search.

## Where the difference persists and where it fails

**The weakest sites go the other way.** Dividing the atlas sites into fifths of control H3K27ac measured in other collections gives later-minus-earlier adult responses of −0.091, +0.085, +0.308, +0.291 and +0.355 log₂ on average across the three held-out dates. Every collection gives the same sign in each fifth. The curves in panel D describe different restricted populations, each with its own control imbalance. [All dates and support](results/quintiles.tsv).

**Nearby sites still differ.** Giving the two groups equal total weight in each shared 100 kb tile leaves +0.171 log₂ for H3K27ac, above the maximum obtainable by flattening by +0.160. Moving the grid by 50 kb gives +0.170 and +0.159. With 25 kb tiles, corresponding excesses are +0.132 and +0.056. These last sets are much smaller. A separate comparison that divides the high-group signal by the sum of the group means *inside each tile* also increases across every width, including +2.38 [1.93, 2.82] percentage points at 100 kb. It cancels tile-specific scaling. Changing the support changes the population. [Design](geography.md) · [Tiles, denominators and intervals](results/geography.tsv).

**The result is not confined to sites accessible in other cell types.** Where the mature granule accessibility signal plus one CPM exceeds twice the corresponding signal for the other P63 cells in both sex-specific profiles, 2,347 later and 3,058 earlier sites retain +0.273 log₂, +0.266 beyond the limit. This includes no direct cell-specific H3K27ac measurement from the Bap1 animals. Residual imbalance and missing cell states remain plausible. [Reference data and support](results/specificity.tsv) · [Balance](results/specificity_balance.tsv).

**Technical sensitivity.** The excess is +0.264 with the extended Cre interval removed, +0.269 after averaging adult control CPM profiles before optimizing, +0.300 after subtracting nearby 2–10 kb signal and clipping negative values, and +0.254 to +0.286 across 64 read-thinning draws at one quarter of the smallest library’s depth. A weighted later site outranks an earlier site with probability 54.5% in controls and 58.0% in mutants, counting ties as half. Large sites alone are unlikely to explain the pattern. [Mask](results/history.tsv) · [Pooled controls](results/history_pooled.tsv) · [Flanks](results/flank_subtraction.tsv) · [Thinning](results/thinning.tsv.gz) · [Checks and limitations](sensitivity.md).

**Reference uncertainty matters.** Reusing four choices of a single P7 and a single P60 library for normal reference adjustment gives an adult excess of +0.118 to +0.305. In the other normal libraries, measured P7-to-P60 change still differs by +0.21 to +0.73 log₂ despite matching the ranking libraries. The Zhao comparison thus isolates a reproducible **set of loci** better than it isolates the biological effect of a particular developmental week. [All reference splits](results/age_reference.tsv) · [Measurement error in the original analysis](../../investigations/nuclear/history.md#more-stringent-comparisons).

## How much does the general activity gradient explain?

![Acetylation and ubiquitination across independently ranked activity levels](figures/curves.png)

[Vector curves](figures/curves.pdf) · [Underlying libraries](results/decile_libraries.tsv.gz) · [All estimates](results/deciles.tsv)

Ranking the 84,977 externally defined distal DNase sites on control H3K27ac in other collections, the highest versus lowest tenth gains more H2AK119ub signal at 1–3 kb, by +0.34 at P12 and +0.59 log₂ in adults. The 36,419 P14-active atlas sites give +0.23 and +0.54. These are equal averages of within-library log contrasts across splits. Every split has the same direction. For H3K27ac at the atlas centers the same contrasts give **+0.03** at P12 and **−0.39** in adults, with considerable variation by collection. Position, assay and measurement error differ. At the center itself the corresponding H2AK119ub contrast is positive at both ages in both panels. [Split estimates](results/rank_contrasts.tsv).

The [earlier Frank late-to-early peak comparison](../../investigations/development/README.md) narrows in mutants at both ages. A loss fraction fitted at those same sites can describe that sign switch, as [Opus demonstrated](../opus_audit/astra_timing/README.md#7-competing-explanation-compression-and-global-enrichment). **It does not automatically transfer.** I fitted a common power curve at 61,044 other external sites at least 2 kb from any of the three test sets. The fitted exponent was 0.924. It predicts +0.089 and −0.220 log₂ for the Frank peak comparison at P12 and adult, versus +0.355 and −0.518 measured. Thus the signs agree and the magnitudes differ. For the adult Zhao comparison it predicts −0.009 versus +0.275 measured. Fitting a separate curve per collection or adding a constant background also misses this comparison. [Fitted exponents](results/training.tsv) · [Complete transfer tests](results/transfer_summary.tsv).

**What I would say to the lab.** Bap1 loss shifts relative H2AK119ub toward stronger elements even when the accompanying acetylation response is weak. In one developmental comparison, the sites with the higher mean signal in adult controls show the smaller proportional loss in mutants. This is compatible with different sensitivity of regulatory programs to chromatin perturbation. An alternative is differential representation or recovery of the cells using those programs. The reference labels cannot distinguish a changed cell population, a change in the same cell state, or a shift in which regulatory factors occupy these loci. A lineage-resolved follow-up could test the fixed high and low site groups in matched normal and mutant granule states. A disappearance of the relative gap within states would favor changing representation, while persistence would strengthen a within-state explanation. Uniform dilution of a bulk profile by a flat signal cannot account for the adult contrast. The data do not identify which cells changed or establish the timing of the response.

[Methods, software and execution](methods.md) · [Reproduction checks](logs/check.log) · [Suggested register entry](register.md)


---

# Review - Synthesis Activity - Decision

<!-- research/reviews/synthesis_activity/decision.md -->
# Can one graded loss of H3K27ac explain the age and reference contrasts?

**Question and decision recorded December 20, 2026 at 02:00 UTC.** I have seen all relevant aggregate results from [Astra](../../investigations/development/README.md), [the raw fragment analysis](../../investigations/fragments/README.md), [the two normal studies](../../investigations/nuclear/history.md), [Opus](../opus_audit/astra_timing/README.md), the [register](../../memory/hypotheses.md), and [Fable’s proposed interpretation and test](../FABLE_REVIEW.md). The new curve and bound calculations have not yet been run. This is retrospective testing of a proposal motivated by those results. No new animals or assays enter.

## Why test the claim?

The strength of a site’s control activity could predict its loss of acetylation. If the same transformation applied everywhere, the developmental history or cell specificity of targets might contribute little beyond their present activity. In that case the age-dependent reversal at external Frank early and late elements could simply reflect their switched starting levels. A different explanation is that Bap1 loss affects particular sets of elements beyond their starting levels. The selection of differently affected cells, tissues or loci could give this result, even if the same mechanism operated in every affected cell. Unequal background or recovery of fragments could mimic part of either effect.

The published research record already gives P12 and adult H3K27ac shifts of +0.355 and −0.518 log₂ for the late versus early Frank classes. A common loss of about a quarter of their separation is a plausible description after flank subtraction. It does not predict independent observations. Earlier pairwise matching on control level alone retained +0.274 and −0.304 on tracks, but the baselines were imperfectly matched in separate controls. A more informative challenge comes from normal P7–P60 whole-cerebellum (Frank) and P10–P20 labeled granule (Zhao) scores at common externally defined sites. Their conditional residuals in adult H3K27ac oppose each other. For Zhao, adult mutant high-to-low signal is further from parity, not closer. Means alone do not test a nonlinear map acting on each site.

## Approach and decision rule

Use the [audited fragment counts](../opus_audit/astra_timing/results/counts/) at external summits. This is a focal 1,001-bp assay of the original age contrast, not a new peak overlap. Draw one curve per age by ranking the same external sites in other control collections and measuring control and mutant means separately at the held-out collection. Keep plots and comparisons invariant to multiplicative library scaling by centering responses on a common reference set. Compare control ranks, their measured absolute range in fragments per million, and the extent to which the high versus low classes converge. Contrast independent assays of ubiquitin on the same ranked bins where available. Do not mix the original width-varying adult peak population with the external site comparison.

On the held-out comparisons test three nested explanations.

1. A common power-law compression of the starting signal (an approximately linear effect on log scale) at both ages, or separate slopes.
2. A nonnegative additive background and a multiplicative factor on the original scale. This flattens low and high sites even if all biological signals scale equally.
3. Allow **any** nonnegative transformation of measured control signal that is nondecreasing, with proportional retention nonincreasing. This permits an arbitrary common monotone flattening, including both simpler families. For two weighted groups, find the largest and smallest ratio of transformed group means they can generate. Extend to independent controls, collection strata, and support restrictions. Check analytic bounds against small exhaustive and known-truth cases.

Keep the externally defined, mutually exclusive Frank P7 and P60 detection sets and the original externally balanced Frank and Zhao scores. Also ask about the same classes after matching on independent laboratory controls. Address control noise by comparing mixtures of separate reference libraries, held-out empirical differences, and aggregate intensities. Test a specific sensitivity to the other cells in the atlas if the departures appear substantial. Retain the Cre mask sensitivity with chr8:30–72 Mb excluded. Document actual choices and alternative analyses, including checks that fail. Quantify observations over collections and genomic support separately. Do not use chromosomes as biological replicates.

If the held-out effects follow one curve and the bounds cover the reference contrasts, I would retain a common flattening as an adequate first-order model for those groups. A reproducible residual across collections and locations outside *even* the flexible bounds would prompt a search for a specific assumption that fails, especially the mixture of cells or the recovery of signal. A bound on observed mean signal cannot rule out a nonlinear response to latent true activity obscured by noise. It cannot distinguish a technical from a biological interaction. Confirm or qualify this interpretation with a second implementation or control and stop when further refinements would not change it. This review uses no new DNA calculations.


---

# Review - Synthesis Activity - Geography

<!-- research/reviews/synthesis_activity/geography.md -->
# Is the acetylation contrast local?

The earlier calculations revealed an adult Zhao contrast beyond any measured monotone flattening. It survives restricting to mature granule-selective sites and subtracting local flanks. The high and low groups nevertheless differ in their genomic neighborhoods. H2AK119ub shifts on the shoulders of these sites by similar *relative* amounts in adults. Their baseline H2AK119ub and hence their absolute changes on the library-share scale differ. Fable proposed a common relationship between control activity, ubiquitin gain and acetylation loss. Whether the apparent departure from this relationship survives a change of regional context affects that reading.

As a final sensitivity I will equalize the total high and low site weights within fixed autosomal tiles, starting at 1 Mb and moving through 250 kb and 100 kb to 25 kb. A disappearance on common support would favor differences between neighborhoods or strong dependence on which sites are represented. Persistence would favor variation at a finer scale. A separate test using the original control splits will check the age and genotype contrasts in H2AK119ub and H3K27ac when both were in the balance model, without treating the same libraries as independent validation. I will also test the existing Frank-replicate rotations to see how much the numerical bound depends on the whole-tissue age reference. None of these is a fresh cohort. Stop there. December 20, 2026 at 02:12 UTC.


---

# Review - Synthesis Activity - Sensitivity

<!-- research/reviews/synthesis_activity/sensitivity.md -->
# Why check normal cell references and measurement noise?

At 02:07 UTC December 20, 2026 I had seen the [history results](results/history.tsv), [library contrasts](results/context.tsv) and [decile curves](results/deciles.tsv). The adult high-to-low Zhao contrast is 0.465 log₂, compared with 0.190 in controls and a maximum 0.195 for an arbitrary monotone flattening of the measured control signal, after the earlier study’s external matching. Every mutant exceeds the largest attainable control value. This motivates three checks. They are sensitivity analyses of an observed result.

1. **Cell identity.** Fable suspected non-granule contamination. At the adult sites chosen in the earlier [external history analysis](../../investigations/nuclear/history.md), examine preferential accessibility of normal mature granule cells at P63 over other P63 nuclei, in each sex. If the phenomenon is confined to non-granule or weakly selective elements I would demote a granule-intrinsic interpretation. Repeat the test with stricter granule-selective thresholds and with other-cell-enriched centers. Normalize the external weights anew but keep the original partition. Tabulate the resulting support and imbalances. A result that persists in granule-selective sites does not rule out a mixture of granule states or errors in transferring an accessibility reference to H3K27ac.
2. **Is the response a few strong sites?** Compare the weighted probability that a randomly chosen high site has more H3K27ac than a randomly chosen low site, counting ties as one half. Strictly increasing transformations of noiseless site values preserve this ordering statistic. Given finite, unequal depths, vary the support and compare counts at common depth by binomial thinning. Inspect leave-one-chromosome-out sensitivity of the mean ratio and division by normal activity. Hold out different collections, rank in control H3K27ac, and locate the residual across ranks, including a comparison using the other publication’s timing score. Distinguish raw matched-label and weighted estimates.
3. **Alternative technical contribution.** Is the apparent departure from flattening just present in the background? Check the same focal ratios after subtracting nearby signal, inspect the direction and size of the contrast in flanks alone, and test the dependence of the observed bounds on sub-sampling the controls. A site-specific change in recovery can still mimic the result. I will not infer a unique latent curve or a causal directional effect from these diagnostics.
