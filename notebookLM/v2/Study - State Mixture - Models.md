# Study - State Mixture - Models

<!-- investigations/state_mixture/models.md -->
# How much change of cell mixture could hide in the ATAC signal?

**The answer depends strongly on the transfer assumptions.** Several tests permit a six-percentage-point increase in P14 differentiating accessibility. The same markers can permit many times that change under looser models. None of these weights is an estimate of the fraction of immature cells, or of immature-cell DNA.

[Main findings](README.md) · [Measurement and inference](methods.md) · [Reference/sample assignment](results/states.tsv) · [Test order](predictions.md) · [Reproduction](reproduce.md)

## Signal scale

Let pᵢₖ be the mean insertion count per element in panel i in state k, divided by that state's mean in 50,091 distant elements. Take c and m to be control and mutant vectors of nonnegative contributions summing to one on this reference scale. The states include P4 and P7 progenitor, differentiating and early postmitotic granule cells, P14 differentiating and mature granule cells, and P63 mature granule cells plus ten other P63 classes. See the [laboratory values](results/libraries.tsv.gz) and [normal profiles](results/normal.tsv.gz).

A strict linear model would predict mean normalized signal pᵢ·c in controls and pᵢ·m in mutants. The weights incorporate nuclear abundance, transposition yield, ability to recover the selected nuclei and the fraction of signal entering the denominator. Capped per-nucleus counts in the source and endpoint collapse in the laboratory can violate linearity. An individual cell moving towards an earlier profile can have the same projection as a change in its population's abundance.

To allow a constant recovery factor for each panel and a common difference of scale, I also tested

    predicted foldᵢ = s × (pᵢ·m)/(pᵢ·c)

The marker fit allows s to vary freely. Factors specific to each panel but shared between genotypes cancel. Relative responses within a panel can still be biased if its constituent elements differ in recovery and in cell-state specificity. The [recovery analysis](opposite.md#could-unequal-recovery-by-locus-reverse-the-result) examines this limitation directly.

For a mixture of the same profiles over biological samples I use arithmetic mean normalized signal by genotype, then the log₂ ratio. Under linear transfer this retains a mixture interpretation even with unequal weights between individual libraries. I approximate its standard error by linearizing each observation within its genotype as log₂(μ) + (y/μ − 1)/ln 2, then fitting the collection model to these values. For two panels I first subtract their linearized values **within each library**. These estimates are close to the mean-log summaries used for direct observations. For example, the early-only RING1B contrast is +0.778 compared with +0.786. [Implementation](code/model.py).

## Distant markers reveal strong differences between studies

The reference ranking uses only normal counts outside all candidate regions. In one atlas series I select 500 elements per panel, then ask the other series to provide the normal activity profiles. I use 19 panels high relative to other classes, another 19 high relative to other classes but also accessible in reference P63 granule cells, 16 panels contrasting eight pairs of granule stages and four panels with similar normal granule signal at different adult intensities. The [precise rankings](code/panels.py) and [site membership](results/panels.parquet) retain overlaps across the 58 panels. There are 15,533 distinct sites for the female selection and 15,208 for the male selection. “Similar” uses the least variable sites across nine normal profiles in each of four P63 intensity bands. It does not assert their stability after mutation.

In the 19-state model the smallest achievable maximum absolute discrepancy on **control marker levels** is 1.263 or 1.102 log₂, depending on which atlas series selects sites. If I also let overall scale vary freely it is still 0.917 or 0.852. At least one marker panel therefore misses its measured level by a factor of about 1.8 even with free scale. Accuracy depends on the panel. With only the 19 high-specificity markers the first direction's minimum discrepancy with free scale is 0.245. With only six published groups it is 0.055. A low error with six groups and 19 weights is weak evidence about individual contributions. [Level fits](results/absolute.tsv) · [Predicted versus observed](results/absolute_profiles.tsv.gz) · [Example weights](results/absolute_weights.tsv.gz).

For the **genotype shifts**, extra error beyond the point estimates is smaller, 0.138 or 0.131 log₂ in the 58-panel ratio model with free scale and no restrictions on the starting composition. Both series admit pairs of mixtures inside the individual 95% marker intervals. A model requiring P63 granule control weight ≥70% and total younger granule weight ≤2% requires a further 0.031 or 0.026 log₂ beyond those marginal intervals. Both accept the larger simultaneous intervals. [Marker-only compatibility](results/marker_feasibility.tsv).

## Bounds with no ATAC measurements at the target sites in the fit

For a marker fold interval [Lᵢ,Hᵢ], absorb s into u = s m and impose

    Lᵢ (pᵢ·c) ≤ pᵢ·u ≤ Hᵢ (pᵢ·c).

These are homogeneous linear inequalities. For a particular target panel I set its denominator pᵢ·c to one and extremize pᵢ·u. For the difference of two log ratios, I bound the second log ratio in intervals. Subject to an upper bound h on it, let U(h) be the largest possible first log ratio. On an interval [l,h] the contrast is ≤ U(h) − l. An actual feasible optimizer supplies a lower bound on the maximum. I subdivide until these differ by ≤0.004 log₂ for primary contrasts and ≤0.012 in sensitivity tests. An analogous calculation bounds normalized weight changes, generally within 0.003 on the 0–1 scale. The results include outer limits, attainable values and example mixtures. [Linear programs](code/feasible.py) · [Bound construction](code/bounds.py).

The table gives the most favorable target effect among all feasible mixtures for each of three directions. Each entry shows F → M, then M → F. The two reference directions share the bulk data. Each optimum can use a different mixture. The fitting intervals use a t critical value with nine degrees of freedom and a Bonferroni adjustment for 58 marker means. This widening guards against rejecting a model on one noisy panel, conditional on the marker selection and linearization. Reference error and exploration of different marker sets remain outside these intervals. The stress test gives each marker another 0.15 log₂ in either direction, motivated by its point-fit discrepancies.

| Assumption | RING1B gain / below, largest | Normal gain both / neither, largest | Normal loss acetylation down / rest, smallest |
|---|---:|---:|---:|
| Observed ratio of arithmetic means | +0.778 [0.618, 0.937] | +0.385 [0.323, 0.446] | −0.463 [−0.543, −0.382] |
| 19 states, unrestricted | +0.663, +0.457 | +0.186, +0.115 | −0.279, −0.305 |
| Same, extra 0.15 | +0.829, +0.655 | +0.271, +0.159 | −0.349, −0.377 |
| 19 states, restricted control | +0.474, +0.391 | +0.137, +0.101 | −0.092, −0.094 |
| Quartiles and background, unrestricted | +0.688, +0.627 | +0.346, +0.340 | −0.317, −0.313 |
| Quartiles and background, extra 0.15 | +0.857, +0.841 | +0.413, +0.407 | −0.391, −0.393 |

[All primary paired bounds, F selection](results/prediction_pairs_main_F.tsv.gz) · [M selection](results/prediction_pairs_main_M.tsv.gz) · [Attaining mixtures](results/witness_main_F.tsv.gz) · [Alternative marker, class, mask and read specifications](results/prediction_pairs_sensitivity_M.tsv.gz). The last row can reach the first two observations and overlap the nearer endpoint of the third interval. The RING1B result is especially sensitive to model choice. A separate [held-out-profile bound](code/heldout.py) taking optima for each side separately often allows the full class range because different mixtures achieve the extrema. The corresponding [table](results/matched_marker_limits.tsv) is a weak outer bound.

### How much earlier-state signal can increase?

These are percentage points of the **distant ATAC denominator**. The “restricted” control means ≥70% P63 granule and ≤2% earlier granule contribution. That choice illustrates a granule-rich control. I have no direct measurement of either cutoff. Granule cells account for 88.6% of the distant-element counts among the 11 included P63 classes in the pooled atlas. Their composition need not carry over to the laboratory.

| Model and extra error per marker | Largest total earlier-state increase | Largest P14 differentiating increase | Largest P14 mature increase |
|---|---:|---:|---:|
| 19 states, unrestricted | 26.3, 26.9 | — | — |
| 19 states, restricted | 15.7, 14.5 | 6.4, 7.3 | 11.2, 13.6 |
| 19 states, restricted, extra 0.15 | 30.2, 28.1 | 13.5, 13.9 | 26.8, 27.0 |
| Quartiles and background, restricted | 25.9, 31.1 | 16.5, 20.1 | 23.4, 28.7 |
| Quartiles and background, unrestricted, extra 0.15 | 59.7, 61.3 | — | — |

[All increases and decreases in F](results/shift_main_F.tsv.gz) and [M](results/shift_main_M.tsv.gz). Dashes mark quantities not individually bounded in that run. The maxima should not be added. The marker intervals permit earlier-granule decreases as well. In a separate sensitivity I required predicted control marker levels to match the laboratory to within a factor of four, instead of assuming a P63 percentage. The unrestricted 19-state upper bounds on total earlier-state change become 24.0 and 21.7 points. Zero P63 granule weight in controls is still possible under this imprecise absolute calibration. [Level bounds](results/level_weights.tsv) · [Predicted ratios](results/level_predictions.tsv) · [Full grid](code/marker_caps.py).

### Starting from the actual control signal

As a distinct sensitivity I let the mutant keep some of the measured mean control profile and replace the remainder with normal atlas profiles. This assumes we can mix counts on the two platforms after the same denominator scaling. For replacement by a single source, a pair's expected change on the fold scale is (1+q d₁)/(1+q d₂), where dᵢ is the source-to-control ratio on panel i minus one. Solving for q uses no fitted cellular proportions. With held-out control calibration, the control profile comes from one collection and the genotype contrast from the other.

[One-source calculation](results/control_exchange.tsv.gz) · [Multiple-source bounds](results/control_limits.tsv) · [Predicted targets](results/control_predictions.tsv) · [Algebra and code](code/empirical.py). Using the pooled lab control as the starting profile, 58 simultaneous marker intervals allow from zero to 15.9 or 15.6 points of replacement by earlier states, up to 6.6 or 5.9 by P14 differentiating and 13.1 or 12.4 by P14 mature. The smallest attainable normal-loss acetylation contrast is only −0.050 or −0.051. Allowing 0.15 more per marker increases total earlier allowances to about 27 points. These quantities are replacements in a chosen template and cannot correct its unknown original composition.

For comparison, [a pure P63 baseline](results/single_exchange.tsv.gz) needs 28.9% P14 differentiating contribution [21.1%, 38.1%] for the RING1B ratio using the male source. The quantitative P14 differentiating marker ratio needs 1.5% [0.8%, 2.4%]. Using laboratory controls changes these specific numbers substantially, as shown in [the main figure](figures/targets.pdf). Both calculations give very different replacements across panels.

## Why a common mixture is harder to fit

For the six unweighted target groups alone, separate simultaneous intervals for individual changes can admit a mixture. Using these plus the 58 marker changes and marginal intervals requires a further 0.101 or 0.112 log₂ per measurement for an unrestricted 19-state fit. At simultaneous widths this gap disappears. Including more reference profiles can admit the marginal intervals too. I included P0 and P14 progenitor profiles and other supported postnatal populations. A final stress test gives separate weights to the female and male profile of each state, although all the lab ATAC samples are male. The largest system has 143 components and just 64 measurements. [All fits](results/joint.tsv.gz) · [Extended reference samples](results/postnatal_extra_states.tsv) · [Calculation](code/joint.py).

Comparing two panels directly retains covariance between their measurements. The marker-only test uses 47 ratios, comprising eight opposite quantitative rank comparisons, 18 state-specific and 18 higher-baseline comparisons against the corresponding P63 granule list, and three ratios within the four similar-signal panels. A [nonlinear search](code/witness.py) found actual pairs of mixtures satisfying all 47 simultaneous intervals in both reference directions, even with the restricted control. Fit quality is poorer than that may sound. Their worst standardized residuals are 3.45 and 3.00. The permitted t multiplier is 4.74. The examples allocate 14.6% and 7.5% of control signal to the early-interneuron profile, which is based on only 15 reference nuclei across both samples. Those weights are difficult to interpret biologically. The two examples predict only +0.254 for the RING1B ratio, −0.026 and +0.048 for normal gain, and −0.040 and −0.026 for normal loss.

[All examples](results/witness_weights.tsv) · [Held-out predictions](results/witness_predictions.tsv) · [Optimization attempts](results/witness_trials.tsv). Adding seven [distant age ratios](ages.md) to the 47 still permits unrestricted examples in both directions. With the control restriction I found an example for the female selection only. The unsuccessful local search does not prove the other direction impossible.

### A conservative test for the direct ratios

For panels A and B the predicted fold of their ratio is

    (pA·m)(pB·c) / [(pB·m)(pA·c)].

Put Zᵢⱼ = mᵢ cⱼ. Products in the numerator and denominator are linear in Z. Any genuine mixture pair has nonnegative Z summing to one with rank one. I relax the last requirement and permit *any* nonnegative matrix summing to one. For example a control contribution of at least 70% from P63 granule cells implies that column's share in **each row** is at least 70%. I apply those conditional constraints when the corresponding restriction is present.

A fit in this larger set need not correspond to any real pair. A failure excludes every actual pair under the stated model. For every failed main comparison I obtained weights on the normalized inequality rows such that their weighted sum is strictly positive for every possible cell-class pair. This contradicts the requirement that the weighted sum be nonpositive for an admissible Z. A [separate implementation](code/certify.py) reconstructed the original counts and weights, checked all direct ratio estimates, verified the saved matrices and confirmed all 107 certificates among 168 cases. [Audit](results/proof_checks.tsv) · [Constraint weights](results/paired_primary_proof.tsv.gz) · [All 361 or 841 values for the unrestricted 53-ratio tests](results/proof_values.tsv.gz).

| Ratios and assumptions | Minimum additional log₂ error needed, F → M | M → F |
|---|---:|---:|
| 47 markers only, 19 states | 0 | 0 |
| 47 markers plus three raw target ratios, 19 states | 0.016 | 0 |
| Also include the three profile-balanced target ratios | 0.067 | 0.069 |
| Same 53, require ≥50% granule contribution in both groups | 0.121 | 0.128 |
| Same 53, ≥70% P63 and ≤2% earlier in controls | 0.209 | 0.199 |
| Same 53, quartiles plus uniform background, unrestricted | 0.053 | 0.058 |

These are extra widths beyond approximate Bonferroni intervals **within the indicated set** of ratios. They quantify a discrepancy, without accounting for reference error or the search across sets and definitions. The first row has independent feasible examples as above. The zero in the second row is inconclusive for rank-one feasibility. The unrestricted errors in the third and last rows are modest. With the original 50 ratios, the unrestricted test passes in the other DNA assignment and several processing variants. The restricted 19-state scenario continues to miss by about 0.18–0.20 across all 12 variant-by-reference combinations. [Primary tests](results/paired_primary.tsv) · [Sensitivity](results/paired_sensitivity.tsv) · [Direct measurements](results/paired_primary_observations.tsv.gz).

The 29-component model replaces P14 differentiating, P14 mature and P63 mature by four within-library pseudotime groups each, plus a uniform count per element as diffuse background. This admits changing distributions among technical as well as biological subgroups. For example, P63 female fragment depth ranges from 13.5k to 25.7k per cell between first and last quarters. Neither the binning nor the uniform signal uniquely describes a physical cell type. Repeating the 53-ratio calculation with [equal nucleus weights](results/cell_model.tsv) gives about 0.06 extra error in both directions. Including high and low pseudotime after stratifying on depth still gives about 0.06.

### Calibration

In the unrestricted 19-state 53-ratio test only the true labeling and its reversal fail among all 400 assignments within collections. The exact assignment comparison requires exchangeability and the same fixed marker definitions. The ratio family was chosen during exploration.

For a check with a known generative model, I divided each library's signal by its panel average within genotype and collection. I reassigned these multiplicative deviations within collection, then scaled them by the expected profile in one atlas series for a known control mixture (90% P63 granule, 10% other P63, by distant counts) and specified substitutions. The model tried to fit the other atlas series. There were zero failed relaxed fits among 400 residual-noise null assignments and zero among 80 assignments for each of nine substitutions in each direction. These include replacing 5% or 20% of the signal with P14 differentiating or mature, 5% with P7 differentiating, P7 progenitors or oligodendrocytes, 2% with Purkinje and 10% with pooled other P63 classes. The [fixed seed](code/calibration.py) is 725711.

Agreement on feasibility leaves the actual amounts uncertain. Using the exact generating weights but the other reference sample missed at least one simultaneous interval in 80/80 Purkinje examples in each direction, and 6/80 or 80/80 examples with the 20% P14 differentiating substitution. The relaxed system could absorb these errors. The two libraries share a study, selection used the generating reference, and division by the small within-group mean removes much biological variation. The test does not simulate protocol changes specific to a mutant sample. [Calibration counts](results/ratio_calibration_counts.tsv) · [Every reassignment](results/ratio_calibration.tsv.gz) · [Transfer predictions](results/ratio_synthetic.tsv.gz).

## Genome-wide projection

I centered each library across elements in the genomic population. Let a and b be the two collection vectors of mean mutant minus control normalized counts. Let P be the fixed orthogonal projection onto the centered normal profiles, with completely unrestricted coefficients. I computed both aᵀb/n and (Pa)ᵀ(Pb)/n. When the collections have the same underlying effect δ and independent zero-mean errors, these estimate ‖δ‖²/n and ‖Pδ‖²/n. With real differences between the ages and preparations the cross-products simply describe their shared variation. The ratio of the two estimates can be negative or greater than one. It is sensitive to changing the per-library denominator.

Across 129,861 clean visible elements the cross-product is 0.13118, its 19-state part 0.01171 and the residual 0.11947 in squared units of the distant mean. Thus 8.9% of shared change lies in the measured linear span, compared with 78.3% of shared control covariance. Removing a single ATAC library gives 2.1–16.0% for the genotype fraction. The residual cross-product remains positive with each library or chromosome removed. Four of 400 label assignments give residual cross-products as large in absolute value. Reversing either collection preserves the absolute cross-product, making 4/400 the smallest attainable fraction. Independent least squares directly on the element matrix recovers these results in [the log](logs/projection_1.log).

* Normalizing to the mean over the whole selected panel gives 4.5% for genotype. Duplicates, midpoint, raw endpoint and short and long fragment choices with the common distant denominator give 8.6–9.0%. Splitting the three P14 and P63 profiles into quartiles gives 10.4%. Allowing independent 19-state coefficients in 40 strata of normal P63 intensity, GC content and start proximity gives 15.8%. These tests measure agreement with a shape. They allow more freedom than a physical mixture.
* A separate control library from each collection scaled the reference signal at each element. Estimates on the remaining libraries average 13.1–13.6% over nine overlapping control choices with two shrinkage values. Control covariance fractions near or slightly above 1 after calibration show the limits of interpreting these ratios literally. [Control calibration](results/projection_calibrated.tsv).
* Within normal-loss sites with reduced H3K27ac a higher 43.1% lies in the span under the distant denominator. It falls to 7.6% if normalized within those same sites. A near-uniform proportional decrease at a group of already active sites can look like the starting activity profile.
* In synthetic P63-to-earlier exchanges generated by one normal library and projected on the other, the 19-state calculation captures 87–88% for P14 differentiating and 70–75% for P14 mature. For the Purkinje exchange it captures only 18–25%. Sparse references and true differences between the lab and atlas can leave a substantial residual even under a mixture explanation. [All transfers](results/projection_transfer.tsv).

[Projection program](code/projection.py) · [All site sets and scales](results/projection.tsv) · [Chromosome omissions](results/projection_chromosomes.tsv.gz). These projections cannot identify the fraction of affected loci or the extent of a causal contribution from changing cell numbers.
