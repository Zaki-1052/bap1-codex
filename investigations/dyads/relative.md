<!-- investigations/dyads/relative.md -->
# Relative abundance and absolute 5hmCG have different spatial profiles

**The 5hmCG fraction can increase while 5hmCG accounts for a smaller share of modified CG at the same positions.** At ATAC-loss centers, the absolute fraction increases by 5.15 points, but the same-site share falls about six points. This is important for interpreting models in which 5hmCG production, subsequent oxidation or removal changes.

[Results with plots](README.md) · [How the question arose](predictions.md) · [Outside criticism](../../reviews/dyads/assessment.md)

## A common denominator for comparing the two forms

Use the originally supplied common CpGs for this comparison. At each dyad, average the measured fractions within each genotype. Write m for 5mCG, h for 5hmCG, s = m + h, and f = h/s. A zero subscript denotes control and a one denotes mutant. The notation E below means an average over dyads and then over loci, so large intervals have no extra influence. The comparison is between bulk control and mutant estimates at each genomic position.

The initial [whole-window comparison](../spatial/README.md) used the difference in the ratio of mean h to mean s, which changed from 46.87% to 45.18% at the centers of lower-accessibility sites. Changing which sites carry modified CG can change this ratio, even if the share stays constant at each occupied site. To compare a share at the **same** positions, weight each by s₀s₁ and calculate

~~~text
weighted change in f = E[s₀ h₁ − h₀ s₁] / E[s₀ s₁].
~~~

The products are over different groups. This requires no division by tiny site-specific denominators and works when either estimated sum is zero. Such a dyad receives zero weight, so this quantity has limited relevance to sites that lack any observed modified reads in a group. A difference in weighted share alone is insufficient to describe absolute modification.

| Lower ATAC in mutant | Control weighted share | Mutant weighted share | Difference, points [95% chromosome interval] | Range across the 16 individual pool comparisons |
|---|---:|---:|---:|---:|
| Center | 49.80% | 43.78% | −6.02 [−6.66,−5.38] | −6.63 to −5.17 |
| Flanks | 32.38% | 26.65% | −5.74 [−6.14,−5.33] | −6.68 to −4.90 |

At ATAC-gain sites the weighted share rises by 2.34 and 1.79 points in the two windows. At H2AK119ub gains it falls by 1.37 and 1.12. At RING1B gains it rises by 1.82 and 1.06. All of these are estimates of composition. Each panel draws on the same eight pools and overlaps other panels. [Estimates by weighting scheme, all comparisons](results/share_estimands.tsv) · [Individual comparisons](results/share_library_pairs.tsv.gz) · [Summary](results/share_dyads.tsv) · [Implementation](share.py).

### An exact decomposition without restricting to occupied sites

Set u = 1 − s. This complement includes the few unclassified modified calls in these tracks. Since the three categories sum to one,

~~~text
E[h₁ − h₀] = E[h₁ u₀ − h₀ u₁] + E[h₁ m₀ − h₀ m₁].
~~~

The first term is the difference between two products involving 5hmCG in one genotype and the complement in the other. The second is the numerator of the weighted share contrast, on the original fractional scale. These terms describe pairings of statistically independent draws of the two genotypes at a given position. They are not observed transitions. This identity does not supply the rates or fluxes of any chemical reaction.

| Lower ATAC | Term involving u | Term involving m | Δ5hmCG |
|---|---:|---:|---:|
| Center | +5.82 | −0.67 | +5.15 |
| Flanks | +1.81 | −4.15 | −2.34 |

Both terms change markedly between windows. Highly modified CGs contribute more weight to the second term. In the center there is much more opportunity for pairing with unmodified positions. The [site-level counts](../counts/results/site_results.tsv) give an additional check on the roles of unclassified and unmodified cytosines.

## Can a uniform shift reproduce this?

For two states i and j, define

~~~text
R(i,j) = log₂ { E[i₁ j₀] / E[i₀ j₁] }.
~~~

This is a log ratio of cross-products. It differs from a ratio of aggregated state averages and from a log ratio at an individual site. If the odds of i vs j change by the same factor at every position, the factor can be taken outside the sum. That gives a falsifiable constraint on these measurements. The two genotypes need not have the same total or site-specific baseline.

| Region | R(m,u) | R(h,u) | R(h,m) | R(s,u) | R(h,u) − R(m,u) − R(h,m) |
|---|---:|---:|---:|---:|---:|
| ATAC losses, center | +1.324 | +1.535 | −0.367 | +1.417 | +0.579 |
| ATAC losses, flanks | +0.795 | +0.822 | −0.457 | +0.805 | +0.484 |
| ATAC gains, center | −0.401 | −0.397 | +0.154 | −0.400 | −0.150 |
| ATAC gains, flanks | −0.041 | +0.012 | +0.172 | −0.025 | −0.119 |
| H2AK119ub gains, center | +0.412 | +0.542 | −0.109 | +0.463 | +0.239 |
| H2AK119ub gains, flanks | +0.445 | +0.585 | −0.102 | +0.492 | +0.242 |

One multiplier for m/u and one for h/u at all sites would force the last column to be zero. In the ATAC-loss centers it ranges from +0.53 to +0.63 across the four matched pool pairs, with an aggregate chromosome interval [+0.54,+0.62]. An alternative model has a constant multiplier q on s/u and a decline in h/m at every site. That would give h₁u₀ ≤ q h₀u₁ at each position and hence R(h,u) ≤ R(s,u). In the ATAC-loss centers that inequality runs the other way. These checks argue against simple uniform transformations of the measured bulk state. A single biological process can nonetheless have heterogeneous effects. Tissue composition and genomic or assay dependence can also produce this result.

Using the two m/u and h/u factors measured in flanks of one batch to constrain the core of the other implies gains of 7.13 and 7.37 points for the two orientations. The actual gains are 12.43 and 11.76. This calculation uses the symmetric sum of opposing cross-products from the evaluation sample to set the scale. It tests a mathematical restriction on direction and relative magnitude. It is **not** a forecast from controls alone.

The proximity of R(h,m) in the two windows also has limits. At ATAC losses, the core-minus-flank difference is +0.090 [0.051,0.128] over chromosomes, while an interval over the four pool-pair contrasts spans −0.003 to +0.184. At sites called late in Frank et al. the difference is +0.022 [−0.001,+0.046] over chromosomes, but at their earlier-active sites it is −0.117 [−0.140,−0.094]. At lower ATAC sites, the finer profile shows a smaller reduction in h/m within 100 bp of the summit (−0.191) than 201–300 bp away (−0.551). It stays negative 10–20 kb away (−0.372). The peaks overlap at those distances. These are profiles of genomic associations, not inferred domains of chromatin spreading.

[All state ratios](results/state_ratios.tsv) · [Pool-pair estimates](results/state_pairs.tsv) · [Window contrasts](results/odds_windows.tsv) · [Ratio differences in the other batch](results/odds_transfer.tsv) · [Uniform model checks](results/state_transfer.tsv) · [Fine-scale table](results/distance_summary.tsv.gz) · [Code](state.py)

## Are larger amounts of modification acquired preferentially at sites rich in 5hmCG?

One clue comes from the apparent inconsistency of the three ratios. We can ask about the composition of those positions where control and mutant differ in overall modified state. For independent draws define A = u₀ s₁ and B = s₀ u₁. At a single dyad A and B are the probabilities of modification in only the mutant draw or only the control draw, respectively. A−B equals the difference in s. Neither event is directly paired on one molecule.

With an extra weight proportional to the control sum s₀, the mean control 5hmCG shares among the A and B positions are estimated by E[h₀ A]/E[s₀ A] and E[h₀ B]/E[s₀ B]. I used different pools whenever a product contained two factors of the same genotype. At the center, that difference in control share is +2.61 points [2.10,3.12] over chromosomes. In flanks it is **+6.22 [5.95,6.49]**. Yet the corresponding weighted change in share among the A positions is −3.12 and −6.94 points. Thus positions weighted toward increased modification can have **higher relative 5hmCG in controls** while showing a **fall in that share** after Bap1 loss. Other weights change these numbers, especially in centers with little modified CG.

This prompted the more direct [neighbor comparison](README.md) using the new counts. It also revealed a weakness of selecting by control amounts within very small central windows. Among the 738–772 eligible lower ATAC centers in the first such test, control groups chosen to differ by nine points of absolute 5hmCG differ by only 1.11 points when measured in the other controls. In flanks the corresponding differences are 24.56 points and 13.69 points. I trust the latter separation more. See [matched local comparisons](results/within_average.tsv), [moment results](results/composition_location.tsv), [cohort and weighting definitions](heterogeneity.py) and [notes on aggregation](methods.md).
