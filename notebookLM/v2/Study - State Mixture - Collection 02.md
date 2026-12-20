# Study - State Mixture - Overview

<!-- investigations/state_mixture/README.md -->
# Can normal cell mixtures explain adult Bap1 ATAC?

**Greater representation of earlier granule states could explain part of the accessibility pattern. It predicts the wrong direction at a specific pair of site groups and gives a poor account of the changes shared by both adult collections.** There is a reproducible shift toward some P4–7 markers. That result does not extend uniformly to P14. The measurements leave room for altered cell composition, altered chromatin within a lineage and mixtures of both.

The most direct test needs no estimated cell fractions. At 69 elements where modified CG normally falls and both H3K4me3 and RING1B increase in mutants, each of eight earlier granule states is *less* accessible than P63 granule cells. At 1,769 elements where modified CG normally rises and H3K27ac decreases in mutants, every earlier state is *more* accessible. Replacing a given amount of P63 granule **ATAC signal** by the same amount of any combination of those states must lower the first-to-second ratio, holding other contributions fixed. The observed ratio **rises 1.66-fold** (+0.732 log₂ [0.549, 0.915]). I chose this comparison after seeing the component effects. These particular sites test the generality of a delay explanation. The main DNA shortfall occurs elsewhere.

[Direction test, assumptions and sensitivity to recovery by locus](opposite.md) · [One-page figure](figures/opposite.pdf) · [Marker definitions and biological samples](methods.md) · [Full mixture tests](models.md) · [Age effects](ages.md) · [Reproduction and sources](reproduce.md)

![ATAC by library, marker-balanced effects, model replacements and shared variation](figures/targets.png)

[PDF](figures/targets.pdf) · [A, libraries](results/figure_target_libraries.tsv) · [B, weighted comparisons](results/figure_target_balanced.tsv) · [C, required signal replacements](results/figure_exchange.tsv) · [D, projected covariance](results/figure_projection.tsv) · [Code](code/figures.py). Vertical lines in A give group means after subtracting the six-control mean. B and C show 95% intervals conditional on the marker sets or transfer model. Gray bars in B give the full range possible from the nine held-out granule profiles alone. D shows a geometric projection. Its dark lines remove one ATAC library at a time.

## What the primary groups show

I measured shifted ATAC insertions in the same 501 bp intervals as the [normal single-nucleus reference](references.md). The twelve bulk libraries are male, P92–144. Each of the March and July collections has three controls and three mutants. Sites were selected by separate DNA and histone measurements. No ATAC change enters the selection.

The [normal directions](../acquisition/activation.md) are gains or losses of at least 20 percentage points of total modified CG from P12 to adult in one half of control pools. “Both” means H3K4me3 and RING1B each pass an increase screen in the central kilobase. “Neither” can include low signal. The [early-only group](../valleys/README.md) uses control low-modification segments and adult RING1B peaks. Of the 69 matched RING1B gains, 28 also occur in the matched normal-gain “both” panel. The two analyses overlap.

| Numerator / comparison | Eligible source sites | Matched elements | March | July | Mutant − control log₂ ratio [95%] |
|---|---:|---:|---:|---:|---:|
| Low only at P12, RING1B gain / below cutoff | 144 / 557 | 69 / 306 | +0.630 | +0.943 | +0.786 [0.628, 0.945] |
| Normal gain, both / neither | 3,259 / 61,478 | 1,092 / 11,176 | +0.380 | +0.400 | +0.390 [0.329, 0.452] |
| Normal loss, H3K27ac down / rest | 3,043 / 13,275 | 893 / 3,125 | −0.423 | −0.507 | −0.465 [−0.543, −0.387] |

The ratios cancel uniform library scaling. The 95% t intervals condition on collection and fixed sets. Each comparison reaches 2/400 label assignments as extreme in absolute value under within-collection exchangeability. The broad normal-gain versus normal-loss ratio, with no histone subgrouping, gives only +0.143 [−0.069, 0.354]. Large effects in selected subgroups should not be generalized to every developmental site.

* The [complete source populations](results/source_ratios.tsv.gz), including positions without a close or readable atlas element, give +0.682, +0.409 and −0.470 in the original 401 or 500 bp windows. Sites without an atlas match have no measured state profiles. The chosen subset bounds the scope of the mixture tests.
* The direct effects are +0.940, +0.401 and −0.483 at distal sites and +0.549, +0.366 and −0.448 with the other DNA half. Raw endpoints, duplicates, midpoints and different fragment lengths give similar directions. [Coverage](results/support.tsv) · [All contrasts](results/contrasts.tsv.gz).
* Giving each 100 kb block equal weight within group yields +0.787, +0.393 and −0.460. Removing tiles overlapping any tested RING1B peak leaves +0.370 [0.305, 0.435] in 783 versus 10,161 normal-gain sites and −0.485 [−0.561, −0.408] in 626 versus 2,509 normal-loss sites. [Regional checks](results/regional_counts.tsv).

### How often do individual elements change in the predicted direction?

These are signs of arithmetic genotype differences within both collections after normalization to the mean of 50,091 elements more than 5 kb from any nominated center. A single small difference can change sign. The intervals below vary genomic representation by omitting one chromosome. They do not describe variation in mice.

| Comparison | Same predicted sign in both collections | Frequency ratio [95% chromosome interval] | Opposite sign in both |
|---|---:|---:|---:|
| RING1B gain vs below, higher ATAC | 47/69 vs 133/306 | 1.57 [1.16, 2.12] | 8/69 vs 95/306 |
| Normal gain both vs neither, higher ATAC | 498/1,092 vs 1,906/11,176 | 2.67 [2.51, 2.85] | 160/1,092 vs 3,743/11,176 |
| Normal loss H3K27ac down vs rest, lower ATAC | 696/893 vs 1,108/3,125 | 2.20 [2.07, 2.34] | 42/893 vs 895/3,125 |

[All directions and ties](results/element_signs.tsv) · [Frequency differences and uncertainty](results/recurrence.tsv). The remainder includes discordant point estimates. No per-element significance claim is made.

## What survives profile matching?

I weighted the two sides of each comparison to have the same mean normal accessibility across 19 states, including ten non-granule classes. I tested residual normal differences using the other atlas series. The two directions are robustness checks on the same laboratory measurements.

* **Normal gain, both versus neither.** Adult ratios still rise by +0.374 or +0.368. In the held-out atlas, even allowing complete substitution between any two of nine granule states, the largest possible magnitude is 0.097 or 0.102. In a second test I also balanced sequence and one collection's control ATAC, then assessed the other collection. Effects are +0.298 to +0.319. The effective sample sizes exceed 850 and 8,890 in those fits.
* **Normal loss, H3K27ac down versus the rest.** Adult ratios still fall by −0.446 or −0.442. The comparable normal granule range is 0.061 or 0.090. The four held-out control comparisons give −0.481 to −0.408.
* **Early-only RING1B.** The ratio shrinks to +0.333 or +0.202. The held-out granule ranges are 0.192 and 0.227. One of the two estimates is inside its range. The much smaller number of loci matters. One site labeled Nrxn3 by nearest gene (chr12, summit 89,553,570 in zero-based mm10) supplies 38–43% of weighted control counts at the gains. Omitting it increases the two estimates to +0.607 and +0.467. Rebalancing after omitting each chromosome produces estimates of +0.259 to +0.482 and +0.158 to +0.483, with wide genomic intervals spanning zero. This group alone is poor evidence against broader cell-state mixtures.

[Weighted comparisons](results/match_reference.tsv.gz) · [Independent control collection](results/match_control.tsv.gz) · [Reference limits](results/matched_range.tsv) · [Omissions](results/refit.tsv) · [Site influence](results/ring_influence.tsv.gz). Including every non-granule class can give a much wider held-out range. The least precise profiles include 10 Purkinje and 15 early interneuron nuclei. The balanced comparison is strongest against shifts confined to the represented granule states.

## How large a change could be hidden?

In a model replacing part of the observed control ATAC profile with a normal P14 differentiating profile, the quantitative distant markers need 2.8–3.4% replacement and the RING1B contrast needs 16.3–16.7%. The normal-gain contrast needs 49–58%, and the normal-loss contrast is outside the single-state range. The required amounts change with the starting profile. Using all 58 distant marker panels together leaves room for about 16% total earlier-state replacement in that particular control-template model. A more permissive unrestricted 19-state fit allows increases of about 26–27 percentage points, and substantially more with finer states and added measurement error.

Across the 129,861 readable elements the 19 normal profiles capture 78.3% of control ATAC covariance shared by the two collections, versus 8.9% of the shared genotype-change covariance. This is a measure of similarity to the supplied profiles. It does not identify a proportion of the biological effect caused by cell composition. The [model report](models.md) includes direct joint tests, alternative specifications that do fit, reassigned labels and synthetic transfers. Absolute agreement between the two ATAC methods is too poor for interpreting fitted weights as abundance.

## A partial early program remains plausible

Among elements away from all targets, the P4–7 to P14 **differentiating** comparison gives +0.149 log₂ in both directions of marker selection. The corresponding comparison at mature sites gives −0.048 and −0.029. Matching normal cells on their distribution along the atlas's own ATAC trajectory weakens the differentiating result. [Why the marker choice matters](ages.md) · [Age comparison figure](figures/ages.pdf).

The strongest conclusion is a failure of simple normal-state substitution to reproduce the full accessibility pattern. The data cannot determine which cells carry these changes or whether the same mixture applies in the DNA experiments. The most informative extension would measure accessibility and abundance in identified granule and non-granule states in age-matched mutants and controls. Cell-resolved CG measurements would be needed to connect these accessibility differences to a particular DNA mixture. A per-state response, changing nuclear recovery and an unrepresented population remain plausible.


---

# Study - State Mixture - Opposite

<!-- investigations/state_mixture/opposite.md -->
# An ATAC ratio that moves opposite to the earlier granule profiles

**In both adult collections, the mutant increases the ratio of two accessibility signals that a simple expansion of earlier granule states should decrease.** The difference is +0.732 log₂ [0.549, 0.915], or 1.66-fold. This is an exploratory falsification of one mixture model. I chose the comparison after seeing the component ATAC effects and pooled normal profiles. The membership of each group was already fixed by control DNA, histone measurements and reference coverage. See the [order of tests](predictions.md#two-secondary-groups-predict-the-opposite-response-from-a-simple-earlier-state-exchange).

![Normal reference elements and a direction test in the two adult ATAC collections](figures/opposite.png)

[PDF](figures/opposite.pdf) · [Normal profiles](results/figure_opposite_normal.tsv) · [Individual bulk libraries](results/figure_opposite_libraries.tsv) · [Definitions and intervals](results/figure_opposite_sensitivity.tsv) · [Main report](README.md)

## The sign prediction

* **Numerator.** The 69 atlas elements map to sites where modified CG normally decreases by at least 20 percentage points and both H3K4me3 and RING1B pass the adult increase screen.
* **Denominator.** The 1,769 elements map to sites where modified CG normally increases by at least 20 points and H3K27ac passes the adult decrease screen.

Each mean is per element. The ratio is calculated within each ATAC library. The primary [501 bp comparisons](methods.md) require complete sequence visibility and center-to-center distance ≤250 bp. The numerator is a rare subgroup, 69 of the 4,018 matched normal-loss elements in this assignment. These 69 loci differ from the 69 early-only RING1B gains used elsewhere.

In the female atlas series, the eight earlier granule profiles have 23.2–86.3% of mature P63 granule accessibility in the numerator and 120.7–175.7% in the denominator. The male series gives 23.2–88.6% and 108.2–152.4%. The reference denominator for each state's scale is a distant set of 50,091 elements, never the two groups in the ratio. The published age labels and [sample sizes](results/states.tsv) distinguish P4 and P7 progenitor, differentiating and early postmitotic populations and P14 differentiating and mature populations.

Let A and B be positive starting signals. Replace an amount q of mature P63 granule signal with q of any combination of the eight earlier profiles, keeping all other contributions fixed. The numerator changes by q times a strictly negative difference, the denominator by q times a strictly positive difference. Therefore A/B must fall whenever q > 0. This remains true for arbitrary starting amounts of the other classes. Constant panel-specific multipliers cancel when comparing genotypes.

With a pure P63 baseline, exchanging 10% for differentiating P14 predicts −0.131 log₂ using pooled references, or −0.039 for mature P14. In the lab, each of the six mutants exceeds each control. March gives +0.742 and July +0.722, with 2/400 label assignments as extreme in absolute value. [Predictions by class](results/opposite_profiles.tsv.gz) · [All measurements](results/opposite.tsv) · [Code](code/opposite.py).

This argument concerns exchanging **equal amounts of reference-normalized ATAC signal**. Replacing equal numbers of cells can change the total amount of ATAC signal they supply. Simultaneously changing the proportions of other cell types, changing the distribution *within* a reference state, or changing the profiles themselves are additional possibilities. The [broader mixture tests](models.md) address some of them.

## Stability of the observation

| Measurement | Numerator / denominator | Mutant − control log₂ ratio [95% library interval] |
|---|---:|---:|
| Primary atlas elements | 69 / 1,769 | +0.732 [0.549, 0.915] |
| Distal sites only | 49 / 1,130 | +0.750 [0.544, 0.955] |
| Other control DNA halves | 72 / 1,794 | +0.603 [0.436, 0.769] |
| Sites passing only one of the two histone criteria | 60 / 1,736 | +0.849 [0.679, 1.020] |
| All source tiles, their original 500 bp | 333 / 7,158 | +0.686 [0.528, 0.843] |

The chromatin screens use other assays. Shared material remains possible where ages and collections overlap. A site can simultaneously gain both H3K4me3 and RING1B and lose H3K27ac. The fourth row removes these intersections within each trajectory. The two sides of the ratio are always disjoint because the normal DNA directions differ. The last row checks the observed ATAC effect, including sites where the atlas cannot evaluate a prediction.

[Source tile measurements](results/opposite_source.tsv) · [Coverage and reference sensitivity](results/opposite_reference.tsv) · [Chromosome exclusions](results/opposite_chromosomes.tsv). The primary observation varies from +0.682 to +0.764 omitting one element and from +0.671 to +0.779 omitting one chromosome. Counting midpoints gives +0.742, retaining duplicates +0.752. The two libraries of each earlier reference class retain the opposite signs after each whole-chromosome omission. The inequalities also hold in every combination of the two DNA screens, the primary and distal subsets, the 500 bp distance limit, and alternate visibility rules when retaining all histone intersections.

There are limitations. After combining several restrictions and dropping the intersections, one of eight classes occasionally fails a single inequality. The complete-shift ratio still decreases from pure P63 in every such comparison. The eight P14 pseudotime quartiles separately meet the two inequalities on the primary coordinates. When giving each nucleus equal weight and considering depth-stratified pseudotime, the upper P14 mature group in the male atlas has denominator signal 0.995 of P63. That specific profile fails the denominator inequality. Its complete-shift ratio is still lower by 0.105 log₂. [Individual variants and measured zeros](results/opposite_profiles.tsv.gz).

### Could unequal recovery by locus reverse the result?

A change in coverage or assay recovery can weight particular elements much more in bulk than in the atlas. I used one collection of adult controls to scale the normal signal at each element, then tested the ratios in the other ATAC collection. The multipliers were (measured control + offset)/(modeled control + offset) with offset 0.25 or 1 in normalized units. The modeled control used 70%, 90% or 100% P63 granule signal, with the remainder distributed like the other P63 classes in that atlas series. Each adjusted normal state was divided by its own mean across the adjusted distant elements. All eight earlier profiles still satisfy the two inequalities in both assignments, even though the nearest adjusted numerator ratio reaches 0.981. [Calibrated results](results/recovery_calibrated.tsv).

There is an informative failure mode. Starting from pure P63, let every element have an unknown multiplier between 1 and F, shared between states and genotypes. Choose the multipliers adversarially and search over every earlier profile. A 1.6- to 2.0-fold range can reverse the predicted sign for *some* exchanges. To reproduce the point estimate, complete replacement needs at least a 4.77- to 5.47-fold range depending on atlas series. Restricting replacement to 20% increases the required range to **47.8- to 62.9-fold**, or 29.1- to 31.2-fold to reach the nearer interval endpoint. The 20% choice is illustrative. The experiment supplies no universal bound on recovery.

The [calculation](code/recovery.py) sorts sites by their younger-to-mature signal. For a candidate optimal ratio r, raising a weight increases the ratio exactly when the younger signal exceeds r times the mature signal. The maximum therefore uses a cutoff in the sorted list, and the minimum uses the reverse cutoff. The two groups have no overlap, so the upper bound can independently maximize the numerator fold and minimize the denominator fold. For fixed multipliers a mixture of earlier profiles cannot exceed the best single profile because its ratio is a weighted mean of their ratios. [All thresholds](results/recovery_extremes.tsv) · [Enumeration check](logs/recovery_1.log). These are mathematical sensitivity limits for the supplied counts. Large multipliers can concentrate weight on very sparse measurements.

The [marker-only calculation](results/opposite_bounds.tsv) allows all 19 classes to change. With simultaneous marker intervals and no extra error, the upper bound is +0.503 or +0.509, compared with +0.727 using the log of arithmetic genotype means. Giving each marker an extra 0.15 log₂ allowance increases the bounds to +0.828 and +0.816. This ratio alone cannot rule out such a permissive change in cell mixture. Requiring control P63 granule weight ≥70% and earlier granule weight ≤2% lowers these two bounds to about +0.175.

## Interpreting the two histories

The original labels select different chromatin responses in mutants. That choice matters. In a separate four-group check, I excluded every site passing both histone criteria and compared the H3K4me3/RING1B-increased sites with H3K27ac-decreased sites *within each normal trajectory*. All four groups were balanced together with [entropy weights](code/crossed.py). The values are adult mutant minus control differences of log₂ ATAC ratios.

| Groups | No balance | Balance 19 states in F | Balance 19 states in M |
|---|---:|---:|---:|
| Normal gain, 1,059 / 1,736 | +0.630 | +0.479 | +0.457 |
| Normal loss, 60 / 884 | +1.049 | +0.857 | +0.941 |
| Direct gain minus loss contrast | −0.419 [−0.553, −0.286] | −0.378 [−0.516, −0.240] | −0.484 [−0.698, −0.269] |

The effect follows the histone grouping in both directions and is larger in normal loss. The 60 normal-loss sites passing the joint increase screen limit precision. The smallest effective group sizes are 25.8 and 27.8 in the two atlas fits. Some variants adding control ATAC or requiring distal sites fall below 15. [Effective support](results/crossed_fits.tsv) · [Observed contrasts](results/crossed.tsv.gz) · [Class profiles](results/crossed_normal.tsv.gz) · [Held-out ranges](results/crossed_ranges.tsv).

The unweighted 69-site numerator shows a held-out normal DNA change of −26.59 percentage points. Its held-out adult mutant difference in total modified CG is only −0.53 points. At the denominator the corresponding estimates are +34.93 and **+7.88** points. This pair tests the generality of an earlier-state explanation for accessibility. It does not concentrate the main DNA shortfall in the numerator. [DNA descriptors and bulk signal for all six groups](results/source_panel_check.tsv) · [Wider chromatin interpretation](../acquisition/activation.md) · [Analysis history](predictions.md).
