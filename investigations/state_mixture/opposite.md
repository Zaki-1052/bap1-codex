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
