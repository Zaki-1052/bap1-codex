<!-- investigations/nanopore/amount.md -->
# A low 5hmCG amount can coexist with a high share of modified DNA

The TET 5mC-substrate preference predicts more 5hmCG at apparently stable sites and less 5hmCG at sites of normal loss. The result recurs in an independent whole-cerebellum assay. In the latter group **the amount of remaining modified CG falls enough to reverse the 5hmCG association**. Among modified calls the 5hmCG share still rises.

![Total modification, 5hmCG amount and 5hmCG share by enzyme preference](figures/composition.png)

[PDF](figures/composition.pdf) · [Figure data](results/composition_figure.tsv) · [Main numerical estimates](results/key_slopes.tsv) · [Each mouse and technical library](results/replicates.tsv) · [Original predictions](predictions.md)

## How the association splits

I use T for total modified CG per valid call, H for 5hmCG per valid call, and M for 5mCG per valid call. Nanopore T equals H + M. The H share is H/T where T is positive.

At each CpG in a 500 bp tile, I asked how much H it would have at its measured T if its share equaled the average share in that tile. I call that fraction the contribution from T. The residual is the contribution from differences in composition. [The two fitted contributions sum exactly to the H slope](decomposition.md). For opposite strands of one CpG I repeated the calculation with the dyad's share.

| Comparison | Normal group | T slope | Contribution from T | From composition | H slope | H share slope, weighted by T |
|---|---|---:|---:|---:|---:|---:|
| Different dyads in a tile | Stable | −2.77 | −0.44 | +1.28 | +0.84 | +1.65 |
| | Gain | −3.87 | −1.07 | +0.88 | −0.19 | +1.38 |
| | Loss | −6.24 | −3.21 | +0.52 | −2.69 | +1.37 |
| Strands of the same CpG | Stable | −0.67 | −0.19 | +1.32 | +1.13 | +1.64 |
| | Gain | −3.05 | −1.00 | +2.05 | +1.05 | +3.28 |
| | Loss | −4.03 | −2.27 | +1.12 | −1.15 | +2.94 |

The units are percentage points per SD of the reference score. The last column uses T to weight the share regression and has its own scale. It is not an additive component. Estimates adjust for DNMT3A, DNMT3B, DNMT1 and, where they vary, GC and other CpGs in the flanks. The dyad and individual-strand scores have [separate standardizations](methods.md#biochemical-scores). The 95% intervals here omit one chromosome at a time while holding the animals fixed.

* At normal loss, the H slope across dyads is −2.69 [−2.82, −2.55] versus +0.84 [+0.82, +0.86] at stable windows. Their difference is −3.53 [−3.67, −3.39]. The weighted share slopes differ by −0.28 [−0.44, −0.11]. Both remain positive.
* The same-dyad H slope is −1.15 [−1.29, −1.01] at normal loss versus +1.13 [+1.09, +1.16] at stable windows. Their difference is −2.27 [−2.44, −2.11]. Here the weighted share slopes differ by +1.31 [+1.05, +1.56]. Each of the four technical preparations shows the opposite H signs, with estimates from −1.17 to −1.12 at loss and +1.04 to +1.22 at stability.
* The prediction of a smaller loss-versus-stable H contrast across strands holds after expressing both slopes per SD of the **oriented** log preference. The attenuation is +1.44 [1.28, 1.61] points. The stronger prediction that the favored strand always carries more H failed at normal losses. [Direct group contrasts](results/core_differences.tsv.gz) · [Scale comparison](results/scale_contrasts.tsv.gz)

## Does the result require a regression?

The same directions appear in a direct comparison. At sites where the two TET scores differ by ≥1 oriented SD in normal-loss windows, the favored versus opposite strand has 38.11% versus 43.92% T and 18.87% versus 20.49% H. The H difference is −1.62 [−1.95, −1.30] points. H as a fraction of T, computed from the two group means, is 49.51% versus 46.66%, a difference of +2.85 [2.43, 3.27].

Comparing separate dyads in one tile also gives a lower amount but higher share. The direct comparison requires scores ≥+0.5 SD and ≤−0.5 SD in the tile. At loss, favorable dyads have 16.24% H versus 22.85%, with H shares of 49.06% versus 48.13%. These estimates use different populations and leave the other biochemical preferences unadjusted. [Direct differences](results/pairs.tsv.gz) · [Sample sizes and signs](results/pair_counts.tsv)

### How often are both signs present at one CpG?

The two frequency differences don't characterize most individual sites. In the first normal-loss screen, 7,509 dyads met the strong TET orientation criterion. Of these, 6,686 had at least one modified call on each strand in each mouse.

| Observed on the favored strand | CBM2 | CBM3 | Both mice at that site |
|---|---:|---:|---:|
| Lower H amount | 3,426 | 3,608 | 2,241 |
| Higher H share | 3,419 | 3,518 | 2,002 |
| Both lower amount and higher share | 835 | 996 | 239 |
| Higher amount and lower share | 221 | 248 | 39 |

All denominators are 6,686. The first two rows overlap. The two joint-sign rows require strict inequalities. Averaged over screens, 3.47% [3.02%, 3.92%] had the lower-amount, higher-share combination in both animals. The reverse occurred at 0.53% [0.38%, 0.68%]. The difference is 2.94 [2.46, 3.41] percentage points. Requiring at least five modified calls per strand per mouse gave 4.01% and 0.58%, respectively.

To avoid using the same H numerator in both signs, I also compared CBM2 H amount to CBM3 H share at the same positions. The frequencies were 24.75% and 15.18%, a 9.57 [8.02, 11.11] point difference. Swapping roles gave a 10.95 [9.59, 12.31] point difference. This is a different event from requiring both signs in each animal. Sampling error can split the two signs in either direction. [All joint counts, ties and shifted control](results/cooccurrence_counts.tsv) · [Rates and uncertainty](results/cooccurrence.tsv.gz)

## Why denominator and support matter

**Low T.** In 565,741 CpGs with ≤3% total by the adult laboratory controls, the external nanopore mice averaged 1.34% T and 0.63% H. The H share was 47.4%. The [unmodified WGA standards](inputs.md#calibration) also yield a large fraction of H among scarce modified calls. A high share alone can be misleading. In the primary share regression, sites with no T contribute no information to that slope, and weakly modified sites contribute less.

I also required nonzero T on both strands of both mice and weighted the surviving dyads equally within tiles. At normal loss the H share slopes fell to +0.41 [0.25, 0.57] between dyads and +1.84 [1.57, 2.11] across strands. At normal gain the analogous slopes are +1.20 and +3.08. These numbers are conditional on observed modification. [Complete sensitivity table for positive denominators](results/core_slopes.tsv.gz)

I tested the direct normal-loss comparisons under a [restricted model of a uniform error matrix](calibration_plan.md). With a positive-determinant affine relation between true and called (T,H), misclassification between M and H alone preserves the ordering of H shares across groups. False modification on genuinely unmodified DNA can reverse it. Let that false-positive rate vary, treating every such call as H in the worst case. The mean rate needed to erase the observed H-share ordering is 1.88% [1.29%, 2.47%] for the comparison between different dyads and 11.39% [9.74%, 13.04%] for opposite strands of one CpG.

The deposited WGA summaries give 0.56% overall and 1.14% among their >70% GC bins. Using these levels as illustrations in the uniform model preserves both signs. This conditional result cannot exclude errors that vary by motif, strand or chemical state. I applied no correction to the mouse rates. [Thresholds and checks](results/calibration_bounds.tsv) · [Calculation and simulated identities](calibration_bounds.py)

**High T.** I contrasted independently selected sites with ≥70% total and ≥20% H in the laboratory adult controls with sites having the same minimum total and ≤3% H. Of 1,278,323 high-H and 938,111 low-H candidates, the two groups share a matched weight of 761,372 each after balancing the complete 8-mer and five-point T bins. The control T averages are 92.25% and 92.37%. The nanopore T averages still differ (88.78% and 91.27%).

Here the TET strand slope for H is +3.70 [3.64, 3.75] in the high-H group and −0.26 [−0.29, −0.23] in the low-H group. The difference is +3.96 [3.88, 4.03]. The corresponding difference in the failure-rate slope is +0.43 [0.39, 0.48]. A simple fixed rate of miscalling M as H is a poor explanation for a much stronger positive association at H-rich sites. Sequence-dependent sensitivity to H could still contribute. These are equal-dyad estimates. [Controls](results/quality.tsv) · [Calculation](quality.py)

**Masking.** Of 11,838,557 laboratory dyads in clean tiles with ≥5 shared dyads initially, 8,262,855 pass the exact sequence and UCSC mm39 visibility requirements. A total of 7,372,145 have ≥5 valid calls on every strand in every technical preparation. Requiring ≥2 surviving dyads per tile retains 7,276,363 in 1,154,295 tiles. The latter rule ensures an identical set for comparisons of different dyads and opposite strands. [Attrition by group](results/eligibility.tsv)

Visibility and depth retain about 57% of stable-region dyads and 77–78% at normal loss and gain. Recalculating the laboratory adult control H slopes before and after this selection gives +1.29 to +1.27 in stable regions and −3.62 to −3.51 at normal loss. Normal gains are closer to zero. The corresponding laboratory estimates are +0.19 and +0.14, while nanopore gives −0.19. The gain sign does not transfer. [Laboratory support comparison](results/laboratory_slopes.tsv.gz) · [Common-grid results](results/core_slopes.tsv.gz)

Removing every tile with any missing laboratory dyad from the nanopore comparison leaves the H slopes at normal loss at −2.72 between dyads and −1.13 across strands. Requiring ≥10 valid calls for each strand in every preparation gives −2.62 and −1.11. Requiring at least five *modified* calls per strand per mouse gives −1.96 and −1.31, with positive ordinary share slopes of +1.15 and +2.18. The latter selects a more modified subset and can affect the estimate. At normal gain the corresponding between-dyad H slope changes sign to +0.06. [Support variants](results/support_slopes.tsv.gz)

Moving the sequence lookup 21 bases downstream gives an H slope of +0.006 [−0.075, +0.087] across strands at normal loss, and +0.16 between dyads. Removing any other CpG from the actual 8-mer gives −1.15 across strands and −2.76 between dyads. Removing floor-limited contexts gives −1.15 and −2.69. In the 318–359 normal-loss dyads with multiple eligible palindromes per tile, the between-dyad H slope is −3.45 [−5.62, −1.27] and the share slope is too imprecise to interpret (+0.42 [−2.03, +2.87]). Palindromes have no score difference to test across strands. [Compact comparison](results/sensitivities.tsv.gz) · [All specificity models](results/specificity_slopes.tsv.gz) · [Log](logs/repeat_sensitivity_table.log)

## What do the substrate scores identify?

They report a preference of a purified enzyme under particular conditions. The TET 5mC assay reads oxidation through 5hmC. Both H generation and consumption can be fast at the same motif. The 5mC and 5hmC substrate preference scores have a correlation of about 0.98 in the dyad reference. The fitted individual coefficients depend on which correlated profiles enter.

In the alternate human TET2 first-step model, H at normal loss has slopes of −2.15 within tiles and −0.24 across strands, consistent in direction but different in size. Adding the further-oxidation profile changes its first-step slope to +3.03 within tiles and −6.55 across strands. The second-step slopes are −5.48 and +7.29. I wouldn't infer two separately measured reaction rates from these partial regressions. [Alternate models](results/preference_comparison.tsv) · [Conditioning](results/core_conditioning.tsv) · [Literature](literature.md)

For an orthogonal comparison, the [cortical ACE analysis](tissues.md) uses raw nonconversion at the same positions. It exposes where the strand sign does and doesn't recur.
