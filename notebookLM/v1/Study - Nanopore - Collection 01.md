# Study - Nanopore - Amount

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


---

# Study - Nanopore - Strand

<!-- investigations/nanopore/strand.md -->
# The same local sequence can favor opposite strands in the two developmental trajectories

**At CpGs whose flanks favor the same strand for DNMT3A and TET, that strand has more modified CG in regions of normal gain and less in regions of normal loss.** Two unperturbed eight-week cerebella show this pattern at positions classified using the separate Ferguson control series.

The clearest comparison uses chromosomes 5–19, set aside after viewing [the first four chromosomes](logs/pilot_external.log). I [specified the sign test](holdout.md) at that point. Earlier work on Bap1 had used all chromosomes. The set-aside applies to this nanopore comparison.

![The two strands of one CpG at sites of normal gain and loss](figures/orientation.png)

[PDF](figures/orientation.pdf) · [Plot data](results/orientation_figure.tsv) · [Counts and separate mice](results/balance_direct.tsv) · [All estimates and contrasts](results/orientation_balance.tsv.gz) · [Screen and omission data](results/balance_omissions.tsv.gz)

## What was compared

Consider a fixed 8-base sequence containing a central CpG. The two cytosines see different flanks when each strand is read in its own 5′ to 3′ direction. I used the [published activity scores](literature.md) to label the strand with the higher DNMT3A score, then asked whether TET prefers this same strand or its partner. The labels require score differences of at least 1 reference SD for DNMT3A and 0.5 for the TET 5mC-substrate assay. That assay requires oxidation beyond 5hmC.

Within each 500 bp window, control modified CG changed by at least +20 or −20 points from P12 to adulthood. For a given orientation and normal trajectory I compared rates on opposite strands of *one CpG*. To compare the two trajectories I matched *different CpGs* on their exact forward 8-mer and on total modification and 5hmCG at that dyad in the other nanopore mouse, in ten-point bins. I then swapped the mice. [Method and support](methods.md#matching-oriented-sequences)

| Preferred strands | Normal change | Total gap | 5mCG gap | 5hmCG gap | Total gap by mouse, CBM2 / CBM3 |
|---|---|---:|---:|---:|---:|
| Same | Gain | +4.21 [3.88, 4.54] | +0.55 | +3.66 | +4.11 / +4.31 |
| Same | Loss | −2.94 [−3.15, −2.74] | −3.00 | +0.06 | −3.05 / −2.84 |
| Opposite | Gain | +9.38 [9.11, 9.66] | +5.99 | +3.40 | +9.16 / +9.61 |
| Opposite | Loss | +2.99 [2.57, 3.41] | +2.44 | +0.55 | +2.84 / +3.14 |

All differences are percentage points on the DNMT3A-favored strand minus its partner. The intervals measure sensitivity to the 15 chromosomes with mice and screening rules held fixed. The two tissues in the experiment and laboratory differ in preparation and age. [Sample details and mask](inputs.md)

When the scores favor the same strand, the gap changes by **+7.15 points [6.76, 7.54]** between normal gains and losses. Of that separation, 3.55 [3.15, 3.95] points come from 5mCG and 3.60 [3.17, 4.03] from 5hmCG. The near-zero H gap in normal losses (+0.06 [−0.20, 0.31]) is a useful distinction from the [continuous TET score result](amount.md) over a larger population of sites. We selected high DNMT3A preference on this strand as well.

When the scores favor opposite strands, the DNMT3A-favored side carries more modification in both groups. The gap still differs by +6.39 points [5.97, 6.81] between the two trajectories. Adding methylation on one side and removing it from the other could produce such a pattern. No time course of either reaction was measured.

## How often does an individual dyad agree?

For CBM2, screening assignment 11, the joint-preference comparison retained 23,390 of 72,281 eligible gain dyads and 10,241 of 13,836 eligible loss dyads. The two groups shared 724 oriented 8-mers. These are raw counts before applying different stratum weights. Each arm had a total matched weight of 8,645.

| Group | Total higher on favored side | Lower | Equal |
|---|---:|---:|---:|
| Same preferences, gain | 13,785 / 23,390 | 8,334 / 23,390 | 1,271 / 23,390 |
| Same preferences, loss | 3,997 / 10,241 | 5,622 / 10,241 | 622 / 10,241 |
| Opposite preferences, gain | 7,192 / 10,387 | 2,758 / 10,387 | 437 / 10,387 |
| Opposite preferences, loss | 2,922 / 5,120 | 1,919 / 5,120 | 279 / 5,120 |

The individual signs use finite counts and have no per-position significance filter. [Every assignment, denominators and ties](results/balance_direct.tsv)

The aggregate sign reversal is common but far from universal across sequences. In that first example, 324/724 words showed a positive gap in gain and a negative gap in loss. The reverse occurred for 27/724. Both gaps were positive for 188, both negative for 181, and four had at least one zero. The gain gap exceeded the loss gap for 605/724 words.

Averaged over animals and assignments, 52.0% of matched weight showed the reversal and 90.4% had a larger gap in gains. Among words with at least 20 matched units, these rose to 55.6% and 93.7%. Omitting a whole family of immediate 4-mers and their reverse complements gave mean separations from 6.33 to 7.87 points. [By motif](results/context_matches.tsv.gz) · [Counts](results/context_support.tsv) · [Exclusions](results/context_exclusions.tsv)

## What could create the separation?

### Imperfect matching

The ten-point match left gain minus loss differences of +0.59 points in total and −0.95 in H in the matching mouse across all matched words. In the measured mouse the differences were +2.68 and −3.12. For the same-preference subset specifically, total and H differed by +2.59 and −3.26 points in the measured mouse. This is material residual imbalance.

For this subset, matching the **measured mouse itself** in five-point bins left differences of +0.13 and −0.30. The two strand gaps were +3.90 and −2.34, a 6.24-point separation. This check conditions on the observed strand mean and changes which sites contribute. Matching the *other* mouse at five points gave +4.10 and −2.58. Exact sequence alone gave +5.25 and −3.46. [All specifications](logs/balance_final.log) · [Independent reaggregation](logs/check_match.log)

### A fixed sequence effect on the odds of modification

A fixed multiplier on modification odds can give unequal absolute gaps as the overall level changes. For each exact motif, I compared discordant outcomes constructed from different technical preparations on the two strands of one CpG. I then compared gains and losses using pairs of CpGs on different chromosomes. If the strand odds multiplier were constant within the motif, the [ratio of the two sums of products](odds_plan.md) would be 1 in expectation under independent sampling.

| Bases matched | Minimum shared words across screens | Minimum gain / loss dyads | Ratio for total modification | Ratio for H versus M |
|---:|---:|---:|---:|---:|
| 8 | 777 | 94,989 / 17,634 | 1.741 [1.701, 1.781] | 1.109 [1.085, 1.133] |
| 10 | 7,457 | 77,587 / 17,348 | 1.742 [1.706, 1.780] | 1.107 [1.082, 1.132] |
| 12 | 8,156 | 16,636 / 9,344 | 1.777 [1.732, 1.823] | 1.100 [1.059, 1.143] |

This follow-up uses all 19 chromosomes and the same-preference score thresholds, without matching chemical amounts. The technical assignments give 8-mer total ratios of 1.746 and 1.736 separately. Evidence against this particular fixed multiplier leaves many possible nonlinear and methylation-dependent errors. [Ratios and denominators](results/odds.tsv) · [Underlying products](results/odds_omissions.tsv.gz) · [Exhaustive small test](logs/odds_validation.log) · [Extended sequences](results/extended.tsv)

### The enzyme labels

Classifying the sites separately with mouse TET1 or TET2 preserved the sign reversal. The differences were +6.71 and −1.16 with TET1 and +4.38 and −2.99 with TET2. The human TET2 first-step preference also gave opposite signs (+3.17 and −1.97). Changing profiles changes which words pass the thresholds. [Profile comparison](logs/context_checks.log)

The fitted magnitudes depend on how the sequence is controlled. On all matched sites, the adjusted difference between the gain and loss slopes on DNMT3A preference was +3.44 [3.32, 3.56] per oriented reference SD. Holding the interior 6-mer fixed and adjusting for DNMT3B left +1.54 [1.37, 1.71]. Allowing a separate effect of every outer base pair reduced this to +0.54 [0.36, 0.72]. Only 20% of the original conditional score variation remained. Under the last adjustment, DNMT3B gave +0.12 [−0.17, 0.40].

The TET contrast went in the other direction with tighter sequence adjustment. The initial +0.28 [0.001, 0.56] reached +1.99 [1.60, 2.39] after holding fixed the 4-mer, ordered pairs of outer bases, and the other enzyme scores. The latter model used 18% of the initial conditional variation. Flanks carry information even beyond the immediate bases. These results also show why a comparison of two fitted slopes cannot identify which protein acted. [Nested models and retained information](results/nested.tsv) · [Checks against the independent fits](logs/nested.log)

### Confidence filtering and a separate assay

In the joint-preference subset the favored minus opposite failure frequency was −2.80 points in gain and −3.32 in loss. A stricter comparison required ≥8 valid calls per strand of each preparation, ≤15% failures on each strand per mouse, absence of another CG in the 8-mer and removal of floor-coded DNMT assay contexts. It left failure gaps of +0.21 and +0.13. The observed total gaps remained +4.59 and −1.46. This restriction changed the sequence distribution and reduced the mean matched weight from 8,681 to 4,130.

If the probability of being modified among failed calls is the same across trajectories for each strand in each matched cell, allocating those failures adversarially leaves a separation of 0.86 to 12.72 points. Allowing arbitrary assignments in each trajectory expands that range to **−8.53 to +22.11**. The first range itself crosses zero if all other types of unassigned observations are included as well. These bounds concern missing calls only. Errors in passing calls and absent reads remain possible. [Bounds for each mouse and assignment](results/balance_bounds.tsv) · [Calculation](check_match.py)

A separate [matrix-rank diagnostic](measurement.md) allows a different affine reporting function for each strand and 8-mer, including possible misclassification of H, and allows genuine H asymmetry. The hypothesis of identical true T on the two sides still fails this joint restriction under the sampling assumptions. More complex caller behavior remains possible.

The [primary investigator's independent check](../direction/results/check_nanopore.tsv) reproduced 120 nanopore estimates to within 0.000000006 point. More importantly, an ordinary bisulfite assay in [He et al.](https://doi.org/10.1126/sciadv.aba0521) gave the same direction in both seven-week cerebella. With the 8-mer and other-mouse ten-point match, the WGBS gaps were +7.67 and +7.74 in gains and −1.22 and −1.03 in losses. Even the shared nanopore subset with nanopore-based matching gave +6.20 and +5.66 versus −1.06 and −1.26. These separate samples speak against a purely nanopore-specific explanation for the total-modification contrast. The sequence scores and developmental labels are shared inputs. See [the WGBS table](../direction/results/strand_WGBS.tsv.gz) and [related work on aging and cellular composition](../direction/predictions.md).

Neither assay identifies the state of both cytosines on the same DNA molecule. And neither eight-week reference mouse was a Bap1 mutant. [What the strand information adds to the genotype comparison](bap1.md)
