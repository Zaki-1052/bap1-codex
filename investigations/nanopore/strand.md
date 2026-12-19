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
