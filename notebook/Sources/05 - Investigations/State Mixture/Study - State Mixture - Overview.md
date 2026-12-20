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
