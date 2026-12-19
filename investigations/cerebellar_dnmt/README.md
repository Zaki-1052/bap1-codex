<!-- investigations/cerebellar_dnmt/README.md -->
# Cerebellar Dnmt3a deletion affects both classes of normally gaining DNA

**Total modified CG was 34.60 percentage points lower in the deletion libraries at regions that normally gain modification, compared with 3.72 points lower in stable regions.** The large deficit occurs in both sets of chromatin locations where Bap1 mutants respond in opposite directions. A simple reduction of DNMT3A activity across both classes would miss the extra acquisition seen in the [Bap1 acetylation-loss group](../acquisition/activation.md).

The strand carrying a higher biochemical DNMT3A score also loses more of its advantage at normal gains than at stable regions. This second comparison has much less precision. A large fall in the total amount of modification can itself narrow the difference between strands. These are observations in whole cerebellum from **two floxed control and two Nestin-Cre deletion libraries**, all at 10–11 weeks. All intervals here measure genomic uncertainty with these libraries held fixed.

[Original predictions](../direction/predictions.md#another-writer-perturbation-in-cerebellum) · [Analysis choices](plan.md) · [Ledger summary](record.md) · [Methods, input and rerun guide](methods.md) · [Coverage](results/support.tsv.gz) · [All estimates](results/effects.tsv.gz) · [Matched comparisons](results/balanced_effects.tsv.gz) · [Independent checks](results/replication.tsv)

![Four individual cerebellar libraries and estimated changes in the strand slope](figures/gabel.png)

[Vector figure](figures/gabel.pdf) · [Plotted estimates](results/figure.tsv) · [Figure script](figure.py). In B, the normal T and mean shift check uses the external reference and centers each library on its own average departure. The +21 bp score uses the same correction.

## How large is the deficit?

Each cell in the four library columns gives percent protected C by bisulfite sequencing, which combines 5mCG and 5hmCG. The last column gives the deletion minus control difference in percentage points and a 95% chromosome jackknife interval. Each measured CpG gets equal weight after averaging the available strands. Results average four overlapping screens using separate choices of laboratory control groups.

| Normal laboratory trajectory | Flox 1 | Flox 2 | Deletion 1 | Deletion 2 | Difference [genomic interval] |
|---|---:|---:|---:|---:|---:|
| All eligible windows | 68.21 | 67.18 | 59.52 | 60.17 | −7.85 [−8.35, −7.35] |
| Stable | 69.23 | 68.28 | 64.63 | 65.44 | −3.72 [−4.10, −3.34] |
| Loss | 36.70 | 36.14 | 33.50 | 33.05 | −3.14 [−4.45, −1.83] |
| Gain | 58.83 | 56.94 | 23.03 | 23.53 | −34.60 [−35.33, −33.87] |
| Gain, KR | 47.87 | 42.47 | 10.76 | 14.26 | −32.66 [−36.72, −28.60] |
| Gain, Aclow | 58.33 | 58.85 | 20.51 | 22.20 | −37.23 [−39.62, −34.85] |
| Gain, none of the three criteria | 60.96 | 58.98 | 25.47 | 25.64 | −34.42 [−35.22, −33.62] |
| Loss, Aclow | 36.85 | 32.82 | 27.77 | 29.31 | −6.30 [−10.54, −2.06] |

Gain and loss mean ≥20 points in the indicated direction from P12 to adult in **other animals**. Stable means an absolute change ≤5. KR requires higher H3K4me3 and higher RING1B in the adult Bap1 comparisons. Aclow requires lower H3K27ac. The two labels exclude their intersection. The “none” row excludes even an isolated K or R increase. Weak and missing chromatin signals can fall outside all criteria. These groups do not partition the genome. No Dnmt3a chromatin measurements enter these labels.

The first screen illustrates the coverage problem. Counts refer to different units in the two tables. The four rightmost counts below are measured CpGs per library, before requiring both strands. The first two counts come from the fixed DNA grid, with the wider artifact exclusion in each age group.

| Screen 11 | Eligible 500 bp windows | CpGs with identical reciprocal 8-mer | Flox 1 | Flox 2 | Deletion 1 | Deletion 2 |
|---|---:|---:|---:|---:|---:|---:|
| All | 1,486,012 | 11,827,266 | 521,775 | 523,568 | 428,469 | 504,334 |
| Stable | 877,403 | 7,315,208 | 316,830 | 319,313 | 260,710 | 306,895 |
| Loss | 16,318 | 127,772 | 6,531 | 6,355 | 5,376 | 6,205 |
| Gain | 83,834 | 657,921 | 31,490 | 32,399 | 26,528 | 32,063 |
| Gain, KR | 3,138 | 31,318 | 1,434 | 1,555 | 1,357 | 1,543 |
| Gain, Aclow | 7,037 | 53,873 | 2,464 | 2,690 | 2,065 | 2,636 |
| Gain, none | 55,818 | 423,763 | 20,155 | 20,812 | 16,954 | 20,533 |
| Loss, Aclow | 3,017 | 23,333 | 1,119 | 1,106 | 1,120 | 1,196 |

[Eligible positions](results/eligible.tsv) · [Counts including calls, strands and windows](results/support.tsv.gz) · [Screen-specific results](results/splits.tsv.gz). Only 10,369–12,759 of 83,834 gain windows are touched per library. The estimates cannot establish how many individual windows respond.

**Regional specificity.** The gain deficit exceeds that at stable windows by 30.88 points [30.01, 31.76], and that at loss windows by 31.46 [29.82, 33.10]. Balancing the four libraries and both groups on local flank GC count and ten-point bins of independent seven-week normal CpG modification gives a gain versus stable difference of −29.28 [−30.13, −28.43]. KR and Aclow versus stable give −27.53 and −31.18 after the same procedure. The direct KR minus Aclow difference is +4.57 [−0.87, 10.02] before balancing, −1.09 [−5.14, 2.97] after. Their ranking is uncertain. [Matching counts and effective sizes](results/balanced_support.tsv)

**Unequal recovery.** Giving each measured gain window equal weight gives −33.99. Restricting each control–deletion comparison to the same windows gives −34.41 [−36.31, −32.51], with 1,595–2,060 shared windows per comparison and screen. Requiring the same physical CpG strand gives −36.06 [−38.57, −33.56], with 626–968 dyads. These four comparisons reuse libraries. For KR and Aclow the common-window estimates are −33.54 [−40.48, −26.60] and −35.51 [−39.28, −31.73]. In independent seven-week normal WGBS sampled at the precise strands recovered in each library, the apparent gain contrast is −0.10 [−0.66, 0.47]. In stable windows that diagnostic is −0.78 [−1.17, −0.40]. Recovery contributes to some estimates.

## Does the higher-scoring strand lose more?

The [frozen scores](results/scores.tsv.gz) describe in vitro enzymatic preferences. A is the forward minus reverse-complement DNMT3A score, in units of one single-strand reference SD. The main estimate fits forward minus reverse protected C at the **same CpG** against A with DNMT3B, TET, DNMT1 and two displaced sequence predictors. A positive coefficient means extra modification on the higher-scoring strand.

| Gain windows | Paired CpGs across screens | Paired A [genomic interval] | More widely sampled A, centered on the independent normal reference and library shift |
|---|---:|---:|---:|
| Flox 1 | 317–357 | +3.47 [−2.59, 9.52] | +4.53 |
| Flox 2 | 397–439 | +7.02 [1.96, 12.08] | +5.22 |
| Deletion 1 | 247–277 | +0.68 [−2.12, 3.47] | +0.84 |
| Deletion 2 | 371–390 | −1.20 [−3.69, 1.29] | +0.00 |
| Deletion minus control | | −5.51 [−9.61, −1.40] | −4.45 [−5.07, −3.83] |
| Separate eight-week normal cerebella, combined | 162,985–170,900 | +5.12 [4.89, 5.35] | |

In stable windows the direct paired shift is +0.47 [−0.56, 1.51]. The direct gain minus stable interaction is −5.98 [−9.99, −1.96]. Restricting gain to exactly one call per strand gives −5.04 [−9.55, −0.54]. The paired interval is wide enough that a change the size of the [Bap1 pilot estimate](../direction/README.md#the-bap1-pilot) would be hard to resolve. Neither two strands within a library nor two strands observed in the same cell would establish the state of an individual DNA duplex.

**Strand placement matters under a large overall deficit.** The more widely sampled column uses 22,759–28,864 dyads per library and screen with independent seven-week WGBS coverage on both strands in both mice. Signing a singleton relative to the normal dyad average alone gives a shift of −3.55. A control score 21 bp away gives +0.87 [0.37, 1.36]. Unequal strand recovery can turn a library-wide deficit into an apparent strand effect. Removing the contribution from a constant group-wide shift before signing yields −4.45 for A and +0.06 [−0.40, 0.52] for the displaced score. Repeating on the identical strands measured in one control and one deletion library gives −2.29 [−6.04, 1.45] before centering and −5.15 [−7.64, −2.66] after. In that comparison both libraries measure the same strand, but which strand they share is still sequence-dependent.

Replacing the sparse signal with the exact normal strand placements gives +0.008 [−0.26, 0.28] for A. Using the other normal cerebellar series at eight weeks as the reference instead of the seven-week data gives −3.82 [−5.15, −2.49] after centering. Exact 8-mer matching across both orientations and all four libraries gives −4.45 [−5.40, −3.51], with −0.02 for the same measured sides in the independent reference. Matched mass is 13,250–14,166 strand observations per library and screen from 1,495–1,523 reverse-complement pairs. These secondary comparisons can still conflate site differences with strand differences.

**Aligned and opposed preferences.** When both biochemical scores favor the same side, the paired gain gap is +10.08 in controls and −2.54 in deletions. The change is −12.62 [−25.35, 0.12] points from just 47–99 dyads per library and screen. At opposing scores only 22–37 such dyads remain. The matched, independently centered strand observations give changes of −7.32 [−10.71, −3.93] at aligned and −10.86 [−15.00, −6.71] at opposed preferences. In the independent eight-week tissue the directly paired aligned gap is +7.17 in gain and −1.82 in loss, compared with +11.23 and +4.86 at opposed scores.

**Chromatin subgroups.** There are only 14–21 KR and 16–34 Aclow paired gain dyads per library in screen 11. The secondary A estimates after correcting both the average shift and the reference placement are −2.02 [−5.45, 1.42] at KR and −1.97 [−3.96, 0.02] at Aclow. Their difference is −0.05 [−4.09, 3.99]. The total deficits are clear. How much strand separation each subgroup loses remains uncertain.

## Could the published read filter explain the shift?

The deletion study excluded reads with three consecutive modified CH sites. This matters because the perturbation affects CH modification itself. In a [new alignment of the same four public paired-read runs](filter.md), adding this screen changed the estimated gain deficit by −0.07 points [−0.17, 0.04] and the secondary A contrast by −0.12 [−0.27, 0.03]. Both shifts were already present without that screen. A deliberately extreme exclusion of any modified CH reduced the total deficit by 7.24 points. The stringent placement criteria recovered 24.5–29.2% of eligible GEO strand positions. The result constrains this source of bias in a subset. It does not recover any material lost before public deposition.

## A limit on the strand interpretation

When each side supplies one call, fewer discordant observations leave fewer opportunities for a gap. The frequency of discordance in gain falls from 35.39% to 21.37% [difference −14.02 points, −20.44 to −7.60]. Screen 11 supplies 112/345 and 158/428 discordant pairs in controls, 51/254 and 93/384 in deletions. Among these, the increase per A SD in log₂ odds that the **plus** side alone is protected goes from +0.389 to +0.011. The contrast is −0.378 [−0.875, 0.120]. This [additional diagnostic](results/allocation.tsv) is compatible with a change in allocation and also with no change. The sparse data cannot distinguish a change in relative strand odds from narrowing through a change in the total alone. [Counts by screen](results/allocation_counts.tsv)

The deletion affects neural lineages broadly. Whole-cerebellum composition, strain and technical selection can all contribute. These results show where the response to Dnmt3a deletion is large and how strongly it projects on a measured in vitro preference. They do not identify the mechanism of Bap1 antagonism, prove altered enzyme activity in Bap1 mutants, isolate 5mCG from 5hmCG, or provide a developmental time course of deletion effects.
