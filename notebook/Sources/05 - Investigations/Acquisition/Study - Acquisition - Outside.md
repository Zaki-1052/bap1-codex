<!-- investigations/acquisition/outside.md -->
# An assay check in four shared mice and a comparison with normal cerebellum

**The same direction of the adult genotype contrast recurs in the laboratory's shallow WGBS data.** After matching normal control endpoints in the evoC study, the difference between normal-loss and normal-gain regions was +6.48 points by evoC. The same comparison was +6.69 and +5.81 in two WGBS pairs.

A separate study raises an important qualification. The two groups that we matched on adult control chemistry differ in another laboratory's whole cerebellum at seven weeks, then converge at 79 weeks. Similarity at the selected control endpoint need not extend to another age, dissection or measurement method.

[Overview](README.md) · [Chromatin and WGBS plot](figures/marks.pdf) · [Individual sample results and support](results/outside_splits.tsv.gz) · [All estimates and intervals](results/outside.tsv.gz) · [Methods](methods.md#external-data)

## How much of the result recurs with a different assay?

The pilot WGBS data are shallow, particularly in the second pair. I required both genotypes to have counts at each included CpG. One common position suffices for a tile. Only some windows are covered by this check. Effects are adult mutant minus control in percentage points. The number in parentheses is the range of eligible windows over available split assignments for that assay. Pilot estimates average two P12 selections. The corresponding adult reference uses the batch that contributed **neither pilot donor in that pair**. The evoC figures for the first six rows use all common evoC dyads, regardless of pilot coverage, and average four assignments.

| Window set | evoC | WGBS pair 1 | WGBS pair 2 |
|---|---:|---:|---:|
| Normal gain, clean flanks | −1.65 (80,315–84,860) | −1.63 (40,969–41,624) | −0.35 (12,134–12,280) |
| Normal loss, clean flanks | +8.09 (15,601–16,400) | +5.62 (7,814–7,826) | +10.35 (2,105–2,127) |
| Gain with both RING1B and H3K4me3 increases | −10.01 (3,158–3,295) | −10.95 (1,610–1,630) | −3.80 (489–491) |
| Gain with neither increase | −0.69 (58,692–62,213) | −0.59 (29,923–30,429) | +0.30 (8,891–8,994) |
| Gain with lower H3K27ac | +6.62 (7,114–7,250) | +5.38 (3,583–3,708) | +6.27 (1,043–1,078) |
| Loss with lower H3K27ac | +17.99 (2,952–3,075) | +17.54 (1,478–1,501) | +19.56 (404–415) |
| Matched normal gain | +1.38 (14,213–17,207) | +0.66 (6,913–7,736) | +3.61 (2,007–2,272) |
| Matched normal loss | +7.85 (7,849–8,517) | +7.34 (3,964–3,983) | +9.42 (1,088–1,123) |

[Matched control effects](results/calibrated.tsv) · [Chromatin thresholds](results/reach.tsv.gz) · [Chromosome intervals and raw pilot effects](results/outside.tsv.gz). The matched loss-minus-gain intervals are [4.69,8.69] and [−0.44,12.07] for WGBS. They condition on each measured pair. They do not quantify between-mouse variability. Requiring at least one covered site in a region with sparse WGBS can give very noisy estimates for single windows.

The original [early-only RING1B summits](../valleys/README.md) give −17.56 [−27.64,−7.47] at 73–74 covered sites in pair 1 and −21.66 [−49.85,+6.53] at only 17–19 sites in pair 2. At the corresponding below-cutoff RING1B sites the estimates are −8.19 and +0.32, respectively. A directional check is reasonable. Strong evidence for a difference between these already small groups would require better coverage.

The four male pilot animals have identifiers 3139 and 3391 in batch 1, and 3200 and 3201 in batch 2. All four contributed to adult evoC pools. [Animal crosswalk](../cohorts/README.md). The WGBS and evoC numbers reflect different assays and, in part, the same animals. Agreement cannot count as biological replication of the mutation in another cohort. WGBS also cannot confirm the separate 5mCG and 5hmCG estimates.

## What does another laboratory measure at the same CGs?

[He et al.](https://doi.org/10.1126/sciadv.aba0521) studied cerebellum from two male C57BL/6J mice at seven weeks and two at 79 weeks. Their [GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE140125) supplies WGBS and TAB measurements. I used the actual count files. The paper also describes joint estimates constrained to nonnegative fractions and a prediction method based on other assays. Neither enters this analysis.

At a minimum of five calls in every mouse-assay combination, 14,513,316 reciprocal CpG dyads also have all 16 evoC observations. For the group means below, I require at least one such position in each selected window, and compare all assays at exactly those positions. The lab and other study differ in tissue preparation, exact age, genotype, sequencing and chemistry. In particular, the two reference ages are far apart.

| Normal group defined in lab DNA | Lab adult control total | WGBS 7 weeks | WGBS 79 weeks | TAB 7 weeks | TAB 79 weeks |
|---|---:|---:|---:|---:|---:|
| Gain, 77,763–82,119 | 71.09 | 62.01 | 69.63 | 18.20 | 22.99 |
| Loss, 15,391–16,177 | 36.52 | 38.26 | 34.16 | 19.66 | 18.92 |
| Matched gain, 13,749–16,635 | 48.73 | 41.76 | 46.04 | 18.41 | 24.15 |
| Matched loss, 7,746–8,393 | 47.75 | 48.58 | 45.07 | 22.55 | 23.38 |

These are assay-specific percentages. WGBS measures bisulfite resistance and TAB gives an estimate of 5hmCG subject to incomplete conversion. Differences between WGBS and TAB need not give a valid single-site 5mCG value. The paper explicitly discusses the depth needed to distinguish small amounts of 5hmC from technical background. No significance calls are made for the external CpGs.

The two 7-week mice show 7.87 and 5.76 points more modified CG at matched loss than gain sites. At 79 weeks these differences are −1.33 and −0.61. The 7-week TAB differences are +4.60 and +3.70. At 79 weeks they are −0.91 and −0.63. Requiring five jointly covered CpGs per window also gives convergence in the older mice. Within the laboratory the adult mutant difference between these populations still exceeds the control difference by 6.42 points on the He-covered subset. That comparison within the lab is the robust part. We cannot put the lab cohorts on a quantitative age scale by interleaving them with the public animals.

### Remove the laboratory adult control from the selection entirely

Using the two 7-week WGBS controls as the adult reference, I asked which windows differed from laboratory P12 controls by at least 20 points. Each window must now retain at least five cross-study CpGs. This is a comparison of ages **and** tissues and technologies. It leaves all lab adult subjects, and the other half of P12, for assessment.

* In 30,413–31,093 apparent gain windows, the lab controls gain 36.85 points, and adult mutants differ from controls by −1.30 [−1.62,−0.97].
* In 14,486–14,546 apparent loss windows, controls lose 28.05 and the adult genotype effect is +7.00 [6.63,7.36].
* The difference is +8.29 [7.97,8.62]. See `definition=external_age` in [the table](results/outside.tsv.gz). The earlier genotype comparison also remains independent of the two screening P12 pools.

## An attempted reversal of the analysis

If the selected 7- to 79-week age patterns are strong enough, sites identified by the later age interval alone should predict the direction in the Bap1 experiment. I screened on one younger and one older external animal, and compared the other pair without using the same mice in both roles. With at least three reads per assay and animal and five jointly measured CpGs, 1,350,979 windows qualify. An apparent ≥10 point WGBS increase identifies 110,038–197,860 windows, with **+4.19 points** in the other pair and −0.88 in adult Bap1. An apparent ≥10 point decrease identifies 41,804–49,438 windows. Their mean in the other pair actually shifts by **+0.51**, with all four split means positive. The adult Bap1 difference is +1.64.

Larger cutoffs partly address this. Screening on a 20-point drop gives −2.53 in the other animals and +4.46 in Bap1 adults. Screening on a 30-point drop gives −6.11 and +6.44, with only 202–422 windows. The corresponding ≥20-point rise gives +6.81 and −2.13. A selected late-life extreme is a noisy estimate, especially when the number of regions screened is large. In windows that appeared to change in opposite directions in the lab and the external study, the apparent public direction often failed in the other animals. These comparisons do not distinguish strong, truly opposing trajectories reliably.

[All directions, cutoffs and public profiles](results/public_age.tsv.gz) · [Individual assignments](results/public_age_splits.tsv.gz) · [Prediction record](predictions.md#changes-beyond-young-adulthood). A shared directional tendency is informative at an aggregate level. There is no external cohort with Bap1 loss in this comparison.
