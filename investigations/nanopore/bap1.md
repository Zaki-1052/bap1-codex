<!-- investigations/nanopore/bap1.md -->
# The strand signature adds little to prediction of the local Bap1 response

**At sites of normal gain, the DNMT3A-favored strand often carries more modified CG in the external cerebellum. Within a window this predicts a slightly *smaller* deficit of modified CG in Bap1 mutants.** I had expected a larger deficit. The direction recurs in all four adult pool comparisons, but the improvement in held-out prediction is small. At sites of H3K27ac loss the result is weak.

Neither external reference mouse has a Bap1 perturbation. Here the measured orientation is an external predictor of the separate laboratory evoC response. The evoC outcome combines both strands. This analysis can't tell which strand changed in the mutants.

## The large effects are regional

I restricted the [laboratory 500 bp comparison](../acquisition/activation.md) to exactly the dyads meeting the nanopore support rules. Regional effects remain close to those in the original population. The early and adult controls below are measured outside the pools that selected the age direction. The two middle columns show separate animals at eight weeks, so the entries do not form a longitudinal series.

| Laboratory selection | Eligible tiles | P12 control T | 8-week nanopore T | 8-week nanopore H | Adult control T | Adult mutant minus control T | Adult M | Adult H | Adult share |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Stable | 648,654–674,164 | 78.27 | 79.15 | 9.07 | 80.36 | −0.09 | +0.49 | −0.58 | −0.70 |
| Normal gain | 74,416–78,359 | 39.89 | 63.84 | 16.85 | 70.56 | −1.74 | −0.56 | −1.18 | −0.96 |
| Gain, K4 and RING up | 3,062–3,195 | 26.75 | 52.57 | 15.76 | 60.99 | **−10.20** | −7.47 | −2.72 | +1.41 |
| Gain, neither up | 53,560–56,500 | 41.61 | 65.25 | 16.88 | 71.84 | −0.73 | +0.25 | −0.98 | −1.08 |
| Gain, Ac down | 6,749–6,866 | 37.81 | 63.84 | 22.41 | 69.85 | +6.67 | +8.57 | −1.91 | −6.08 |
| Gain, Ac up | 9,680–10,230 | 36.99 | 60.54 | 16.62 | 67.45 | −5.87 | −4.65 | −1.22 | +0.95 |
| Normal loss | 14,272–15,023 | 66.82 | 39.30 | 19.22 | 35.97 | +8.13 | +5.25 | +2.86 | −3.34 |
| Loss, Ac down | 2,778–2,895 | 64.52 | 36.56 | 17.13 | 33.96 | **+17.99** | +10.87 | +7.08 | −4.31 |
| Loss, Ac up | 2,115–2,265 | 71.04 | 46.15 | 22.56 | 42.11 | +1.02 | +1.63 | −0.61 | −2.67 |

Here T is total modification, M is 5mCG, H is 5hmCG and share is the ratio of the group means H/T. The four rightmost columns are all adult mutant minus control in percentage points. The other DNA columns are percentages. EvoC T includes a small untyped fraction. K4, RING and Ac refer to the H3K4me3, RING1B and H3K27ac fragment screens. The marker sets can overlap. They were selected on chromatin differences in the Bap1 program, so they are external to the nanopore data but share the genotype comparison with the evoC analysis. [Cohort details](../cohorts/README.md). [Group estimates with intervals and both external mice](results/levels.tsv) · [Counts, denominators and coverage](results/eligibility.tsv)

The [amount versus share distinction](amount.md) also matters for the laboratory comparisons. With both K4 and RING up in normal gain, H falls by 2.72 [2.42, 3.02] points while the H share rises by 1.41 [1.04, 1.78]. At Ac loss in normal loss, H rises by 7.08 [6.72, 7.43] points while its share falls by 4.31 [3.63, 4.99]. An H increase at the latter sites is compatible with a larger pool of modified DNA in which 5mCG contributes a disproportionate excess.

## What about differences between CpGs inside each window?

At one CpG I multiplied the difference in T between strands of the external cerebellum by the difference in DNMT3A preference between those strands. Positive values mean more modification on the preferred strand. I constructed a second score with TET preference and the opposite sign, so larger values mean less modification on the TET-favored side. One unit is a ten-point directional gap at an interstrand preference difference equal to the root mean square difference in the biochemical table. [Prediction before testing](phenotype_plan.md) · [Model details](methods.md#predicting-the-laboratory-response)

I tested both scores together with a separate intercept per tile. The primary model accounts for the reference scores, the screening controls' T and H at both ages, the external animals' mean T and H, nonlinear baseline terms and quality measures including directional differences in failed calls. The outcome uses independent control pools and their corresponding mutant comparisons within each assignment. I averaged across the two external mice to construct the predictors.

| Normal group | Adult genotype slope on DNMT3A score | Adult genotype slope on TET score | Added percentage of variance predicted by the two scores |
|---|---:|---:|---:|
| Gain | +0.316 [0.297, 0.334] | +0.051 [0.024, 0.077] | +0.160 |
| Gain, K4 and RING up | +0.496 [0.389, 0.604] | +0.048 [−0.065, 0.160] | +0.270 |
| Gain, neither up | +0.273 [0.247, 0.298] | +0.034 [0.007, 0.061] | +0.123 |
| Gain, Ac down | −0.010 [−0.093, 0.073] | +0.028 [−0.051, 0.107] | −0.015 |
| Gain, Ac up | +0.500 [0.396, 0.603] | +0.064 [−0.002, 0.132] | +0.361 |
| Loss | +0.030 [−0.038, 0.097] | +0.078 [0.017, 0.139] | −0.0004 |
| Loss, Ac down | +0.102 [−0.150, 0.353] | +0.053 [−0.104, 0.210] | −0.011 |

Slopes are percentage points of the *within-window* total genotype contrast per unit defined above. All intervals concern chromosomes with the observed pools held fixed. Negative changes in variance explained mean worse performance on held-out chromosomes. [All slope estimates](results/phenotype_effects.tsv.gz) · [Direct group contrasts](results/phenotype_differences.tsv.gz) · [Predictions](results/phenotype_predict.tsv.gz)

* With both K4 and RING up, the DNMT3A coefficient exceeds that with neither up by +0.224 [0.119, 0.329]. The coefficient at Ac loss versus Ac gain within normal gain differs by −0.510 [−0.657, −0.363]. The first group gave +0.409, +0.443, +0.590 and +0.544 in the female batch 1, female batch 2, male batch 1 and male batch 2 comparisons. [Individual pool results](results/response_adult_pools.tsv) · [All held screen assignments](results/phenotype_individual.tsv.gz)
* For normal control age changes, the DNMT3A score at normal gain predicts +1.04 points before controls beyond the tile and the other score. With chemistry and quality included it predicts only +0.11. In normal loss the TET score similarly goes from −0.70 to −0.17. Baseline chemistry already contains much of the information. [Age, genotype and interaction coefficients](results/response_key.tsv)
* The external measurements are reproducible enough to make the weak incremental prediction informative. After the main controls, the correlations of the DNMT3A scores between mice are 0.61 in gain and 0.59 in gain with K4 and RING up. The TET score correlations are 0.47 in loss and 0.45 in loss with Ac down. Both mice share the caller and the sequence inputs. [Residual correlations](results/phenotype_reliability.tsv.gz)

### Could absolute asymmetry, sequence or quality explain this?

The positive DNMT3A association at sites of normal gain persists with an intercept for every exact forward 8-mer as well as every tile. The slope is +0.290 overall and +0.521 where both K4 and RING rise. The full-sample calculation uses the same controls and reports variation across screens. [Exact sequence results](results/exact_words_effects.tsv.gz) · [Independent regression check](logs/validate_phenotype.log)

For the K4 and RING subset, using one external animal at a time gives +0.372 and +0.420. Controlling mean T and H from the other animal gives +0.288 and +0.336. A stricter subset restricted by depth, local CpGs, assay floor and confidence failures gives +0.625. The signed score using a displaced sequence gives +0.072 [−0.015, +0.159]. [Checks](results/phenotype_effects.tsv.gz)

After observing the unexpected sign, I [added controls](followup.md) for absolute asymmetry and for how strongly the two external mice agreed. The K4 and RING coefficient falls to +0.310 [0.166, 0.454]. With further adjustments for strand signals based on other published preferences it is +0.231 [0.049, 0.412]. These scores share the same measured strand gap, so individual coefficients are hard to attribute to a specific preference. [Alternative fits](results/additional_effects.tsv.gz)

### A direct pair comparison

I compared two groups of CpGs in the same tile with a strand difference of at least 1 SD in DNMT3A preference. In one group the favored side carried over 10 points more modification in the two-mouse mean, in the other it carried over 10 points less. The measured genotype deficit at normal gains with K4 and RING increases was 12.58 points in the first and 14.23 points in the second. The difference is +1.65 [0.74, 2.55] in 776–823 of the 3,062–3,195 tiles that remained after the primary filters.

Blocking on the same ten-point bin of mean nanopore T leaves only 287–314 such tiles. Here mean external T is 53.91% versus 53.98%. Laboratory adult control T still differs by 3.07 points, and the external *strand gap in failed-call frequency* differs by 11.62 points. The adult genotype difference of differences is +2.35 [1.02, 3.68]. These unadjusted pairs expose why residual differences and quality deserve attention even when one mean is well balanced. [Counts](results/response_pair_counts.tsv) · [Direct estimates](results/response_pairs.tsv.gz)

## How useful is the added information?

Where both K4 and RING rise, adding the two signed scores increases the proportion of within-tile adult genotype variance explained in chromosome-held-out prediction from 7.67% to 7.94%. The increment is +0.270 [0.141, 0.400] percentage points of variance. When the baseline already includes absolute strand differences, the increment falls to +0.058 [−0.014, +0.129]. With the other preferences included it is +0.020 [−0.042, +0.081]. [Increments](results/predictive_value.tsv) · [Expanded models](results/additional_predict.tsv.gz) · [Direct calculation from held-out residuals](logs/validate_response.log)

I would keep the [strong normal orientation result](strand.md) separate from the modest genotype prediction. The regional genotype effects survive selection of the nanopore-observable sites. The local preference scores explain little of those responses, especially after accounting for other aspects of the strand data. A smaller deficit at more polarized sites does not identify a route by which BAP1 could change methylation. The [separate WGBS investigation](../direction/predictions.md) addresses direct genotype measurements on opposite strands.
