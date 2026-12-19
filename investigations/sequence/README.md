
<!-- investigations/sequence/README.md -->
# Nearby CpGs respond differently to Bap1 loss

**Where H3K27ac decreases, the DNA excess in Bap1 mutants favors sequence contexts that DNMT3A methylates more efficiently in vitro.** The distinction looks very different if we simply plot the amount gained. A CpG already modified in most cells has little room to gain. The levels in controls at both ages help separate this limitation from the underlying association.

The sequence effect is small. It can constrain models for *which CpGs* change. It explains little of the large regional phenotype. In particular, using H2AK119ub gain to select sites recovers substantially less of the sequence pattern than selecting sites of lost acetylation or accessibility. Whether those marks have separate contributions is an open question. None of the sequence comparisons measures recruitment or flux.

[Order of predictions](predictions.md) · [Measurements and statistical approach](methods.md) · [Run procedures](reproduce.md) · [An important problem in one external study](em_check.md)

## Why compare sequences within 500 bp?

Neighboring CpGs within one region share much of their chromatin environment. The flanking bases differ. We can therefore ask whether a biochemical measurement made in another lab predicts a difference in genotype response **within** an element. That is a different question from whether DNA modification changes more at one type of regulatory element than at another. The data here cover 11,838,557 CpGs in 1,486,012 nonoverlapping autosomal windows outside the primary artifact and gap intervals, with at least five dyads measured in every DNA pool. The windows are fixed units, and need not sample one nucleosome or regulatory element. A fourth of a kilobase can span more than one regulatory state.

The individual enzyme scores come from [Gao et al.](https://doi.org/10.1038/s41467-020-17109-4) and [Adam et al.](https://doi.org/10.1038/s42003-022-03033-4). I used substrate measurements from the published tables, with explicit checks of their numerical limitations. The main result below uses the DNMT3A activity score for three flanking bases on each side. An effect is in percentage points of all modified CG per one reference standard deviation of the score. The control age groups and independently measured genotypes are as in [the developmental comparison](../acquisition/README.md). Region sets with rising or falling normal modification use a 20 point threshold. Comparisons explicitly conditioning on normal direction use additional 4 kb neighborhood exclusions and the [read-based histone screens](../acquisition/activation.md).

## What happened to the original reversal?

When acetylation falls in mutants, the DNA phenotype looks qualitatively different depending on the normal direction of development. The adult mutant excess of modified CG is +17.99 points in regions of normal loss, +6.61 in regions of normal gain. The within-window slopes on the DNMT3A score even have **opposite signs**. Here is how that contrast changed.

| Analysis of the adult genotype difference | Normally losing CG modification, lower H3K27ac | Normally gaining, lower H3K27ac |
|---|---:|---:|
| All eligible sites, no control DNA adjustment | +0.95 | −0.29 |
| Retain only windows allowing a two-age match | +0.86 | −0.17 |
| Also retain only the dyads in matched bins | +0.57 | +0.34 |
| Also give equal weight to each occupied matched bin | +0.67 | +0.22 |
| Compare within each window and joint bin of control levels | +0.56 | +0.53 |
| Separate estimator with crossed pools and quadratic control terms | +0.82 [0.63, 1.00] | +0.91 [0.82, 1.00] |
| Same, requiring ≥8 calls per held-out library | +0.83 [0.60, 1.05] | +0.78 [0.68, 0.88] |

The first comparison has 2,952–3,075 windows in the left column and 7,114–7,250 on the right. Minimum support after binning is 1,899 and 4,580. A large part of the shift comes from selection. The alternative estimator uses at least 2,948 and 7,094 windows. The initial raw gap of +1.24 [0.95, 1.53] changes to **−0.09 [−0.32, +0.13]** after quadratic adjustment, or +0.04 [−0.18,+0.27] at the higher depth. All brackets here quantify genomic uncertainty by chromosome omission. Batch, sex and pool measurements have separate limitations. The quadratic comparison is a sensitivity analysis chosen after seeing the reversal. Linear adjustment leaves a larger difference (+0.26 [0.06,0.46]). A less identifiable model including all quadratic and interaction terms for 5hmCG sometimes fails. The result supports similar directions after controlling for chemistry. Precise equality is not established.

[First results by pool](results/lab_effects.tsv.gz) · [Paired group contrasts](results/lab_contrasts.tsv.gz) · [Selection steps](results/selection_effects.tsv.gz) · [All matching schemes](results/match_effects.tsv.gz) · [Crossed-pool results](results/cross_effects_3.tsv.gz) · [Direct differences](results/cross_differences_3.tsv.gz) · [High depth](results/cross_effects_8.tsv.gz) · [Higher-depth differences](results/cross_differences_8.tsv.gz).

**Is the effect specific to losing activity?** With the same quadratic estimator, the slope is +0.71 at all H3K27ac loss peak overlaps versus −0.15 at gains. With lower versus higher ATAC it is +1.02 versus −0.16. The direct ATAC difference is +1.18 [1.01,1.36]. For H2AK119ub gain versus tested peaks below cutoff the corresponding difference is just +0.06 [0.02,0.10]. The comparisons use different, partly overlapping genomic populations. They need a joint test. In the normally gaining regions where both H3K4me3 and RING1B increase the adjusted slope is −0.08 [−0.25,+0.09]. It is lower than the slope where neither rises by −0.46 [−0.62,−0.30]. A negative association in the first group by itself is less certain.

Even with a reproducible average slope, the **additional predictive information is small**. In held-out chromosomes, adding the six sequence predictors to the two-age quadratic model reduces the cross-pool residual product by 0.66 out of an original 110.94 squared percentage points in the normal-loss group with lower H3K27ac, and 0.73 out of 52.52 in normal gain. Control DNA terms alone reduce the original values to 47.46 and 35.28. These results refer to *variation among sites around their own 500 bp means*. They do not estimate the fraction of Bap1 effects caused by DNMT3A. [Prediction table](results/cross_prediction_3.tsv) · [Unstable fits](results/cross_fit_3.tsv).

## A separate test of saturation

If the genotype effect were the same multiplier on the odds of CG modification at every position in a window, the high- and low-scoring sequences would satisfy an exact [cross-product identity](methods.md). A positive value here favors a larger multiplier at high-scoring sites. We compare sites at least half a reference SD above and below the score mean, and count each eligible window once. Disjoint pools contribute the two terms.

| Windows with both score groups | Eligible windows | Log₂ ratio of opposing products [chromosome interval] |
|---|---:|---:|
| Lower H3K27ac in normal loss | 2,471–2,553 | +0.190 [0.149,0.230] |
| Lower H3K27ac in normal gain | 5,844–5,992 | +0.061 [0.030,0.091] |
| Higher H3K4me3 and RING1B in normal gain | 2,748–2,882 | −0.086 [−0.123,−0.049] |
| Lower ATAC, no age selection | 3,401 | +0.189 [0.130,0.247] |
| Higher ATAC, no age selection | 9,723 | −0.092 [−0.116,−0.068] |
| H2AK119ub gains, no age selection | 44,287 | +0.010 [−0.001,0.021] |
| H2AK119ub below cutoff, no age selection | 72,238 | +0.036 [0.027,0.046] |

At lower H3K27ac the corresponding signal after shifting the flanks by 21 bases is −0.003 and −0.020. Filtering at five calls in all libraries gives +0.204 and +0.031, and moving the score threshold to one SD gives +0.243 and +0.066. This challenges a single local odds multiplier in these samples. The ratio weights the locations by their opportunity to contribute products. It is not a mean individual-site odds ratio. [All products](results/pairs_main.tsv.gz) · [Full split estimates and counts](results/pairs_main_by_split.tsv.gz) · [Depth](results/pairs_depth5.tsv.gz) · [Stronger preferences](results/pairs_strong.tsv.gz).

### Positive control in an independent genetic experiment

In [Li et al.](https://doi.org/10.7554/eLife.66909), loss of Dnmt3a in cortical excitatory neurons at P39 produces a more negative modified CG difference at DNMT3A-favored sites. Across 1,468,622 windows, the slope is −0.87 for the P39 effect (mean effect −13.38 points), versus −0.08 at birth (mean −0.21). These same CpGs were covered at both ages in all twelve libraries. In independent control and knockout libraries held out of a screen for a ≥20-point loss, the P39 slopes range from −1.98 to −1.87. The odds diagnostic at P39 is −0.176 and −0.184 over the coordinates of the two Bap1 acetylation-loss groups above. The cohorts, brain region and genetic perturbation differ. This supports sensitivity to the perturbation. **It is not specific to DNMT3A.** The response in that study also has a substantial slope on the TET M-substrate score. Sequence alone does not isolate one protein.

A second external dataset is much harder to interpret. The [Gu comparison and technical investigation](em_check.md) include an apparent problem in the sorted-neuron libraries. Cortex and sorted nuclei agree in direction on many genotype differences. I would set aside attempts to interpret absolute levels or sequence signatures from the sorted series without the controls below. [Public estimates](results/published_effects.tsv.gz) · [Library-level evidence](results/published_observed.tsv.gz) · [Paired tests](results/pairs_external.tsv.gz) · [Within-study comparisons](results/tissue_effects.tsv.gz).

## What does a preferred TET substrate look like in controls?

**Its 5hmCG abundance can be higher or lower.** In regions that normally lose ≥20 points of total CG modification, the TET M-substrate score has an adult control 5hmCG slope of −3.62 points. In regions selected for a normal change of at most five points it is +1.29. These signs and their ordering recur in whole cerebellum in a separate [7-week and 79-week study](../acquisition/outside.md), with −2.94 vs +0.86 at seven weeks and −3.69 vs +1.14 at 79 weeks. The same reference genome and region definitions enter both studies. The latter measurement of 5hmCG uses TAB-seq, which also involves an enzymatic step.

At normal-loss sites, a direct high-versus-low sequence comparison in the same windows gives −8.18 points of 5hmCG, alongside −15.70 points in the total. The high-score sites have less modified substrate left. The **share** in the two groups differs by just +0.18 points [−0.20,+0.56] for the ratio of means, while an opportunity-weighted comparison puts the H-to-M ratio modestly higher. With another score the share difference becomes negative. These differences of scale qualify any simple interpretation of the hydroxymethylation level. The [separate nanopore analysis](../nanopore/README.md) now confirms the difference in direction between amount and share in a normal cerebellar cohort.

The data favor an association between the observed DNA phenotype, substrate preferences and activity loss. They still allow changing access to either class of enzyme, altered transcription, cell composition, changes in normal timing, or features of the underlying sequence other than the measured enzyme preference. The group-specific observations deserve independent criticism and tests after matching local chromatin. They do not establish new deposition at an individual previously unmodified genomic base.
