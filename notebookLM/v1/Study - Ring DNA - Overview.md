# Study - Ring DNA - Overview

<!-- investigations/ring_dna/README.md -->
# Opposite DNA responses at sites that gain H2AK119ub and RING1B

**Most adult H2AK119ub gains accompany an increase in modified CG. A small, informative subset goes the other way.** In 401 bp windows at 15,567 H2AK119ub gain summits, mutant cerebellum has 3.09 percentage points more modified CG on average. At the 484 summits inside a RING1B gain, it has 2.14 points less. This subset contains 14.2% of all decreases greater than five points in both adult DNA batches, despite comprising only 3.1% of the summits.

A normal acetylation profile separates two responses within those 484. At the sites with an adult control H3K27ac peak, mutants gain modified CG. Elsewhere they tend to accumulate less with age. Those shifts nearly erase a normal difference of 13 percentage points between the site groups. Two external studies of granule-cell acetylation identify a similar pattern. The most informative adjustment compares sites with similar H2AK119ub increases, starting DNA and chromatin. A RING1B gain still predicts a **lower** local DNA response on average. We find little evidence that RING1B has opposite molecular functions in the two groups.

![The DNA difference, underlying distributions, and adjustment](figures/dual_gains.png)

[Vector figure](figures/dual_gains.pdf) · [Levels, distributions and direct tests](results/group_interaction.tsv.gz) · [Individual summits](results/group_summits.tsv.gz) · [Matching](results/paired_weights.tsv.gz) · [Plot code](figure.py) · [Methods and commands](methods.md) · [Independent criticism](../../reviews/ring_dna/assessment.md)

## Why compare RING1B to its product?

BAP1 removes ubiquitin from H2AK119. The lab's BAP1 manuscript reports only a subtle aggregate increase in RING1B at sites gaining H2AK119ub, with stronger examples such as the Hist1 cluster (Figure S2). The discussion proposes that noncanonical PRC1 acts transiently and may be hard to capture. It also considers a limiting pool of RING1B. Our [related chromatin analysis](../polycomb/ring.md) finds a strong enrichment of RING1B gains at a small set of active H2AK119ub gain sites newly called for H3K27me3.

The product and its writer can carry different information. The amount of ubiquitinated H2A reflects the balance of several processes, including its removal. Crosslinked RING1B CUT&RUN can detect bound material without identifying the PRC1 subtype or its enzymatic activity. Because some Polycomb proteins favor unmethylated CpGs, loss of DNA modification could itself promote RING1B binding. Neither a peak overlap nor the associated DNA response establishes causation.

The first clue came from the [spatial survey](../spatial/results/first_pass.tsv). The 756 RING1B gain summits lost 4.51 points of classified CG modification. Some [near Eomes](../cell_identity/README.md) show large losses precisely where controls gain modification between P12 and adulthood. Another nearby site goes in the opposite direction. I asked if this held at **the same sites** that gain the BAP1 substrate. The distinction by acetylation was developed after examining the DNA responses in several chromatin subsets. [History and predictions](predictions.md).

## What fraction of the effect is involved?

I used distinct autosomal peaks with a valid summit, excluding Cre and other blacklisted intervals, and required DNA measurements in each core and its flanks. I classified each H2AK119ub summit by the RING1B peak containing its central base. Each adult evoC group has four DNA pools, with three animals per pool. Each sequencing batch has one pool per sex and genotype. Each site gets equal weight after averaging all common CpGs in its window. Total includes unclassified modified CG calls. All effects are mutant minus control unless specified.

| RING1B at H2AK119ub gain summits | Summits | Mean change in total modified CG [95% pool interval] | More than 5 points down in both batches | More than 5 points up in both batches |
|---|---:|---:|---:|---:|
| Significant gain | 484 | −2.14 [−2.51,−1.76] | 122 | 50 |
| Significant loss | 97 | +7.53 [+6.40,+8.67] | 2 | 26 |
| Tested below cutoff | 4,419 | +2.54 [+2.22,+2.87] | 181 | 677 |
| No tested peak at summit | 10,567 | +3.52 [+3.16,+3.88] | 552 | 2,200 |
| All | 15,567 | +3.09 [+2.75,+3.44] | 857 | 2,953 |

[Means and library data](results/cross_lab.tsv.gz) · [Thresholds, signs and chromosome intervals](results/cross_frequency.tsv.gz). A five-point rule applied separately by batch is a way to count large repeatable estimates. It is not a calibrated test of individual loci. Cases failing the rule include changes that are small, opposite, noisy or batch-dependent. Peaks below the RING1B cutoff can also contain real changes.

The frequency of such decreases is **122/484 (25.2%)** at dual gains versus **735/15,083 (4.9%)** at all other eligible H2AK119ub gains. The ratio is 5.17 [4.42,6.05] using chromosome omissions. Among 15,562 corresponding [full peak intervals](../counts/README.md) with count models, significant decreases in modified CG occur at 145/483 versus 712/15,079, ratio 6.36 [5.45,7.42]. The first setting measures the 401 bp summit. The second uses depth-weighted regional counts, sex and batch covariates and the lab peak testing family in the autosomal edgeR reanalysis. **Both give 857 decreases, but only 410 overlap.** Among the overlapping 410, 91 (22.2%) are dual gains. This latter fraction is sensitive to both choices. [All definitions and denominators](results/contribution.tsv) · [Distributions](results/full_comparison.tsv).

The reverse starting point is equally useful. Among 756 RING1B gain summits, total modified CG decreases 4.52 points. At the 498 that fall inside an H2AK119ub gain it decreases 3.84 [−4.41,−3.28]. These are largely overlapping genomic events measured at different positions. Of the 484 dual gains selected from H2AK119ub, 464 contain each other's summit. A stronger average loss at RING1B does not by itself establish that the loss is centered on RING1B. [Paired comparison](#is-the-loss-focal).

## Why the mean conceals two directions

A control acetylation peak can be identified without using mutant acetylation. I use the laboratory's [adult Epi control consensus](results/peak_sources.tsv). I call a site “Ac peak” if its central base lies inside one of those H3K27ac intervals. The other sites can retain weaker or narrower activity. No assumption about enhancer function is necessary.

| H2AK119ub gain and RING1B gain | P12 control → mutant | Adult control → mutant | Adult change in 5mCG | Adult change in 5hmCG | Adult change in total [95% pool interval] |
|---|---:|---:|---:|---:|---:|
| Ac peak, n = 100 | 20.66 → 22.20 | 23.20 → 30.87 | +6.30 | +1.37 | +7.67 [+7.03,+8.31] |
| No Ac peak, n = 384 | 24.65 → 25.33 | 36.22 → 31.53 | −3.78 | −0.91 | −4.69 [−5.21,−4.17] |

Each age column gives the percentage of modified CG. The remaining columns give percentage points. The two effects have different developmental interpretations. In the first group control 5mCG declines from 16.58% to 12.77%, whereas mutant 5mCG rises from 17.67% to 19.08%. In the second group total modification **rises in both** age comparisons, by 11.58 points in controls and 6.21 in mutants. The lower adult mutant value there is consistent with incomplete acquisition. It does not require net loss from the P12 value.

* Modified CG increases by point estimate at 73/100 versus 119/384, ratio 2.36 [1.87,2.97]. It decreases at 25/100 and 260/384. The remaining 2 and 5 are zero to the stated tolerance. Increases greater than 5 points in each batch occur at 34/100 versus 16/384, ratio 8.16 [4.40,15.15]. The corresponding decreases occur at 4/100 versus 118/384. [All frequency comparisons](results/activity_risks.tsv.gz).
* The difference in means, Ac peak minus no Ac peak, is −3.99 points in P12 controls and −13.02 in adult controls. In mutants it changes from −3.12 to −0.66. The effect of genotype on this difference is +12.36 points [11.36,13.35] in adults. It is +11.49 points larger in adults than at P12 [10.49,12.49]. The estimates compare cohorts. They do not follow the same cells over time. The [sample record](../cohorts/README.md) documents age and processing differences.
* The adult difference of medians changes from −19.40 in controls to +0.38 in mutants. Within a control library, a summit from the Ac set has greater modification than a summit from the other set about 33.7% of the time, counting half a tie. This rises to 46.6% in mutants. The 25th percentile still differs by −5.72 points in mutants. **The means nearly coincide. The distributions retain differences.** [Distribution measures](results/group_interaction.tsv.gz).
* For the 4,419 H2AK119ub gains at tested RING1B peaks below cutoff, 2,946 have the control Ac peak and 1,473 do not. The activity gap is −13.04 points in adult controls and −8.51 in mutants. The narrowing is 4.53 points. Comparing the two narrowings **directly within every DNA library** gives +7.83 points [6.94,8.71] over pools and [4.21,11.44] over chromosomes. Even the two control groups' similar gaps arise from different absolute levels. The next section tests how much those differences matter.

The published data and these genotypes are distinct studies. Ranking the 484 by normal granule lineage H3K27ac in [Zhao et al.](https://doi.org/10.1038/s41556-026-02043-2), the top 97 at P20 have a mean adult Bap1 effect of +8.54 points compared with −4.81 in the other 387. The change in their separation is +13.35 [12.83,13.87]. The corresponding contrast from the [Laas et al. preprint](https://doi.org/10.64898/2026.05.05.722847) P21 ChIP relative to input is +7.36 [6.06,8.66], versus +1.22 [−0.32,+2.75] with input alone. Scores using the **ratio** of normal late to early activity do not reproduce this ordering (−0.43 for Zhao, −1.27 for Laas). Activity level distinguishes DNA outcomes here more reliably than an age ratio. [External tests](results/normal_effects.tsv.gz) · [Overlap with the lab groups](results/normal_overlap.tsv). The Bap1 DNA outcomes reuse the same cohort throughout.

## What remains at comparable sites?

A large raw difference can help identify loci even when several measured variables predict it. I asked two different questions.

First, if we concentrate on the part of the 484 with comparable DNA levels and degrees of H2AK119ub gain, how different are the two activities? Balancing on [control DNA](results/paired_weights.tsv.gz) from disjoint pools reduces the 12.36-point difference to 8.68 [3.55,13.81]. Balancing on H2AK119ub and genomic context instead gives 9.39 [6.35,12.43]. Together with other control chromatin, the effect drops to **1.12 [−6.03,8.26]**. Very few sites then resemble the other group, with effective sample sizes of 22–25 and 29. Matching on the simultaneous responses as well leaves inadequate overlap. The evidence for a separate role of activity under otherwise comparable conditions is weak.

Second, can we compare RING1B gains with other **tested** RING1B peaks within acetylation groups? This question has much better support. I held the magnitude of H2AK119ub and its change similar, along with genomic position and sequence features, earlier and control chromatin, and the DNA state at both ages. I used control DNA from one adult batch to construct weights and measured change in the other, then swapped. I also repeated every fit after leaving out a chromosome. The estimates combine the two directions of comparison. They do not treat the repeated assignments as independent samples.

| Difference in adult response, RING1B gain minus below cutoff | Before matching | H2AK119ub, control chromatin and DNA | Also include simultaneous chromatin changes |
|---|---:|---:|---:|
| All, accounting for control Ac group in both adjusted fits | −4.68 | −2.84 [−4.04,−1.63] | −2.32 [−3.90,−0.74] |
| Ac peak | +3.61 | −1.22 | −2.52 |
| No Ac peak | −4.21 | −2.56 | −1.69 |
| Difference between Ac groups | +7.83 | +1.34 [−2.31,+4.99] | −0.83 [−4.60,+2.95] |

[Full estimates and intervals](results/paired_weights.tsv.gz) · [Support](results/weights_support.tsv) · [Balance](results/weights_balance.tsv.gz) · [Chromosome refits](results/refit_chromosomes.tsv.gz). Each row uses its own overlap distribution. The overall coefficient need not equal an average of the separate estimates. Nominal 95% chromosome intervals apply to the weighted difference **conditional on these libraries**. In the last column I also balance changes in acetylation, accessibility, H3K27me3 and H3K36me2, which could lie on the same pathway. This is a description of shared variation.

The apparent positive association of RING1B gain with modification **within the Ac group** goes away on balancing H2AK119ub and context. This analysis does not exclude a positive effect there. The chromosome intervals for this smaller subgroup are wide. In the larger group without the control Ac peak, a negative association is much more consistent. On the combined panel the negative difference is reproducible in both DNA batches. These data support using RING1B to identify heterogeneity and give less reason to propose a context-dependent change in its catalytic role.

## Is the loss focal?

There are 138 reciprocal gain pairs with summit bases separated by at least 401 bp, so the two 401 bp windows share no dyads. The mean effect is −5.45 points at the RING1B center and −1.81 at the H2AK119ub center. At **the same loci**, the difference is −3.64 [−4.74,−2.54] over DNA pools and [−6.06,−1.22] over chromosomes. With raw evidence for repeated RING1B gain in 73 of these pairs the difference is −5.62. The predicted localization is present in the means.

However, at the 1,122 separated pairs with H2AK119ub gain and RING1B below cutoff, the difference is also negative (−2.03). The **additional** RING1B-centered deficit of −1.61 has a pool interval of [−2.86,−0.35] but a chromosome interval of [−4.05,+0.84]. RING1B locations already differ from H2AK119ub locations by 18 and 24 points in the respective sets of adult controls. This strong positional asymmetry makes it difficult to infer two distinct biochemical processes from the offset alone. [All reciprocal positions](results/reciprocal_peaks.tsv.gz) · [Location effects](results/paired_effects.tsv.gz) · [Other marks](results/paired_profiles.tsv.gz).

## How much of the pattern can be checked independently?

**Reconstruction.** A separate [peak and count implementation](../../reviews/ring_dna/direct.py) rebuilt all 4,903 contributing H2AK119ub summits, RING1B labels, activity groups and sixteen-library site means from raw interval rows and the original indexed count exports. The genotype effect on the difference between gaps is 7.63 using read-weighted fractions versus 7.83 with equal CpGs. Control batch and sex differences are each below one point. [Checks and alternatives](../../reviews/ring_dna/effects.tsv) · [Assignment tests](../../reviews/ring_dna/diagnostics.tsv).

**Independent assay processing.** The original three RING1B libraries per genotype and an earlier pair have raw paired fragments. Requiring every primary mutant to exceed every primary control and the direction to recur in the earlier pair, both before and after collapsing duplicates at high mapping quality, retains 211 of the 484 sites. The difference narrows 11.02 points [3.91,18.14] over chromosomes. Only 38 of these are in the Ac group. This check does not remove the original selection. The narrower restriction to peaks with positive H2AK119ub shifts in both numbered library groups retains 36 versus 157. [Stratification](results/activity_contrasts.tsv.gz) · [Fragment counts](results/ring_fragments.tsv) · [Reference mask](../masking/plan.md).

**A second DNA chemistry.** In the [shallow WGBS pilot](results/pilot_bs.tsv), identical CpG positions in each of four control–mutant pairings give a gap change of +13.6 to +15.4 points at joint gains. All pairings agree on the two directions of change. The pooled comparison covers just 64 and 255 summits. At control Ac peaks in the RING1B-below-cutoff group, using control 3139 instead of 3200 reverses the WGBS sign. The difference of the two group contrasts is +12.67 with a wide chromosome interval [−0.75,+26.08]. The four mice overlap the [adult DNA pools](../cohorts/README.md). This is useful evidence about the direction at the joint gains with limited power to evaluate the full interaction.

**Normal cell populations.** In 96 granule nuclei from [Liu et al.](https://doi.org/10.1038/s41586-023-06805-y), the group difference is −10.63 points. On those very same positions it is −13.02 in adult Bap1-study controls and −0.69 in mutants, at 100 and 383 summits. When all six major reference classes are required, 89 and 343 sites remain. The two measured genotype effects are +6.41 and −5.13. Even allowing arbitrary starting proportions, a mixture of these six mature classes would require a change of at least 76% of the contributing mixture to reproduce both point estimates, or 66% to match the two marginal intervals. This constraint assumes transfer of exact reference profiles, including sparse measurements. Restricting to all twelve reference classes leaves **5 and 28** summits. The estimate there is too fragile to exclude other accounts. The model omits immature or altered states. [Observed profiles](results/mature_effects.tsv.gz) · [Mixture bounds](results/mature_mixture_bounds.tsv) · [Reference study design](../composition/README.md).

No independent Bap1 perturbation cohort contributed. The most promising mechanistic questions concern whether loss reflects reduced normal DNA acquisition, and whether lower methylation favors retention of RING1B. [Developmental boundaries](../valleys/predictions.md) and [the cortical comparison](predictions.md) are testing the predictions. See also the [review and response](../../reviews/ring_dna/assessment.md).

[The continuous comparison](continuous.md) changes the interpretation of the group differences. Across all tested RING1B summits, larger H2AK119ub changes and smaller RING1B changes predict higher CG responses when accounting for baseline and their joint variation. When the other contemporaneous chromatin, RNA and contact changes enter the nonlinear model the two additional predictors together add almost nothing to average out-of-sample accuracy. The [developmental comparison](../valleys/README.md) distinguishes a localized failure to acquire modified CG and examines independent cortical methylation measurements. The new [raw histone measurements](../valleys/chromatin.md) identify an additional H3K4me3 and accessibility increase at these positions.
