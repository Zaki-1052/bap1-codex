# Study - Acquisition - Overview

<!-- investigations/acquisition/README.md -->
# How a region got to its adult DNA state predicts what happens after Bap1 loss

**Two groups of genomic regions converge on about 48.5% modified CG in adult controls. They separate in the mutants.** Where control DNA normally loses modification, mutants have 7.85 percentage points more than controls in adulthood. Where controls normally gain modification to reach the same level, mutants have 1.38 points more. The two groups have similar adult control 5hmCG. It rises in one and falls in the other after Bap1 loss.

This is a matched comparison of genomic locations within enriched mouse cerebellum. It gives an empirical answer to a question about **history versus endpoint**. Knowing the two measured forms of adult control DNA modification does not suffice to explain the local response. There is still room for differences in cell composition, changing gene regulation, sample processing, and the timing or balance of enzymatic reactions.

![Matched normal DNA and individual pool effects](figures/age_response.png)

[Vector figure](figures/age_response.pdf) · [Individual pools](results/age_figure_pools.tsv) · [Effects](results/age_figure_effects.tsv) · [All matched results](results/calibrated.tsv) · [Calculation checked from the original input files](../../reviews/acquisition/assessment.md)

Read this together with [how independent developmental evidence narrows the contrast](broader_match.md), [which chromatin changes mark the largest responses](activation.md), [independent assays and ages](outside.md), [the two-step chemistry test](../kinetics/README.md) and [what first led us here](../valleys/README.md). [Methods and reproduction](methods.md) · [Order of predictions and analyses](predictions.md) · [All selected window locations](results/windows.parquet).

## What the matched comparison measures

The normal age change is adult minus P12. I first asked which 500 bp windows gain or lose at least 20 percentage points of total modified CG. The totals include 5mCG, 5hmCG and calls classified as modified with uncertain type. Each estimate uses the same CpGs across the 16 measurements. Half the control pools at each age define the groups. The other half, and the corresponding mutants, give the primary effects. I repeated the analysis with the control halves swapped. Sex is balanced within these halves. Each half in adults corresponds to a different experimental batch. These are cross-sectional age contrasts. Adult ages vary across the experiment and may extend to 129–163 days in the second DNA batch. [Evidence on ages and pools](../cohorts/README.md).

In the full population the two groups reach different adult levels, so their response could follow simply from where they start as adults. I first matched on measured normal adult levels and the magnitude of the control developmental change. The [initial match](results/balance_age.tsv) still left a 2.49-point difference in held-out adult 5hmCG even after considering CpG count, sequence and reference visibility. Some of the apparent initial balance reflected noisy estimates in the selection pools.

A third set of controls helped address that problem. I used two control pools per age for selection, a third for calibration of expected DNA levels on other chromosomes, and the fourth plus its same-sex mutant counterpart to assess the response. The finer match grouped windows by predicted adult total, 5hmCG and size of the developmental change. After exchanging the roles of pools, each genotype supplies four separate measurements at each age. The displayed points average each measured pool over its two appearances in the evaluation role. No mutant contributes to selection or calibration. [Design and sensitivity](methods.md#matching-normal-history) · [Diagnostics](results/calibrated_support.tsv) · [All assignments](results/calibrated_splits.tsv) · [Weights](results/age_weights.parquet).

| Matched group | Normal P12 → adult | Mutant P12 → adult | Adult 5mCG effect | Adult 5hmCG effect | Total adult effect |
|---|---:|---:|---:|---:|---:|
| Normal gain | 23.49 → 48.60 | 23.57 → 49.98 | +2.76 | −1.39 | +1.38 |
| Normal loss | 73.70 → 48.44 | 73.50 → 56.29 | +6.10 | +1.72 | +7.85 |
| Loss minus gain | | | +3.34 | +3.11 | **+6.48** |

The normal endpoints differ by −0.17 points in total and +0.37 in 5hmCG. The difference of the genotype effects is +6.48 [6.02,6.93] in adults, compared with −0.28 [−0.42,−0.13] at P12. Their direct difference is +6.75 [6.36,7.14]. Replacing a quadratic calibration with regression trees gives +6.40 in adults. Other calibrated versions give +6.35 to +6.55. Individual assignments in the displayed comparison give +5.85 to +6.78. In each of them the shared weights retain effective sizes of at least 6,007 and 7,012 among normal loss and gain windows. The actual numbers of eligible windows are larger. See [all models](results/calibrated.tsv) and [occupancy of matched strata](results/calibrated_support.tsv).

The 95% intervals here vary chromosomal contributions keeping the observed pools and fitted calibration functions fixed. They measure sensitivity to genomic location. They can be narrow despite having few animals or pools. Normal gain and normal loss require different initial states. Balancing adult averages does not make the two backgrounds identical, or prove history itself is causal. The [other cerebellar study](outside.md) illustrates why this qualification matters.

## The overall direction is asymmetric

The matched subset above is informative precisely because the average windows in the two trajectories have different adult chemistry. For a statement about **all** large normal changes, use the following larger populations. I examined 1,486,012 nonoverlapping windows after excluding blacklists, gaps and sites with fewer than five common CpGs. They cover 11,838,557 CpGs. In all windows combined, total modification rises by 4.51 points in controls and 4.61 in mutants.

| Direction in separate control pools | Windows across assignments | Normal age change | Mutant age change | Difference in changes | Fraction of normal change missing |
|---|---:|---:|---:|---:|---:|
| Gain of ≥20 points | 80,534–85,090 | +29.99 | +28.14 | −1.85 [−2.09,−1.61] | 6.2% [5.4,6.9] |
| Loss of ≥20 points | 15,647–16,452 | −30.50 | −22.31 | +8.19 [7.78,8.60] | 26.9% [25.4,28.3] |

[Counts and observations](results/trajectory_splits.tsv.gz) · [Estimates](results/trajectory.tsv.gz) · [Ratios of means and direct differences](results/shortfall.tsv) · [Same-sex, same-batch contrasts](results/shortfall_pools.tsv). Percentages refer to group means. The difference between the two shortfalls is 20.7 percentage points [18.6,22.7] over chromosomes.

In the first split, 9,715/16,371 normally losing windows have over five points **more** modified CG in adult mutants and 1,113/16,371 have over five points less. At normally gaining sites the counts are 15,619/84,062 more and 24,602/84,062 less. The remainder fall within five points by estimate. There is no equivalence test for each window here. The numerical dominance of normally gaining windows means a modest average shortfall there can have a substantial aggregate effect.

* Reducing the screen to 10 points gives 31.3% missing for loss versus 5.0% for gain. Increasing it to 30 gives 23.3% and 6.9%. The broad asymmetry persists and its size changes.
* Giving each uninterrupted stretch of qualifying windows equal weight gives +8.15 versus −1.56 for the change in genotype effect. Giving each CpG equal weight within the whole group gives +8.07 versus −2.49. Even the broader screen with only one common CpG required gives +7.30 versus −0.94 with equal window weights. The deficit during normal acquisition is much larger in CpG-rich regions. [Sensitivity table](results/trajectory.tsv.gz)
* In a restricted label exchange, 12 of 256 assignments gave an absolute difference in shortfall fractions at least as large as observed. There were 9/256 for the normal-loss interaction and 23/256 for normal gain. I repeated the screen after exchanging labels within sex and batch or early suffix at both ages. The null is exchangeability of genotype labels under no effect in either cohort. The post hoc asymmetry test does not isolate equal versus unequal slopes in the presence of other real genotype effects. These fractions are descriptive after a large exploratory search. [Exchange results](results/exchange.tsv) · [All 256 assignments](results/exchange_assignments.tsv).

## What further interpretation is justified?

There is a strong, localized relationship between developmental change and genotype that was much less apparent in [25 kb summaries](../progression/age.md). Much of the DNA undergoing developmental change still changes in mutants. Both the size and direction of any shortfall vary with local chromatin. At sites with lower H3K27ac, mutants can exceed the normal increase or fail to complete the normal decrease. At a subset with higher H3K4me3, RING1B and accessibility, mutants gain particularly little of the normal increase.

This complicates a common-slowing account. In the overall normal-loss set, mutants acquire more 5hmCG than controls even while losing less total modification. A [transient intermediate](../kinetics/README.md) can generate much of that combination without changing the order of reactions. There is no direct measurement of TET or DNMT activity here. Age-resolved cell composition and the relation of these events to activation, silencing and Polycomb recruitment remain important alternatives.


---

# Study - Acquisition - Activation

<!-- investigations/acquisition/activation.md -->
# Opposite local chromatin changes identify the largest DNA differences

**The two normal directions reveal different exceptions to a developmental delay.** At regions that normally gain DNA modification, lower H3K27ac can mark *more* acquisition in mutants. Elsewhere, higher H3K4me3 together with higher RING1B marks much less acquisition, even far from promoters. At regions that normally lose DNA modification, lower H3K27ac marks incomplete loss.

This page describes associations on a common set of 500 bp windows. The more stringent [laboratory RING1B peak comparison](../valleys/README.md) first prompted the analysis. See [how the regions were selected](README.md), [earlier observations and predictions](predictions.md) and [the underlying measurements](results/windows.parquet).

![Frequency and size of the genotype effects by chromatin change](figures/marks.png)

[Vector figure](figures/marks.pdf) · [Numerical labels and WGBS counts](results/mark_figure.tsv) · [Library metadata](results/counts_base.tsv) · [Alternative definitions](results/reach.tsv.gz)

## Two questions with the same denominator

How many genomic windows follow the prediction? How much of the average DNA shift comes from them? These can give quite different answers. A few large deficits can make up much of a small *net* change. Windows with changes in the opposite direction can substantially reduce that denominator.

The primary screen uses one central kilobase of occupied fragment midpoints around a 500 bp DNA window. An appreciable increase requires over +0.5 log₂ units in the ratio of mean mutant to control fragments per million, adding 0.25 to both means, with ≥10 fragments across the included libraries. H3K27ac decrease uses the symmetric negative criterion. We used high-quality proper pairs and counted a repeated pair of outer endpoints only once within a library. The screen measures size. It does not assign statistical significance to a peak. Low signal and small or negative changes all fall outside a given increase criterion.

### Where modified CG normally increases

The first split has 83,834 normally gaining windows clear of artifacts out to 2 kb. The two chromatin increases below refer to H3K4me3 and RING1B. The first three columns of counts use this split. The mean difference in age changes and the adult genotype effect average all four splits. Both DNA effects are in percentage points. An adult decrease greater than five points means mutant minus control <−5, without a per-site significance claim.

| Increase screen | Windows | Adult decrease >5 | Adult increase >5 | Normal age change | Difference in age changes | Adult genotype effect |
|---|---:|---:|---:|---:|---:|---:|
| Both | 3,259 | 2,070 | 235 | +33.66 | −9.34 | −10.01 |
| H3K4me3 alone | 6,807 | 3,333 | 784 | +31.58 | −5.18 | −5.89 |
| RING1B alone | 12,290 | 3,642 | 2,197 | +30.65 | −2.06 | −1.83 |
| Neither | 61,478 | 15,484 | 12,359 | +29.49 | −1.04 | −0.69 |

[All assignments and counts](results/reach_splits.tsv.gz) · [Absolute and relative frequencies](results/rates.tsv) · [Per-split numerators](results/rates_splits.tsv) · [Direct differences](results/reach_differences.tsv.gz)

Across assignments, a >5 point decrease occurs at 65.2% against 26.6% for both versus neither, a frequency ratio of 2.45 [2.32,2.59] and a difference of 38.6 percentage points [36.3,40.9]. H3K4me3 alone gives a ratio of 1.91 [1.83,1.99] versus neither. RING1B alone gives 1.17 [1.12,1.21]. The intervals are over chromosomes, holding these samples fixed. H3K4me3 has three comparable libraries per genotype, and the primary RING1B experiment also has three. The earlier RING1B pair gives a separate directional check. The same assay can have very different sensitivity across low and high baseline regions.

* **H3K4me3 increase**, with or without RING1B, covers 9,712–10,156 of 80,315–84,860 windows (12.1%). They contribute 43.1% [38.2,48.1%] of the signed net shortfall. They include 21.8% [20.4,23.1%] of all windows with decreases >5 points. Ignoring interactions of the opposite sign, their share of the sum of estimated negative interactions is 20.8% [19.5,22.1%]. The latter counts noise as well as biology.
* **Both increases** cover 3,158–3,295 windows (3.9%), contributing 20.0% [17.3,22.7%] of the signed net shortfall and 8.3% of the number of >5 point adult decreases. Changing the log₂ increase threshold to 0.25 or 1 gives 8.6% or 0.8% of windows and 33.0% or 6.4% of the net shortfall, respectively. The adult effect in the selected set increases in magnitude from −7.62 to −15.33. There is no unique cutoff.
* **RING1B differential peak calls** are more restrictive than our read screen. Only 726–770 windows overlap the lab's gain peaks in the population before requiring clean flanks, contributing 5.4% [4.0,6.9%] of the signed gap. The [earlier 57.7% result](../valleys/README.md) asks a different question. Its denominator is the net decrease at 756 RING1B gain summits. Its numerator is the contribution from summits classified as low only at P12. Neither number is a fraction causally explained. [Accounting](results/shortfall_contribution.tsv)

### Does the joint pattern depend on testing a RING1B peak?

No. Outside all tested RING1B and H2AK119ub peaks, 1,195–1,280 normally gaining windows meet the joint read criterion. Their mean adult deficit is 8.39 points and their interaction is −7.66. These regions can have measurable Polycomb signal. Being outside a list of tested peaks does not demonstrate biological independence from either protein.

At normally gaining windows, requiring the directions to recur within each H3K4me3 collection and in an earlier RING1B pair leaves 1,782–1,861 joint increases, with an interaction of −10.45. Requiring every primary mutant library to exceed every control in both assays leaves 921–952 and an interaction of −12.23. Requiring a change in both marks that is at least 0.25 log₂ greater at the center than in flanks gives −10.17. TMM gives −9.83, including the unpaired fourth H3K4me3 control gives −9.52 under simple library scaling, and requiring that all 500 bp and all measured CGs be visible in the historical reference gives −9.39. These comparisons change membership and reuse much of the same evidence. [Sensitivity estimates and counts](results/reach.tsv.gz) · [Normalization factors](results/scales_base.tsv) · [Reference mask](../masking/README.md)

### Where modified CG normally decreases

In the first split with 16,318 windows, 3,043 show lower H3K27ac. Of these, 2,690 have higher adult modified CG by >5 points and 20 have a decrease that large. Of 2,379 with higher H3K27ac, 762 have such an increase and 490 a decrease. The remaining 10,896 windows meet neither acetylation criterion.

Across the four assignments, the two frequencies of a >5 point increase are 87.1% and 30.8%, giving a ratio of 2.83 [2.51,3.19]. The normal changes are comparable in mean magnitude, −30.44 and −28.65. Mutants lose 13.48 and 26.65 points in those two sets. The 18.8% with lower acetylation contribute 39.0% [35.7,42.4%] of the signed shortfall in DNA loss. The control DNA alone predicts neither the chromatin state nor who will follow this pattern. More detailed conditional comparisons are needed.

H3K27ac decrease also identifies regions where **mutants go beyond a normal increase**. Among normally gaining windows, 3,785/7,158 with lower acetylation in the first assignment have a >5 point increase and 631 have a decrease. With higher acetylation, the counts are 1,028 and 4,986 of 10,509. Across assignments, the frequency ratio for an increase is 5.47 [4.94,6.05]. At the first set control DNA rises by 31.57 points and mutant DNA by 36.64. This is another reason that a uniform delay is a poor description. [All frequencies](results/rates.tsv) · [Amounts](results/reach.tsv.gz) · [Independent chemistry](outside.md)

## What are the RING1B sites?

The original comparison used RING1B summits with a low DNA modification region at P12 and no such region at the summit in adult controls. There are 143–145 such gain sites in the four assignments. In the first, only two summits are within 500 bp of a GENCODE gene start, seven within 500 bp of a transcript start, six within 500 bp of a RefSeq start, and nine within 500 bp of a robust FANTOM5 CAGE peak. Fifteen satisfy any of the four. No central base lies in a UCSC CpG island. Using the union of all start maps and both masked and unmasked island sets, **100 of 144 lie more than 2 kb away**. Many of these are inside genes. Calling them all intergenic would be misleading.

* In this first distal set, 83/100 have higher H3K4me3 and ATAC by point estimate, 70/100 show complete separation for H3K4me3, and 58/100 have the two positive estimates with over five points less modified CG. DNA modification increases by 23.99 points in controls and by about 11 points in mutants. The adult difference is −12.71 points. Repeating after excluding the vicinity of exons leaves 97 sites and gives −12.55. Across all splits there are 97–100 distal sites and the adult deficit is 12.37–13.15 points.
* **91/100** overlap distinct regulatory candidates in the [Sarropoulos et al. single-nucleus atlas](../lineage/README.md). Their average reference accessibility is 7.31 counts per million candidate-region counts at P14 in differentiating granule cells, 3.92 in mature granule cells of the same age, then 1.86 in mature P63 cells. The first and last comparisons are 7.33 and 1.95 in the female series, 7.29 and 1.77 in the male series. The corresponding 298/317 below-cutoff sites with an atlas overlap average 11.59, 10.16 and 8.60. These groups differ in starting activity. They leave open immature-state retention and changes in the abundance of cells with different normal profiles.
* In the [local stranded RNA analysis](../local_rna/README.md), the mean change of RNA at the center relative to neighboring intervals shows little evidence for an increase. Some individual changes involve splicing in an already expressed gene. In deep intergenic windows many sites have no accumulated nuclear RNA detected in any adult library. This makes a widespread increase in detectable local RNA an unlikely requirement. Unstable transcription and initiation without persistent RNA remain possible.

[Distances and thresholds](results/summit_distance.tsv) · [Independent activity and methylation](results/summit_groups.tsv) · [All assignments and locus-level measurements](results/ring_early_only.parquet) · [Gene and CAGE annotation](methods.md#genomic-context) · [Full RING1B methods](../valleys/methods.md).

The H3K4me3 observation fits several interpretations. Active early regulatory sites might stay active in a subset of cells, CpG-binding complexes might be recruited to DNA with less modification, or H3K4me3 could affect methylation. Neither joint expression of these marks in one nucleus nor formation of a new promoter is established. [What experiments in other systems establish](../../literature/README.md) and [the critical review](../../reviews/acquisition/assessment.md) explain why direction remains open.
