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
