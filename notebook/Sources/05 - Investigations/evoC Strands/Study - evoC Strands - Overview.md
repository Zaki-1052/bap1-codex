<!-- investigations/evoc_strands/README.md -->
# What happens to the two strands as neurons mature?

**At sites of normal DNA modification gain, adult Bap1 mutants show a smaller difference between the strands of a CpG.** In controls, 5hmCG accounts for most of the growing difference over age. In the mutants that part still grows. Most of the adult genotype difference in the fitted relationship instead comes from 5mCG.

The most useful distinction is between the **amount** of modified DNA at a CpG and **which strand** carries more. In one set of regions both strands lose modification in the adult mutant. In another both gain. In both sets the strands become more alike in their total modified fraction. A regulatory model that only predicts the average has a second, different observation to explain.

![Positions with a large difference in sequence score at both ages, and measured changes in the two adult assays](figures/chemistry.png)

[Adjacent evidence on the same CpGs in both assays](../../verification/README.md) · [Individual CpG limitations](../../reviews/audit_primary/README.md) · [P7 and P21 normal series](../granule_dna/complete.md).

[PDF](figures/chemistry.pdf) · [Figure values](results/figure_chemistry.tsv) · [Code](figure.py) · [Predictions and qualifications](predictions.md) · [Timing and share tests](timing.md) · [Methods and reproduction](methods.md) · [Independent criticism](../../reviews/evoc_chemistry/assessment.md).

## How to read the measurements

A CpG contains two target cytosines on opposite strands. At the same physical location the flanking sequence can be a much better substrate in one direction than the other. I assign each strand a score using [Gao et al.'s biochemical measurements](https://doi.org/10.1038/s41467-020-17109-4) on all 4,096 eight-base sequences with a central CG. **Favored** names the side with the higher DNMT3A score. It does not imply that the enzyme occupied this site in a mouse. All outcomes below use the sequence as a reference, with no selection for the direction of the measured genotype effect.

The question was prompted by [unrelated cerebellar methylomes and four Bap1 pilot animals](../direction/README.md). The prediction then held in [eight adult EM-seq pools](../em_strands/README.md). I recorded the predictions for age and chemistry before Zara provided the [strand-resolved evoC panel](input/evoc_strands.zip). Considerable exploration in the earlier strand-combined measurements preceded that request. The agreement between EM and evoC compares two chemistries on the same 24 adult mice. The four pilot males recur in the adult pools. The early pools contain different animals. No independent Bap1 cohort is implied.

* I call a 500 bp window a normal gain when the average fraction of modified CpG rises by ≥20 percentage points between the laboratory's P12 and adult controls. Separate control pools define the windows and measure the age and genotype differences. The [four control selections](../acquisition/methods.md) and two sexes give eight assignments, using only **four measured pools per age and genotype**, three mice per pool.
* The 211,420 CpGs include random samples of normal gains and losses and a separate 0.5% sample of the eligible genome. We kept both strands. [All five count fields](../../logs/evoc_release.log) summed exactly to the earlier quant export at every site in every pool. A separate calculation in R recovered all 384 tested fits and 420 computed contrasts. [Comparison](../../logs/evoc_matched.log). T means total modified CG, M means 5mCG and H means 5hmCG. T includes rare untyped modified calls. Each percentage uses modified plus unmodified calls as its denominator.
* The two strands are population frequencies. A 5-point difference can occur with a range of true fractions of asymmetric molecules. These measurements cannot link the two calls on an original duplex, count those molecules or establish which cytosine changed first. [What actual duplex data would add](../../reviews/strand_biology/tests.md).

## Test specified before delivery

For each sample, fit the difference in modified fractions between plus and minus strands to the difference in sequence scores between those strands. Include DNMT3B, TET, DNMT1 and two shifted controls with the original score definitions. A unit of the predictor is one standard deviation of the **single-orientation** score across the 4,096 sequences. No score is learned from the mutant DNA.

| Per score SD at normal gains | P12 control | P12 mutant | Adult control | Adult mutant | Adult effect | Change of genotype effect with age |
|---|---:|---:|---:|---:|---:|---:|
| Total modified CG | 1.175 | 1.062 | 4.108 | 2.602 | **−1.506** | **−1.393** |
| 5mCG | 0.797 | 0.723 | 1.651 | 0.653 | −0.997 | −0.924 |
| 5hmCG | 0.377 | 0.338 | 2.468 | 1.967 | −0.502 | −0.464 |
| Untyped modified CG | 0.002 | 0.001 | −0.011 | −0.018 | −0.007 | −0.006 |

Units are percentage points. Adult effect means mutant minus control. The last column subtracts the corresponding P12 effect. This first analysis requires at least one call per strand in the measured pool, giving 91,113–99,147 CpGs per assignment at P12 and 92,072–99,124 in adults. Ranges reflect variation in both selection and coverage. The continuous score and the strong-score group in the figure have different units and different denominators.

1. The four adult T differences were −1.478, −1.575, −1.425 and −1.545 in M1, M2, F1 and F2. Their mean is close to the EM-seq prediction test, −1.484. At P12 the values were −0.020, −0.030, −0.223 and −0.178. The P12 mean −0.113 has an approximate t interval of [−0.276, +0.051] across these four comparisons. I would avoid calling P12 unaffected.
2. About two thirds of the adult change is M. Its signed contribution minus half of the T change is −0.244 [−0.320, −0.169] over chromosome omissions. This direct comparison supports the predicted larger contribution from M. These coefficients do not measure the amounts deposited or converted by enzymes.
3. **Identical CpGs in every pool** give 78,951–83,323 locations per selection. The T effect is −0.118 at P12 and −1.444 in adults. The difference of effects is **−1.326** [−1.463, −1.189]. Control M strand preference increases +0.795 [0.678, 0.913] over age, while mutant M preference changes −0.084 [−0.183, 0.015]. Control and mutant H preferences increase by +2.040 and +1.596. Restricting all samples to three calls per strand gives a T interaction of −1.156. Age is confounded with some preparation differences. No early EM cohort tests that result.

I also [withheld entire adult batches and redefined the comparison](../../reviews/integrated/assessment.md). The total effect recurs even on the smaller, unselected sample. That sample has only about 3,200 gain CpGs per assignment and does not resolve a difference between the two chemical contributions. The larger sample supports the bigger measured M contribution. The magnitude of this split need not recur at every sequence or locus.

[Full estimates including control terms and uncertainty](results/estimates.tsv.gz) · [All library measurements and site counts](results/measurements.tsv.gz) · [Independent fits](results/independent_fits.tsv) · [Age and batch definitions](../cohorts/README.md). Unless otherwise stated, brackets describe 95% genomic intervals from omitting whole autosomes with the observed pools fixed. Pool intervals also work with repeated selections. Neither accounts for every uncertainty or for selecting an interesting result from the entire investigation.

## Which side changes?

Take the previously used threshold of two SDs between the two scores and require both strands measured in all 16 evoC pools. These 18,464–19,440 CpGs per selection come from 16,442–17,287 windows. The **gap** below is the mean percentage on the favored side minus that on its partner, in points. These are direct averages without a regression.

| Measurement | Control gap at P12 | Mutant gap at P12 | Adult control gap | Adult mutant gap | Adult effect on the gap |
|---|---:|---:|---:|---:|---:|
| Total | +2.20 | +1.79 | +8.02 | +4.91 | −3.11 [−3.33, −2.89] |
| 5mCG | +0.56 | +0.25 | +1.30 | −0.99 | −2.28 [−2.58, −1.98] |
| 5hmCG | +1.65 | +1.55 | +6.77 | +5.93 | −0.84 [−1.07, −0.61] |

The adult average T effect was −3.06 points on the favored side and +0.04 on the other. The other side concealed a **gain of 0.82 in M and loss of 0.76 in H**. On the same 18,355–19,320 sites observed in both assays per selection, the T gap changes by −3.11 in evoC and −3.06 in EM. Direct difference −0.048 [−0.285,+0.189]. With three observations on both strands throughout, the changes are −2.56 and −2.63. These are two measurements of substantially the same material.

**The sign change of the mean M gap is unexpected and sensitive to sequence.** All four adult control estimates are positive and all four mutant estimates are negative under the strong score rule. But when DNMT3A and TET scores favor the same side the M gap is already negative in controls (−2.85 to −3.99). When they oppose it is positive in both (+7.46 to +5.46). These subgroups use a difference ≥1 SD for DNMT3A and ≥0.5 for TET. Each can overlap the stronger group. The change in the mean cannot tell us how many individual CpGs switched sides.

[Absolute measurements](results/rates.tsv.gz) · [Assignments and both strands](results/rates_by_screen.tsv.gz) · [Counts and eligibility](results/rates_support.tsv.gz).

## The chromatin groups answer a different question

Use two disjoint classes defined from [raw fragment changes at the same locations](../direction/mixture.md). Sites meeting both group definitions are excluded from both. The strong sequence and coverage criteria above leave 814–856 CpGs per selection in the first class, 1,596–1,654 in the second. Each effect is adult mutant minus control, in points.

| Markers of the adult response | Favored T | Other T | T gap | M gap | H gap |
|---|---:|---:|---:|---:|---:|
| Higher H3K4me3 and RING1B | −13.41 | −9.07 | −4.34 | −1.82 | −2.51 |
| Lower H3K27ac | +5.90 | +7.16 | −1.26 | −1.87 | +0.52 |
| First minus second | −19.30 | −16.23 | **−3.07** | +0.05 | −3.03 |

In the continuous model the corresponding difference in T slopes is −1.36 [−1.75, −0.97] per SD. In the raw comparison, the extra contraction of the T gap in the first group is −3.07 [−4.07, −2.08]. The H difference is −3.03 [−4.91, −1.15]. Most of the extra change is H **by point estimate**. The direct contrast of half the T change with M includes zero, so H dominance in that difference remains uncertain. The between-group contrast of the age interactions on T gap is also uncertain, −1.74 [−3.92, +0.45]. The whole group and the difference between two selected subsets are distinct comparisons.

A [separate study](../regulatory_dna/README.md) with a broader set of windows, matched control levels at both ages and no sequence requirement supports the opposing mean changes. The groups were defined by adult responses in other chromatin experiments. That classification cannot tell us which change happened first.

**Interpretation.** I consider the strand observations and their chemical decomposition well supported for these pools and locations. Earlier chemistry gives a way to mark susceptibility to Bap1 loss. A substantial part of the decline follows the pre-existing strand difference. [Simple timing and proportional explanations](timing.md) face different limitations. An alteration in oxidation, substrate supply, removal, DNA recovery or cell states remains plausible. Only changing M to H within the measured pool of modified cytosines cannot change their sum. Assay agreement limits several platform-specific explanations while leaving common sources of bias. Cre, background and changes of cellular composition are still linked to the experimental comparison.
