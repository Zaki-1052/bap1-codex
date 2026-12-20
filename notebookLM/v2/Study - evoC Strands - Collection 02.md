# Study - evoC Strands - Overview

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


---

# Study - evoC Strands - Timing

<!-- investigations/evoc_strands/timing.md -->
# How far can a simpler explanation go?

**A broad proportional weakening predicts much of the change in strand difference. A single developmental position and a common rescaling of both chemical gaps still miss something.** These observations put limits on two simple models. They do not rule out a developmental effect, a mixture change, more complete removal of modified cytosines, or impaired acquisition. [Observations](README.md) · [Proposed tests and order of exploration](predictions.md) · [Methods](methods.md) · [Criticism](../../reviews/evoc_chemistry/assessment.md).

## How much does a general weakening predict?

The absolute drop in the association of modified CG with the DNMT3A sequence preference is much larger at regions of normal gain than at stable regions. But control differences are large there to begin with. I took the separate 0.5% sample of eligible CpGs, excluded normal gains under the current control selection, and estimated the ratio of mutant to control slopes from all chromosomes except the one to be tested. I then multiplied each test site's control strand difference by this factor and fitted the original model to the remaining mutant signal. Fitting and evaluation use disjoint chromosomes. The same pools supply both training and test data.

| Group | Original change in slope | After scaling by the sequence slope | After scaling by the full gap profile |
|---|---:|---:|---:|
| All normal gains | −1.444 | −0.161 [−0.384,+0.061] | −0.417 [−0.797,−0.037] |
| Stable | −0.153 | +0.040 [−0.026,+0.105] | +0.002 [−0.110,+0.115] |
| Gain with higher H3K4me3 and RING1B | −1.960 | −0.746 [−1.114,−0.378] | −0.990 [−1.451,−0.529] |
| Gain with lower H3K27ac | −0.781 | +0.002 [−0.245,+0.250] | −0.155 [−0.474,+0.164] |

Effects are in percentage points per single-orientation reference SD on complete evoC support at ≥1 call per strand in each of 16 libraries. The sequence-based multiplier averages 0.679 in the first group. The second multiplier (0.743) uses the cross-sex product of the genome-wide differences at the same CpGs, with no sequence score. I used male control times female mutant and the converse in the numerator and male control times female control in the denominator. All are on the non-gain training set above. This estimates a common scale assuming comparable underlying profiles across the sexes and independent error. The genomic intervals refit the factor with one additional chromosome omitted. Estimates can fluctuate if control gaps are small.

The [random sample](results/scale.tsv) includes locations outside the age tails. Recomputing the original slope change within its selected gains gives −1.507. Outside the gains it is −0.302. Both the scale and the choice of locations matter. The larger absolute change at gains appears genuine. A special fractional sensitivity at all such gains is much less certain. The group with changes in both H3K4me3 and RING1B deviates even after these two corrections. Those adult chromatin responses are markers selected during the investigation. I would prioritize their [independent comparisons](../regulatory_dna/README.md) over treating this residual as proof of regulation by either mark. [Training](results/scale_training.tsv) · [Every screen](results/scale_tests.tsv) · [Source](scale_test.py).

## Why the smaller 5hmCG gap need not indicate a strand-specific change of oxidation

Let T be the total modified proportion on one strand and S the fraction of T assigned to H. In strong-sequence sites of normal gain, the gap in absolute 5hmCG is smaller by 0.84 points. Its dependence on T makes it useful to examine S separately. I compare S within the same sites using weight equal to the product of all four T values (two strands, two genotypes). Each share enters the numerator once, cancelling the corresponding T. This has a well-defined product expression even when a measured T is zero. The comparison gives more influence to sites where modification is abundant on both sides in both conditions.

At ≥1 read per strand throughout, the gap between sides in the H share goes from 6.22 to 6.36 points. Its change is +0.14 [−0.16, +0.45]. The two sides' shares fall by 1.06 and 1.20 points. Across genomic contexts the mean shifts are different. Among the two sets of strong sites with marker responses, the H share changes by +1.81 [0.71,2.90] with higher H3K4me3 and RING1B, versus −6.74 [−7.53,−5.96] with lower H3K27ac, direct difference +8.55 [6.98,10.13]. The former's t interval over four pool differences includes zero. At higher H3K4me3 and RING1B the absolute amount of H drops even while the remaining modified DNA has a higher share of H. This is one reason to avoid labeling H/T as activity. [Share estimates](results/partition.tsv.gz) · [Support](results/partition_support.tsv.gz).

For identical weights the change in H on each strand is exactly

    change in H = average S × change in T + average T × change in S.

Here an average is over the two genotypes at one position. Measuring these products without reusing a call twice requires at least two observations per strand. Correcting for self-products matters under a finite-depth model. At 13,707–14,441 sites per assignment (effective 8,650–9,182 by weight), I estimate the following **changes of gaps** in points.

| Component | Observed change | From changed T at the average share | From changed share at the average T |
|---|---:|---:|---:|
| Total | −1.816 | −1.816 | 0 by construction |
| 5mCG | −1.412 | −1.334 [−1.495,−1.173] | −0.079 [−0.409,+0.252] |
| 5hmCG | −0.415 | −0.479 [−0.562,−0.396] | +0.064 [−0.262,+0.390] |
| Untyped | +0.012 | −0.003 | +0.015 |

This estimate addresses a high-T-weighted population. Its T change is smaller than the unweighted −3.11. A separate calculation using the corresponding EM observation for the additional total term gives −0.511 and +0.044 for H on its matched support. The share change contributes little **on average to the gap change** here. Share differences by genotype on individual strands, at individual sites or across chromatin groups need not be small. Impaired or altered TET action is not excluded. [All estimates](results/weighted.tsv.gz) · [Counts](results/weighted_support.tsv.gz) · [Derivation and check](weighted.py).

## Test a literal position on the control developmental line

At each CpG take x as the mean T of the two strands and y as their difference in T. Let E and C denote early and adult control states, and M the adult mutant in this section. The two movement vectors are a = C − E and b = M − C. A delay, an advance or a change of mixture *along this line* predicts that b is proportional to a at each site. The factor can differ freely across sites. This implies

    aₓ bᵧ − aᵧ bₓ = 0.

I average the product difference over the individual CpGs. A value of zero would be a necessary condition. A positive and negative deviation could also cancel. Because x and y include the same adult control measurement, the two apparent within-control products are identical and subtract exactly. The [implementation](line.py) verifies that equality in every row. The remaining terms pair distinct pools. The test requires unbiased margins and adequately independent measurement errors across those pools, conditional on coverage.

In strong-score gain sites the observed mean is **−98.84 [−109.29, −88.39] points²**. Using different sexes to supply a and b gives −99.57. Using P12 mutant as the starting point gives −97.91. Using the age-by-genotype interaction as b gives −87.37. Dividing the first by the mean T increase in controls gives −3.33 points, a way to express scale. This ratio is not the average prediction error of a clock fitted at individual sites.

* Orientation from independent young-adult WGBS or nanopore, using a ≥10 point gap to select a side, gives −80.08 and −133.72 points². Orienting by the +21 bp decoy gives −12.60 [−23.59,−1.61]. That decoy is not completely neutral. Orientation by a strong TET score alone gives +4.95 [−12.33,+22.22].
* The random sample gives −11.30 [−16.92,−5.68]. Regions with nearly flat normal development supply little leverage. At higher H3K4me3 and RING1B the value is −111.69, versus −63.76 at lower H3K27ac. Their difference −47.93 [−102.07,+6.21] does not establish different departures. For T mean and **H mean** instead of T gap the corresponding values are +20.71 and −240.29 points².

[All components and alternatives](results/line.tsv.gz) · [Separate estimates](results/line_screens.tsv.gz) · [Support](results/line_support.tsv.gz).

## Could a general change of measured gap rescue this timing model?

Yes, to a substantial degree for T alone. For the model above, now let a multiplier scale the mutant gap after moving to an arbitrary position on the control line. With the non-gain multiplier of 0.679 on average, the residual on T falls from −98.84 to −14.89 [−28.84,−0.95] points². But for the **H gap** as y, the observed −24.05 becomes **+54.16 [40.30,68.03]** after the same adjustment. Thus this general adjustment reduces the particular T discrepancy at the cost of a larger discrepancy elsewhere.

I then allowed *each CpG its own multiplier* on both T and H gaps. For a measured gap g define its expected numerator

    B(g) = (x_M − x_E) g_C + (x_C − x_M) g_E.

At a given position, both g_M values should then be the same multiple of B(g). The following expression has to vanish even if the multiplier and the amount of progress through development both vary across sites.

    R = g_M(T) B(H) − g_M(H) B(T)

This test is invariant to swapping genomic strands. No sequence rule is needed. In 60,392–63,767 normal-gain CpGs per selection with ≥2 observations per strand in all evoC pools and ≥1 in all EM pools, I obtained **−346 [−446, −246] points³**. The four paired estimates were −217, −388, −364 and −416 (M1, M2, F1, F2). The two average product terms were 1,373 and 1,719. Correcting for shared calls within a strand uses a multinomial sampling assumption. With the independent assay for the mutant T mean the contrast is −338 [−425,−250]. An [independent R implementation](check_timing.R) reproduced all 24 estimates on this support from both input archives. [Numerical verification](results/timing_check.tsv) · [Assay variants](results/timing_site.tsv) · [Eight assignments](results/timing_site_support.tsv).

This rejects a particular combined account of the three margins under its assumptions. It is not a general test of development, and cannot exclude nonlinear trajectories, changing mixtures of more than two profiles, separate effects on the two strands or chemistries, or genotype-linked bias. A [simple nonlinear model](../kinetics/README.md) already reproduces much of an apparent hydroxymethylation overshoot elsewhere. No two-age series establishes kinetics.
