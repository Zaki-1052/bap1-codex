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
