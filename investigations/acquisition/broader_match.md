<!-- investigations/acquisition/broader_match.md -->
# Can other normal measurements account for the difference?

**Much of the six-point contrast is shared with the normal maturation program.** Matching the adult control DNA endpoint in the Ferguson data leaves a large difference in the adult Bap1 response. Matching several additional normal measurements from independent mice substantially reduces that contrast. In one subset with good reference accessibility data the remaining estimate is small and uncertain.

This qualifies the [main result](README.md). An endpoint in one experiment can leave information about its normal history in many other measurements. The data support different outcomes at similar adult DNA levels. They do not establish a separate causal effect of methylation history, independent of the chromatin that changes with it.

## Comparable groups at successive levels of detail

I kept the finer groups used for the [matched figure](figures/age_response.pdf) and added a requirement of usable measurements in all the additional assays used in each panel. A comparison can give unequal mean acetylation in two groups that were closely balanced for both measured forms of DNA modification. I therefore reweighted regions while maintaining the same distribution of the fine DNA matching strata in each group. Each row below includes the matching information above it. The last two rows of the first table distinguish the controls from the genotype effects in the chromatin data.

All reported differences are **normal-loss minus normal-gain regions**, for the mutant-minus-control difference in adult modified CG. Intervals are 95% chromosome jackknives with the fitted weights fixed. The support column gives the lowest effective number of locations in the smaller arm across the eight assignments.

| Information added | Difference in adult response, points | Minimum effective size |
|---|---:|---:|
| Matched control DNA, restricted to covered positions | +6.45 [5.99,6.91] | 5,889 |
| Sequence, repeat, distance and annotation | +6.47 [5.94,6.99] | 5,341 |
| Seven-week cerebellar WGBS and TAB | +4.79 [4.26,5.32] | 3,603 |
| Both measurements at 79 weeks | +2.99 [2.44,3.55] | 3,135 |
| Normal acetylation, P7 and P60 plus P10, P14 and P20 | +1.45 [0.89,2.01] | 1,614 |
| Early lab control chromatin | +1.32 [0.62,2.03] | 1,350 |
| Adult lab control chromatin | +2.12 [1.38,2.86] | 1,195 |
| Adult chromatin changes | +3.45 [2.73,4.18] | 1,157 |

[All stages and outcome measurements](results/history_adjustments.tsv.gz) · [Per-assignment results](results/history_by_pool.tsv.gz) · [Every support check](results/history_support.tsv). With normal acetylation and both external DNA ages balanced, the two normal age changes in the lab still differ by 45.10 points. The held-out adult controls differ by −0.04 points in total and −0.62 in 5hmCG. The remaining adult response gap is +0.45 points for 5mCG and +0.98 for 5hmCG. In the original comparison those were +3.34 and +3.11.

The rise back to +3.45 after balancing adult chromatin changes deserves caution. The assay responses could be downstream of Bap1 loss, or influenced by the same unmeasured state differences. Matching the amount of change in each can amplify differences in other features, and the target population changes. A drop or increase across rows is **not a mediated fraction**. The correspondence between normal accessibility, turnover of DNA modification and acetylation is biologically interesting even if the individual effects cannot be isolated.

### Independent accessibility, RNA and Hi-C

A separate subset required an overlapping candidate element in the [normal cell atlas](../lineage/README.md). On this support the control-DNA comparison alone gives +6.79 [6.28,7.31]. Through matching early control chromatin as above it gives +0.84 [−0.24,1.92]. Balancing the external granule-lineage accessibility measurements as well gives +0.72 [−0.63,2.07]. Effective sizes fall to at least 353 and 394 per arm. The residual could be small. We cannot establish absence of a relationship.

In a different subset with regional measurements, both control levels and changes in bulk Hi-C PC1 and nuclear RNA are available. Adding those six quantities to the local adult measurements and changes moves the comparison from +3.51 to +3.57. That specific adjustment gives little indication of additional explanation by PC1 or RNA. Other contact patterns, nonlocal partners and intragenic transcription are separate questions. See [regional and RNA tests](../contacts/cg_response.md).

## Methods and checks

[Prediction chronology](predictions.md#does-developmental-direction-predict-the-response-beyond-other-molecular-profiles) · [Construction of covariates](covariates.py) · [Joint analysis](integration.py) · [Weighting](stratified.py).

I restricted the common panel to positions clean over 4 kb, with at least three shared dyads covered at depth three or higher throughout the He assays and with complete measurements for the selected variables. The two supplementary panels add their own coverage requirements. For each assignment the original stratum is defined by calibrated control adult total, adult 5hmCG and absolute developmental span. No tested lab DNA measurement enters calibration. After each restriction I recompute the minimum number of sites in either direction per stratum. This is the initial total weight for each arm in that stratum.

I fitted a logistic model of loss versus gain with one intercept per retained stratum and common standardized slopes for the named covariates. Within each stratum each initial weight is multiplied by the predicted probability of the opposite arm. The intercept score equations imply equal stratum mass between arms. A ridge of 0.0001 only on the slopes aids numerical stability. `stratified.py` implements a Newton update that eliminates the diagonal intercept block. I checked it against the explicit weighted binomial GLM implementation in statsmodels on four generated datasets without the small penalty. Maximum absolute weight disagreement was below 2 × 10⁻¹³. This checks numerical implementation. It does not validate the choice of controls. The fits on study data store residual imbalance, maximum weight, number of occupied strata and effective sizes.

The normal controls include sequence and annotation, WGBS and TAB at both He et al. ages, [normal acetylation](../nuclear/history.md), P12 control signals for H3K27ac, H3K27me3 and H2AK119ub plus an early reference for H3K4me3, and the adult H3K4me3, ATAC, H3K27ac, H3K27me3, H3K27me1, RING1B, H2AK119ub, H3K36me2 and H2A.Z controls. For H3K27me1 I use the four genotype-matched libraries per group and for H3K4me3 the comparable three. The H2AK119ub, K36me2 and H2A.Z measurements here use numbered relative signal tracks. They remain subject to [the original alignment mask](../masking/README.md). The current chromatin responses and coverage measurements should not be interpreted as independent assays of enzyme activity.

After [preparing the profiles](reproduce.md#additional-covariates), run the following.

~~~bash
source research/code/activate.sh
d="$RESEARCH/investigations/acquisition"
"$PY" "$d/stratified.py"
"$PY" "$d/integration.py"
~~~

[GLM verification](../../logs/acq_balance_check.log) · [Execution](../../logs/acq_history_adjustment.log) · [What changes with the external controls](outside.md).
