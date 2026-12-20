<!-- investigations/polycomb/cross.md -->
# Does the H3K36me2 distinction require a called H2AK119ub gain?

**Active sites without a called H2AK119ub gain also show the inverse association.** In four comparable groups, the adult H3K27me3 response differs by −0.722 log₂ between the high and low H3K36me2 groups at H2AK119ub gains. The corresponding difference elsewhere is −0.610. The direct difference between these estimates is −0.113 [−0.379, +0.153] across adult libraries. A smaller distinction may occur outside called gains, and a difference of zero also lies within the interval.

The [original study](README.md) asked what distinguishes H3K27me3 outcomes where H2AK119ub rises. Here I asked if this distinction is peculiar to those sites. A lack of an H2AK119ub call does not establish absence of modified H2A at baseline, a zero change or no change in a particular cell population. This comparison concerns measured changes at these genomic locations.

## How I made four groups comparable

I retained 9,094 H2AK119ub-tested summits in control H3K27ac peaks without a control H3K27me3 peak. Of these, 5,025 have a significant H2AK119ub gain. The comparison group of 3,481 has no significant change and no summit of an H2AK119ub gain within 2 kb. The other 588 are losses or have a nearby gain. This differs from the 4,752-site analysis of H2AK119ub gains, which requires additional data support for other measurements.

I then used the [same 36 sex-balanced partitions](timing.md) of the six H3K36me2 library pairs. One male and one female pair select the upper and lower quarters of change across the combined 8,506 sites, two separate controls provide baseline signal, and two further pairs from different animals test whether these contrasts recur. Each partition therefore defines four groups of sites. Their weights make three conditions hold simultaneously.

* The four weighted groups have the same mean control H2AK119ub, H3K27ac, ATAC and H3K36me2 signal, mean H3K27ac response, reference masking, sequence composition and genomic covariates. The main coverage is 4,001 bp. Starting H2AK119ub and both H3K27ac measurements also enter in 1,001 bp intervals.
* Within each H2AK119ub class, sites with high and low H3K36me2 change have equal mean H2AK119ub changes at the two widths. The overall difference between the H2AK119ub classes is allowed.
* In the upper quarter, sites with and without H2AK119ub gain have the same mean and mean squared H3K36me2 change. The same holds in the lower quarter. The validation measurement of H3K36me2 is excluded from this matching.

I solved for maximum-entropy weights, with each group normalized to a sum of one. This makes the weights as close to uniform as possible under the stated constraints. The [dual optimization](code/cross_design.py) uses the sum of group log-mean-exponentials of the moment columns and verifies the original equations. A separate check reproduces the analytical solution with a binary balancing variable. All 36 main fits have support. Their smallest effective sample size for a single arm is 139. The averaged estimates reuse animals and sites across partitions. They are a single comparison of measurements in the same libraries.

[Population and weight calculation](code/cross_groups.py) · [All positions](results/cross_primary_positions.tsv.gz) · [Weights](results/cross_primary_weights.tsv.gz) · [Assignment and support](results/cross_quality.tsv) · [Balance diagnostics](results/cross_primary_balance.tsv.gz) · [Numerical checks](logs/cross_reconstruction.log)

## Results at each age

The H2AK119ub change is **+0.312 versus −0.071** at 4,001 bp on the log₂(1 + signal) scale. Each group has mean H3K27ac change −0.232 and 15.74% masked reference. The H3K36me2 separation in the two groups of assignment samples is +0.668. In the held H3K36me2 samples it is +0.340 at called H2AK119ub gains and +0.327 in the comparison group. Thus the contrast recurs in both and is smaller than the assignment contrast.

Here each outcome is the change from control to mutant in the log₂ ratio of weighted mean H3K27me3 counts at the upper versus lower H3K36me2 groups. The use of the same sample for those two means cancels a uniform library multiplier. The direct comparison also uses those same libraries, retaining covariance. Intervals in the first three numerical columns use paired collection strata.

| H2AK119ub class | P12 difference | Adult difference | Adult minus P12 | Adult difference, chromosome interval |
|---|---:|---:|---:|---:|
| Gain | −0.257 [−0.414, −0.099] | −0.722 [−1.015, −0.430] | −0.466 [−0.741, −0.190] | [−0.875, −0.573] |
| Other | −0.047 [−0.142, +0.048] | −0.610 [−0.730, −0.489] | −0.563 [−0.682, −0.443] | [−0.997, −0.274] |
| Difference | −0.210 [−0.461, +0.042] | −0.113 [−0.379, +0.153] | +0.097 [−0.185, +0.379] | [−0.498, +0.245] |

The P12 difference of −0.210 has a chromosome interval of [−0.343, −0.084] and a library interval that spans zero. The separation appears earlier at the adult H2AK119ub gains, but the direct age comparison is uncertain. I would avoid describing different timing of onset.

Both groups of sites show a larger mean H3K27me3 increase at the lower H3K36me2 response. The **amount** of separation is also of interest. At the H2AK119ub gains, adult H3K27me3 increases by +0.115 and +0.048 of the historical reference median in the lower and upper H3K36me2 groups. In the other sites it increases by +0.067 and +0.028. The absolute contrast differs between H2AK119ub classes by −0.027 [−0.049, −0.005] in those reference units across libraries and [−0.057, +0.002] across chromosomes. A larger absolute contrast and similar fold changes are compatible when a larger signal accumulates at sites with stronger H2AK119ub gain. The difference of mean log₂(CPM + 0.25) responses is −0.052 [−0.188, +0.085] across libraries. Each scale addresses a different quantity.

[Group means and contrasts](results/cross_group_summaries.tsv) · [Changes by group](results/cross_group_changes.tsv) · [Direct comparisons](results/cross_direct.tsv) · [Source measurements](results/cross_primary_samples.tsv.gz) · [Readout method](code/cross_outcomes.py)

## How much depends on the site definition?

When all six H3K36me2 pairs identify the groups and their genotype-pooled signal serves as the baseline covariate, the adult difference of H3K27me3 log ratios is −0.181 [−0.554, +0.193]. In 11,020 sites defined with the independent P60 acetylation calls it is −0.066 [−0.233, +0.101]. At control-active H3K27ac and ATAC summits, I compared the sites lying in a significant H2AK119ub gain interval against sites outside an H2AK119ub call with no nearby gain summit. The corresponding contrasts of H3K27me3 **plot** signals are −0.358 [−0.530, −0.186] at 17,511 H3K27ac summits and −0.343 [−0.605, −0.081] at 19,820 ATAC summits. Both chromosome intervals span zero. These alternative landmark contrasts leave room for stronger separation in H2AK119ub gains and show why the main result cannot establish an interaction of zero.

The direct comparison between upper and lower quarters of H2AK119ub change has poor common support. The fit with all six pairs failed the minimum effective sample size check. Only 24 of 36 split fits met the criteria. The corresponding adult estimate +0.125 has a very wide chromosome interval [−0.920, +1.159]. Numerical warnings arose in attempts to balance those extreme groups and the unsupported estimates were excluded. It would be misleading to use this result to infer an opposite relationship. The main peak-based comparison has more overlap and did not lose any partitions.

[Exposure definitions](code/cross_groups.py) · [Independent P60 comparison](results/cross_external_effects.tsv) · [Acetylated sites](results/cross_acetyl_effects.tsv) · [Accessible sites](results/cross_access_effects.tsv) · [Extreme change comparison](results/cross_amount_effects.tsv) · [Every unsupported fit](results/cross_amount_unsupported.tsv) · [Initial numerical trace](earlier/cross_first/)

An initial numerical solver reached weighted standardized differences of at most 1.4 × 10⁻⁸ but reported precision loss in some primary fits. I refined all solutions by solving the original moment equations with their analytical Jacobian, then required convergence and checked support. The maximum change of any stored weight in the primary fits was 4.6 × 10⁻¹⁰. The first downstream direct contrast stopped at a row-label check. Resetting the local table index and asserting equality of the site identifier, chromosome, center and group fields resolved the failure. The [independent check](code/cross_verify.py) recomputes all contrasts from the per-sample tables.

## When a separate measurement confirms little average H2AK119ub change

**The H3K36me2 ordering persists where H2AK119ub changes little on average and is stronger where H2AK119ub rises.** This comparison uses control-active H3K27ac summits without control H3K27me3, independently of H2AK119ub calls. Unlike the preceding assay of H2AK119ub-defined summits, it separates response groups on quantitative signal from disjoint halves of the H2AK119ub data. The difference between the two studies shows why a H2AK119ub call and a measured response should be kept separate.

![A four-group comparison with held measurements of both marks](figures/flat.png)

[Figure PDF](figures/flat.pdf) · [Plot code and reconstruction from each sample](code/plot_flat.py) · [All age and assay contrasts](results/flat_split_counts_effects.tsv) · [Four groups per library](results/flat_split_counts_samples.tsv.gz) · [Every H2AK119ub assignment](results/flat_split_counts_folds.tsv) · [Averaged weights](results/flat_split_counts_weights.tsv.gz)

For each of 18,384 [candidate H3K27ac centers](results/flat_positions.tsv.gz), I measured the H2AK119ub change in mean log₂(1 + signal) in half the libraries, leaving the other half out. In eight partitions, each side contained one of the P55 and P68 pairs, one P50 pair and one P60 pair. The P55 and P50 names correspond to P56 and P51 in older files. Each assignment put 1,962–2,177 sites within ±0.05 of zero and 6,055–7,335 at +0.20 or more. Intermediate changes and decreases outside that range were excluded. The thresholds were chosen after seeing the first four-group comparisons and before examining these assignments.

Within each assigned set of sites I used all 36 sex-balanced splits of H3K36me2 to define the upper and lower quarters of its change, balance the initial levels, and check the difference in two unused pairs. I used the same four-arm constraints as above, including H3K27ac change, reference visibility and H2AK119ub measures from the assignment half alone. All 288 fits had support. The smallest effective number in any arm was 61. The maximum absolute standardized imbalance in a constrained variable was below 10⁻¹⁴. After averaging the weights, 12,490 distinct sites contribute, 3,045 in more than one arm across different assignments. The data consist of the same six H3K36me2 pairs and six H2AK119ub pairs throughout. There are no extra animals in the 288 fits.

| Average measured difference in log₂(1 + signal) | Small H2AK119ub change, lower H3K36me2 | Small, upper | H2AK119ub gain, lower | Gain, upper |
|---|---:|---:|---:|---:|
| Assigned H2AK119ub change | +0.002 | +0.002 | +0.410 | +0.410 |
| Held H2AK119ub change | +0.012 | +0.032 | +0.363 | +0.382 |
| Assigned H3K36me2 change | −0.346 | +0.316 | −0.346 | +0.316 |
| Held H3K36me2 change | −0.199 | +0.085 | −0.168 | +0.131 |
| H3K27ac change | −0.264 | −0.264 | −0.264 | −0.264 |

The held H3K36me2 differences are +0.284 and +0.299. Individual H2AK119ub pairs in the small-change group include decreases and increases. At 1,001 bp instead of 4,001 bp, the held H2AK119ub means for that group are −0.055 and −0.035. The experiment establishes little **average** change at 4,001 bp by this measurement. It cannot demonstrate no H2AK119ub change at a specific nucleotide, gene or cell. At 4,001 bp the four groups have identical mean starting H2AK119ub (1.634), baseline H3K36me2 (1.961) and proportion of additional masked bases (21.73%).

| H2AK119ub category | P12 H3K27me3 | Adult H3K27me3 | Adult minus P12 | Adult minus P12, chromosome interval |
|---|---:|---:|---:|---:|
| Small change | −0.079 [−0.151, −0.007] | −0.377 [−0.553, −0.200] | −0.297 [−0.464, −0.131] | [−0.461, −0.121] |
| Gain | −0.202 [−0.319, −0.085] | −0.752 [−1.073, −0.432] | −0.551 [−0.855, −0.246] | [−0.708, −0.395] |
| Gain minus small change | −0.122 [−0.202, −0.042] | −0.376 [−0.523, −0.229] | −0.253 [−0.392, −0.115] | [−0.487, −0.029] |

As above, H3K27me3 is the mutant-minus-control change in log₂(upper/lower weighted mean fragment signal) within each age. The first three intervals use the four outcome-library contrasts at each age. The direct adult difference is negative in all four strata (−0.471 to −0.284), across the eight H2AK119ub assignments (−0.446 to −0.308), and with whole-chromosome uncertainty [−0.601, −0.181]. The corresponding mean-log difference is −0.172 [−0.239, −0.105] in log₂(CPM + 0.25). Signals relative to the late-peak benchmark yield a difference of −0.033 [−0.050, −0.017] in units of its median. The direct adult ratio contrast remains −0.361 on requiring unique endpoints and −0.347 for central 1,001 bp windows.

There is evidence of a graded interaction at the H3K27ac summits and of an inverse association even under low mean H2AK119ub change. This does not imply that variation in H2AK119ub causes that extra separation, or that H3K36me2 change precedes it. The age comparison also changes sex composition, collection and cell-state distributions. The lower and upper groups need not have the same transcriptional response. The weaker effect in the original call-based comparison remains informative about generality across genomic populations.

[Assignment code](code/flat_groups.py) · [Read counting with 4,752 calibration intervals](code/flat_counts.py) · [First read cohort](results/flat_early_sources.tsv) · [Adult cohort](results/flat_adult_sources.tsv) · [Estimation](code/flat_outcomes.py) · [Measured assignments](results/flat_split_counts_exposure.tsv) · [All held H2AK119ub observations](results/flat_split_counts_held.tsv) · [First of eight assignment audits](results/flat_0_support.tsv) · [Threshold and pooling alternatives](results/flat_all_counts_effects.tsv)

