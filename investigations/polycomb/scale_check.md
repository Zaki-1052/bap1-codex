<!-- investigations/polycomb/scale_check.md -->
# What remains after changing the H3K36me2 scale?

**The more negative adult H3K27me3 contrast survives a change of H3K36me2 scale at the active sites. The magnitude of the change in preference within a single gene is less stable.** The first result concerns the log ratio of pooled signals. Once each locus has a fixed contribution, the change in its share or the change in ordering can be small, especially in outer flanks and gene interiors. These quantities answer different questions.

[Initial age and position test](timing.md) · [How the averages differ](position_profiles.md) · [Response versus endpoint](adult.md) · [Scientific history](questions.md#is-the-rank-sensitivity-inside-long-genes-also-present-at-active-h2ak119ub-gains-0309-utc)

## Re-selecting positions from each library

The original H3K36me2 score is the difference of mutant and control means of log₂(1 + normalized signal). A uniform multiplier does not cancel in this expression. I repeated the entire comparison using log₂(signal) where all measurements are positive, and separately after converting each library's regional values to percentiles. The latter measure asks how far each region moves through its sample's distribution. The comparison preserves the earlier separation into marker selection, control and check samples, and preserves all 36 allocations of the same six H3K36me2 control and mutant indices.

I repeated the original orientation and matching procedure, including its held control value on the corresponding scale. At 4,752 H2AK119ub gain centers I compared upper and lower quarters. In the 4,437 neighborhoods with all flanks represented I ranked left and right bands together within a library for each distance, then chose the largest quartile of absolute right-minus-left response differences. I verified all original weights and all corresponding H3K27me3 library scores before estimating alternative scales. In the percentile version, the difference of H3K36me2 changes in the unused measurements, evaluated on the original log₂(1 + signal) scale, remains +0.382 at centers and +0.122, +0.148 and +0.173 at the three distances.

The table reports adult minus P12 in the **genotype difference of log₂ ratios of weighted mean H3K27me3**. Negative means a greater deficit on the higher-H3K36me2-response side in adults. An individual region on that side can still gain H3K27me3. Intervals use the four controls and four mutants at each age, accounting for collection and sex when estimable and allowing separate residual variances at the two ages.

| Region | Original | Ordinary log₂ | Within-library percentile | Percentile minus original [95% library interval] |
|---|---:|---:|---:|---:|
| 4,001 bp center | −0.652 | −0.653 | −0.598 | +0.054 [−0.001, +0.109] |
| Flanks 1–2 kb | −0.238 | −0.205 | −0.213 | +0.025 [−0.010, +0.059] |
| Flanks 3–10 kb | −0.242 | −0.211 | −0.167 | +0.075 [+0.040, +0.111] |
| Flanks 11–50 kb | −0.340 | −0.316 | −0.167 | +0.173 [+0.153, +0.193] |

The ordinary-log analysis uses 4,366 sites at 1–2 kb and 4,403 at 3–10 kb with every H3K36me2 value positive. The original and percentile analyses use all eligible positions. Filtering on positivity uses the verification libraries too. The other comparisons have complete positive support on all scales. The 3–10 and 11–50 kb intervals for the **difference between estimates** by chromosome are [+0.028, +0.123] and [+0.114, +0.237]. The original spatial result is attenuated under percentiles, increasingly so at larger distances.

At the centers, the mean-log H3K27me3 age difference is −0.317 [−0.457, −0.178] under the original scale and −0.257 [−0.385, −0.129] after choosing by percentiles. The latter comparison also gives adult FDR <0.05 H3K27me3 gains at 729 of 2,317 positively weighted positions in the upper group and 1,185 of 2,429 in the lower group. Their weighted frequencies are 34.6% and 51.1%, ratio 0.68 [0.58, 0.77] by chromosome. Decreases occur in 11 and three, respectively. New peak counts are eight and 49, weighted frequencies about 0.3% and 3.4%, ratio 0.09 [0.03, 0.19]. Some sites enter both groups under different assignments.

[Centers](results/k36_metrics_center_effects.tsv) · [Event rates](results/k36_metrics_center_events.tsv) · [Flanks](results/k36_metrics_flanks_effects.tsv) · [Site weights](results/k36_metrics_flanks_weights.tsv.gz) · [Fit diagnostics](results/k36_metrics_flanks_support.tsv.gz) · [Code](code/k36_metrics.py)

## Fractions at the same physical location

On the percentile assignment the mean H3K27me3 share on the higher side falls **1.37, 1.87 and 1.69 percentage points** in adults, for the three distances. These are weighted averages of each site's high-side signal divided by its two-side sum, with a half assigned when neither side has reads. The additional changes from P12 to adult are −0.73 [−2.06, +0.61], −0.56 [−1.95, +0.84] and +0.27 [−1.34, +1.89] points. The larger age contrast in pooled signal need not imply a similarly widespread change of local preference.

For the 11–50 kb percentile-based comparison, simply asking which side has more measured H3K27me3 even reverses the apparent age dependence. The mutant-minus-control probability of more H3K27me3 on the higher side, counting ties half, changes −4.68 points at P12 and −1.10 in adults. This is a difference of +3.58 [+0.02, +7.14] points across libraries and [+1.41, +5.46] across chromosomes. This observation followed several transformations and can be influenced by measurement depth.

## What is changed by an alternate alignment reference?

At the revised stop point I had verified paired alignments of 2 million selected spots in all eight adult libraries and the first five P12 libraries. Only **two P12 control and two P12 mutant samples**, all female and from one collection, formed a complete same-collection comparison. The other P12 control was included only in verification. The original age study includes all eight P12 libraries and remains the basis for the age estimates. The new subset is a technical check on the mapping and sampling procedure. The [reference report](reference_check.md) describes the index and broader adult results.

I compared the same original H3K36me2 locations under both references, and separately sampled each high-quality autosomal midpoint list down to **722,391 pairs**, the minimum across the 24 measurements in the 12 libraries. Each trial retained a random set of physical fragments without replacement for all windows together. This preserves read overlap among sites. Twenty trials with seed 62903 give mean library values and technical ranges. Trials give no extra biological units. I confirmed all eight previously measured adult reference contrasts for the four locations on the original K36 scale.

| Original H3K36me2 assignment | Laboratory index | Full index | Full minus laboratory [library interval] | Full at equal depth [library interval] |
|---|---:|---:|---:|---:|
| Center | −0.879 | −0.775 | +0.104 [−0.024, +0.231] | −0.757 [−1.088, −0.427] |
| 1–2 kb | −0.217 | −0.181 | +0.036 [−0.027, +0.098] | −0.195 [−0.342, −0.048] |
| 3–10 kb | −0.179 | −0.171 | +0.008 [−0.088, +0.103] | −0.169 [−0.359, +0.021] |
| 11–50 kb | −0.347 | −0.339 | +0.008 [−0.041, +0.056] | −0.338 [−0.448, −0.228] |

The estimand is the same log-ratio age contrast as in the first table, conditional on the reduced library set. The outer-flank ordering result is imprecise in the reduced sample. On the percentile-based assignment its age contrast is +1.99 points [−6.26, +10.24] for the lab reference, +2.09 [−1.55, +5.72] for full, and +0.43 [−4.39, +5.25] for full at equal depth. For the latter, individual depth trials range from −2.72 to +2.34 points. This weakens a claim of a robust reversal. These tests hold the K36me2 track itself and the original peak discovery fixed. They cannot recover sites excluded by the original procedure.

[All 13 sources and status](results/mask_subset_sources.tsv) · [Counts](results/mask_subset_counts.tsv.gz) · [Depth draws](results/mask_subset_trials.tsv) · [Comparison table](results/mask_subset_effects.tsv) · [Samples and trials](results/mask_subset_samples.tsv.gz) · [Code](code/mask_subset.py) · [Execution](logs/mask_limited.log)

## What changes within genes?

For positions selected within genes **without** requiring an H2AK119ub gain, the first [scale sensitivity](position_profiles.md#does-the-direction-hold-when-positions-are-chosen-by-rank) found that percentile selection changes the adult H3K27me3 share estimate from −1.05 to −0.31 points in 1,449 genes. The two methods still select exactly the same pair of sites in 34,704 of 52,164 assignments. The ordering reverses for 1,400. The remaining 16,060 use a different pair of positions. I expected that the change in site choice would matter more than the change in weights. A symmetric decomposition found that site choice contributed +0.326 points [+0.084, +0.569] and changed weights +0.412 [+0.148, +0.676]. Both contributions matter. The higher side still had greater H3K36me2 change by +0.096 in the verification samples on the original scale, compared with +0.108 under the original selection.

Switching to percentiles removes differences between the distributions of the input libraries. It also changes how far apart two sites are on that scale. For a separate check, I compared the original log and its pooled percentile, and the within-library percentile and its inverse transformation using the same pooled distribution. The reference distribution used the four samples assigning a pair in each split. One further gene lacked distinct positions after pooling the ranks. In the common 1,448 genes, quantile standardization with log spacing left a −0.938 [−1.317, −0.559] point effect. Symmetrically comparing the alternatives, changing the spacing accounts for +0.487 points of the +0.744 total change of estimate, standardizing the distributions for +0.147, and the change in control adjustment for +0.110. This decomposition addresses the sensitivity of the statistical result. It cannot define the correct biochemical scale.

[Assignment consistency](results/position_components_agreement.tsv) · [Independent H3K36me2 checks across scales](results/position_components_held.tsv) · [Changing positions and weights](results/position_components_summary.tsv) · [Quantile and spacing comparison](results/position_spacing_effects.tsv) · [Additional ties](results/position_spacing_ties.tsv) · [Decomposition](code/position_components.py) · [Transformations](code/position_spacing.py)

