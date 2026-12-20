<!-- investigations/nuclear/history.md -->
# Which change in normal activity predicts sensitivity to Bap1 loss?

**Two normal H3K27ac studies mostly agree on which sites activate. Where their rankings differ, they predict opposing changes in the mutant.** On a set of regulatory sites active around P14, increasing activity over the longer window in whole cerebellum often points toward a greater adult DNA modification gain and relative acetylation loss. Increasing activity over the narrower window in a labeled granule-cell cohort can point in the other direction once the broader change is held similar. The residual differences also distinguish normal cell states in an independent accessibility atlas.

I regard this as a useful way of identifying a susceptible set of loci. Treating either ranking as a developmental clock would go beyond the evidence. The studies differ in the cells measured, their preparation and the time window. Even the contributions of the two rankings are sensitive to measurement error.

![Normal H3K27ac, cellular accessibility and adult effects](figures/history.png)

[Vector figure](figures/history.pdf) · [A, normal ChIP at the same loci](results/normal_lineage_scores.tsv.gz) · [B, snATAC signals per sex and state](results/history_balances.tsv.gz) · [C and D, estimates](results/history_figure.tsv) · [All library measurements](results/history_libraries.tsv.gz) · [Lab control rotations](results/temporal_split_effects.tsv.gz) · [Code](history_figure.py)

## A stronger test of an apparent contradiction

The lab already knows that responses depend on normal development. In [the peak-based comparison](../development/README.md) the late-to-early H3K27ac ratio rose in young Bap1 mutants and fell in adults. But [using sorted granule profiles](timing.md) it rose at both ages, with a weaker effect in adults. This could reflect different peak selection, intensity, stage, tissue or normalization. To test what mattered I reconstructed the normal profile in [Frank et al.](https://doi.org/10.1038/nn.3995) by independently aligning the four P7 and P60 ChIP libraries to mm10, the same assembly as the Bap1 study. This provides quantitative values in unselected regions, distinct from the original normal peak calls.

I started with distal regulatory regions defined by [Sarropoulos et al.](https://doi.org/10.1126/science.abg4696) in normal mouse cerebellum. I retained 36,419 with signal of at least 0.15 in the [Zhao et al.](https://doi.org/10.1038/s41556-026-02043-2) control ChIP at day 8 after labeling at P6. They are the same sites as in the preceding age comparison with the all-gene TSS filter and common coverage at the center and in the flanks. Each time I classified sites within deciles of this P14 signal, then compared the highest and lowest fifth of normal change. The comparisons use 7,290 and 7,280 sites, respectively, for each main score. A positive chromatin result means a larger ratio of signal at the high group to signal at the low group in mutants. DNA differences subtract the two groups' genotype effects. Units are log₂ for chromatin and percentage points for DNA.

| Ranking by normal H3K27ac | P12 acetylation | Adult acetylation | Adult ATAC | Adult core 5mCG + 5hmCG | Adult spatial 5hmCG |
|---|---:|---:|---:|---:|---:|
| Frank, P60 vs P7 whole cerebellum | +0.218 | +0.000 | −0.122 | +4.93 | +3.02 |
| Zhao, nominal P20 vs P10 labeled granule lineage | +0.310 | +0.197 | −0.015 | +3.30 | +2.15 |

The two rankings correlate strongly (Spearman ρ = .838). Only 12 and 2 loci fall into the opposite extreme fifths. Those are too few for the planned comparison of opposing extremes. The more informative test compares the two contrasts directly in each Bap1 library. The **Zhao minus Frank** difference in adult H3K27ac change is +0.196 [+0.130,+0.263]. The estimated difference in change of the core classified sum is −1.63 [−1.87,−1.39] and in the core-minus-flank 5hmCG comparison −0.87 [−0.97,−0.77]. The direct P12 acetylation difference is +0.092 [+0.059,+0.125]. Replacing the ratio of means with the mean log value gives −0.258 for Frank and −0.054 for Zhao in adults. Thus the ranking of the studies persists even when the signs change.

I also used a third independent reference. The [Laas et al. preprint](https://doi.org/10.64898/2026.05.05.722847) supplies ChIP and input in P7 granule precursors and P21 granule cells. The change in ChIP relative to input predicts +1.77 points in the core classified sum and +1.42 in spatial 5hmCG. The change in input alone gives +0.19 and +0.02. This supports using activation history. It does not control for all effects of tissue or preparation. There is a single deposited value per track at each location.

[All results](results/normal_effects.tsv.gz) · [Library-level data](results/normal_pools.tsv.gz) · [Direct differences](results/normal_comparisons.tsv.gz) · [Correlations](results/normal_correlations.tsv.gz)

### What remains after using common loci?

The prior strong negative result for adult acetylation does **not** generalize to all ways of defining sites that activate over the wider age range. I repeated the main analysis at 22,217 P14-active Frank DNase sites, with the same coverage criteria. The quantitative P60/P7 quintile comparison gives −0.011 for the adult ratio, while the Zhao contrast is +0.175. Among 2,444 and 849 sites selected for replicated P60-only and P7-only H3K27ac peak detection in the same universe, it is −0.471. A large contrast in the selected binary categories and a much smaller one across a quantitative ranking can coexist. The original result is especially relevant to sites that move across the detection threshold in both independent reference replicates.

## Holding one study similar exposes the other

Within each P14 decile, I also grouped sites by decile of normal change in one reference. I then ranked the sites by change in the other reference within these groups. “Higher Frank” and “higher Zhao” below each compare the highest fifth against the lowest fifth of that **conditional ranking**. They use different partitions of the same starting set, not a direct measurement of the same segment of development. Conditioning on strongly correlated scores can magnify small systematic differences.

| Adult contrast of high minus low | Higher Frank, 7,298 vs 7,219 | Higher Zhao, 7,300 vs 7,219 | Direct difference, Frank minus Zhao [95% library interval] |
|---|---:|---:|---:|
| H3K27ac | −0.282 | +0.351 | −0.633 [−0.854,−0.411] |
| ATAC | −0.166 | +0.145 | −0.311 [−0.392,−0.230] |
| H2AK119ub | +0.21 | −0.20 | +0.41 [0.27,0.55] |
| Core 5mCG + 5hmCG | +4.35 | −1.78 | +6.12 [5.34,6.90] |
| Center minus flanks, 5hmCG | +2.35 | −1.02 | +3.37 [2.82,3.91] |

The difference in adult acetylation also persists using mean log values (−0.409 vs +0.299) and at the separate set of Frank centers (−0.285 vs +0.338 with the ratio of means). This locates a source of heterogeneity that is missed when the two scores simply mark the same loci. [Direct tests](results/history_direct.tsv.gz) · [Both source panels](results/normal_effects.tsv.gz).

### Normal cell states

Both a timing difference and a cell-type difference receive some support. In the 36,419-site panel, normal mature granule accessibility at sites in the higher Frank group exceeds that in its lower group by 0.12 at P7, 0.19 at P14 and 0.63 at P63 on a log₂ scale. At P7 progenitors the difference is −0.76. At P63 among the other sampled cell classes together, it is −0.35. The two P63 mature granule estimates are +0.64 and +0.62. The selection enriches particularly for sites active in mature granule cells relative to other cells in the tissue.

The corresponding higher Zhao comparison is different. The sites have substantially *lower* normal accessibility in mature P7 granule cells (−1.07) and differentiating P14 granule cells (−1.00). They have a much smaller difference in mature P14 and P63 granule cells (−0.22 and −0.05). In the other P63 cells they have a positive difference (+0.39). These observations refine the interpretation of the [cell-state study](../lineage/README.md). They cannot establish that a particular cohort of mutant granule cells advanced faster or slower. There is one reference sample per sex and age here. The ATAC atlas also helped define the original list of positions.

### More stringent comparisons

I used overlap weighting to balance both endpoints of the opposite study, the average intensity of the study used to rank, GC, CpG and gene-start distance, Laas profiles, and the observed chromatin accessibility of several cell states. I checked each added group of features separately. After this adjustment the direct difference in genotype effects is **−0.490** for H3K27ac [−0.637,−0.344] and **+3.20 points** for the core sum [2.53,3.88]. The high Frank and high Zhao core effects separately are +2.26 and −0.94. Chromosome uncertainty for the latter is wider, −1.97 to +0.09. The row of estimates should be interpreted as a difference between rankings.

[All specifications](results/history_matched.tsv.gz) · [Chromosome influence](results/history_chromosomes.tsv.gz) · [Weights](results/history_weights.parquet) · [Balance](results/history_balances.tsv.gz)

For a final check, I matched on the Bap1 study's own controls and measured genotype effects in disjoint control and mutant libraries. This reduced the strength of the contrasts, especially for the broad age score. Across four overlapping combinations of control sets, the Frank and Zhao estimates were −0.066 and +0.187 in adult H3K27ac, +1.21 and −1.02 in the core sum, and +0.059 and −0.605 in spatial 5hmCG. The **direct differences** ranged from −0.301 to −0.206, +1.96 to +2.43 and +0.531 to +0.865, respectively. These are sensitivity ranges. Including study controls can remove part of the developmental information because that information contributes to the measured control state. Remaining overlap weights imply effective groups as small as about 1,474 for Frank and 2,021 for Zhao, and remaining levels in withheld controls are imperfectly matched.

[Held-out libraries](results/temporal_split_libraries.tsv.gz) · [Per-split differences](results/temporal_split_effects.tsv.gz) · [Direct differences](results/history_direct_splits.tsv) · [Checks of balance](results/temporal_split_balance.tsv.gz).

**Measurement error still matters.** The two nominal replicate estimates of Frank age change have rank correlation .898 on these sites. Using only one P7 and one P60 library to classify, I recover the chosen high-versus-low age difference in another pair of Frank libraries. After external adjustment the mean difference in the ranking pair is +2.02, versus +0.97 when measured on the other pair. When controlling for Frank while ranking Zhao, the weighted mean Frank score balances almost exactly in the two libraries used for conditioning. Yet it still differs by +0.46 on average in the withheld Frank pair. Thus the analysis does not isolate a pure effect of the shorter developmental phase. Even so, across the four assignments, the adjusted adult acetylation contrast is negative for Frank (−0.346 to −0.037) and positive for Zhao (+0.118 to +0.326). [All tests](results/history_repeated.tsv.gz) · [Held reference balance](results/history_repeated_balance.tsv) · [Methods, source and validation](history_methods.md)

The most informative extension is a study with multiple chronological ages in the same separately measured cell class and experimental workflow. Paired normal and Bap1 profiles at intermediate ages would help distinguish a change associated with normal activation timing from differential recovery of specific cells or regulatory elements.
