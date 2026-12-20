# Study - Nuclear - History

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


---

# Study - Nuclear - Timing

<!-- investigations/nuclear/timing.md -->
# Normal granule-cell history exposes two different DNA trajectories

**A higher adult level of modified CG has two different developmental explanations at the level of the measured trajectories.** Centers of sites that activate later normally lose 5mCG and gain 5hmCG. In Bap1 mutants, they lose less 5mCG and gain more 5hmCG. Sites more active earlier normally gain both. Mutants gain even more. The second result runs counter to a uniform delay.

![Development of DNA modification by normal activity history](figures/core_trajectories.png)

[Vector PDF](figures/core_trajectories.pdf) · [All estimates and intervals](results/timing_absolute.tsv) · [Each library](results/lineage_timing_libraries.tsv.gz) · [Plotting code](absolute_figure.py)

## How these sites were chosen

I used the [Sarropoulos atlas](../lineage/README.md) to define independently measured regulatory centers. I applied the more restrictive [all-gene start filter](../lineage/methods.md) and required at least one common measured CpG at the center (±200 bp) and at 501–2,000 bp. These comparisons all use the same loci within each history and the same CpG coordinates in all 16 lab libraries. No Bap1 effect or DMR call enters the classification.

I then added **sorted normal granule-cell H3K27ac** at P10, P14 and P20 from [Zhao et al.](https://doi.org/10.1038/s41556-026-02043-2). These are genomic profiles of cohorts labeled at P6 and measured 4, 8 and 14 days later. I used their [public condition-level ChIP tracks](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE339012) at the same 1,001 bp intervals. The source study has two, three and three control runs at these stages. The available tracks combine signal within a condition. We cannot estimate between-run variability from these tracks.

The primary analysis has 36,419 eligible sites with P14 signal ≥0.15, a cutoff chosen to enrich for activity and varied in sensitivity tests. Within each P14 decile, I compared the upper and lower fifths ranked by log₂(P20 + 0.05) − log₂(P10 + 0.05). The 7,290 **later-active** and 7,280 **earlier-active** sites have very similar P14 signal (difference in mean log signal 0.004). They differ strongly at both other ages. This definition requires relative early or late enrichment. It does not require one of the marks to become undetectable. [All assignments](results/lineage_timing_groups.parquet) · [Matching summaries](results/lineage_timing_balance.tsv.gz).

## The two shifts behind the difference

The table gives adult minus P12 percentage points, averaged equally across loci. Each stage and genotype contributes four observed pools. The last column subtracts the control change from the mutant change. The values are differences across age groups. The tissues were collected from different mice. We did not follow individual cells or methylation events.

| Activity history | Center measurement | Control | Mutant | Difference in changes, 95% interval |
|---|---|---:|---:|---:|
| Earlier | 5mCG | +4.74 | +6.89 | +2.15 [1.03, 3.27] |
| Earlier | 5hmCG | +11.07 | +11.61 | +0.53 [0.10, 0.97] |
| Earlier | Sum | +15.81 | +18.50 | +2.69 [1.57, 3.80] |
| Later | 5mCG | −24.59 | −19.93 | +4.66 [3.33, 5.98] |
| Later | 5hmCG | +6.99 | +9.49 | +2.50 [2.08, 2.93] |
| Later | Sum | −17.61 | −10.44 | +7.16 [6.04, 8.29] |

At adult centers, 5mCG + 5hmCG is **4.17 points higher** in mutants at earlier-active sites and **7.47 points higher** at later-active sites. The difference between the two changes is +3.30 [2.55, 4.05] points. It is +3.30 in each DNA batch to two decimals. At P12 this contrast is −1.17 [−1.71, −0.64]. The direct difference of those contrasts across ages is +4.47 [3.73, 5.22]. A uniform additive effect on the percentage-point scale cannot by itself explain the difference between these classes. The absolute levels, conversion properties, study batches, starting states and cell mixtures may all differ, and the adult age labels are by convention. See [cohort evidence](../cohorts/README.md). The classified sum excludes untyped modified calls.

The higher adult 5hmCG at later-active centers also accompanies a stronger spatial change. Adult 5hmCG changes at these centers by +2.40 points and in their flanks by −0.55. Earlier-active centers gain +0.75 points with −0.05 in the flanks. The center-minus-flank genotype contrast differs by **+2.15 points** between the two histories, compared with −0.05 at P12. The result recurs at other [Frank DNase positions](results/frank_timing.tsv.gz) grouped by the same independent reference, though those positions overlap some atlas sites. The two analyses use the same lab samples.

**What this resolves.** The usual gene-body observation of higher 5mCG with lower 5hmCG need not describe the centers that are biologically interesting. At later-active centers, adult mutant 5hmCG exceeds the P12 value in either genotype and also the adult control. The simplest pure lag, stopping partway between the two normal means, fails. Earlier production followed by retention, reduced removal of modified bases, greater methylation supply with continuing oxidation, altered turnover, a different mixture of cells and altered transcription could still matter. A rise in steady-state 5hmCG does not measure oxidation flux. This result does not say that a site undergoes chemical conversion in the same molecule or cell. [Relevant TET and DNMT evidence](../../literature/README.md).

## Why the acetylation comparison looks different

![Activity strength and both endpoints](figures/timing.png)

[Vector PDF](figures/timing.pdf) · [Signal and replicate data](results/strength_libraries.tsv.gz) · [All timing contrasts](results/strength_effects.tsv.gz) · [Direct tests](results/midpoint_effects.tsv.gz) · [Weight and overlap checks](results/midpoint_support.tsv.gz)

The main ratio is the mean signal at later-active sites divided by the mean at earlier-active sites, measured on log₂ scale within each lab library. Bap1 loss increases the ratio by +0.310 [0.156, 0.464] at P12, as predicted. In adults, it also increases it by +0.197 [0.011, 0.382]. The interaction is −0.113 [−0.330, +0.104]. **The expected adult reversal failed in this comparison.** The adult mutant and control means for the later-active set are 30.35 and 32.49 in relative units. For the earlier-active set they are 10.40 and 12.76. Both are lower, with a larger proportional difference in the earlier set.

The sign depends on the question. Giving every site equal weight on the log₂(signal + 0.25) scale gives +0.339 at P12 and −0.054 in adults. High-intensity sites exert more influence on a ratio of two means. The adult mutant effect on that ratio ranges from −0.169 in the first P14 decile to +0.342 in the last. Comparing the top three with the bottom three deciles gives a direct difference of +0.411 [0.271, 0.551] in adult H3K27ac, +0.167 [0.101, 0.232] in adult ATAC and −5.13 [−5.58, −4.68] points in combined center modification. The corresponding H2AK119ub difference is +0.039 [−0.012, +0.090]. This suggests strong differences among regulatory histories with similar *aggregate* H2AK119ub effects. It does not establish equal H2AK119ub at each locus.

I tested whether the intermediate age has special explanatory power. Earlier and later H3K27ac also differ between the P14-high and P14-low strata. Matching the other two ages in the extreme comparison leaves effective samples of only 45–79 sites per arm from over 2,100. I withheld those estimates. Using the upper and lower halves of P14 activity leaves effective counts of 949–1,167 per group after matching. The H3K27ac difference falls from +0.354 to +0.055 [−0.017, +0.126] and ATAC from +0.167 to +0.030 [−0.020, +0.080]. The combined DNA difference **changes sign**, from −3.60 to +0.86 [0.52, 1.19] points. Choosing activity tails afresh within P10 and P20 strata gives +1.31 [0.81, 1.81] points. The original strong contrast does not identify P14 as a unique sensitive period. The comparisons have different common support and reuse the same measurements. The smaller positive residual deserves its own check before assigning it a mechanism.

The [Frank developmental result](../development/README.md) used **peak detection at P7 and P60** in whole cerebellum. At those same positions, defining histories by the sorted P10–P20 changes again produces an adult ratio of +0.175, whereas the detection definition produces −0.509 on the subset with measured DNA. Restricting the latter to P14-active elements and matching P14 signal leaves −0.482. Among sites with H3K27ac peaks detected at both P7 and P60, the sorted-cell contrast is +0.339. Site identity alone cannot explain the disagreement. Age span, a gain or loss of peak detection versus a quantitative change, and tissue composition all differ. The conclusion that Bap1 reduces the normal contrast holds especially at elements with strong stage-specific detection. A single rule for all late enhancers is not supported.

## Did loss of Etv1 make the same sites change as Bap1 loss?

The extended-data H3K27ac comparison in the Zhao study contains 1,067 sites. I recovered 1,055 clean autosomal intervals, 559 with lower and 496 with higher H3K27ac after Etv1 depletion. Their [pooled public ChIP tracks](results/zhao_signal.tsv.gz) reproduce the direction of 1,054 of 1,055 calls (Spearman ρ = .955 for track log ratios versus the reported coefficients). This is a check on the release and extraction using the same underlying material. The published results are selected on significance.

I then tested response in the lab's independent Bap1 comparison. Both sets tend toward *less* adult H3K27ac in Bap1 mutants, with 390/559 and 338/496 negative site estimates, respectively. Taking the ratio of mean signals, the adult Bap1 effects are −0.370 [−0.467, −0.272] and −0.478 [−0.680, −0.276] log₂ units. The direct difference is +0.109 [−0.017, +0.234]. The adult H2AK119ub estimates are +0.209 and +0.213, difference −0.004 [−0.113, +0.105]. The site sets differ including in width and prior state. Similar averages do not imply similar responses at all sites.

5mCG increased at 509/556 of the first group versus 383/493 of the second among intervals with at least three measured common sites. The other 47 and 110 estimates were negative. The mean changes are +5.88 [5.13, 6.64] and +3.84 [3.06, 4.63] points. The difference of +2.04 [1.82, 2.26] in adults is opposite to the P12 difference of −0.73 [−1.16, −0.30]. Differences between groups in 5hmCG are smaller (adult −0.59 [−0.89, −0.28]). The first group starts with 50.9% 5mCG at P12 compared with 38.9% in the second, and generally acquires H3K27ac in normal sorted granule cells while the second group tends to lose it. These observations helped motivate the independent history analysis. These are differences across **whole published intervals**, not the ±200 bp measurements in the figures above.

I also compared public dependency scores log₂(control + 0.05) minus log₂(perturbation + 0.05) at other public atlas sites. After stratifying by both P14 signal and normal P10–20 activity change, the top-versus-bottom Etv1 dependency comparison gives +0.097 log₂ H3K27ac in adult mutants with −1.31 points in combined center modification. For Brd4 dependency the corresponding values are −0.274 and +1.15. These measurements are strikingly different. The perturbation tracks are condition summaries with a common comparison track and possible composition or signal recovery effects. Neither shows that Bap1 regulates the factor or vice versa. The most informative next step is a replicate-resolved comparison.

[All site estimates](results/locus_effects.tsv.gz) · [Distributions and counts](results/locus_summary.tsv) · [Direct sample-level comparisons](results/phenotype_effects.tsv.gz) · [Raw measurements](results/site_values.tsv.gz) · [Full external comparisons](results/lineage_timing.tsv.gz)

## Statistical scope

The biological unit in each test is one library. We took the signed difference inside each library first. Control and mutant labels were compared within the experimental strata where known. The DNA intervals adjust for sex and batch strata, as in the [earlier developmental analysis](../development/methods.md). The comparisons of change across ages combine separate within-age estimates by Welch–Satterthwaite variance. For descriptive developmental changes within each genotype, we used unpaired Welch limits across pooled library values, with equal representation of the sexes in both age groups. The accompanying label permutations in those cross-age rows are diagnostic only. In particular, age cohorts and processing batches differ. No permutation supplies exchangeability by construction. Contrasts of genotypes in matched age groups are more secure than age trajectories themselves.

For chromatin, the primary measurements use within-library ratios of mean normalized signal across sites. The alternate method compares means of log₂(signal + 0.25). For accessibility and the H2A.Z family, the code also uses verified collection and sequencing runs. For P12 chromatin, it uses the established preparation split. Adult H3K27ac comparisons use separate genotype variances while the public realignment is underway. Genomic coordinates are mm10, 0-based, half-open. We treated workbook interval endpoints as BED-like throughout, with [direct extraction checks](results/public_signal_checks.tsv) and original source coordinates preserved. The reference gene starts use GENCODE vM25. This investigation concerns measured loci. It does not establish a particular target gene for every regulatory interval.

The timing group and activity intensity contrasts are exploratory. We examined both the atlas and Frank centers, a range of signal thresholds, conditional groups and alternative boundaries. All comparisons are retained. The strongest- versus weakest-decile analysis and the endpoint matching followed the observation that different log transformations gave different estimates. The latter uses logistic overlap weights with polynomial, quantile and interaction terms in the log-transformed external signal, with mean balance checks within each timing group. We withheld a comparison if effective size fell below 100 or 5% of the original, or if standardized imbalance reached 0.01. The additional matched groups exclude most extreme combinations. Model intervals do not account for this search or external region selection.

[Weighting code](crossing.py) · [Support](results/midpoint_support.tsv.gz) · [Individual libraries](results/midpoint_libraries.tsv.gz) · [All point estimates](results/midpoint_effects.tsv.gz) · [Alternative anchors](results/frank_timing.tsv.gz) · [Full reproduction](reproduction.md) · [Test history](../../memory/hypotheses.md).

The [new quantitative comparison](history.md) reanalyzes raw P7 and P60 H3K27ac and compares it to the shorter window using the same regions. The two rankings largely agree. The conditional contrasts and held-out controls provide additional insight into why their Bap1 associations differ. [Figure](figures/history.pdf)
