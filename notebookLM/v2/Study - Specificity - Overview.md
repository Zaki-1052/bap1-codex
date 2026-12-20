# Study - Specificity - Overview

<!-- investigations/specificity/README.md -->
# The spatial 5hmCG response follows accessibility in both adult collections

At independently defined regulatory sites, rank the adult ATAC genotype changes using one set of three control and three mutant cerebella. The second collection recovers a similar trend. At the end of the ranking with the greatest accessibility loss, 5hmCG rises in the center and falls in the flanks. At the other end the average pattern reverses. **The difference in this spatial shift between deciles is about 9.4 percentage points** in both directions of the sample split.

The relationship persists after matching control signal, sequence and starting chromatin. Accounting for the change in H3K27ac makes a substantial difference. Matching H2AK119ub change alone has little effect on this comparison. The analysis tests genomic associations and leaves the causal order unresolved.

![ATAC split collections and CG modification](figures/specificity.png)

[Vector figure](figures/specificity.pdf) · [All deciles and positions](results/split_effects.tsv) · [Library values](results/split_libraries.tsv) · [Overlap-weighted contrasts](results/overlap_effects.tsv) · [Earlier analysis of both ATAC directions](../spatial/README.md)

## A test that does not require the lab's differential regions

We started with [loci from Sarropoulos et al.](../lineage/README.md) measured in normal cerebellar development. We included all 176,245 distal autosomal candidates passing masks and with CG measurements in both center and flanks. This includes sites across many cell types without requiring state-specific detection. I used the raw [ATAC alignments](../fragments/README.md) of the 12 adult libraries, each from the March or July collection. The two collections differ in date, age range and depth. Each has three control and three mutant libraries.

For the main comparison, I required at least ten unique high-quality ATAC fragment midpoints per 10 million usable fragments in the central 401 bp, averaging across the six **ranking** libraries. I divided sites into ten equal groups by their ATAC change and tested the other collection on the same coordinates. I evaluated both lower and higher signal directions regardless of methylation.

| Ranking collection | Eligible sites | Sites at each extreme | Lower extreme, 5hmCG center / flanks | Higher extreme, 5hmCG center / flanks | Difference of spatial effects |
|---|---:|---:|---:|---:|---:|
| March | 37,983 | 3,799 | +5.27 / −2.00 | −0.84 / +1.31 | +9.41 |
| July | 35,694 | 3,570 | +5.18 / −2.00 | −0.82 / +1.44 | +9.45 |

The units are percentage points of 5hmCG at the matched dyads. The difference subtracts the center-minus-flanks change of the higher-ATAC decile from that of the lower one. In the March ranking, 92.4% of the bottom decile also has lower estimated ATAC in July and 92.3% of the top decile has higher ATAC. With July as the ranking sample the corresponding numbers are 87.8% and 97.0%. Spearman correlations across all eligible loci are 0.631 and 0.648. **Every held-out mutant library has a lower ratio of bottom to top signal than every held-out control library** in both directions of the split. This comparison cannot be guaranteed by discovering ATAC differences in the ranking libraries.

The procedure picks up a continuum. In the March ranking the first five groups give spatial 5hmCG changes of +7.27, +3.42, +2.31, +1.36 and +0.77 points. The last group's estimate is −2.14. The P12 contrast in those first and last groups is only −0.19 versus −0.66. These are positions selected by the adult ATAC comparison. The P12 calculation uses P12 DNA and does not observe P12 ATAC.

The two directions reuse the same evoC measurements, with four adult libraries per genotype. They also reuse the same two ATAC experiments with different roles. This establishes independent recurrence of the accessibility gradient and reproducibility across computational choices. It is not independent replication of the entire DNA result.

**Where it weakens.** The difference of spatial effects is smaller with a more inclusive coverage cutoff. Requiring only two normalized fragments instead of ten gives +3.32 and +4.55 on the same reference. Ranking ±500 bp rather than ±200 bp with the ten-fragment cutoff gives +6.58 and +7.87. The independently defined Frank DHSs give +9.55 and +9.38 under the original choices. Weak sites have noisier measurements and may also differ biologically. [All support counts](results/split_support.tsv) · [Every contrast](results/split_contrasts.tsv) · [Other marks in these groups](results/split_marks.tsv).

## Same starting context, different outcomes

A reviewer suggested the [spatial comparison](../spatial/README.md) could reflect sequence context, baseline signal, or assay chemistry. I used the lab's full tested ATAC population in a separate analysis. I compared the 3,782 ATAC losses and 8,266 gains in turn with 24,194 other sites having FDR ≥0.05 and |ATAC Fold| ≤0.10. The latter are small point estimates. The experiment does not establish that their true effect is zero.

The table gives the difference between the weighted groups in adult mutant minus control 5hmCG, center minus flanks. Positive means a larger spatial shift in the selected group. Each row has a different weighting and a different comparison population.

| Balanced features | ATAC loss vs small, 95% interval | ATAC gain vs small, 95% interval |
|---|---:|---:|
| Sequence, CG support, annotations and control ATAC | +5.79 [5.58,6.00] | −2.78 [−2.95,−2.61] |
| Above plus P12 control DNA and control chromatin | +4.47 [4.20,4.73] | −2.46 [−2.63,−2.30] |
| Second row plus H2AK119ub change | +4.47 [4.24,4.70] | −2.39 [−2.53,−2.24] |
| Second row plus H3K27ac change | +1.91 [1.49,2.33] | −1.49 [−1.68,−1.29] |
| Second row plus H2AK119ub, H3K27ac and H3K27me3 changes | +1.93 [1.63,2.24] | −1.26 [−1.46,−1.06] |

In the second row, the estimated spatial change is +6.93 in the loss group and +2.47 in the comparison group. The 95% chromosome resampling range for the difference is 3.96–5.03. The difference persists in two additional tests balancing adult control 5mCG and 5hmCG using only controls from the opposite batch (+4.08 and +4.08). In the last row, the effective sample sizes for the loss comparison fall from 3,364 and 7,455 to 2,011 and 3,722. The three-mark match retains a center difference of +3.23 points in the **classified sum**, compared with only +0.10 in the flanks. Thus signal close to the accessible center remains informative even where the broad changes are similar.

The initial difference in H2AK119ub signal change between the two groups after balancing starting chromatin was already small (−0.079 log₂ in the core). H3K27ac differed by −0.698. This comparison shows why **the association between H2AK119ub and total modification at 25 kb does not resolve the 401 bp pattern**. It does not establish that H3K27ac mediates or causes the spatial effect. Differential H3K27ac and ATAC share biology, genomic context and measurement issues. Either could occur downstream of another change. Weights from one row cannot be carried into another as a fraction of mechanism explained.

[Support and effective sample sizes](results/overlap_support.tsv) · [Balance of individual terms](results/overlap_balance.tsv.gz) · [Library-level comparisons](results/overlap_libraries.tsv.gz) · [Signed weights](results/overlap_weights.parquet) · [Study at 25 kb](../contacts/cg_response.md).

## Methods and reproduction

[split.py](split.py) counts MAPQ ≥30 fragments after collapsing repeated endpoints, at 401 and 1,001 bp around reference centers. It divides by the library's analogous autosome-wide count in tens of millions. It uses a one-unit offset for the log₂ ratio of genotype means at a site. Absolute fold values depend on the offset and library background. The aggregate ratio across deciles uses no offset. Comparisons repeat with the two normal reference panels, both collection assignments and the two signal thresholds. Spatial summaries use the same dyads across all 16 evoC libraries and identical sites within each selected set.

[prepare.py](prepare.py) extracts exact GC content and the two bases flanking each measured reference CG in genome orientation. [overlap.py](overlap.py) estimates the probability p of a site belonging to the selected group among eligible comparators by weakly regularized logistic regression. The weights are proportional to 1−p for selected loci and p for comparators. They emphasize sites that could plausibly belong to either group based on the measured covariates. The weighting scheme is a descriptive use of [Li, Morgan and Zaslavsky's overlap weights](https://doi.org/10.1080/01621459.2016.1260466). There is no assumption that ATAC labels are assigned like treatments.

The first balance includes core and flank GC, CG counts, site coverage, neighboring bases, peak width, distance to a gene start, CGI, gene body, CTCF peak and motif indicators, DiffBind control concentration and control ATAC signal in the 401 and 4,001 bp windows. The second adds early control DNA fractions in center and flanks, P12 control H2AK119ub, H3K27ac and H3K27me3 and their adult controls, adult H3K36me2, H3K36me3, Ring1B and three H2A.Z tracks. The code preserves squares, quantile indicators, interactions and all variants. Signal covariates are log₂(mean signal + 0.25). Post-genotype adjustments match changes on this scale. The largest absolute imbalance among the included standardized terms for the five main loss comparisons is below 0.0001. This does not guarantee equal joint distributions. Restricting both groups by measured baseline ATAC may also condition on noise present in the differential label. Comparisons to every remaining ATAC site and direct comparisons between loss and gain groups are retained.

Intervals use a t critical value with 3 degrees of freedom on the four sex-by-batch differences for a fixed genomic population. The adult DNA samples contribute four library observations per genotype. For the opposite-batch fits, there are only two stratum pairs in the test batch. I report their estimates and ranges separately. The genomic sensitivity uses 4,000 whole-chromosome draws with seed 992012, normalizing fixed weights within each draw and group. These two types of uncertainty answer different questions. Reported effects are exploratory and depend on the analysis selections in the [test record](../../memory/hypotheses.md).

Run the [paired spatial](../spatial/methods.md), [reference site](../lineage/methods.md) and [fragment](../fragments/README.md) stages first. From the common workspace root run

```bash
source research/code/activate.sh
s="$RESEARCH/investigations/specificity"
"$PY" "$s/prepare.py"
"$PY" "$s/overlap.py"
"$PY" "$s/split.py"
"$PY" "$s/figure.py"
```

[Preparation](../../logs/specificity_prepare.log) · [Fits](../../logs/specificity_overlap.log) · [Collection split](../../logs/specificity_split.log) · [Figure](../../logs/specificity_plot_labels.log). The joblib warning announces serial operation in this environment. These calculations are intentionally single-threaded. I inspected the rendered plot.
