# Study - Asymmetry - Overview

<!-- investigations/asymmetry/README.md -->
# Where within a region does the DNA change follow H2AK119ub?

**The answer depends on distance and on which form of modified CG we measure.** At the scale of several kilobases, the side with the greater H2AK119ub change tends to gain more 5hmCG. It can have a *smaller* 5mCG change. The H2AK119ub association with positive 5mCG change is much clearer over tens of kilobases. At shorter distances 5mCG changes follow **loss of H2A.Z** and acetylation more consistently. This pattern argues for testing the lab's methylation model separately at regulatory centers, in their surroundings and across larger domains. Endpoint associations cannot tell whether deposition, oxidation, removal or another process accounts for them.

![Positional agreement and prediction over distance](figures/scale.png)

[Vector figure](figures/scale.pdf) · [Underlying split correlations](results/panel.tsv) · [Oriented measurements](results/balanced.tsv) · [Adjacent windows](results/grid_prediction.tsv.gz) · [Code](figure.py)

### A comparison within each locus

Imagine an independently chosen regulatory element. Split the flanking genomic sequence into equal left and right intervals. For each mark, the measurement is mutant minus control on the right, minus mutant minus control on the left. A change that is uniform across the whole region cancels. We oriented the region toward the side with the greater measured H2AK119ub change. Both sides could gain or both could lose this mark.

We used [normal developmental accessibility peaks](../lineage/methods.md) with the original distal protein-coding TSS filter, and compared adult Math1-Cre samples. For each distance we used the fifth of eligible sites with the largest absolute right-left H2AK119ub difference in one split of the chromatin libraries. Measurements of the normal state came from the other split and the DNA controls of one batch. We then measured the DNA response in the other batch. We alternated those assignments independently. The table gives averages over four versions of the comparison. The intervals in parentheses give the range over these versions, which reuse the same cohorts. All quantities are percentage points.

| Distance on each side | Eligible centers | Selected per split | Effective number after weighting | Relative 5mCG change | Relative 5hmCG change | Change in classified sum |
|---|---:|---:|---:|---:|---:|---:|
| 1–400 bp | 106,085 | 21,217 | 19,834–20,112 | −0.05 | +0.03 | −0.02 (−0.09 to +0.10) |
| 201–800 bp | 133,651 | 26,731 | 22,384–23,529 | −0.07 | +0.08 | +0.01 (−0.04 to +0.04) |
| 501–2,000 bp | 177,983 | 35,597 | 26,289–27,790 | −0.18 | +0.23 | +0.04 (+0.02 to +0.06) |
| 2–5 kb | 180,251 | 36,051 | 16,625–18,318 | −0.27 | +0.44 | +0.18 (+0.12 to +0.23) |
| 5–12.5 kb | 177,762 | 35,553 | 6,855–8,325 | +0.01 | +0.60 | +0.61 (+0.54 to +0.71) |
| 12.5–50 kb | 163,626 | 32,726 | 1,819–2,443 | +0.79 | +0.30 | +1.08 (+1.01 to +1.16) |

The first two bands overlap, as do the second and third. Each of the three larger bands starts one base beyond the previous endpoint. The smallest differences are poorly resolved by the chromatin assay. The cross-split correlation of the signed H2AK119ub asymmetry is 0.059 in the 400 bp arms, rising to 0.516 at 2–5 kb and 0.927 at 12.5–50 kb. The strongest spatial association of 5hmCG with accessibility at regulatory centers was demonstrated [by comparing center and flank](../spatial/README.md). It can occur in both arms simultaneously and would then disappear from this test.

### How much depends on the baseline?

A lot. In an initial analysis oriented by the first H2AK119ub split at 2–5 kb, the arm with the larger increase started **8.01 points lower** in the classified sum in adult controls. Without matching, differences in 5mCG and 5hmCG change were +0.27 and +0.89. Part of the relationship therefore involves dissimilar starting profiles. Across the baseline-balanced comparisons at that distance, 5mCG is now −0.31 to −0.23 and 5hmCG +0.42 to +0.47. These are small differences in a large population with heterogeneous individual effects. Our [additional balance on contemporaneous changes](results/balanced.tsv) gives a smaller 5mCG difference (−0.08) and +0.34 in 5hmCG. These are different comparison populations. Some of the adjustments could remove biologically important parts of the response.

At the widest distance, there is too little overlap to ask how the same comparison looks after matching changes in all other marks. Those marks nearly predict which side has the larger H2AK119ub change. I withheld estimates in all four versions with this adjustment. [Initial failure](../../logs/asymmetry_balance.log) · [Separation diagnostics](../../logs/asymmetry_support.log) · [Support by term](results/balance_checks.tsv.gz). I would not read the transition between rows as a change in the optimal distance for a specific enzyme. The width, distance, resolution, availability of comparable sites and nature of the selected changes all vary.

### A third set of chromatin libraries checks the ordering

A separate [analysis using three distinct groups](../variant/confirm.py) reserves one group of chromatin libraries for assigning the arm, one for estimating the starting chromatin and a third for validation. At 2–5 kb in [H2AK119ub](../variant/results/ub_held.tsv.gz), the validation set recovers the designated side in the aggregate in every rotation, by +0.147 to +0.192 log₂ units after baseline matching. 5hmCG differs by +0.296 to +0.400 points and 5mCG by −0.248 to −0.184. At the largest scale, 5mCG differs by +0.530 to +0.859 points. After balancing other changes at 2–5 kb, 5hmCG is +0.224 to +0.322 and 5mCG −0.096 to −0.040. A different change in the **composition** of modified CG is more evident here than a large net change.

The side with greater **H2A.Z** change shows an inverse relationship to 5mCG. We re-counted high-quality fragments from the [original alignments](../variant/results/bam_metadata.tsv), collapsed repeated endpoints and used three actual sequencing runs. At 0.5–2 kb, [all comparisons](../variant/results/z_held.tsv.gz) show the expected orientation in the withheld H2A.Z run (+0.065 to +0.139 log₂) and a lower 5mCG effect (−0.98 to −0.46 points). After additionally matching other changes the ranges are +0.047 to +0.098 and −0.63 to −0.30. This was an exploratory extension of the original comparison of H2AK119ub, H3K27ac and accessibility.

These checks make pure chromatin measurement noise less plausible. Correlated effects in unmeasured features, opposing changes in cell types, different chromatin recovery, different regulatory activity and effects of DNA modification on H2A.Z remain possible. [Variant evidence and method limits](../variant/README.md).

## Moving away from preselected centers

I divided each autosome into nonoverlapping pairs of adjacent windows, with no regulatory coordinate at the midpoint. Here the two 25 kb arms cover 50 kb together. The model predicts which side changes more in the mutant. The [original regional analysis](../contacts/cg_response.md) instead predicts the direction and amplitude at a single 25 kb bin relative to all bins. A broad effect shared by neighboring windows contributes to that analysis and cancels here.

At 25 kb, there are 42,190 eligible pairs. The table gives the average change in held-out Q² for a term added last to the model, including nuclear RNA and compartment score. A change of .01 means the improvement in squared-error prediction amounts to one percent of the measured outcome variance. A small value can reflect noisy measurements, overlap with other predictors, weak association or a poor model.

| Added measurement | 5mCG | 5hmCG | Classified sum | 5hmCG share |
|---|---:|---:|---:|---:|
| H2AK119ub | .0011 | .0123 | .0137 | .0047 |
| H3K27ac | .0151 | .0024 | .0099 | .0086 |
| H2A.Z | .0016 | .0010 | .0044 | .0005 |
| ATAC | .0012 | .0003 | .0006 | .0013 |

At 1 kb all ten terms individually add at most about .001 for the sum. At 4–8 kb, H2A.Z and H3K27ac stand out for 5mCG, and H2AK119ub for 5hmCG. At 100–400 kb the marks share much more signal. H3K27ac contributes substantially for both individual modifications. With regional RNA and PC1 the incremental value of H2AK119ub at the widest scale is near zero specifically for 5hmCG, remaining positive for 5mCG. This agrees qualitatively with a distinction between shorter and longer scales. The grid models do not by themselves show a negative 5mCG effect at intermediate scales. At 8 kb the fitted partial 5mCG coefficient for H2AK119ub is close to zero and its incremental prediction is minimal.

[All added-first and added-last estimates](results/grid_prediction.tsv.gz) · [Chromosome-level errors and coefficients](results/grid_heldout.tsv.gz) · [Direct associations and precision](results/grid_correlations.tsv) · [Window counts](results/grid_n.tsv)

**Contested H3K36 inputs.** Including the sixth pair of H3K36me2 libraries and omitting H3K36me3 leaves .0008, .0128, .0128 and .0052 for the H2AK119ub row. [All four configurations](results/histone_sensitivity.tsv.gz) include the original five-pair comparison and separate changes to each measurement. The analysis recovered those primary increments to absolute tolerance 10⁻⁸. Check the [pooling issue](../cohorts/README.md) and the [separate H3K27me3 analysis](../polycomb/README.md). Neither presence of H3K36me3 in a model nor a relationship with its signal establishes that the antibody exclusively measures the intended mark at a given locus.

## Implementation and uncertainty

* [Extraction](extract.py) uses the [shared 50 bp relative signal and common 16-library dyad grid](../../code/core/README.md). Window endpoints depend only on the center and distance. For center c and absolute distances from L through H inclusive, the left interval is [c−H, c−L+1) and the right is [c+L, c+H+1). I masked the full span against the Cre-associated exclusions and the mm10 blacklist, required zero N bases in both arms and ≥3 common CpGs per arm. The chromatin intervals were checked against direct partial-bin dot products and the DNA means against direct dyad averaging within chromosomes. [Site definitions](results/centers.tsv.gz) · [Support](results/support.tsv).
* [Contrasts](effects.py) use log₂(mean per-genotype relative signal + 0.25) and DNA fractions in percentage points, averaged over the same dyads. A larger signed shift includes a less negative effect. This is relative orientation. It is possible for the mark to decline on both sides. The [H2A.Z-family sequencing runs](../variant/results/bam_metadata.tsv) are disjoint between splits. The [other partitions](results/splits.tsv) use preassigned track numbers. Only adult ATAC and the H2A.Z family had alignment-based checks of the specific library labels at this stage. Equal numbering across different assays does not establish animal identity.
* [Orientation](direction.py) includes alternative peak sources, minimum signal, CpG support, nonoverlapping intervals, symmetrical P12 DNA and transformation sensitivities. [All such contrasts](results/oriented.tsv.gz) retain the wider and more weakly resolved tests. The ATAC difference between splits itself predicts DNA change at wide arms. Consequently, broad ATAC estimates have limited specificity to the shared genotype signal. Primary quantitative claims use the H2AK119ub comparison, for which the split difference gives much less signal.
* [Balance](balance.py) uses paired overlap weights. For each interval pair, a logistic model predicts whether the selected side is on the right from right-minus-left features. The weights are proportional to one minus the fitted probability of the observed orientation. They balance specified functions of GC, reference and measured CG support, P12 controls, control chromatin and, in the main table, opposite-batch adult DNA. The code includes squares, interactions and quantile thresholds. Baseline features come from different libraries from the selection or measured DNA effect for the same assay. The optional adjustment also balances the genotype changes of the other marks. Success on included moments does not imply equality of every joint distribution. The response remains observational.
* [Adjacent windows](paired_grid.py) use 1 kb tiles, integrating DNA weighted by the number of common CpGs in each tile. A subset was checked against raw CGs and the original 50 bp representation. The requirement of ≥5% classified modification per arm in every adult library allows estimation of share. I require complete PC1 observations at widths ≥25 kb. The [nuclear RNA counts](../contacts/code/count_rna.py) use unique high-quality fragments on each 25 kb bin. The input here is the mean of normalized counts per million per 25 kb with 0.1 added before log₂. It does not incorporate gene-level assignments or RNA from the wider neighborhood. This differs from the full regional adjustment. Pairs with any N or blacklist overlap are omitted. The fraction retained falls at the largest widths.
* [Prediction](scale.py) uses the change in the selected split and controls from the opposite split, with a separate choice of evaluation batch for DNA. Predictors change sign upon swapping arms, including the difference of the square on each side and differences of interactions. Regressions have zero intercept and ridge penalty 0.0001 on the scale of the diagonal of the training cross-product. Prediction error is computed on each excluded chromosome, normalized by the squared deviation from zero, the symmetric null. Direct augmented least-squares fits verify the analytic error for test models at 25 and 400 kb. Coefficients are standardized using training root mean square. The `first_sign` and `last_sign` fields are mean signed coefficients, not probabilities.
* Uncertainty among loci and among libraries differ. The genomic ranges use 2,000 whole-chromosome bootstrap draws with seed 312974 and fixed scores or errors. Scores for neighboring sites share windows. Reported ranges across split choices are sensitivity diagnostics. For the unweighted adult DNA calculation, a t interval uses four matched sex-by-batch contrasts. In each single-batch comparison there are only two strata and individual values are retained. The same animals and regions contribute to many tests. All findings here come from an exploratory search, and the supplied intervals do not correct for it.

## Reproduction

Run [core preparation](../../code/core/README.md), [lineage anchors](../lineage/methods.md), [spatial panels](../spatial/methods.md), [RNA bin counts and TMM factors](../contacts/reproduce.sh) and [H2A.Z metadata and alignment cross-check](../variant/README.md) first. Use a fresh output root and log label.

```bash
source research/code/activate.sh
s=research/investigations/asymmetry
"$PY" "$s/extract.py" --workers 2
bash "$s/checked.sh" replication effects direction balance paired_grid scale
"$PY" "$s/histone_sensitivity.py"
"$PY" "$s/figure.py"
```

The [initial extraction](../../logs/asymmetry_intervals.log) still underlies both runs. The first [ordered samples](results/number_splits/) are archived because H2A.Zac sequencing runs were incompletely balanced by sample number. At 5–12.5 kb using sequencing runs changes its split correlation from .218 to .563. See the [updated driver](../../logs/asymmetry_run_groups.log), [scale model](../../logs/flowcell_scale.log), [H3K36 sensitivity](../../logs/histone_sensitivity.log) and [figure](../../logs/asymmetry_figure_labels.log). I inspected the rendered PDF. The [first grid feasibility check](../../logs/asymmetry_grid_trial.log) expected more than 50 interval pairs even on the smallest chromosome at 400 kb. That threshold was unrelated to the estimator. Ten eligible pairs on chr19 passed the [direct checks](../../logs/asymmetry_grid_pilot.log) and enter the genome-wide model.
