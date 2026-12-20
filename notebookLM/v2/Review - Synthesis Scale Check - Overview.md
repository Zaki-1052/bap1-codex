# Review - Synthesis Scale Check - Overview

<!-- reviews/synthesis_scale_check/README.md -->
# Where the adult 5hmCG contrast grows

**The adult 5hmCG contrast widens within the highest fifth of genes by P20 H3K27ac. Across the other four fifths combined, the mean change is close to zero.** Comparing high with low genes instead gives a pronounced narrowing. A second external reference gives the same directions for the overall changes, with a very different starting contrast inside genes. Both rankings use the same Bap1 DNA pools.

[Question and primary analysis plan](../../investigations/gene_contacts/scale_plan.md) · [Reconstructed effects](effects.tsv) · [Per-pool contrasts](pools.tsv) · [Upper-fifth check](top_summary.tsv) · [Independent arithmetic check](agreement.tsv)

## What changes with age and scale?

H is the percentage of measured CGs classified as 5hmCG. F is the percentage of classified modified CGs that are 5hmCG. Each number below is a **change in a high-minus-low contrast**, in percentage points, mutant minus control. The last column subtracts the P12 effect from the adult effect. Brackets give nominal 95% intervals from pool variation.

| Ranking and comparison | P12 H | Adult H | Adult F | Adult minus P12 H |
|---|---:|---:|---:|---:|
| P20 within genes | −0.012 | +0.352 [0.306, 0.399] | −0.621 | +0.365 [0.254, 0.475] |
| P20 between genes | −0.307 | −2.685 [−3.097, −2.272] | −4.410 | −2.378 [−2.771, −1.985] |
| P21 relative to input, within | −0.006 | +0.308 [0.245, 0.371] | −0.187 | +0.315 [0.255, 0.374] |
| P21 relative to input, between | −0.256 | −1.604 [−1.754, −1.453] | −2.803 | −1.347 [−1.489, −1.206] |

At P20 the **within minus between** H difference is +3.037 [2.578, 3.496] in adults and +0.295 [0.150, 0.439] at P12. Its age interaction is +2.742 [2.309, 3.175]. At P21 the interaction is +1.662 [1.490, 1.834]. The between-gene change is already measurable at P12 in both rankings. Age also differs in collection and preparation. The two ages cannot establish the onset of a biological effect.

The primary within-gene comparison uses 11,342 bins per tail, giving equal weight to each of 2,922 genes. The between-gene comparisons use all eligible bins in 584 genes per tail, 26,254 bins at P20 and 21,767 at P21. Limiting the within comparison to those same 1,168 genes in each ranking gives +0.898 H at P20 and +0.493 at P21. The overall directions also survive raising the minimum from 10 to 25 common CGs per bin or restricting to interiors or longer contributions.

The signal separation between fifths can differ by scale. On all 62,567 positions, the slope of the adult H response per log₂ unit of the P20 signal is +0.945 within genes and −1.393 between genes. The P21 ratio slopes are +0.397 and −2.295. These slopes use one exposure definition for both scales in each study. The two studies used different protocols and offsets. [All effects](effects.tsv).

### Is the P20 effect typical?

I took mutant minus control first at each bin within each adult sex and batch, then averaged the high and low positions for each gene. In the highest fifth of genes, 2,441 bins per tail contribute. The mean within-gene H effect is **+1.792** [1.554, 2.030] by pool and [1.698, 1.886] by chromosome. The median is +1.491. Of 584 genes, 447 have positive effects and 137 have negative effects. The two adult batches agree on positive signs in 360 genes and negative signs in 97.

The remaining 2,338 genes average −0.007 [−0.031, 0.017] by pool and [−0.075, 0.061] by chromosome. There are 1,166 positive and 1,172 negative effects, including 735 positive and 740 negative in both batches. Signs near zero are uncertain. The counts describe estimates without a significance filter. The fifth is an exploratory subdivision selected after observing the overall result. [Group summaries](top_summary.tsv) · [All 584 upper-fifth estimates](top_genes.tsv) · [Primary estimates](../../investigations/gene_contacts/results/scale_fifths.tsv).

## What the second ranking adds

With P20, H is higher at the more acetylated positions by 4.811 points in controls and 5.164 in mutants. Among the high positions the mutant loses 0.915 point. Among the low positions it loses 1.267. The wider contrast therefore reflects relative preservation. The P21 ranking gives −0.028 in controls and +0.280 in mutants. **The positive change recurs, while a pre-existing positive difference does not.** Both sets of positions lose H on average in this ranking too. [Levels by tail](mixture_arms.tsv) · [Overall contrasts](ranges.tsv).

The [P20 score](../../investigations/gene_contacts/methods.md) is log₂(mean signal + 0.05) at day 14 after P6 labeling in Zhao's controls. For P21, the external score is log₂[(IP + 0.01)/(input + 0.01)]. Changing the offset to 0.001 or 0.05 yields +0.313 or +0.308 within genes. Ranking by IP alone gives +0.336 within and −1.893 between. Input alone gives +0.029 [−0.070, 0.128] within and −0.569 [−0.628, −0.510] between. The between-gene input result cautions against attributing all separation to acetylation. Each Laas track has one sample record. The [reference designs](../../investigations/progression/methods.md) differ in sampling and preparation. The results provide no comparison of a P20 and a P21 intervention.

The identity H = S F / 100 uses S = 5mCG + 5hmCG, excluding untyped modified calls. I changed S first and then F at each position, repeated in the opposite order and averaged the contributions. For the P20 adult within-gene H change, the S contribution is +0.595 and the F contribution −0.242. Between genes those contributions are +0.712 and −3.397. With P21 the within contributions are +0.315 and −0.007. The weighted F contribution can be close to zero even when the F contrast shrinks, because S varies across positions. These identities distinguish amount and share arithmetically. The measurements cannot separate changes in chemical production, conversion, loss, tissue composition or assay behavior.

## Can a common compression of measured H account for the local result?

Consider a single nondecreasing function whose output increments never exceed its input increments. I sorted the two weighted control distributions separately. For quantile rank u let D(u) be the high quantile minus the low quantile. The greatest attainable contrast is the integral of max(D, 0), and the least is the integral of min(D, 0). Each quantile pair obeys the bound by monotonicity and the increment limit. For attainment, give the function slope one on intervals traversed by positive pairs and zero elsewhere. Sorted quantiles ensure that no negative pair crosses the interior of a positive interval. Reverse the choice for the lower bound. The code partitions the unit interval at the combined cumulative weights, and tests this approach against exhaustive slope choices in a discrete example.

| Adult within-gene H | Pooled control ceiling | Mutant contrast | Excess [95% chromosome interval] | Smallest mutant contrast vs largest single-control ceiling |
|---|---:|---:|---:|---:|
| P20 | 4.812 | 5.164 | +0.351 [0.287, 0.416] | 5.132 vs 4.826 |
| P21 relative to input | 0.240 | 0.280 | +0.039 [−0.112, 0.191] | 0.266 vs 0.249 |

The P21 excess is positive in all 19 chromosome omissions, ranging from 0.011 to 0.080. Its jackknife interval is wide. The stronger P20 result concerns the **measured** profiles. Noise in the control distribution can change the bound, and genotype-dependent recovery could change the observed contrast. Both F contrasts individually fall within the allowed adult ranges. These separate calculations do not determine whether one curve fits both scales jointly. [Bounds for each control, age and scale](ranges.tsv) · [Offset and chromosome checks](within_range.tsv) · [All omissions](chromosome.tsv).

A simple counterexample shows why the word *common* matters. Allow a separate linear slope between zero and one for each gene. Giving slope one to genes with positive control contrasts and zero to the others yields 5.654 points at P20 and 1.999 at P21. Scaling those slopes down can reproduce either observed within-gene mean separately. This construction chooses slopes using the control signs. It establishes feasibility for one aggregate contrast and says nothing about the fit to individual genes, the second scale or a biological mechanism.

### A necessary condition for one restricted cell mixture explanation

Suppose exactly two classes supply DNA in proportions 1−p and p in controls, and 1−p−δ and p+δ in mutants, with δ positive. Assume identical class-specific chemical profiles across genotypes, a common mixing fraction at all loci and exact measurement. Consider each tail's average H, 5mCG and remaining fraction (100−S). For a category with observed control level c and change d, the two class means would be c−pd/δ and c+(1−p)d/δ. Nonnegativity requires p/δ ≤ A and (1−p)/δ ≤ B, where A is the minimum c/d over positive changes and B the minimum c/|d| over negative changes. Thus δ ≥ 1/(A+B).

The P20 constraints give **at least 4.13 percentage points of exchanged DNA fraction**. The limiting categories are 5mCG among high genes and H among low positions within genes. P21 gives 3.04 points. Combining both requires at least 4.13. This mathematical lower bound uses tail averages only. It neither estimates a change in cell numbers nor shows that a single pair of class profiles could reproduce all overlapping positions. Measurement error, additional classes, changing within-class chemistry or locus-specific recovery remove the basis for using this exact limit. [Input levels](mixture_arms.tsv) · [Calculation](mixture_limits.tsv).

## Audit and reproduction

I read the [plan](../../investigations/gene_contacts/scale_plan.md), relevant implementation definitions and reported results before writing this verification. It is a separate computation using the same saved inputs. The review does not regenerate the genome grid, verify the original raw tracks, or supply a new Bap1 cohort. Thread `01a291bd-4281-7e02-b247-1034d8f22dbe` completed the check for primary Astra.

[verify.py](verify.py) joins [DNA](../../investigations/gene_contacts/results/grid.parquet), [P20](../../investigations/gene_contacts/results/scale_input.parquet) and [P21](../../investigations/gene_contacts/results/secondary.parquet) by chromosome, start and gene, using the [library key](../../investigations/acquisition/results/libraries.tsv). It computes F separately for each bin and pool. Stable sorts select floor(n/5) entries per tail, breaking ties by input order. At least six positions must remain per gene. Slopes use a pseudoinverse on gene means or weighted deviations from each gene's mean. The long subset requires 20 bins, interior requires distance ≥20 kb and the higher coverage subset requires 25 common CGs.

The P12 genotype estimate adjusts for sex through orthogonal contrasts, with five residual degrees of freedom. The decomposition averages all within-sex pool combinations. The adult estimate averages four sex-by-batch differences with three degrees of freedom. Pools in the same stratum represent different animals. Age interactions sum the variances and use Welch–Satterthwaite degrees of freedom. The P12 suffix plays no pairing role. [Cohort context](../../investigations/cohorts/README.md). For genomic sensitivity [qualify.py](qualify.py) holds selection fixed, omits each autosome and recomputes the contrasts and bounds. The interval radius is the population SD over the omissions times √18 and the 97.5th t percentile with 18 degrees of freedom. These exploratory intervals quantify separate sources of variation.

All 250,268 pairs of bin weights matched exactly. The 9,600 library values, 1,800 effect rows and 144 bound rows matched to less than 6 × 10⁻¹² absolute error across checked fields. The P20 and P21 ratio tests cover all five population definitions. The P21 IP and input checks cover the full population. [Source hashes](inputs.tsv) · [Errors by field](agreement.tsv) · [Main execution](verify.log) · [Upper fifth and sensitivity execution](qualify.log).

From the workspace root, use the [wrapper](replay.sh) with the research Python environment. Pass `verify` or `qualify` for a single stage. Rerunning replaces the local tables and logs.

```bash
bash research/reviews/synthesis_scale_check/replay.sh
```
