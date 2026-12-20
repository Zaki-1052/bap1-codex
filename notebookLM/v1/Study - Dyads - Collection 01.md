# Study - Dyads - Relative

<!-- investigations/dyads/relative.md -->
# Relative abundance and absolute 5hmCG have different spatial profiles

**The 5hmCG fraction can increase while 5hmCG accounts for a smaller share of modified CG at the same positions.** At ATAC-loss centers, the absolute fraction increases by 5.15 points, but the same-site share falls about six points. This is important for interpreting models in which 5hmCG production, subsequent oxidation or removal changes.

[Results with plots](README.md) · [How the question arose](predictions.md) · [Outside criticism](../../reviews/dyads/assessment.md)

## A common denominator for comparing the two forms

Use the originally supplied common CpGs for this comparison. At each dyad, average the measured fractions within each genotype. Write m for 5mCG, h for 5hmCG, s = m + h, and f = h/s. A zero subscript denotes control and a one denotes mutant. The notation E below means an average over dyads and then over loci, so large intervals have no extra influence. The comparison is between bulk control and mutant estimates at each genomic position.

The initial [whole-window comparison](../spatial/README.md) used the difference in the ratio of mean h to mean s, which changed from 46.87% to 45.18% at the centers of lower-accessibility sites. Changing which sites carry modified CG can change this ratio, even if the share stays constant at each occupied site. To compare a share at the **same** positions, weight each by s₀s₁ and calculate

~~~text
weighted change in f = E[s₀ h₁ − h₀ s₁] / E[s₀ s₁].
~~~

The products are over different groups. This requires no division by tiny site-specific denominators and works when either estimated sum is zero. Such a dyad receives zero weight, so this quantity has limited relevance to sites that lack any observed modified reads in a group. A difference in weighted share alone is insufficient to describe absolute modification.

| Lower ATAC in mutant | Control weighted share | Mutant weighted share | Difference, points [95% chromosome interval] | Range across the 16 individual pool comparisons |
|---|---:|---:|---:|---:|
| Center | 49.80% | 43.78% | −6.02 [−6.66,−5.38] | −6.63 to −5.17 |
| Flanks | 32.38% | 26.65% | −5.74 [−6.14,−5.33] | −6.68 to −4.90 |

At ATAC-gain sites the weighted share rises by 2.34 and 1.79 points in the two windows. At H2AK119ub gains it falls by 1.37 and 1.12. At RING1B gains it rises by 1.82 and 1.06. All of these are estimates of composition. Each panel draws on the same eight pools and overlaps other panels. [Estimates by weighting scheme, all comparisons](results/share_estimands.tsv) · [Individual comparisons](results/share_library_pairs.tsv.gz) · [Summary](results/share_dyads.tsv) · [Implementation](share.py).

### An exact decomposition without restricting to occupied sites

Set u = 1 − s. This complement includes the few unclassified modified calls in these tracks. Since the three categories sum to one,

~~~text
E[h₁ − h₀] = E[h₁ u₀ − h₀ u₁] + E[h₁ m₀ − h₀ m₁].
~~~

The first term is the difference between two products involving 5hmCG in one genotype and the complement in the other. The second is the numerator of the weighted share contrast, on the original fractional scale. These terms describe pairings of statistically independent draws of the two genotypes at a given position. They are not observed transitions. This identity does not supply the rates or fluxes of any chemical reaction.

| Lower ATAC | Term involving u | Term involving m | Δ5hmCG |
|---|---:|---:|---:|
| Center | +5.82 | −0.67 | +5.15 |
| Flanks | +1.81 | −4.15 | −2.34 |

Both terms change markedly between windows. Highly modified CGs contribute more weight to the second term. In the center there is much more opportunity for pairing with unmodified positions. The [site-level counts](../counts/results/site_results.tsv) give an additional check on the roles of unclassified and unmodified cytosines.

## Can a uniform shift reproduce this?

For two states i and j, define

~~~text
R(i,j) = log₂ { E[i₁ j₀] / E[i₀ j₁] }.
~~~

This is a log ratio of cross-products. It differs from a ratio of aggregated state averages and from a log ratio at an individual site. If the odds of i vs j change by the same factor at every position, the factor can be taken outside the sum. That gives a falsifiable constraint on these measurements. The two genotypes need not have the same total or site-specific baseline.

| Region | R(m,u) | R(h,u) | R(h,m) | R(s,u) | R(h,u) − R(m,u) − R(h,m) |
|---|---:|---:|---:|---:|---:|
| ATAC losses, center | +1.324 | +1.535 | −0.367 | +1.417 | +0.579 |
| ATAC losses, flanks | +0.795 | +0.822 | −0.457 | +0.805 | +0.484 |
| ATAC gains, center | −0.401 | −0.397 | +0.154 | −0.400 | −0.150 |
| ATAC gains, flanks | −0.041 | +0.012 | +0.172 | −0.025 | −0.119 |
| H2AK119ub gains, center | +0.412 | +0.542 | −0.109 | +0.463 | +0.239 |
| H2AK119ub gains, flanks | +0.445 | +0.585 | −0.102 | +0.492 | +0.242 |

One multiplier for m/u and one for h/u at all sites would force the last column to be zero. In the ATAC-loss centers it ranges from +0.53 to +0.63 across the four matched pool pairs, with an aggregate chromosome interval [+0.54,+0.62]. An alternative model has a constant multiplier q on s/u and a decline in h/m at every site. That would give h₁u₀ ≤ q h₀u₁ at each position and hence R(h,u) ≤ R(s,u). In the ATAC-loss centers that inequality runs the other way. These checks argue against simple uniform transformations of the measured bulk state. A single biological process can nonetheless have heterogeneous effects. Tissue composition and genomic or assay dependence can also produce this result.

Using the two m/u and h/u factors measured in flanks of one batch to constrain the core of the other implies gains of 7.13 and 7.37 points for the two orientations. The actual gains are 12.43 and 11.76. This calculation uses the symmetric sum of opposing cross-products from the evaluation sample to set the scale. It tests a mathematical restriction on direction and relative magnitude. It is **not** a forecast from controls alone.

The proximity of R(h,m) in the two windows also has limits. At ATAC losses, the core-minus-flank difference is +0.090 [0.051,0.128] over chromosomes, while an interval over the four pool-pair contrasts spans −0.003 to +0.184. At sites called late in Frank et al. the difference is +0.022 [−0.001,+0.046] over chromosomes, but at their earlier-active sites it is −0.117 [−0.140,−0.094]. At lower ATAC sites, the finer profile shows a smaller reduction in h/m within 100 bp of the summit (−0.191) than 201–300 bp away (−0.551). It stays negative 10–20 kb away (−0.372). The peaks overlap at those distances. These are profiles of genomic associations, not inferred domains of chromatin spreading.

[All state ratios](results/state_ratios.tsv) · [Pool-pair estimates](results/state_pairs.tsv) · [Window contrasts](results/odds_windows.tsv) · [Ratio differences in the other batch](results/odds_transfer.tsv) · [Uniform model checks](results/state_transfer.tsv) · [Fine-scale table](results/distance_summary.tsv.gz) · [Code](state.py)

## Are larger amounts of modification acquired preferentially at sites rich in 5hmCG?

One clue comes from the apparent inconsistency of the three ratios. We can ask about the composition of those positions where control and mutant differ in overall modified state. For independent draws define A = u₀ s₁ and B = s₀ u₁. At a single dyad A and B are the probabilities of modification in only the mutant draw or only the control draw, respectively. A−B equals the difference in s. Neither event is directly paired on one molecule.

With an extra weight proportional to the control sum s₀, the mean control 5hmCG shares among the A and B positions are estimated by E[h₀ A]/E[s₀ A] and E[h₀ B]/E[s₀ B]. I used different pools whenever a product contained two factors of the same genotype. At the center, that difference in control share is +2.61 points [2.10,3.12] over chromosomes. In flanks it is **+6.22 [5.95,6.49]**. Yet the corresponding weighted change in share among the A positions is −3.12 and −6.94 points. Thus positions weighted toward increased modification can have **higher relative 5hmCG in controls** while showing a **fall in that share** after Bap1 loss. Other weights change these numbers, especially in centers with little modified CG.

This prompted the more direct [neighbor comparison](README.md) using the new counts. It also revealed a weakness of selecting by control amounts within very small central windows. Among the 738–772 eligible lower ATAC centers in the first such test, control groups chosen to differ by nine points of absolute 5hmCG differ by only 1.11 points when measured in the other controls. In flanks the corresponding differences are 24.56 points and 13.69 points. I trust the latter separation more. See [matched local comparisons](results/within_average.tsv), [moment results](results/composition_location.tsv), [cohort and weighting definitions](heterogeneity.py) and [notes on aggregation](methods.md).


---

# Study - Dyads - Methods

<!-- investigations/dyads/methods.md -->
# Testing agreement at identical CpGs

[Findings](README.md) · [Relative chemistry](relative.md) · [Prediction history](predictions.md) · [Computation check](../../reviews/dyads/README.md) · [Scientific criticism](../../reviews/dyads/assessment.md)

## Populations and samples

The [original grid](../../code/core/README.md) has one position per autosomal mm10 CpG dyad, measured in all 16 evoC libraries, stored in thousandths. The [exact export](../counts/versions.md) permits sensitivity analyses by count, depth, type and release. The two are distinguished throughout. The modalities are measured on enriched cerebellar tissue. A library is a pool of three mice, with four pools per genotype at each age. The adult batches each include a male and a female pool for each genotype. Each calculation uses the sample identifiers in the [manifest](../../manifests/evoc_samples.tsv). A repeated mouse within a pool, or repeated use of a pool for several genomic intervals, cannot generate additional independent samples. The current [cohort evidence](../cohorts/README.md) identifies disjoint sets of three contributing mice for adult pools.

* [Paired assay windows](../spatial/methods.md) have a valid summit, mapped signal, and coverage in both central and flank regions. Absolute distance from the summit is 0–200 or 501–2,000 bp. Thus the center covers 401 bp, the flanks together 3,000 bp. We mask both the peak and the neighborhood. These are tests at adult DiffBind peaks, including below-cutoff controls. The original lab coverage-weighted DMR calculation on the entire peak has a different unit.
* [Frank et al.](../development/README.md) supplies an independent definition of normal chromatin activity. Early or late denotes a set of lifted, distal DNase sites at which H3K27ac peaks are replicated at P7 only or P60 only. A peak absence does not establish absence of acetylation. The first calculation allows all measurable loci *per window*. Direct matched comparisons across center and flank require both windows, leading to slightly different counts. The paper did not test Bap1 loss.
* GENCODE vM25 coding bodies, normal P20 activity from Zhao et al., the early-selected 1,221 genes and 25 kb genome grid follow the [developmental comparison](../progression/methods.md). Dyad counts are **occurrences** if intervals overlap. The 25 kb partition has unique, nonoverlapping genomic bins. Genes or peaks on the same chromosome can be correlated. A genomic holdout or distinct assay measuring the same animals cannot supply a new Bap1 cohort.
* Several numbers change slightly with minimum coverage. The [exact count analysis](../counts/exact_sites.py) requires coverage as specified for all eight new adults. It gives old-grid comparisons on the exact intersection, and depth alternatives in which the adult-only grid is eligible. The [neighbor study](site_counts.py) uses the original all-stage panel, dropping positions absent in the new counts. Of 1,397,781 distinct dyads in those candidate panels, one was excluded.

## Disjoint-library contrast products

Use percentage points. For each position in a region take the vector v of the 32 observations from the 16 libraries, alternating 5mCG and 5hmCG. [moments.py](moments.py) computes both the average outer product v vᵀ and the outer product of the locus means, then sums these over regions in each chromosome. Thus the same underlying measurements can support calculations with different contrast weights. Each region has one vote unless the explicit dyad-weighted partition is used. The [region and file manifest](results/fractions_matrix.tsv.gz) identifies the retained moment arrays by hash.

For each modification the signed weights for each adult half are −1/2 for its two control pools and +1/2 for its two mutant pools. For a pair of modifications average the product of changes in the two possible directions of the disjoint halves. This gives, for example, (Δm₁Δh₂ + Δm₂Δh₁)/2. At a fixed position, the two estimates do not share molecules. Under a common effect and independent errors across halves, their expected product is the product of the true effects. If the effects differ across halves, the result still measures alignment of the two cohort contrasts. The method requires no fit to an individual CpG. Biological saturation, shared genotype biases and cell composition do not cancel. The raw product tracks direction and magnitude and is uncentered. Subtracting the product of the averaged shifts yields the covariance.

**Same, different, local and broad.** Take changes a and b over the n dyads in a region. In the [product table](results/fractions_products.tsv.gz), `site` is the mean of aᵢ bᵢ. The product of the two regional means is `locus`. Their difference is `within`. The mean over all ordered pairs with i ≠ j is (n × locus − site)/(n − 1), recorded as `other` when n ≥2. The implementation checks small sets against explicit pair matrices. [A different implementation](../../reviews/dyads/direct.py) reads original tracks and calculates products directly. A negative mean can include many positive sites, and the statistic is not a measure of the number of changing sites.

[contrasts.py](contrasts.py) also tests splitting by sex, shifts across preparations, pseudo-assignments, individual adult stratum comparisons, alternative panel definitions, and developmental contrasts. With four balanced pairs the 16 possible label flips are too few to make fine distinctions. Early data have one processing batch. I used all 16 ways to choose one pool from each sex and genotype in an early half, comparing it with the remaining four. An early result in a set selected with early DNA measurements is descriptive only.

For the [spatial partition](results/scale_plot.tsv), each of 17,586,817 measured dyads in 87,779 clean 25 kb intervals gets equal weight. Within nested 25 kb, 5 kb, 1 kb, 200 bp and single-dyad bins, replace each dyad by the mean of its bin in each library. At each step calculate the cross-product between separate batches and subtract the product at the previous, coarser level. Start with the product of grand means and end with the raw dyad product. The increments sum exactly to the centered between-batch product. The three within-mark comparisons measure reproducible variation in 5mCG, 5hmCG and their declared sum. The fourth is the covariance between changes in the two forms. Component percentages of a negative total covariance are meaningful here because the signs agree at every scale. The calculation places intervals by physical coordinate, ignores empty child bins and does not determine a unique biological length scale. Small rounding errors can make displayed percentages sum to 101.

## Rank and composition

[heldout.py](heldout.py) ranks the sites in each eligible window by change in 5mCG in one adult batch and measures changes in the other. A quarter of the positions' weight goes into each extreme even when n is not divisible by four. Ties divide the available weight at their joint rank equally, including ties spanning a boundary. If every value ties, the contrast is zero. The implementation checks the faster rank algorithm against explicit counts of higher, lower and tied positions in 1,500 simulated rankings (seed 115). These are code tests, not simulated biology. Eligibility requires four observations in the particular region. Additional checks reverse which mark is used for ranking. [Rank weights and input hashes](results/rank_inputs.tsv) · [Chromosome totals](results/rank_by_chr.tsv.gz) · [Summary](results/rank_summary.tsv).

[share.py](share.py), [odds.py](odds.py) and [state.py](state.py) use products of control and mutant means at the same positions with the identical window definitions. [The biological interpretation](relative.md) defines the measures and exact identities. In cross-batch transfer the fitted ratio r between opposing products multiplies a symmetric exposure. If the products are A and B, the change implied by that ratio is (A+B) × (r−1)/(r+1), compared with the actual A−B. The three-state restriction uses h/m ratio implied by m/u and h/u. The unrestricted model uses the separately measured pair ratios. The two-stage model tests s/u on its own with the h/m comparison reported separately. We do not reconstruct the mutant by assuming its total is observed in control samples. These are mathematical model checks on the same bulk signals.

[heterogeneity.py](heterogeneity.py) estimates third and fourth moments using different pools for repeated factors of the same genotype within a position. For example, for two control factors x and y, the default uses the average over all 12 ordered choices of different pools. I checked this arithmetic at sampled positions on every autosome against a direct evaluation of 144 ordered assignments for the two genotypes. Separate analyses use splits by batch, sex, or the other balanced partition. One sensitivity omits each matched stratum in turn. [Moment terms and chromosome sums](results/composition_moments.tsv.gz) · [Results](results/composition_location.tsv). The terms describe weighted locations. The underlying quantity is not a paired before-and-after change in the same DNA.

## Matching on adult controls

[conditional.py](conditional.py) preserves the original observations and selects controls independently of the evaluation contrasts. At each of the two batches we choose a control for assigning the baseline and retain the other control and its sex-matched mutant for evaluation. This gives four split arrangements. At baseline, use the mean of the two control fractions at each site. Within each window, assign a site 1/n of the weight of the region containing it. For a control bin with total mass a in centers and b in flanks, use a common weight proportional to ab/(a+b). Within each bin retain the relative weights of the original positions. For the two targeted distributions use common weights proportional to a or b on supported bins. A minimum of 10 site occurrences in each window defines support. Additional comparisons use one. All profiles average the same four split estimates. Cross-products within each split use the individual matched pairs from separate batches, reversing assignments of 5mCG and 5hmCG. The [stratified baseline figures](results/baseline_summary.tsv) report weights, not nonoverlapping counts. Positions enter several training arrangements. [Support](results/matched_support.tsv.gz) · [Details](results/matched_splits.tsv.gz).

[within.py](within.py) repeats the calculation within each region. A pair of windows must have at least one nonempty control bin in common. We use overlap weighting within the supported bins of that particular region, then give each contributing region one vote. The full-window comparator uses all positions in the same selected regions, preserving the set of loci for the direct comparison. Other rules vary the width of the control bin or match 5mCG and 5hmCG separately. An additional analysis compares the highest and lowest control shares inside one control bin, with separate control pools for estimation. It led to the new neighbor comparison. [All selections](results/within_counts.tsv) · [Measurements](results/within_splits.tsv.gz) · [History](predictions.md)

### Nearby positions sharing a regulatory flank

[neighbors.py](neighbors.py) enumerates all eligible position pairs under each window definition. Matching starts with the measured **full** modified fraction in the training controls and the ratio of their mean 5hmCG to mean typed modification. Both positions need a measured total from 10 to below 90 percent, a difference in that total no greater than five points and at least 20 points of separation between shares. I required unambiguous 102 bp sequence at each position. Opposite sides cannot contribute to the primary ≤200 bp comparison of flanks. We average high-share minus low-share estimates over pairs within one element before giving each element equal weight. The main table and plot use the two split directions between the adult batches. Additional comparisons use the four training choices described above.

This is an exploratory search. The full [support](results/nearby_support.tsv.gz) and [test table](results/nearby_splits.tsv.gz) contain all distance, depth, training, methylation and sequence controls. The earlier expected outcome is [recorded here](predictions.md). “Matched early” requires the P12 control 5hmCG and total modified CG to be within five points. “Matched local” requires the 102 bp neighborhoods to differ by less than 10 points in GC and at most two in CpG count. A four-base context comparison requires matching the flanking bases up to reverse complement. The “matched many” analysis combines the earlier and local rules, all adult depths at least five and a 2.5-point caliper on the training total. Some sets have fewer than 30 contributing elements. They retain the support counts without an effect estimate. Membership differs by rule. No multiple-test-adjusted discovery is claimed for this comparison. [Independent sample of 228 calculations from original counts](../../reviews/dyads/neighbors.tsv).

## Uncertainty

Except where explicitly noted, 95% intervals omit each of 19 autosomes in turn. The standard error is the square root of 18/19 times the sum of squared leave-one-out deviations from their mean, using a t multiplier with 18 degrees of freedom. Bin assignments and any fitted overlap weights remain fixed. The intervals are conditional on the biological samples and describe influence across genomic populations. Paired library intervals in distance profiles use the four mutant-control differences within sex and adult batch and 3 degrees of freedom. Ratios from the mean products across a cohort need not equal means of library-specific ratios. Both are retained. The two endpoints of a range over data splits are not confidence limits.

## Reproduction

Run the [common data preparation](../../code/core/README.md), [spatial analysis](../spatial/methods.md), [Frank reference](../development/methods.md), [25 kb inputs](../contacts/README.md) and [temporal comparisons](../progression/methods.md) first. The adult [count audit](../counts/methods.md) through audit.py and the P12 packed counts are required for site_counts.py, neighbors.py and exact_sites.py. The original BigWig contrasts split the library set within each age. They can run before the new count export is present. No trained model is required to read the stored summaries.

~~~bash
source research/code/activate.sh
d="$RESEARCH/investigations/dyads"
mkdir -p "$d/results" "$d/figures" "$WORK/retained/dyads"
"$PY" "$d/moments.py"
"$PY" "$d/contrasts.py"
"$PY" "$d/share.py"
"$PY" "$d/odds.py"
"$PY" "$d/state.py"
"$PY" "$d/heldout.py"
"$PY" "$d/heterogeneity.py"
"$PY" "$d/radial.py"
"$PY" "$d/conditional.py"
"$PY" "$d/within.py"
"$PY" research/reviews/dyads/direct.py
"$PY" "$d/site_counts.py"
"$PY" "$d/neighbors.py"
"$PY" research/reviews/dyads/check_neighbors.py
"$PY" research/investigations/counts/exact_sites.py
"$PY" "$d/plots.py"
~~~

Use a separate writable root to repeat changed input analyses. [Moment pilot](../../logs/dyad_moment_pilot.log) · [Full moments](../../logs/dyad_moments.log) · [Products](../../logs/dyad_contrasts.log) · [Weighted fraction](../../logs/dyad_share.log) · [Paired odds](../../logs/dyad_odds.log) · [Distribution constraints](../../logs/dyad_odds_states.log) · [Within-locus ranking](../../logs/dyad_rank.log) · [Heterogeneity](../../logs/dyad_composition_location.log) · [Distance](../../logs/dyad_radial.log) · [Baseline support](../../logs/dyad_overlap.log) · [Within-element check](../../logs/within_repeated_part1.log) · [Count packing](../../logs/dyad_counts_part1.log) · [Neighbors](../../logs/nearby_dyads_part1.log) · [Figures](../../logs/dyad_figures.log). I inspected both plots. The earlier [within-element run](../../logs/dyad_within.log) received status 143 at 19:45:35, simultaneously with two of the long alignment tasks. The [first site-count run](../../logs/dyad_sites_exact.log) stopped at a missing JSON import before committing the first block. The corrected run recalculated it and completed all 19 chromosomes.
