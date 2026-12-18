<!-- investigations/nuclear/trans.md -->
# Are enhancer-rich regions less likely to contact each other?

**Yes, by a similar fraction at P13 and in adulthood in the 100 kb maps.** The normal increase in contact preference is largely preserved. A mutant brain with a weaker adult contact signal can have undergone most of the same increase. This comparison also distinguishes availability of contacts across chromosomes from preference for a particular group of partners.

![Public perturbation check and lab estimates](figures/lab100.png)

[Vector PDF](figures/lab100.pdf) · [Original source selection](README.md) · [Library estimates](results/lab100_contrasts.tsv.gz) · [Counts and expectations](results/lab100_enrichment.tsv.gz) · [Contrasts and intervals](results/lab100_effects.tsv.gz)

### A test from a separate study

The previous lab analysis found high self-association of large enhancer domains and a smaller signal in Bap1-mutant adults. It used 171 stitched domains in the lab's own H3K27ac data. We retrieved the external enhancer-dense and gene-dense contact windows of [Zhao et al., Nature Cell Biology (2026)](https://doi.org/10.1038/s41556-026-02043-2). Of 195 enhancer-dense windows, 78 overlap a lab domain. The 261 gene-dense windows merge into just 66 contiguous blocks. We combined covered bases within each class before mapping them onto each contact grid. The labels come from external data. The lab comparisons share the original Hi-C cohorts.

The primary analysis considers how often one of the external regions contacts another **on a different chromosome**. The baseline model preserves the number of contacts that each bin makes with each partner chromosome. For example, it permits a region to have many more contacts than its neighbor while asking whether those contacts disproportionately reach enhancer windows. A value of 2 indicates twice the contacts expected under that model. It does not locate the region within the nucleus.

With the same mask in all 12 maps, 350 of 388 bins touched by the enhancer reference are usable. Those retain 18.355 of the original 20.475 Mb. The gene-dense panel retains 23.8 of 26.1 Mb, 238 of 261 bins. A control example shows how the denominator matters. In adult control M1 we observed 46,010 weighted, oriented raw counts between enhancer-dense windows. Spreading contacts uniformly within each chromosome pair would predict 7,192, yielding 6.40-fold enrichment. Preserving marginal counts instead predicts 19,732, yielding 2.33-fold preference. The two directions of a pair are both represented, and fractional bin overlap makes the counts non-integer. [All 12 raw and balanced calculations](results/lab100_enrichment.tsv.gz) include the actual denominators and a second version of the uniform model averaging chromosome-pair normalized ratios.

### What changes with age?

| Comparison of enhancer self-preference | Geometric mean before | Geometric mean after | Difference, 95% interval |
|---|---:|---:|---:|
| P13 mutant vs control | 1.570 | 1.469 | −6.42% [−11.99, −0.50] |
| Adult mutant vs control | 2.425 | 2.264 | −6.62% [−10.24, −2.86] |
| Adult vs P13, controls | 1.570 | 2.425 | +54.47% [+45.29, +64.23] |
| Adult vs P13, mutants | 1.469 | 2.264 | +54.13% [+47.60, +60.96] |
| Ratio of developmental fold changes, mutant vs control |  |  | −0.22% [−6.05, +5.98] |

The contrast is clear in these libraries. Inference beyond them is limited by only three biological replicates per group, and by age being confounded with the experimental series. The smallest possible two-sided fraction among genotype allocations within either age is 2/20 = 0.10. Both age comparisons reach this limit. These are Welch-type intervals on log₂ estimates. We cannot establish that the interaction is exactly zero or resolve small changes in trajectory.

The adult preference result also holds for raw contacts (−6.06% [−11.09, −0.74]) and in each chromosome omission. Using the laboratory's own domains gives −5.50% [−9.87, −0.92]. The uniform reference gives a larger adult loss at the external regions (−9.77%), with another −3.37% in the part attributable to the regions' marginal trans contacts. The factors combine by multiplication. The larger result from the uniform reference should not all be read as loss of partner selectivity. The [25 kb cross-resolution test](#the-comparison-at-25-kb) gives similar genotype effects.

### Is this a specific failure of the Etv1-dependent process?

The current evidence does not establish that. It makes a strong prediction possible. Zhao et al. show regions that depend especially strongly on Etv1 for forming trans contacts. We asked whether these regions show a disproportionate loss after Bap1 deletion.

I mapped their Fig. 5j groups to genomic coordinates using the unique high-precision control values in Fig. 4e at day 8 after labeling. All 195 have one and only one match within 5.1 × 10⁻¹⁰, and every other candidate is more than 10⁻⁷ away. The assigned day 14 response values give the three published counts and the expected threshold for the strongest group. The day 14 *control* data vary between panels. The inferred correspondences yield within-class correlations of 0.94–0.97. The count labels in Fig. 5k differ (34, 107 and 54), and the source workbook does not identify which other criteria changed them. I do not use those counts to assign positions. [Assignment and source values](results/enh_loci.tsv.gz) · [Parsing log](../../logs/nuclear_panel_ids.log).

I tested the map using the four merged public datasets in [GSE339018](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE339018). In the 25 kb KR-balanced matrices the recalculated vs published contact scores have Spearman correlations ≥0.990 in each condition. The actual log₂ changes have correlations of 0.872 at day 8 and 0.841 at day 14. We recover a day 14 decrease at 41/41 of the strong, 103/104 of the weak, and 34/50 of the comparison group. These groups were selected by those same data. The check validates the correspondence and approximate procedure. It cannot supply independent evidence of Etv1 biology. [By locus](results/public_by_locus.tsv.gz) · [All score correlations](results/public_check.tsv) · [Sign counts](results/public_directions.tsv) · [Direct pixel verification](results/public_pixels.tsv).

For the strong versus comparison groups, the recalculated difference in log₂ contact preference with enhancer-rich regions after Etv1 depletion at day 14 is −0.168. It is −0.017 at day 8. In the lab's adult Bap1 contrast at 100 kb the ratio of these preferences changes by just −0.97% [−4.38, +2.56]. The corresponding early effect is +2.18% [+0.40, +4.00]. The genotype-by-age estimate is −3.09% [−6.39, +0.32]. These comparisons differ in cell selection, perturbation, resolution, masks and time of measurement. They argue against singling out this particular Etv1 ranking as the obvious explanation of the Bap1 network change.

### A second comparison gives a different result

The [published long-transcript lists](results/long_transcripts.tsv.gz) distinguish genes that lose expression after Etv1 knockdown from genes that gain expression, and genes that lose expression upon Brd4 knockdown. These are selected by RNA response. I tested contacts **in Bap1** between the genomic regions spanned by each list and the 195 external enhancer-dense windows. A bin contributes according to the fraction of bases spanned by the transcript union. The estimate is weighted toward longer loci. Twenty similar transcripts of one gene do not contribute the same region twenty times.

| External comparison | Transcripts / gene symbols | Adult control preference | Adult mutant preference | Adult mutant change, 95% interval |
|---|---:|---:|---:|---:|
| Lower after Etv1 knockdown | 105 / 53 | 1.327 | 1.313 | −1.05% [−3.55, +1.52] |
| Higher after Etv1 knockdown | 334 / 146 | 0.636 | 0.714 | +12.36% [+8.73, +16.11] |
| Lower after Brd4 knockdown | 165 / 92 | 1.324 | 1.210 | −8.62% [−10.23, −6.97] |

The first two sets illustrate a pitfall. A large contrast between groups can come from the *opposite* group. Here the set with higher expression following Etv1 knockdown shows a large increase in Bap1 contact preference and still has fewer contacts than expected. We cannot attribute the entire relative change to loss from the Etv1-dependent genes. A general weakening of segregation between very different chromatin states could produce this pattern.

The two groups with reduced expression after knockdown have similar **mean** preference in controls and different responses to Bap1 loss. The ratio of the first row to the last rises 8.29% [3.57, 13.22] in adults and 2.73% [1.26, 4.21] at P13. Direct interaction +5.41% [1.18, 9.82]. This comparison is exploratory. The perturbation assays distinguished FANS nuclear RNA from ribosome-associated RNA. Gene length, the distribution of baseline states, developmental change and overlap with the partner windows could differ despite these near-identical means. The [gene-by-gene comparison](../long_genes/checkpoint.md) subsequently found that which partners appear most affected depends on the masks and resolution. The difference does not show that Brd4 causes the contact change or that transcription drives compartmentalization.

## The comparison at 25 kb

At this resolution the 195 regions overlap 975 bins. The common filter retains 941 bins and 19.74 of the 20.475 Mb, compared with 18.355 Mb at 100 kb. Starting with the original 5 kb maps, I independently coarsened and balanced all 12 libraries. The six adult files match 60,000 sampled pixels per library from a separate cooler implementation. Among >100,000 common finite bins in each file, the 99th percentile absolute log₂ weight difference after removal of the median scale is <8 × 10⁻¹¹. All 12 maps have converged ICE weights and agree on raw totals with their source libraries. [Exact checks for each map](results/lab25.tsv) · [Mask support](results/lab25_support.tsv) · [Pixel counts](results/lab25_depth.tsv) · [Plot](figures/lab25.pdf) · [All effects](results/lab25_effects.tsv.gz).

| 25 kb data | P13 | Adult | Adult versus P13 |
|---|---:|---:|---:|
| Control self-preference | 1.736 | 2.876 | +65.63% [53.72, 78.46] |
| Mutant self-preference | 1.605 | 2.657 | +65.57% [57.00, 74.61] |
| Mutant versus control | −7.58% [−14.09, −0.58] | −7.61% [−13.64, −1.16] | Interaction −0.04% [−7.19, +7.67] |

The raw common-mask comparison at 25 kb also has negative point estimates, −7.29% [−17.32, +3.97] early and −6.50% [−13.09, +0.60] late. The intervals include zero. The two resolutions use the same source libraries. Thus the data favor an offset in enhancer-dense preference with most developmental strengthening retained. They provide limited evidence on the size of a small genotype-by-age interaction.

The difference between Bap1 effects at the strong vs NC Etv1 groups is −0.91% [−5.53, 3.94] in adults, consistent with the weak 100 kb result. The published Brd4-loss and Etv1-loss transcript regions start with almost identical adult preference (1.4155 vs 1.4158). Bap1 effects are −10.06% vs −0.62%, respectively. The ratio of the *Etv1 to Brd4* groups changes +10.50% [6.85, 14.27], with a +6.78% [3.56, 10.11] genotype-by-age interaction. These are the original span-weighted comparisons. The [balanced gene scores](../long_genes/results/resolution_summary.tsv) show why they do not by themselves establish a mechanism specific to a particular class of trans partners.

### What did the other perturbations do in their own Hi-C experiment?

I retrieved three additional public merged maps for Brd4 at day 8 and day 14, and Top1/2b at day 8. In the gene windows, the calculated versus published day-14 log₂ response ranks for Brd4 and Etv1 loss groups correlate at .863 and .878, respectively. The corresponding correlations of the underlying control and perturbation scores exceed .99 in both groups. The Etv1 gain set is less well recovered (change ρ = .600). Its panel provides only day 14. The day-14 Brd4 map has a different sequencing set label (B) than the released control (A). Use as a check on the public scores, with no new individual biological variance estimate.

In a shared 88,023-bin mask, the day-14 Brd4 perturbation changes preference of the Brd4-loss transcript regions for enhancer-dense partners by +.010 log₂, even though the selected RNA changes are negative. The corresponding comparison of Etv1 perturbation at Etv1-loss genes is −.080 log₂. At day 8 those changes are −.028 and −.030. This illustrates a limitation of treating changes in RNA as proof of a particular contact shift. Experimental timing, assay, cohort and perturbation differ from those in Bap1. [Control and perturbation comparisons](results/transcript_checks.tsv) · [Individual transcript values](results/transcript_scores.tsv.gz) · [Seven-map comparisons](results/public_seven.tsv.gz) · [Reproduction](reproduction.md).

## Methods

[Panel definition](panels.py) · [Coverage](results/lab100_support.tsv) · [Per-library contact totals](results/lab100_depth.tsv) · [Source files](results/lab100_sources.tsv) · [Streaming counts](network.py) · [Statistical comparisons](contact_effects.py).

Let i, j be bins on distinct chromosomes a, b, with raw or balanced counts Cᵢⱼ. Let fᵢ, gⱼ give the fraction of the bin spanned by the respective target groups. The observed count O equals the sum of Cᵢⱼ fᵢ gⱼ across all ordered trans bin pairs. Let Tₐᵦ equal their chromosome-pair total before applying the regional weights, and let nₐ, nᵦ count valid bins.

* The uniform expectation U replaces each count by Tₐᵦ/(nₐ nᵦ). The columns `uniform` and `block_mean` are, respectively, O/U and the fractional-pair-weighted mean of Cᵢⱼ divided by its block expectation. These differ in how they weight chromosome pairs.
* The conditional expectation M replaces each count by the product of its row and column trans totals **within this chromosome pair**, divided by Tₐᵦ. The `preference` estimate is O/M. The `supply` column is M/U. Their product equals O/U. This benchmark allows each bin to have a different overall contact rate with each chromosome. Conditioning on those totals removes some potentially biological change. Neither quantity is an absolute molecular abundance.
* The lab 100 kb primary maps use the same filtered set of 19,606 autosomal bins across 12 libraries, excluding partial bins and blacklist overlaps, requiring finite balancing weights within fivefold of each library's autosomal median. The alternative in the same files uses raw counts with identical masks. The public check retains all autosomes with finite positive weights separately within each file. Public scores use divisive KR. The lab matrices use multiplicative ICE weights. The code checks the HDF5 weight semantics and matches the count totals to the independent 5 kb source audit or converted map identity. Block matrices recover all incident counts from both endpoints. Empirical checks cover symmetry of the block sums, equality to the directly accumulated group counts and exact recovery of conditional marginals.
* We use one log₂ estimate per sample. Genotype, development and direct interaction contrasts use Welch–Satterthwaite limits across the corresponding independent libraries, exponentiated for percent changes. These describe model-based uncertainty with very small n. The `omit` series removes a chromosome and all its incident pairs. The minimum and maximum in `min_jk` and `max_jk` are log₂ sensitivity values. They do not represent a further set of animals. A within-stage two-sided allocation check uses all 20 assignments. There is no search-wide multiplicity correction. See [all comparisons](results/lab100_effects.tsv.gz), including those that did not look promising.
* Public maps are aggregates. The comparison with the public figure uses the mean of balanced, block-normalized scores over valid bases of each source region. The scoring and placement differ slightly from the authors' Matlab analysis. Small numerical differences remain. Day 8 and 14 after electroporation at P6 correspond to P14 and P20. The lab age labels P13 and adult refer to separate cohorts.
* See [the reproduction steps and logs](reproduction.md). I inspected the rendered figure for axis direction, mark labels and uncertainty intervals.
