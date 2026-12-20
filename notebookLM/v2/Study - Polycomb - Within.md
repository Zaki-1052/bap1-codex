# Study - Polycomb - Within

<!-- investigations/polycomb/within.md -->
# H3K36me2 and H3K27me3 at different positions on one gene

**The same gene tends to accumulate less H3K27me3 in the region with the larger H3K36me2 change. The positional preference is modest.** Across 1,451 expressed long genes, the share of H3K27me3 signal on the higher H3K36me2 side drops by about 1.23 percentage points in adult mutants. Its drop at P12 is about 0.59 points.

The much larger contrast in pooled density requires care. The pooled ratio differs by −0.406 log₂ in adults. About two thirds of that difference reflects changes in the relative amount of H3K27me3 contributed by different genes. A change in position preference *within genes* accounts for the remaining third. These two phenomena can coexist. This distinction is material to the interpretation of the [initial summit comparisons](timing.md).

These analyses select regions independently of H2AK119ub gain calls, using the [25 kb units](methyl_states.md#does-the-signal-vary-within-one-gene) from the H3K27me1 study. They capture a broader part of the response to Bap1 loss. They do not establish a biochemical reaction or a direction of causality between these marks.

![Position and amount contributions near H2AK119ub gains and within long genes](figures/redistribution.png)

[Figure and direct comparison of K27me1, K27ac and K27me3 shares](position_profiles.md) · [Full-resolution PDF](figures/redistribution.pdf) · [Does H3K36me3 account for the shift?](k36_states.md)

## Region assignment and checks

I considered all 1,471 expressed genes at least 100 kb long under the GENCODE vM25 definition. I counted consecutive full 25 kb blocks from the annotated gene start and excluded the first and last complete blocks. At least 20 kb of each block must lie in the masked, disjoint coding-gene regions. In the 1,451 genes with two or more eligible internal blocks, there are 11,509 choices. Each gene contributes once per assignment. Neither the H3K27me3 result nor the number of recovered H3K27me3 reads is a selection criterion.

I split the six H3K36me2 samples per genotype into three groups using [all 36 sex-balanced assignments](code/k36_six.py). One male and one female sample per genotype define the response in each block by the mutant-minus-control difference in mean log₂(1 + normalized signal). Within each gene I select the largest and smallest changes. High therefore denotes **larger change**, which can include losing less signal. A different male and female control supply the initial H3K36me2 measurements for balancing. The remaining samples check the contrast. There are no extra biological replicates in these 36 assignments. The labels, including the fourth mutant, follow the [cohort checks](../cohorts/README.md).

To prevent a systematic preference for the 5′ or 3′ end, I compared pairs where the higher H3K36me2 change lay nearer the start with pairs where it lay farther away. The overlap weights balance the difference between the two positions in relative position, GC, CpG density, laboratory reference masking, length retained, unresolved sequence and initial H3K36me2. The two directions contribute equally. In an alternative model I also balanced P12 and adult H3K27me3 controls from half the libraries, then tested H3K27me3 changes in the unused library halves. Further models include the measured control and response of H3K27ac, H3K27me1 or both. Dependence on these measurements is informative even where they could themselves be affected by Bap1 loss.

All 36 basic position and sequence matches had support. The minimum effective number of genes was 1,259. Average separation was 84 kb. The nominated H3K36me2 difference of +0.234 in log₂(1 + signal) recurred at +0.108 in the verification samples, range +0.097 to +0.119. In the first assignment, which uses sample indices 1 and 4 for selection, 2 and 5 for baseline and 3 and 6 for checking, 1,066/1,451 retained their H3K36me2 ordering and 731/1,451 had a smaller adult H3K27me3 log-count change on the high side. Across all assignments these counts ranged from 1,050–1,124 for H3K36me2 and 731–831 for H3K27me3. The mean percentages after weighting are 72.7% and 54.7%. A strong average difference in the amount of signal has limited power to determine the order at one gene.

[Windows](results/me1_blocks_positions.tsv.gz) · [Exact measured bases](results/me1_blocks_parts.tsv.gz) · [Every internal assignment](results/within_orientation_initial_pairs.tsv.gz) · [Checks](results/within_orientation_initial_support.tsv.gz) · [Summary](results/within_orientation_initial_summary.tsv) · [Averaged block weights](results/within_orientation_initial_weights.tsv.gz) · [Implementation](code/within_orientation.py)

## What happens at the two positions?

I used the same genomic weights for all libraries. For each gene its two sides have equal weight. Averaging the assignments permits one block to contribute some weight to each side. The first outcome below is log₂ of the high-side mean density divided by the low-side mean density. A separate comparison uses the mean paired difference in log₂(density + 0.025). Density counts properly paired autosomal fragment midpoints with minimum mate MAPQ 30 per kb per million passing fragments.

| Assay | Genotype effect on log₂ ratio of means [library interval] | Chromosome interval | Effect on mean log₂ density differences [library interval] |
|---|---:|---:|---:|
| P12 H3K27me3 | −0.172 [−0.265, −0.080] | [−0.218, −0.125] | −0.043 [−0.056, −0.029] |
| Adult H3K27me3 | −0.406 [−0.484, −0.327] | [−0.461, −0.352] | −0.083 [−0.103, −0.064] |
| Adult minus P12 | −0.233 [−0.334, −0.132] | [−0.286, −0.187] | −0.041 [−0.061, −0.021] |
| Adult H3K27me1 | −0.075 [−0.093, −0.056] | [−0.093, −0.054] | −0.039 [−0.053, −0.026] |
| Adult H3K27ac | +0.097 [+0.075, +0.118] | [+0.055, +0.135] | +0.088 [+0.063, +0.113] |

The library comparison estimates genotype differences in each summary using collection and sex where estimable. The two age groups for H3K27me3 have four controls and four mutants each. The age contrast uses the sum of the age-specific variances, with Welch–Satterthwaite degrees of freedom. The chromosome intervals use 3,000 draws over the 19 autosomes with all library measurements and weights held fixed. These address separate sources of uncertainty.

Excluding repeated endpoints gives −0.399 for H3K27me3 in adults and −0.229 for the age contrast. Including the first and last 25 kb blocks in the assignment gives −0.525 and −0.299, respectively. The paired reanalysis of 2 million spots per adult H3K27me3 library gives −0.383 on the original reference versus −0.373 on the full reference. [Paired reference comparison](reference_check.md)

After balancing for both H3K27me1 and H3K27ac control levels and changes, and an independent H3K27me3 baseline at both ages, H3K27me3 differences persist in both unused library halves. In the first assignment of H3K27me3 controls the effect in adults is −0.322 [−0.505, −0.140] with age difference −0.252 [−0.431, −0.072]. In the other assignment they are −0.384 [−0.627, −0.140] and −0.301 [−0.403, −0.200]. These smaller subsets support direction and give limited precision. The held H3K36me2 contrast remains +0.093. The balancing variables are log-transformed combinations of sample measurements. This does not force equality of every raw count or every signal distribution.

[Effects and alternative specifications](results/within_orientation_initial_effects.tsv) · [Per-library values](results/within_orientation_initial_samples.tsv.gz) · [Cross-check of the other H3K27me1-based nomination](code/me1_within.py)

## Could two or five genes account for it?

No. I computed the exact leave-one-gene change in the log-ratio response for every gene. I then removed the two or five most influential genes by the absolute shift in either the adult result or the age difference. This keeps the original selection and weighting, excluding all mass at the omitted genes. The weights change neither location nor direction in the others. The deletions are diagnostics chosen after observing the signal.

| Ranking for removal | Genes remaining | Adult contrast [library interval] | Adult minus P12 [library interval] |
|---|---:|---:|---:|
| None | 1,451 | −0.406 [−0.484, −0.327] | −0.233 [−0.334, −0.132] |
| Adult, highest two | 1,449 | −0.388 [−0.458, −0.317] | −0.231 [−0.320, −0.143] |
| Adult, highest five | 1,446 | −0.366 [−0.434, −0.298] | −0.216 [−0.302, −0.130] |
| Age difference, highest two | 1,449 | −0.405 [−0.484, −0.326] | −0.248 [−0.342, −0.154] |
| Age difference, highest five | 1,446 | −0.406 [−0.483, −0.329] | −0.255 [−0.343, −0.167] |
| Adult, highest 50 | 1,401 | −0.330 [−0.409, −0.252] | −0.207 [−0.294, −0.119] |

The first five by adult influence are Pex5l, Enox1, Esrrg, Pde4d and Pbx3. By age influence they are Grik3, Kcnip1, Col27a1, Enox1 and Iqsec3. Removing the 146 genes with highest total H3K27me3 density of their selected regions across adult libraries gives −0.350 [−0.469, −0.230]. Restricting to the 1,200 genes without overlap of any selected position with any adult control or mutant H3K27me3 consensus peak gives −0.217 [−0.279, −0.155] and age difference −0.172 [−0.233, −0.111]. Peak overlap refers only to eligible measured bases within the blocks, and the exclusion uses the outcome itself.

[Gene contributions and ranks](results/within_influence_genes.tsv) · [All removal and control-density comparisons](results/within_influence_effects.tsv) · [Block memberships](results/within_influence_blocks.tsv.gz) · [Per-library components](results/within_influence_components.tsv.gz) · [Code](code/within_influence.py)

## How a change across genes affects a position comparison

The log₂ ratio of mean densities can change even where no individual gene changes its ratio of one position to the other. Suppose two genes have the same genomic weight. One has its signal mostly on the higher H3K36me2 side, the other on the lower side. If the second gene gains more signal overall, its contribution to the numerator and denominator increases. The pooled ratio falls even if neither gene changes its own preference.

I separated those two sources arithmetically. Within each library, define p for every gene as the share of its measured signal on the higher H3K36me2 side. Let w be its share of the total signal across all genes on both sides, including the fixed genomic weights. The pooled fraction P equals the sum of w times p. The original log₂ ratio equals log₂(P/(1−P)). Between a control and a mutant sample, the change in P is exactly the sum of two terms.

* The **within-gene term** is the sum of each gene's change in p multiplied by its average w.
* The **amount term** is the sum of each gene's change in w multiplied by its average p.

I scaled both terms together by the slope of the line joining the two observed fractions on the log₂ odds scale. The result adds to the observed change in the log₂ ratio. I averaged over all 16 control-mutant comparisons at each age. The 16 are a way of decomposing one comparison of four mutant with four control libraries. Treating them as independent animal pairs would underestimate uncertainty. The intervals in this table are chromosome jackknife intervals.

| Source of pooled difference | P12 | Adult | Adult minus P12 |
|---|---:|---:|---:|
| Within genes | −0.081 [−0.103, −0.059] | −0.139 [−0.161, −0.116] | −0.057 [−0.077, −0.037] |
| Relative amounts across genes | −0.091 [−0.131, −0.051] | −0.267 [−0.324, −0.210] | −0.176 [−0.230, −0.121] |

The amount term accounts for about 66% of the observed adult log ratio and 75% of the age difference under this symmetric allocation. The split is descriptive. It is not a decomposition of underlying biological causes. The within-gene term retains a dependence on signal strength through the average w. A direct comparison fixing the genomic weights alone gives a decline of 1.229 percentage points [0.712, 1.746] in the adult share on the higher H3K36me2 side. The corresponding P12 decline is 0.593 points [0.337, 0.849]. The difference is 0.636 points [0.216, 1.056]. With equal weights across genes the adult decline is 1.037 points.

Where both positions had zero counts in one library, I assigned that gene the other library's p for the comparison, so it contributed no within-gene change. At most one P12 gene and 12 adult genes had a zero denominator in any library. Giving all such missing fractions a value of one half gives an adult decline of 1.232 points and age difference of 0.643 points. Under the joint H3K27me1 and H3K27ac balance in the two held comparisons, the within-gene terms remain −0.139 and −0.142 in adults.

[Exact decompositions](results/within_contribution_initial_summary.tsv) · [Per-gene terms](results/within_contribution_initial_genes.tsv.gz) · [Control and mutant combinations](results/within_contribution_initial_samples.tsv.gz) · [Implementation](code/within_contribution.py)


## Sensitivity to the uncertain sample label and the sex distribution

I removed both members of H3K36me2 group 4 from selection, baseline and validation. The remaining samples allow 12 assignments with a male and female of each genotype for selection, a disjoint male and female of each genotype for validation, and the unused male control for the baseline. The mean held K36me2 contrast is +0.106. The observed H3K27me3 ratio contrast remains −0.406 [−0.492, −0.319] in adults and −0.239 [−0.347, −0.131] for the age difference.

I also selected positions using male samples alone and tested the K36me2 ordering in females, or the reverse, balancing for mean K36me2 levels pooled over both genotypes. The independent response differences are +0.116 in females and +0.117 in males. The adult H3K27me3 ratio effects are −0.504 [−0.616, −0.393] for the male assignment and −0.483 [−0.574, −0.392] for the female assignment. All adult H3K27me3 libraries are male, so the result tests how the K36 assignment generalizes across sexes. It cannot demonstrate female adult H3K27me3 responses.

For another sensitivity I used all six pairs together to identify H3K36me2 extremes, balancing for the genotype-pooled mean. I repeated the assignments for all 240 labelings preserving genotype counts within sex and date of birth in that assay. The actual assignment gave the most negative adult H3K27me3 effect on both the pooled ratio and mean log scales. Two of 240 labelings, including the observed one, gave an age difference at least as negative on the ratio scale. With the original split weights held fixed, the measured H3K27me3 labeling gave the most negative effect of the 24 allocations in each age group within sex and collection. Complementary assignments reverse each sign. These ranks describe the result relative to label changes. They do not assert that the alternative allocations would be equally likely under a null experiment or account for the preceding genomic search.

[Sex and omission estimates](results/within_labels_effects.tsv) · [K36 validation support](results/within_labels_support.tsv) · [Assignment ranks](results/within_labels_ranks.tsv) · [K36 labelings](results/within_labels_k36.tsv) · [K27 labelings](results/within_labels_me3.tsv) · [Code](code/within_labels.py)

## Does the local RNA change at the same positions?

Among 1,439 genes with sufficient supported intronic sequence in a K36-selected pair, the local change in host-strand RNA differs by −0.009 [−0.017, −0.001] log₂ across the seven adult control and seven mutant libraries, with chromosome interval [−0.022, +0.003]. Holding gene weights fixed, the share of intronic RNA on the higher K36me2 side changes by only +0.007 percentage points [−0.117, +0.131]. This leaves little evidence that the difference in position preference in H3K27me3 simply follows a corresponding positional change in host RNA abundance. Other features of transcription and RNA processing remain possible. [Stranded RNA methods, counts and sensitivity](within_rna.md)


## What if each measured activity profile must match?

The earlier adjustment balanced summaries, leaving small differences on the arithmetic scale. For a more stringent test I added the raw density and, separately, log₂(density + 0.025) in **each** H3K27me1 and H3K27ac library. I also balanced both scales in the designated half of the H3K27me3 controls at both ages. The unused H3K27me3 samples supplied the outcome. The H3K36me2 assignment and orientation procedure were unchanged. All 36 fits in each version converged. The smallest effective number of genes was 955. The maximum absolute difference among all the matched raw or log-transformed library means was below 10⁻¹².

| H3K27me3 half used for balance | Held K36me2 change | Adult H3K27me3 [library interval] | Adult minus P12 [library interval] | Within-gene part of adult contrast [chromosome interval] |
|---|---:|---:|---:|---:|
| A | +0.082 | −0.273 [−0.508, −0.037] | −0.200 [−0.433, +0.034] | −0.119 [−0.153, −0.085] |
| B | +0.081 | −0.307 [−0.702, +0.088] | −0.240 [−0.488, +0.008] | −0.118 [−0.144, −0.093] |

The ratio effect diminishes, as does the separation on the held H3K36me2 measurement. The two estimates of the positional part are close. Both smaller H3K27me3 cohorts contain just two controls and two mutants, making library-based age comparisons imprecise. These results make a simple explanation based on different average H3K27ac and H3K27me1 counts less likely. The data can still differ in local distributions and cell types and the adjustment includes measurements downstream of Bap1 deletion.

[All 36 assignments](results/within_adjusted_initial_pairs.tsv.gz) · [Averaged weights](results/within_adjusted_initial_weights.tsv.gz) · [Balance and support](results/within_adjusted_initial_support.tsv) · [Per-variable comparisons](results/within_adjusted_initial_imbalance.tsv.gz) · [H3K27me3 changes](results/within_adjusted_initial_effects.tsv) · [Within-gene components](results/within_adjusted_initial_decomposition.tsv) · [Code](code/within_adjusted.py)

