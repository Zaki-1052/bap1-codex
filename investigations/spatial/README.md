<!-- investigations/spatial/README.md -->
# A 5hmCG gain at the center can sit inside a much larger 5hmCG loss

At **3,782 adult ATAC peaks with lower accessibility in mutant cerebellum**, mutant 5hmCG was 5.15 percentage points higher at the center and 2.34 points lower 0.5–2 kb away. In both windows 5mCG rose by about 6.95 points. At 8,266 peaks with higher accessibility the 5hmCG pattern ran in the opposite direction, with smaller effects.

This offers a way to read two observations the lab had already made. A long gene can gain 5mCG while losing 5hmCG. Its regulatory elements can gain **both**. A test that pools the two scales can misstate the direction at the element of interest. The result concerns methylation on CG dinucleotides in enriched bulk cerebellar nuclei.

![Paired profiles of adult 5hmCG and both CG modifications](figures/paired_profiles.png)

[Vector figure](figures/paired_profiles.pdf) · [Individual library means](results/paired_libraries.tsv) · [100 bp profile table](results/atac_profiles.tsv.gz) · [All comparisons](results/paired_estimates.tsv) · [Plot code](figure.py)

## The same peaks, two different answers

The table gives mutant minus control in percentage points. Center is ±200 bp relative to the ATAC summit. Flanks pool both sides at absolute distance 501–2,000 bp. Each peak has at least one CpG measured in all 16 libraries in each region. Each library contributes one mean per region, weighting peaks equally.

| Adult ATAC | CG measurement | Center | Flanks | Center effect minus flank effect, 95% interval |
|---|---|---:|---:|---:|
| Lower, n = 3,782 | 5mCG | +6.94 | +6.96 | −0.02 [−0.65, +0.61] |
| | 5hmCG | +5.15 | −2.34 | +7.49 [+7.08, +7.89] |
| | 5mCG + 5hmCG | +12.09 | +4.62 | +7.47 [+6.99, +7.95] |
| Higher, n = 8,266 | 5mCG | −1.74 | −1.30 | −0.44 [−0.65, −0.22] |
| | 5hmCG | −0.85 | +1.15 | −2.00 [−2.23, −1.77] |
| | 5mCG + 5hmCG | −2.59 | −0.15 | −2.44 [−2.73, −2.15] |

The difference of the two effects uses the within-library spatial contrast. Adult uncertainty is a model-based t interval from four libraries per genotype with sex and sequencing batch included. It has four residual degrees of freedom. The small uncertainty on the mean over thousands of peaks does not extend to any individual peak. The classified sum omits undifferentiated modified calls that the vendor includes in modC. A separate [count audit](../../code/core/pack_counts.py) addresses this distinction.

Averaging over a 4,001 bp window, as in the [initial screen](results/first_pass.tsv), gives **−0.93 points of 5hmCG** at the ATAC losses, opposite to the center. The 100 bp profile crosses zero around 400 bp from the summit. The profile maximum of 5hmCG stays near 600 bp on either side in the CpG-weighted means. I see no basis here to call this physical movement of particular molecules. Also, the near equality of the 5mCG shifts in the two broad windows masks a larger local change around 200–500 bp. It is a window-specific result.

### How often does this happen?

Of the 3,782 ATAC losses, 2,993 have positive estimated center 5hmCG differences. Both 5mCG and 5hmCG rise in 2,628. At **2,218/3,782 (58.6%)** 5hmCG rises in the center and falls in the flanks. The reverse occurs at 192/3,782 (5.1%). Requiring more than two points of change each way yields 1,234 vs 19. Requiring the full four-part pattern of 5mCG gain in both windows and 5hmCG gain inside and loss outside gives 1,882 vs 23 for the complete reverse. These are signs and thresholds on point estimates. They are noisy at individual sites.

The center-minus-flank 5hmCG change is positive at 3,180/3,782 (84.1%). It is positive in **both adult batches** at 2,712/3,782. The two batches agree on the relative ordering of the individual spatial changes (Spearman ρ = 0.67). Among ATAC gains, 3,028/8,266 have a negative center and positive flank change in 5hmCG, versus 914 with the reverse. Sites without a differential ATAC call have a smaller average spatial contrast of +0.89 points. They differ in baseline information and measurement precision, so they are a descriptive comparator.

[Exact locus counts and thresholds](results/locus_signs.tsv) · [Batch recurrence](results/paired_signs.tsv) · [Batch correlations](results/batch_concordance.tsv) · [Support and denominators](results/paired_support.tsv)

## Two contributions to the 5hmCG change

Let *S* be the mean classified sum and *f* the ratio of mean 5hmCG to *S*. For a fixed region set, Δ5hmCG equals mean(*f*) × Δ*S* plus mean(*S*) × Δ*f*, where the means in this formula average the two genotype group values. This is a symmetric decomposition of a product. It estimates no rates of synthesis, oxidation or removal.

| At ATAC losses | Control to mutant *f* | From change in sum | From change in share | Net 5hmCG change |
|---|---:|---:|---:|---:|
| Center | 46.87% to 45.18% | +5.57 | −0.41 | +5.15 |
| Flanks | 32.83% to 28.19% | +1.41 | −3.75 | −2.34 |

At the center the larger pool of classified modifications more than offsets a smaller hydroxymethylated share. In the flanks the share change dominates. Thus the **amount** of 5hmCG and its **share** of modified calls can have different signs. The data do not require one TET response in the core and another in the flanks. They also cannot say whether a particular molecule bearing 5mCG later bore 5hmCG.

[Decomposition](results/composition.tsv) · [By distance](results/profile_composition.tsv) · [Calculation](geometry.py)

## Does the mutant simply look younger?

![Early and adult measurements by library](figures/development.png)

[Vector figure](figures/development.pdf) · [Control endpoint contrasts](results/control_endpoints.tsv)

At the centers of the eventual ATAC losses, controls go from 28.35% to 18.38% in the classified sum between P12 and adult. Mutants go from 29.82% to 30.47%. The genotype-by-stage contrast is +10.62 points [9.41, 11.84]. For 5hmCG alone the mutant center moves from 6.99% to 13.77%, above both control values (6.94%, 8.62%). The center-minus-flank 5hmCG contrast changes by an additional +7.69 points [7.21, 8.17] in mutants over development.

A linear mixture of the two control stage means cannot generate that adult center. A delay through an unmeasured intermediate with higher 5hmCG, different cell representation, a change in developmental trajectory, or a genotype-dependent assay effect could. Early and adult cohorts used different pipeline versions. A main effect of version can mimic an age effect. The direct interaction removes a common additive shift but remains vulnerable to interactions between chemistry, sample composition and genotype.

The P12 sites were chosen using adult ATAC. There is no P12 accessibility contrast in this calculation. “Loss” means less accessible in mutants in adult samples, not a direct observation that the sites closed during development. [Additional external comparisons](../development/) use sites identified without reference to the Bap1 phenotype.

## What other data say

A pre-specified prediction was that WGBS should show an increase in total modified CG at the ATAC loss centers and a decrease at gain centers. Conventional bisulfite data combine 5mCG and 5hmCG, so this can check the sum but cannot validate the split.

* At closing centers, all four two-by-two comparisons between pilot libraries gave a positive change over shared CG dyads, +5.71 to +10.86 points by site. Using equal peak weights gave +8.31 to +11.82. Each comparison covers only 324–1,381 peaks. Flanking effects were smaller (+2.50 to +4.67 by site).
* At opening centers, three pairwise estimates were negative and one positive (range −7.10 to +1.33 points). Restricting to sites covered in all four libraries leaves just 260 CG occurrences at 157 gain peaks and 122 at 84 loss peaks. Estimates there are −0.91 and +11.34, respectively.
* Pilot IDs 3139 and 3391 occur in adult batch 1, and 3200 and 3201 in [adult batch 2](../cohorts/README.md). The four pairings reuse two animals per genotype. This is supporting evidence from another chemistry, with all four pilot mice shared and uneven coverage. Sample 3139 is unusually high at many normally accessible centers. The sign at gain sites deserves further verification.

[Per-library read counts](results/wgbs_library.tsv) · [Pairwise identical sites](results/wgbs_pair.tsv) · [Four-way overlap](results/wgbs_all_four.tsv) · [Pilot code](wgbs.py) · [Raw-count alignment](../../code/core/pack_wgbs.py)

## Is the signal confined to a few neighborhoods?

Each of the 19 autosomes has a positive mean center and negative flank 5hmCG response among ATAC losses, and the opposite pattern among gains. The chromosome resampling interval for the mean center-minus-flanks effect at losses is +6.95 to +8.04. The mean is also positive after requiring ≥3 common CpGs in the center and ≥6 in the flanks (+7.09, n = 3,052), retaining only peaks >4 kb from the next valid summit (+7.45, n = 2,114), removing chromosomes 6 and 8 (+7.47, n = 3,359) or excluding CpG islands, proximal sites and sites overlapping CTCF reference or motif (+7.96, n = 3,103). In the small group overlapping CpG islands the effect is weaker (+1.67, n = 80).

Across the 16 pairwise choices of one mutant and one control library, the mean 5hmCG change at ATAC loss centers ranges from +4.77 to +5.66 points and the flanking change from −2.88 to −1.79. These comparisons reuse the same libraries. Only 16 assignments are possible when exchanging adult labels within sex and batch, so even a uniformly signed aggregate has a minimum two-sided permutation P of 0.125 with that restriction. The independent unit is a library or pool. A chromosome bootstrap describes a different uncertainty, variation over genomic locations at fixed libraries.

[Chromosome effects](results/by_chromosome.tsv) · [Resampling](results/genome_uncertainty.tsv) · [Sample pairs](results/paired_sample_pairs.tsv) · [Stratum exchanges](results/adult_sign_flips.tsv) · [All subsets](results/paired_estimates.tsv)

## Context and evidence limits

The lab previously profiled regulatory elements by class in `early-modality/viz_sections/section_06b_regulatory_metagene_adult.R` and compared gene DMRs with ATAC and acetylation in adult sections 12, 13 and 19. Our comparison follows the direction of adult ATAC at each element and separately tests the center, flanks and their paired difference in both ages. The [H2AK119ub peak reproduction](legacy/legacy_peaks.tsv) alone does not show this spatial distinction.

There is relevant precedent. [Mellén et al.](https://doi.org/10.1073/pnas.1708044114) examined DNA modifications and MeCP2 in cerebellar granule neurons, including flanking **CA** hydroxymethylation. [Colquitt et al.](https://doi.org/10.1016/j.neuron.2014.07.013) connected Dnmt3a with the flanking modification pattern at neuronal enhancers in the olfactory system. In a different cerebellar lineage, [Stoyanova et al., Fig. 4G](https://doi.org/10.7554/eLife.66973) found that removing TET activity after cell cycle exit can leave **both** 5mCG and 5hmCG higher at sites that normally demethylate. The result here neither proves a TET deficit nor excludes altered oxidation or further removal. A widespread fall in Tet transcripts is unsupported by the [actual adult RNA estimates](../rna/REPORT.md).

For the starting data, region definitions, code, selection history and limitations, see [methods](methods.md) and [shared preparation](../../code/core/README.md). All directions are mutant minus control unless labeled as developmental. These are exploratory, convergent observations within the Ferguson Lab cohorts.

## Why this can happen

The [same-CpG investigation](../dyads/README.md) finds that much of the very large ATAC-loss difference can be reproduced by the distribution of baseline modification. The physical profiles above are unchanged. The new tests weaken the case that the crossover alone requires different local changes in oxidation. [Frank reference and matched comparisons](../dyads/figures/starting_levels.pdf) · [Direct test at identical dyads](../dyads/figures/same_cpg.pdf). The [full modified count study](../counts/README.md) and [repeat of cell-mixture comparisons](../composition/exact.md) include additional modified calls without an assigned type.
