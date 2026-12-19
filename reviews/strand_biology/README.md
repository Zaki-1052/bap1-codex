<!-- reviews/strand_biology/README.md -->
# What a difference between the two strands can tell us

**The strongest finding is a change in the strand distribution of modified CpG in the adult conditional genotype.** Among CpGs with a strong sequence preference in regions of ordinary gain, the side favored by a DNMT3A assay averages 3.57 percentage points less modification in mutants. The other side averages 0.37 points less. The corresponding fitted slope decreases in all four sex-by-batch comparisons, including both female pools from outside the pilot. These experiments establish a pattern of strand frequencies in granule-enriched cerebellar DNA.

The enzyme interpretation is still open. In my [reanalysis of a purified DNMT3A reaction](enzymes.md), the same sequence rule predicts which side of a linked pair carries modification. The model also assigns a positive coefficient to the DNMT1 score in both DNMT3A reactions, despite DNMT1 having no assigned role in that assay. The coefficients measure resemblance to experimental preferences. They cannot count enzyme contributions.

[Closest prior studies](literature.md) · [Independent TET3 data and figure](tet.md) · [Methyltransferase controls](enzymes.md) · [Alternative explanations and tests](tests.md) · [Search and reproduction](methods.md) · [Proposed records](handoff.md)

## What is already established?

* **Asymmetric molecules occur in normal cerebellum.** [Halliwell et al., Fig. 4](https://doi.org/10.1038/s42003-025-07681-0) read both strands of individual DNA molecules. In their data, the largest class with two different bases is 5mC opposite 5hmC. Both contribute to the bisulfite-protected total, so that class alone produces no total strand difference. Their joint measurements are distinct from the [strand averages available here](../../investigations/nanopore/inputs.md).
* **A genomic strand can be favored repeatedly in neurons.** [Patiño-Parrado et al., Fig. 5](https://doi.org/10.1093/nar/gkx518) observed preferential loss of bisulfite protection on the sense strand at a short imprinted region in P15 mouse cortical neurons. Studies of active gene bodies report biases in 5hmCG and 5mCG with conflicting strand labels. [Wen et al., Figs. 5–6](https://doi.org/10.1186/gb-2014-15-3-r49) and the [Xu et al. preprint, Fig. 2](https://doi.org/10.64898/2026.02.18.706675) found reciprocal changes with little corresponding signal in total protection. Their orientation follows transcription.
* **Local sequence can make the two strands behave differently.** [Lin et al., Fig. 6](https://doi.org/10.1128/MCB.22.3.704-723.2002) documented this in vitro for murine Dnmt3a. In mouse ESCs, [Ravichandran et al., Fig. 6B–C](https://doi.org/10.1126/sciadv.abm2427) measured different rates of loss of total protection for a sequence and its reverse complement during TET3 induction. [Mukamel et al., Fig. 5](https://doi.org/10.1038/s41594-022-00885-6) used both strand preferences to predict average methylation in developing epiblast models.

What looks distinctive in the [normal analysis](../../investigations/direction/README.md) is that **the sign of a sequence-oriented difference in total modification depends on the independently classified developmental direction of the region**. This is an average across matched sequences at different positions. It does not establish that the two strands exchange rank over time at each CpG. The effect is largest in younger adult data, recurs under different chemistries, and is detectable within single granule nuclei. Those nuclei can supply reads from different homologs.

The [Bap1 comparison](../../investigations/em_strands/README.md) adds evidence that the difference contracts in a genetic model, including in regions where the mean rises. I found no earlier test of this particular combination in the [search performed](methods.md). I would avoid a priority claim.

## An internal check using the two chromatin groups

The difference in **means** between two disjoint groups increased at the same time as their within-CpG strand differences decreased. A single common linear change of scale with an offset cannot do both. This argument applies even if a different scale is allowed for each sex-by-batch pair.

I used the [reported estimates](../../investigations/em_strands/results/sides.tsv.gz) for the same strong sequence comparison, with at least three observations on both strands in all eight libraries. For any model of the form `mutant = a + b × control` common to sites and strands, each pairwise difference must be multiplied by the same b. These are ratios of average differences in points.

| Difference | Control | Mutant | Required b, chromosome interval |
|---|---:|---:|---:|
| Mean in lower H3K27ac group minus mean in higher H3K4me3 and RING1B group | 10.10 | 27.75 | 2.747 [2.314, 3.180] |
| Favored minus other strand in lower H3K27ac group | 4.52 | 3.28 | 0.726 [0.640, 0.812] |
| Favored minus other strand in higher H3K4me3 and RING1B group | 7.78 | 3.36 | 0.432 [0.363, 0.501] |

The first multiplier exceeds the second by 2.021 [1.548, 2.494] and the third by 2.315 [1.858, 2.771]. All four pairwise comparisons have the same ordering. Thresholds of one or five calls give the same qualitative result. The two groups contain 1,769–1,823 and 941–992 CpGs per primary screen. I used the project's 19 chromosome omissions and kept all donors, site definitions and the analysis choice fixed. This is a post hoc model check on the original measurements. [Ratios, uncertainties and individual pairs](affine.tsv) · [Calculation](affine.py) · [Verification](affine.log) · [Source counts](../../investigations/em_strands/results/figure_strands.tsv)

An assay error that uniformly attenuates all strand differences could still accompany a separate true change of means. Likewise, a biological process could add a site-dependent offset to each strand. Real mixtures have locus-specific cell profiles. The [empirical contraction test](../../investigations/em_strands/models.md) specifically allows the average at each site to change freely. Its success in predicting part of the gap change is consistent with this check.

## What changes when the chemistry is resolved?

[The added evoC comparison](tests.md#the-additional-evoc-measurements) on common, strongly oriented gain sites gives a 3.11-point contraction, with 2.28 points assigned to 5mCG. For the additional contraction at higher H3K4me3 and RING1B relative to lower H3K27ac, 5hmCG contributes the larger point estimate. The direct comparison of the two contributions in this smaller subset is imprecise. The chemistry of a group difference can differ from the chemistry of the average response.

## Limits on the mechanistic claim

The EM panel samples four matched pairs of pooled libraries. The 24 contributors also enter adult evoC and the four male pilot mice recur in EM. The stronger effect in normally gaining regions is clearest in absolute units, with weaker evidence for a larger fractional contraction than at stable sites. The H3K4me3, RING1B and acetylation groups use adult mutant measurements. The data cannot separate cell-state changes, Cre-associated effects, direct action of BAP1, substrate supply, oxidation, repair or copying of one modified strand to the other.

The [age comparison](../../investigations/em_strands/age.md) makes a useful distinction. A strand with the larger age increase tends to be relatively spared in Bap1 mutants. At those positions the two-strand means move in opposite directions. A single general advance through normal aging therefore does not explain the joint pattern. A smaller gap can also occur while the two sides still differ substantially in 5hmCG.

*Review scope.* I inspected the stated analyses, study designs, results tables and literature. The numerical work here reanalyzes public reference experiments and tests a restriction on reported EM summaries. I did not rerun the full laboratory pipeline. Subsequent laboratory tests of these profiles should be evaluated separately.
