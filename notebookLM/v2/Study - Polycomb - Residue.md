# Study - Polycomb - Residue

<!-- investigations/polycomb/residue.md -->
# A measurable loss of RNA at genes whose intragenic site remains low in H3K27me3

**At 44 expressed genes, the same intragenic site loses H3K27me1 and H3K36me3 and gains H3K36me2 in two sets of measurements. Adult nuclear RNA decreases at 35/44 of these genes and 213/716 of the other genes at FDR <0.05.** Every one of those 44 sites has a low mutant H3K27me3 level by a separate peak-level benchmark. At 21 of them, H3K27me3 nevertheless increases significantly.

**Low H3K27me3 at the site is also common in the other genes.** In the 716, 676 have a supported low endpoint, eight have a supported high endpoint, nine are uncertain and 23 lack sufficient counts. Their sites have 158 supported H3K27me3 increases and five decreases. In the 44 there are 21 increases, 23 without a supported change and no decreases. The [paired mapping check](adult.md#are-low-h3k27me3-endpoints-an-artifact-of-the-masked-genome) retains low mean endpoint signal in 44/44 sites on the full mm10 reference. [Count-model calls](results/endpoint_review_groups.tsv)

This is a small and selected part of the RNA phenotype. The 44 genes account for 35 of 248 supported decreases (14%) in a **760-gene subset**, which already requires local H2AK119ub gain. The RNA result is exploratory. I examined it after noticing the predominance of negative RNA estimates in the 44. It cannot establish why the genes lose RNA, or whether the pattern occurs within a single cell.

## How the three marks were used

The [earlier comparison](joint_methyl.md) separated changes in H3K27me1 and H3K36me2. I asked whether the same ordering occurs **when H3K36me3 also falls**. In another cell type, a loss of H3K36me3 can accompany redistribution of H3K27me1 to H3K27me2 rather than H3K27me3. [What the literature can and cannot tell us](k36_states.md#a-missing-h3k27-state-could-matter). No mutant H3K27me2 assay was available here. The [H3K36me3 measurements](specificity.md) have a specificity concern.

I used one 4,001 bp window centered at each of the original [4,752 H2AK119ub gains](README.md#the-distinction-between-more-h3k27me3-and-a-called-peak). The windows overlap control acetylation and no adult control H3K27me3 consensus peak. Changes are mutant minus control in adult tissue. Thresholds were [specified before counting](questions.md#do-falling-h3k27me1-and-h3k36me3-coexist-with-h3k36me2-gain-at-the-same-active-sites-0224-utc).

* Require H3K27me1 to fall by more than 0.25 in mean log₂(CPM + 0.25) and H3K36me3 to fall by more than 0.1 in mean log₂(1 + plotting signal).
* Compare sites with a rise of more than 0.1 in H3K36me2 on the latter scale against those with a fall of more than 0.1. These are separate relative scales for different assays. They cannot measure a conversion.
* The first assignment uses H3K27me1 indices 1 and 3, H3K36me2 indices 1 and 4, and H3K36me3 indices 2 and 5. H3K27me1 indices 2 and 4 and H3K36 indices 3 and 6 provide separate measurements of the same criteria. Every index refers to one control and one mutant. The two H3K36 assays share the same mice at a given index. The other assays have different sampling designs. [Cohorts](../cohorts/README.md)

A site is “confirmed” below when the thresholds are also met in the unused measurements. This term refers to the three measured markers. Confirmation involved no H3K27me3 or RNA value.

| First assignment | Sites | Same directions in check | Also past the cutoffs in check | Adult H3K27me3 gains among confirmed | Losses among confirmed | Below endpoint benchmark among confirmed |
|---|---:|---:|---:|---:|---:|---:|
| H3K36me2 rises | 970 | 561 | 341 | 150/341 | 1/341 | 332/341 |
| H3K36me2 falls | 547 | 249 | 129 | 108/129 | 0/129 | 108/129 |

Among the 341, 186 do not pass a differential threshold and four miss the count minimum. Median mapped totals across four libraries are 16 control and 37 mutant fragments. Among the 129, 20 are unresolved and one misses the count minimum, with medians of 26 and 113. One of 341 and two of 129 acquire a new consensus peak. Even the three-mark pattern with rising H3K36me2 has a median H3K27me3 model estimate of +1.16 log₂ units. Calling it an absence of H3K27me3 change would be inaccurate.

[Every first assignment](results/residue_initial_illustration.tsv.gz) · [Broader and narrower cutoffs](results/residue_initial_first_counts.tsv) · [Confirmation and endpoints](results/residue_initial_confirmed_counts.tsv) · [Endpoint definition](adult.md#the-two-questions-give-different-answers)

## Holding the measured declines and local chromatin similar

I used 144 selections, four H3K27me1 choices by 36 disjoint H3K36 assignments. Each selection contributed an upper and a lower group at the **nominal thresholds**, with separate verification after selection. The weighted results here therefore address the full assignments. They do not restrict the comparison to the 341 and 129 confirmed positions. I matched the magnitudes of the two selected declines, H3K36me2 in separate controls, H2AK119ub and H3K27ac levels and changes from plotting tracks, starting accessibility, RNA in separate controls, gene location, sequence and reference masking.

In the separate verification profiles the H3K36me2 differences were +0.222 and −0.194, H3K27me1 −0.829 and −0.803, H3K36me3 −0.222 and −0.191. The average verified H3K36me3 differences stayed negative under [two illustrative subtractions](k36_states.md). The proportions of selected sites maintaining the three directions in the check were 61.3% and 58.5% after weighting. The stricter fractions maintaining all three thresholds were only 39.5% and 36.5%. Individual classification remains noisy.

| Outcome | K36me2 rises | K36me2 falls | Difference [95% library interval] | Chromosome interval |
|---|---:|---:|---:|---:|
| P12 H3K27me3 | +0.416 | +0.605 | −0.189 [−0.234, −0.145] | [−0.271, −0.103] |
| Adult H3K27me3 | +0.922 | +1.461 | −0.539 [−0.681, −0.397] | [−0.690, −0.392] |
| Adult nuclear RNA, same window | −0.425 | −0.308 | −0.117 [−0.171, −0.064] | [−0.173, −0.056] |
| Adult nuclear RNA, overlapping 25 kb bin | −0.515 | −0.371 | −0.144 [−0.202, −0.086] | [−0.210, −0.070] |

The mean of log₂(CPM + 0.25) is used for same-window signals. The larger region uses the [25 kb log CPM matrix](readouts.md). For RNA, four controls and four mutants are withheld from baseline matching. Each H3K27me3 age has four controls and four mutants. The adult-minus-P12 difference of the H3K27me3 contrasts is −0.350 [−0.489, −0.210]. On the alternative log ratios of pooled means the adult contrast is −0.783 [−0.967, −0.599]. Across threshold choices, requiring only the three directions gives an adjusted adult mean-log difference of −0.343, and doubling all cutoffs gives −0.806.

The H3K27me3 gain rates after weighting are 47.1% and 69.1%, ratio 0.68 [0.62, 0.74] across chromosomes. There are 861/1,929 and 1,015/1,661 increases among sites with any weight in each arm, with 9 and 2 decreases. A position can enter different arms in different assignments. The supported frequency of a greater-than-twofold gain is 12.1% versus 34.9% (237 and 375 observed calls), ratio 0.35 [0.26, 0.43]. New peaks are much less precise, 9 and 27 events, weighted rates of 0.54% versus 1.67%, ratio 0.32 [0.07, 1.16].

[Matching and checks](results/residue_initial_groups.tsv) · [Weighted rates and denominators](results/residue_initial_rates.tsv) · [Effects](results/residue_initial_effects.tsv) · [Independent R reconstruction](results/residue_initial_verified.tsv) · [Code](code/residue_states.py) · [Run](logs/residue_check_initial.log)


## Does the RNA difference concern whole genes?

![Three concurrent H3 changes, adult decreases in nuclear RNA, individual samples and local H3K27me3](figures/three_marks.png)

[PDF](figures/three_marks.pdf) · [A, rates](results/residue_plot_combinations.tsv) · [B, samples](results/residue_plot_samples.tsv) · [C, positions](results/residue_plot_locations.tsv) · [D, contrasts](results/residue_plot_increment.tsv) · [Plotting code](code/plot_residue.py)

I returned to the [760 coding genes](genes.md) whose selected active H2AK119ub gain sites map inside the same single coding gene in both annotation versions. Within a gene I retained one site with high control H3K27ac, without selecting for any H3K36 or RNA response. Each gene has a joint-model RNA base mean of at least 100. In panel A a filled circle means the specified threshold was met in both sets of measurements. An open circle includes smaller, opposite and discordant estimates. The initial comparison of 44 genes with 716 others is **the top row versus all the other rows**. It is exploratory. [Selection history](questions.md#do-the-genes-identified-by-three-measured-changes-show-a-transcriptional-phenotype-0402-utc)

At the adult stage, 41/44 estimated RNA changes are negative. At FDR <0.05 the 44 have **35 decreases and no increases**. The other genes have **213 decreases and 71 increases** among 716. The relative frequency of decreases is 2.67 [2.19, 3.17] over chromosomes. At P11–12 the corresponding counts are 18 decreases and two increases versus 92 decreases and 22 increases, ratio for decreases 3.18 [2.16, 4.36]. The stronger mean effect later was tested separately.

I estimated an overlap-weighted comparison using gene expression in three control RNA libraries, log length, position in the gene, sequence, alignment visibility, starting accessibility, and the control levels and mutant differences in H2AK119ub and H3K27ac at the site. Effective sizes are 41.4 and 176.2 genes from 17 and 19 autosomes. The weighted frequencies of a supported adult RNA decrease are 78.3% and 52.1%, ratio 1.50 [1.20, 1.84]. The significance calls use the [full RNA model](../rna/tables/salmon_joint_adjusted_adult_genotype.tsv). They therefore include the controls used for baseline matching. For the separate mean difference below I withhold the other four adult controls and the four corresponding mutant observations from the baseline calculation. The held gene expression contrast is based on log₂(normalized counts + 0.5) in these eight adults and all ten P11–12 samples. Each age has its own residual variance. The linear models adjust for sex and the recorded collection and age groups. [Model and biological design](genes.md)

| 44 genes minus 716 others, responses in log₂ RNA | Unweighted difference | Matched difference [library interval] | Matched, chromosome interval |
|---|---:|---:|---:|
| P11–12 | −0.256 | −0.076 [−0.134, −0.018] | [−0.233, +0.076] |
| Adult | −0.576 | −0.281 [−0.388, −0.173] | [−0.482, −0.089] |
| Adult minus P11–12 | −0.320 | −0.205 [−0.313, −0.098] | [−0.294, −0.113] |

The 144 library assignments yield 72 distinct three-marker gene sets, ranging from 21 to 58 genes. Averaging their genomic weights, the corresponding matched RNA differences are −0.099, −0.339 and −0.240. The 144 selections reuse the same assay profiles. They measure sensitivity to which samples defined the criteria.

[All gene coordinates and effects](results/residue_genes_initial_locations.tsv) · [Matching diagnostics](results/residue_genes_initial_assignment.tsv) · [Event frequencies](results/residue_genes_initial_events.tsv) · [RNA age comparison](results/residue_genes_initial_rna.tsv) · [Assignments](results/residue_rotation_codes.tsv.gz) · [Sensitivity to the assignments](results/residue_rotation_rna.tsv)

## Does the same gene gain H3K27me3 elsewhere?

At 701 of the genes there are adequate positions for the [same three nonoverlapping measurements](genes.md). Among these, 41 meet the three-marker definition and 660 do not. Panel C uses mean log₂(0.025 + count density per kb per million) with separate matching in this subset. The H3K27me3 genotype effect for those 41 is +1.12 near the selected intragenic site and +1.24 at the transcription start. The corresponding effects in the matched comparison group are +1.22 and +0.95. The within-gene contrast of start minus selected site in the 41 alone is +0.12 [−0.38, +0.61]. The **difference of those location contrasts between groups** is +0.383 [0.168, 0.597] by library and [0.050, 0.713] by chromosome.

The latter difference is +0.303 [0.139, 0.467] with weights averaged across the 144 assignments and the same mean-log statistic. Taking the log of the arithmetic means instead gives +0.104 [−0.186, +0.393]. The comparison therefore supports an association with position under some summaries. It provides weaker evidence for a general shift toward the promoter. The low level at the summit cannot be taken to describe the promoter or the whole gene. It also cannot rule out an important effect of even low H3K27me3 on a minority of cells.

[Per-position data](results/residue_genes_initial_marker_libraries.tsv.gz) · [Effects and changes in effects](results/residue_genes_initial_markers.tsv) · [Group estimates from R](results/residue_gene_check_initial_effects.tsv) · [Dependence on weighting](results/residue_rotation_markers.tsv)

## What does the H3K36me2 criterion add?

Among genes where H3K27me1 and H3K36me3 both decline in each of two sets, the first assignment leaves **93 genes**. The 44 with a confirmed H3K36me2 rise had 35 supported RNA decreases, compared with 27/49 without a confirmed rise. Of those 49, seven pass a decline threshold in both sets, 27 pass an increase threshold in just one, and 15 meet neither of those criteria. Pooling these latter categories does not specify the biochemical state in any one gene.

This apparent distinction remained under tighter adjustment. I balanced the average magnitudes of the two declines in addition to the previous gene characteristics, H2AK119ub and H3K27ac. On the first assignment, the held adult RNA difference is −0.326 [−0.499, −0.153]. In all 144 assignments the estimate remained negative, ranging from −0.611 to −0.140. Within each assignment the difference remained negative after dropping any one gene and rescaling the remaining weights. The minimum effective sizes across assignments were 18.2 and 23.4.

Panel D averages the weights across all 144 choices. The held adult RNA response is −0.778 in the higher H3K36me2 group and −0.445 in the other group, difference **−0.333 [−0.415, −0.250]**. The equivalent P11–12 difference is −0.137 [−0.173, −0.101]. The adult-minus-early difference is −0.196 [−0.277, −0.114] across libraries and [−0.311, −0.083] across chromosomes. Supported adult RNA decreases occur in 76/116 and 77/153 genes receiving any positive weight across the two groups, weighted rates 80.1% and 61.5%, ratio 1.30 [1.11, 1.58]. The membership of these groups can overlap. The two other tests of adding one criterion each had incomplete support under the same adjustment for magnitudes, 140/144 for H3K36me3 and 70/144 for H3K27me1. I did not calculate an all-split adjusted average for either.

[All combinations](results/residue_rotation_combinations.tsv) · [Direct first comparisons](results/residue_rotation_rna.tsv) · [Repeated assignments](results/residue_increment_partitions.tsv.gz) · [Support and single-gene influence](results/residue_increment_support.tsv) · [Unsupported comparisons](results/residue_increment_unsupported.tsv) · [Weight vectors](results/residue_increment_weights.tsv.gz) · [RNA differences](results/residue_increment_effects.tsv) · [Event counts](results/residue_increment_events.tsv)

### Where the evidence ends

Fourteen genes met all three criteria in every assignment. These included *Myt1l*, *Rgs3*, *Ncald*, *Mcu* and *Wipf3*. All fourteen have negative adult RNA estimates, twelve have a supported decrease and eight have a supported **local H3K27me3 increase**. Two counterexamples to a deterministic prediction are *Hmcn1* (RNA log₂ fold estimate −0.03, adjusted P = 0.984) and *Bzw2* (−0.36, adjusted P = 0.098). The [location table](results/residue_genes_initial_locations.tsv) retains all 760 rows and both signs, including fragment totals, confirmation counts, gene models and the available marker levels.

An independent [R calculation](code/residue_gene_check.R) reconstructed all 44 selected genes and the 35 versus 213 RNA decreases, refit the overlap logistic regressions in both gene populations and repeated 122 effect and interval checks from the original RNA and chromatin tables. Maximum differences were below 6 × 10⁻¹⁷ for the weights and 1.1 × 10⁻¹⁴ in the model comparisons. [Run](logs/residue_gene_validation_fixed.log) · [Weights](results/residue_gene_check_initial_weights.tsv) · [Code for the assignment checks](code/residue_rotations.py) · [Third-criterion comparison](code/residue_increment.py)

The marker selection uses mutant responses. It does not forecast gene expression from unperturbed tissue alone. The importance of H3K36me2 relative to the other criteria cannot be formally ranked from contrasts of dissimilar subsets. Gene activity, changes in cell composition, normalization, co-recovery and transcription-associated redistribution of H3K36 states remain possible explanations. The joint signal suggests where a direct H3K27me2 assay might be informative. It gives no measurement of H3K27me2 in a Bap1 mutant.


## Does the result depend on the disputed H3K36me2 sample?

**It survives omission of both fourth H3K36me2 libraries.** The disputed file S8 has a control label even though the workbook, genotype evidence and other records favor a mutant. In 48 of the original 144 assignments, H3K36me2 index 4 is used for neither nomination nor confirmation. Those assignments still use H3K36me3 at index 4. I compared the confirmed H3K36me2 rise with the remaining genes among those with both confirmed declines, using the full adjustment for their average magnitudes. All 48 held adult differences and all 48 age interactions are negative. Individual group membership can change.

| Same contrast, different H3K36me2 library inclusion | P11–12 | Held adults | Adult minus P11–12 |
|---|---:|---:|---:|
| All 144 assignments | −0.137 [−0.173, −0.101] | −0.333 [−0.415, −0.250] | −0.196 [−0.277, −0.114] |
| 48 assignments omitting H3K36me2 index 4 | −0.165 [−0.201, −0.129] | −0.377 [−0.468, −0.285] | −0.212 [−0.302, −0.122] |

The estimates use averaged gene weights, log₂(normalized counts + 0.5) and 95% model intervals for each RNA contrast. The 48 assignments reuse many genes and samples, so they check dependence on the library label. They supply no extra mice. The contrast among the first 44 genes and the entire complement of 716 in the first figure is a **different comparison**. Its exact set of 44 depends on index 4.

For the audit I repeated the coordinate and signal calculations from the active-site roster. Explicit interval tests recovered exactly 2,087 sites fully within a single coding gene in vM25 and 2,047 in vM10 before intersecting releases. Using control H3K27ac for ranking and the original expression criterion recovered all 760 identifiers and coordinates. I read the original BigWig data at base resolution, preserving their 50 bp bin heights, and counted fragment midpoints within the selected windows directly from all eight H3K27me1 and eight adult H3K27me3 libraries. All 52 BigWigs and 16 fragment files matched their source digests. The two H3K36 assays and both H3K27 count measurements agreed exactly with the inputs to the four-group study. Matching uses the GC fraction in 1,001 bp, the fraction masked in 4,001 bp and unprefixed signal levels in 4,001 bp.

A separate R implementation reconstructed all 109,440 classifications, refit all 144 logistic models of H3K36me2 status within the two-decline group and recomputed the held RNA results. The largest discrepancy in any age or genotype coefficient was below 3.2 × 10⁻¹⁵. These checks use common biological samples, underlying source data, mappings and RNA normalization. They would not detect a label change shared by the source files or validate antibody specificity.

[Source and coordinate audit](code/residue_sources.py) · [File identities](results/residue_recount_sources.tsv) · [Values](results/residue_recount_values.tsv.gz) · [Agreement](results/residue_recount_errors.tsv) · [Source log](logs/residue_sources_verified.log) · [Refit](code/residue_refit.R) · [All partitions](results/residue_refit_partitions.tsv) · [Weights](results/residue_refit_weights.tsv) · [Summary](results/residue_refit_groups.tsv) · [R log](logs/residue_source_refit.log)

