# Study - Polycomb - Joint Methyl

<!-- investigations/polycomb/joint_methyl.md -->
# Two histone changes separate the H3K27me3 and RNA responses

**At active H2AK119ub gains, larger H3K27me1 and H3K36me2 changes each identify smaller H3K27me3 increases. Their associations with nuclear RNA point in opposite directions.** With the other mark accounted for, a higher H3K27me1 response accompanies less RNA loss. A higher H3K36me2 response accompanies more RNA loss.

One consequence is visible at an intragenic site in each of 760 expressed genes. Genes with a **lower H3K27me1 and higher H3K36me2** change have a gene RNA response 0.225 log₂ more negative than those with the converse combination. This distinction is already present at P11–12 (−0.099) and increases with age (−0.126 [−0.195, −0.057] for the difference). The H3K27me3 contrast between these two combinations changes sign with the way counts are averaged. A much clearer H3K27me3 difference occurs when both histone changes are high versus both low. Those groups have a smaller difference in the RNA response.

This is an exploratory **conditional association** in bulk cerebellar tissue. The histone measurements are genotype effects and could result from the same underlying changes as RNA. They do not establish two causal pathways, or the sequence of molecular changes in an individual neuron. These observations qualify the idea that one local gain in repressive chromatin predicts a proportional expression loss.

![Conditional changes at active sites and associated genes](figures/methyl_groups.png)

[Figure PDF](figures/methyl_groups.pdf) · [Direct comparisons](results/methyl_plot_contrasts.tsv) · [Individual RNA scores](results/methyl_plot_gene_libraries.tsv) · [Plotting code](code/plot_methyl_groups.py) · [All fixed inputs and measurement definitions](results/rebalance/README.md)

[Motivation in long genes](methyl_states.md) · [Earlier K36me2-only gene analysis](genes.md) · [Position changes inside these genes](within.md) · [Stranded intronic RNA](within_rna.md) · [Prediction history and alternatives](questions.md)

## Construction and verification

I started with the [4,752 eligible H2AK119ub gain summits](README.md) in adult control H3K27ac peaks, excluding H3K27me3 peaks in controls. I measured each mark in the same 4,001 bp centered on the summit.

1. Choose an H3K27me1 collection at P63 or P78 and assign sites to the upper and lower halves of its genotype difference. Cross this assignment with the corresponding halves of H3K36me2 change in a sex-balanced selection of samples. Match the groups so that the H3K36me2 change has the same mean and mean square in both H3K27me1 groups at a given H3K36me2 level. Do the same for H3K27me1. The four groups are therefore comparable in the size of the two measured changes. The original version balanced H3K27me1 controls in the collection used for selection. The unused collection still had residual control differences.
2. **Use different libraries for selection, baseline and verification of both marks.** For H3K27me1 I used one indexed sample per genotype from each collection for assignment. Of the two remaining sample indices one supplied the control for baseline weighting and the fourth supplied the held genotype contrast. This gives eight arrangements. The indices match sample strata and are not proven mouse pairs. H3K36me2 uses all 36 arrangements of one male and one female of each genotype for selection, separate controls for the baseline and a disjoint male and female sample of each genotype for validation. The compound design has 288 assignments, all on the same biological cohorts.
3. For each assignment I balanced the four groups on local H2AK119ub and H3K27ac means and changes (both 4,001 bp and 1,001 bp), original H2AK119ub fold change and control concentration, site width, control accessibility, sequence and position, reference masking, CpG island and coding-gene overlap, the two baseline marks and two measures of control RNA abundance. I used [the same maximum-entropy weighting procedure](cross.md#how-i-made-four-groups-comparable) and required an effective size of at least 40 in each arm. I checked the held histone measurements without using them to change the weights.
4. I averaged the 288 resulting weights for each position in each group. I measured all outcomes once per library, using those fixed weights. Most comparisons use the mean of **log₂ of the individual region signals**, which keeps sites with little signal informative. I also calculated the log₂ of the arithmetic mean, where regions contributing many fragments have more influence. A direct interaction compares the difference between the two H3K36me2 groups at high versus low H3K27me1. Since both adjustments are made together, the same interaction can also be calculated by reversing the two marks.

The change for H3K27me1 uses proper fragment CPM with minimum mate MAPQ 30, adding 0.25 before the logarithm. H3K36me2 and the initial balance on H2AK119ub and acetylation use the mean of log₂(1 + the laboratory plotting signal). These are relative measurements. Matching the measured levels cannot fix systematic assay differences. The GC fraction and logarithm of 1 + reference CpG count refer to the central 1,001 bp, while the hidden fraction refers to 4,001 bp. [Feature construction](code/models.py) · [Reference visibility](reference_check.md). The analyses here use the existing H2AK119ub profiles. The additional fit on newly aligned H2AK119ub reads is outside the [completed scope](closeout.md).

All 288 primary fits met the support criterion. The numbers of assigned positions in a single fit range from 963 to 1,120 per concordant group and 1,256 to 1,413 per discordant group. The smallest effective number in any group of any fit is 207, rounded. Averaging can place some of the same loci in more than one group. The four columns are four probability weight vectors over the same genome.

| H3K27me1 / H3K36me2 assignment | Mean assigned change in each | Mean independently checked change in each | Positions with nonzero mass across rotations | Effective size of averaged weights |
|---|---:|---:|---:|---:|
| Lower / lower | −0.630 / −0.194 | −0.475 / −0.108 | 2,018 | 723 |
| Lower / higher | −0.630 / +0.211 | −0.466 / +0.109 | 2,278 | 861 |
| Higher / lower | +0.088 / −0.194 | −0.057 / −0.112 | 2,356 | 773 |
| Higher / higher | +0.088 / +0.211 | −0.055 / +0.109 | 2,291 | 1,009 |

In the independent data the higher H3K27me1 group still shows a small average loss. The assignment means larger relative change and can capture relative retention. In all four groups the average H2AK119ub change is +0.436, the H3K27ac change is −0.431 and 16.85% of bases are additionally hidden from alignment by the laboratory reference. The independent control H3K27me1 means range from 2.214 to 2.282 and the control H3K36me2 means from 2.384 to 2.396. These controls are unused in selection or balancing for the reported assignment.

[Initial median comparison](results/methyl_groups_median_effects.tsv) · [Different collections and weights](results/methyl_groups_median_means.tsv) · [Alternative zero cutoffs](results/methyl_groups_zero_effects.tsv) · [Independent baseline assignment](code/methyl_disjoint.py) · [All disjoint rotations](results/methyl_disjoint_main_assignments.tsv.gz) · [Diagnostics](results/methyl_disjoint_main_balance.tsv) · [All position weights](results/methyl_disjoint_main_weights.tsv.gz) · [Four frozen columns and coordinates](results/methyl_keys_main.tsv)

## Responses across the 4,752 sites

The H3K27me3 outcome is change in mean log₂(CPM + 0.25), based on the original public adult profiles and mapped P12 fragments. For nuclear RNA I used controls 1, 2 and 4 for initial matching, then assessed the remaining four control and four mutant libraries at the same sample indices. I analyzed the exact ±2 kb span as log₂(CPM + 0.25), and separately the genomic 25 kb bin containing each center using the [independently produced log₂ CPM with TMM normalization and prior count 2](../contacts/methods.md). The 4,752 centers occupy 3,943 distinct 25 kb bins. There are 659 bins containing more than one center and a maximum of six in one bin. The RNA assay includes intronic and extragenic signal. Multiple RNA summaries at a position come from the same libraries.

| Group | Adult H3K27me3 | Nuclear RNA, same 4,001 bp | Nuclear RNA, surrounding 25 kb |
|---|---:|---:|---:|
| H3K27me1 lower, H3K36me2 lower | +0.976 | −0.232 | −0.252 |
| H3K27me1 lower, H3K36me2 higher | +0.787 | −0.346 | −0.390 |
| H3K27me1 higher, H3K36me2 lower | +0.760 | −0.135 | −0.155 |
| H3K27me1 higher, H3K36me2 higher | +0.560 | −0.227 | −0.270 |

The next table estimates **differences between genotype effects**. The H3K27me1 comparison averages its two high-minus-low contrasts at a fixed level of H3K36me2. The H3K36me2 comparison reverses those roles. The intervals below use the residual variance among libraries after accounting for sex and collection as applicable. Age differences use separate variances and Welch–Satterthwaite degrees of freedom. These are estimates on observed groups after selection, with no correction for the earlier search.

| Outcome | Higher minus lower H3K27me1 | Higher minus lower H3K36me2 |
|---|---:|---:|
| P12 H3K27me3 | −0.044 [−0.075, −0.012] | −0.092 [−0.130, −0.055] |
| Adult H3K27me3 | −0.222 [−0.283, −0.161] | −0.195 [−0.279, −0.110] |
| H3K27me3, adult minus P12 | −0.178 [−0.239, −0.117] | −0.102 [−0.185, −0.019] |
| Adult RNA, same 4,001 bp | +0.108 [+0.068, +0.147] | −0.103 [−0.124, −0.083] |
| Adult RNA, 25 kb | +0.108 [+0.076, +0.141] | −0.127 [−0.163, −0.091] |

Separate chromosome intervals in the same row order address regional variation and overlapping loci. For the adult H3K27me3 contrasts they are [−0.291, −0.149] and [−0.256, −0.140]. Corresponding 25 kb RNA intervals are [+0.084, +0.135] and [−0.152, −0.103]. I used the same 3,000 draws of the 19 chromosomes for every arm within a contrast, holding the fitted weights and the observed libraries fixed.

When both marks have larger changes, the mean log₂ H3K27me3 response is 0.416 units smaller [0.293, 0.540]. In the same comparison the change in exact-window nuclear RNA differs by only +0.004 [−0.033, +0.041], and in 25 kb by −0.019 [−0.032, −0.006]. Comparing the two discordant combinations (lower H3K27me1 and higher H3K36me2 minus the converse) gives an RNA effect of −0.211 [−0.262, −0.160] in the exact window, −0.235 [−0.302, −0.169] in 25 kb, and an H3K27me3 difference of +0.027 [−0.053, +0.108].

[Outcome estimation](code/methyl_readouts.py) · [Disjoint groups and spatial contrasts](code/methyl_disjoint_test.py) · [All estimates](results/methyl_disjoint_main_effects.tsv) · [Individual libraries](results/methyl_disjoint_main_samples.tsv.gz) · [Eight H3K27me1 rotations](results/methyl_disjoint_main_rotation.tsv.gz)

## A test with one active intragenic site per expressed gene

I repeated the assignment in the [original 760 expressed genes](genes.md#what-does-a-change-at-an-intragenic-site-predict-about-the-rna-from-that-gene). This requires the entire summit interval to fall in a single coding gene in vM25 and vM10. The retained site has the highest control H3K27ac level within the corresponding gene. These are a subset of the same sites and a change in unit of analysis.

The smaller sample requires a simpler match. The four groups have equal mean control levels and changes of H2AK119ub and H3K27ac at 4,001 bp, equal average control accessibility, reference visibility, GC and CpG predictors, gene length on the log scale, relative position within the gene, initial RNA from the three control libraries, and independent K36me2 and K27me1 control measurements. The same two conditional moment constraints for each assignment remain in place. All 288 fits reached the effective support threshold of 20, with actual minimum 39.8. The original groups range from 157 to 223 genes per arm. The effective numbers of genes under the four averaged weights are 104, 161, 163 and 142 in table order. Both measured methylation responses retain their ordering in the unused libraries.

The RNA assay now measures the associated gene using log₂(Salmon normalized count + 0.5). Control abundance in the held libraries ranges from 9.299 to 9.336 among the four weighted groups. The corresponding observed genotype effects are −0.112, −0.261, −0.036 and −0.154. The mean H3K27me3 changes in each group's active sites are +0.633, +0.532, +0.443 and +0.327.

| At the same 760 genes | Higher minus lower H3K27me1 | Higher minus lower H3K36me2 |
|---|---:|---:|
| Adult H3K27me3 at the site | −0.197 [−0.338, −0.057] | −0.109 [−0.174, −0.044] |
| RNA in its 25 kb bin | +0.128 [+0.079, +0.177] | −0.160 [−0.208, −0.113] |
| RNA from the corresponding gene | +0.092 [+0.053, +0.130] | −0.133 [−0.166, −0.101] |

The direct difference between the discordant combinations is −0.225 [−0.294, −0.156] for gene RNA, with chromosome interval [−0.301, −0.142]. The two concordant groups differ by −0.042 [−0.059, −0.025], with chromosome interval [−0.108, +0.041]. RNA shows a much smaller difference between the latter groups, but their response is not established as identical.

[Gene-site assignments](results/methyl_disjoint_genes.tsv) · [Disjoint selection and checks](results/methyl_disjoint_genes_assignments.tsv.gz) · [Support](results/methyl_disjoint_genes_balance.tsv) · [Averaged and rotation-specific weights](results/methyl_disjoint_genes_weights.tsv.gz) · [Gene keys and weights](results/methyl_keys_genes.tsv) · [Effects](results/methyl_disjoint_genes_effects.tsv) · [Sample measurements](results/methyl_disjoint_genes_samples.tsv.gz)

## When do the gene RNA differences appear?

I used the same four fixed groups in all ten P11–12 RNA libraries and the eight adult RNA libraries held out of baseline matching. The model includes strata defined by age in days, sex, birth date and collection date, plus genotype and genotype by age. For the intervals in this table I allowed the residual variance to differ by age. Gene-specific [DESeq2 results from all 24 samples](../rna/REPORT.md) provide another estimate using a separate count model. These measurements overlap the first analysis.

| Lower H3K27me1, higher H3K36me2 minus converse | Weighted gene RNA difference [library interval] | Chromosome interval | Full DESeq2 estimate |
|---|---:|---:|---:|
| P11–12 | −0.099 [−0.108, −0.090] | [−0.178, −0.042] | −0.099 |
| Adult | −0.225 [−0.294, −0.156] | [−0.301, −0.142] | −0.263 |
| Adult minus P11–12 | −0.126 [−0.195, −0.057] | [−0.215, −0.026] | −0.163 |

For the H3K36me2 comparison alone, the RNA effect changes from −0.056 at P11–12 to −0.133 in adults, a difference of −0.077 [−0.111, −0.043]. The H3K27me1 comparison changes from +0.042 to +0.092, difference +0.049 [+0.010, +0.089]. The respective chromosome intervals on the age contrast are [−0.118, −0.025] and [−0.021, +0.115]. The latter is less certain across genomic locations. The young and adult samples are different animals. H3K27me1 and H3K36me2 are measured in older tissue in both comparisons, so association with early RNA does not show that the same chromatin changes were already present at the young stage.

[Age comparison and alternatives](results/methyl_gene_age.tsv) · [Every library score](results/methyl_gene_age_libraries.tsv.gz) · [Calculation](code/methyl_age.py)

## How often do the selected responses occur?

One assignment illustrates the raw counts. It uses sample indices 1 and 3 for H3K27me1 selection and 1 and 4 for H3K36me2. These indices refer to the respective ordered assays. I show the first assignment in the fixed ordering without selecting on a result. The four-group balances use every assignment. These counts illustrate heterogeneity, without implying a unique or permanent membership for any gene.

| H3K27me1 / H3K36me2 group | Sites | H3K27me3 increase / decrease at FDR <0.05 | Newly in an H3K27me3 consensus peak | Gene comparison size | RNA decrease / increase at FDR <0.05 |
|---|---:|---:|---:|---:|---:|
| Lower / lower | 1,102 | 771 / 0 | 45 | 191 | 65 / 11 |
| Lower / higher | 1,274 | 578 / 4 | 1 | 189 | 99 / 5 |
| Higher / lower | 1,274 | 401 / 4 | 8 | 189 | 25 / 36 |
| Higher / higher | 1,102 | 147 / 5 | 0 | 191 | 59 / 19 |

The site calls come from the adult H3K27me3 [count model](adult.md). The RNA calls use the [whole-gene adjusted analysis](../rna/REPORT.md), including the samples used for matching. The RNA columns describe the separate 760-gene assignment. Of the 189 lower-H3K27me1, higher-H3K36me2 genes, 85 meet neither RNA significance criterion. In the converse group 128 of 189 meet neither. Comparing the two groups gives a ratio of 3.96 [3.13, 5.85] in the frequency of supported RNA decreases. In the overall site population, the first and last groups differ by a factor of 5.24 [4.72, 6.03] in supported H3K27me3 increases.

**Balance and averaging reduce the separation.** In the 288-assignment model, the lower H3K27me1, higher H3K36me2 group has weighted frequency 39.9% for RNA loss, compared with 17.9% in the converse combination. The relative frequency is 2.23 [1.55, 3.40]. The contributing genes include 154 losses among 370 genes receiving any positive weight and 63 among 373, respectively. Individual genes receive unequal mass and can contribute to several arms. The corresponding weighted frequencies of RNA increases are 4.3% and 18.7% (14/370 and 63/373 among genes with any weight).

For H3K27me3 increases, the weighted frequencies for both lower versus both higher are 47.4% and 25.5%, ratio 1.86 [1.67, 2.07] (1,199/2,018 and 524/2,291 sites having positive weight). For newly occupied summits the estimates are 1.22% versus 0.49%, ratio 2.51 [1.13, 13.16] with 49/2,018 and 7/2,291 sites having positive weight. The higher H3K27me1, lower H3K36me2 group also has 1.30% weighted acquisition (17/2,356 with any weight). Thus the high capture of new peaks in a particular unweighted assignment should not be interpreted as a reliable necessity for lower H3K27me1. The associations with continuous and statistically supported changes are better characterized.

[Counts and weighted frequencies](results/methyl_occurrence_frequencies.tsv) · [Differences and ratios](results/methyl_occurrence_comparisons.tsv) · [Every site](results/methyl_occurrence_main_illustration.tsv) · [Every gene](results/methyl_occurrence_genes_illustration.tsv) · [Analysis](code/methyl_occurrence.py)

## Which parts of this pattern depend on the measurement?

When a log ratio of arithmetic means replaces the mean log signal in the 4,752 sites, the two concordant groups still separate in H3K27me3 (−0.759 [−1.000, −0.518]). The RNA difference at the exact position increases from +0.004 to −0.099 [−0.146, −0.052]. Conversely, for the two discordant groups the RNA difference remains substantial (−0.247 [−0.332, −0.163]). Their H3K27me3 difference changes sign from +0.027 on mean logs to −0.174 [−0.321, −0.026] on pooled density. The comparison of positions within a gene [illustrates the role of unequal contributions](within.md#how-a-change-across-genes-affects-a-position-comparison) to such differences.

There is little support for an interaction between the two methylation responses on the mean log scale. For adult H3K27me3, the directly tested difference between the two H3K36me2 contrasts is −0.011 [−0.065, +0.042] by library and [−0.097, +0.066] by chromosome. In pooled H3K27me3 densities it becomes −0.154 [−0.240, −0.068] by library and [−0.303, −0.041] by chromosome. I would avoid interpreting this scale-sensitive association as evidence for a biochemical switch.

As a further check I balanced H3K27me3 control levels from half the libraries at each age, then measured the other halves. The adult difference between the two concordant groups remained −0.427 [−0.688, −0.166] in one split and −0.383 [−1.536, +0.770] in the other on the mean-log scale. The remaining two controls and two mutants per age leave little precision for estimating some of these changes.

Finally I restricted the original 4,752 center assignments to 4,437 summits with complete flanks through 50 kb, retaining 93–94% of the original weight of each arm. For the two concordant groups the adult H3K27me3 difference on the mean-log scale is −0.415 in the central 4,001 bp versus −0.238 at 11–50 kb. The direct difference is −0.177 [−0.280, −0.074]. In the discordant comparison the RNA effect is −0.224 centrally versus −0.227 in the flanks, a difference of +0.003 [−0.023, +0.029]. I rescaled the flanking counts to equivalent 4,001 bp exposure before applying the offset. The RNA contrast in particular extends beyond the active site. This fits an explanation involving transcriptional differences across a larger region. It does not prove RNA is driving the chromatin changes or that the nominated intragenic site regulates the host gene.

[First half for baseline](results/methyl_disjoint_control_A_effects.tsv) · [Second half for baseline](results/methyl_disjoint_control_B_effects.tsv) · [Flanking comparisons](results/methyl_disjoint_main_spatial.tsv) · [Per-library regional profiles](results/methyl_disjoint_main_spatial_samples.tsv.gz)


### Checks on repeated regions, data processing and library labels

I recomputed the four contrasts and all group effects in a separate [R implementation](code/methyl_validate.R) using the frozen weights and verified interval-level read counts. The maximum absolute difference from Python in 195 estimates was below 10⁻¹². This is an implementation check of the weighted estimates. The same biological data and genomic weights were used. The [initial verification](logs/methyl_validate_R.log) stopped because some R numeric coordinates converted to scientific notation at a string join. After explicit integer conversion, [all 4,752](logs/methyl_keys_R.log) matched the chromosome and bounds of their genomic bins.

In the 3,284 positions alone in their 25 kb bin, the H3K27me1 and H3K36me2 contrasts for adult H3K27me3 are −0.144 and −0.206 and for RNA +0.101 and −0.098. Restricting to the 4,082 sites whose central interval does not overlap any other central interval gives −0.203 and −0.211 for H3K27me3, +0.114 and −0.114 for RNA. These sensitivity tests retain the original weights, rescaling them to sum to one in each arm. The 760 selected gene sites are already disjoint and share no 25 kb bins with one another within that subset.

Of the 24 genotype labelings preserving sex and collection in the adult H3K27me3 data, the observed assignment and its complete reversal give the largest absolute contrast for each methylation feature. The same is true when relabeling the eight reserved RNA measurements within their strata. This is a check on the observed genotype association with the estimated weights fixed. Its inferential resolution is limited. The choice of measurements and hypotheses used observations from the same samples.

In the [paired 2 million-spot subsets](reference_check.md), the two mean-log contrasts for H3K27me3 are −0.254 for H3K27me1 and −0.261 for H3K36me2 on the historical index, versus −0.259 and −0.242 on the full reference. The full-minus-historical differences are −0.005 [−0.052, +0.041] and +0.020 [−0.009, +0.048] across libraries. Subsetting changes counting precision and the influence of the offset. This test asks about the same reads in both references, with the original site and exposure definitions held fixed.

[Independent estimates and all labeling ranks](results/methyl_validation.tsv) · [Execution](logs/methyl_validation_exact.log) · [Paired mapping and both scales](results/methyl_mask_adult_estimates.tsv) · [Replication code](code/methyl_mask.py)


## Does H3K36me3 explain the separation?

**Matching the H3K36me3 change attenuates the gene RNA contrast. It leaves the main H3K27me3 contrast close to the original estimate.** The H3K36me3 assay is informative in transcribed regions and [less clear in Polycomb regions](specificity.md). I tested measured signals as well as an independent normal profile and a hypothetical correction. These are alternative comparisons within the same experimental cohorts.

The first two columns use all 4,752 active sites. The last uses the separate 760-gene comparison. The response in each column is the difference between two mutant-minus-control effects, calculated from mean log₂ signals. For H3K27me3 I compare **higher changes in both marks minus lower changes in both**. For RNA I compare **lower H3K27me1, higher H3K36me2 minus the converse**. These two contrasts answer different questions. Each has four controls and four mutants in its adult outcome assay.

| Additional H3K36me3 adjustment | H3K27me3 at sites | RNA at sites | RNA of corresponding genes [library interval] |
|---|---:|---:|---:|
| None | −0.416 | −0.211 | −0.225 [−0.294, −0.156] |
| Control level in two reserved strata | −0.414 | −0.211 | −0.224 [−0.292, −0.155] |
| Control and change in two reserved strata | −0.410 | −0.204 | −0.204 [−0.271, −0.137] |
| Control in all six strata | −0.411 | −0.212 | −0.222 [−0.290, −0.153] |
| Control and change in all six strata | −0.402 | −0.199 | −0.182 [−0.249, −0.116] |
| P21 granule cell ChIP rank | −0.410 | −0.211 | −0.219 [−0.289, −0.149] |

For the two-stratum comparison, each sex contributes one reserved control and mutant. The assignments rotate as in the original scheme. The H3K36me3 controls come from the same animals as the H3K36me2 controls used for baseline weighting. The animals used for assignment and checking remain separate. I added the mean and mean square of the control and, where specified, change in the logged H3K36me3 track to the four-arm constraints. The P21 comparison instead uses the percentile rank of an input-adjusted IP from the [Laas granule-cell study](specificity.md), measured in the existing rounded reference windows. All 4,752 and 760 positions were covered. Refitting on the covered set before adding this rank gives exactly the original four weights at every position. These normal data are a different assay, preparation and age.

**The withheld measurements matter.** In the discordant gene groups, the H3K36me3 difference is −0.115 in unused samples before adjustment. Although balancing the response in two strata removes their H3K36me3 difference to numerical precision, **−0.063 persists** in the separate verification strata. Matching all six removes the observed average H3K36me3 difference. The same animals are then reused in assignment, adjustment and verification. The measured H3K36me2 contrast in the validation libraries falls from +0.239 to +0.220, and the H3K27me1 contrast from −0.433 to −0.423. The adjusted arms therefore also have slightly smaller differences in the two markers of interest.

I subtracted the original fitted contrast from each adjusted contrast **within each outcome library and chromosome draw**. The all-six adjustment changes gene RNA by +0.043 [+0.035, +0.050] over libraries and [+0.010, +0.070] over chromosomes. Using only the two reserved strata gives +0.021 [+0.015, +0.027], with chromosome interval [+0.003, +0.036]. For H3K27me3 at the 4,752 sites the corresponding shifts are +0.015 [+0.005, +0.025] and +0.006 [+0.001, +0.011]. The largest attenuation here follows matching on a **genotype response** that might itself depend on altered transcription.

As a sensitivity to recognition of another antigen or shared background, I subtracted an H3K27me3-shaped component from the H3K36me3 assay. I used 30% of the [sample-specific ratio in quiet regions](specificity.md#how-sensitive-are-the-associations-to-an-extra-signal-component). This scale nearly removed the earlier positive association in a separate ranking by H3K36me3. It is a hypothetical signal adjustment. I kept negative values, using the sign of the residual times log₂ of one plus its magnitude. I then repeated the all-six matching.

Using the first half of adult H3K27me3 libraries to construct the adjustment and assessing the opposite half, the H3K27me3 contrast at active sites is −0.421 both before and after subtraction. With the split reversed, it changes from −0.383 to −0.384. The changes are +0.00002 [−0.015, +0.015] and −0.00161 [−0.021, +0.018]. Each individual comparison has two controls and two mutants in the H3K27me3 outcome, with correspondingly imprecise absolute estimates. Gene RNA changes from −0.182 to −0.176 in each split, using the full four held controls and four held mutants. The result addresses one assumed form of interference. It cannot establish antibody specificity, and subtraction of one measured signal from the other can introduce a relationship.

### Audit of the added adjustments

All 288 rotations in each of eight configurations per population reached the balance and support criteria. Initial BFGS reported a precision stop in 2,749/4,608 optimizations. Refining the same moment equations changed no weight by more than 3 × 10⁻⁹. The largest remaining standardized balance discrepancy was under 4 × 10⁻¹⁵. The smallest effective number among all individual rotations and arms was 191.5 active sites or 38.0 genes. I independently recomputed 450 mean-log contrasts from the frozen weights, the count and depth tables, the 25 kb RNA grid and the Salmon-derived normalized counts. The maximum difference was below 7 × 10⁻¹⁵. This verifies the reduction after matching. It cannot establish whether the biological comparison is causal.

[Adjustment code](code/methyl_tri.py) · [Count-table checks](code/methyl_tri_checks.py) · [Checks, support and solver status](results/methyl_tri_verification.tsv) · [Run log](logs/tri_verified.log) · [Marker contrasts](results/methyl_tri_contrasts.tsv) · [Compact outcome table](results/methyl_tri_compact.tsv)

| Comparison | All 4,752 | Gene subset of 760 |
|---|---|---|
| Measured data | [Contrasts](results/methyl_tri_main_library_effects.tsv) · [Matched changes](results/methyl_tri_main_library_comparisons.tsv) · [Weights](results/methyl_tri_main_library_weights.tsv.gz) | [Contrasts](results/methyl_tri_genes_library_effects.tsv) · [Matched changes](results/methyl_tri_genes_library_comparisons.tsv) · [Weights](results/methyl_tri_genes_library_weights.tsv.gz) |
| P21 rank | [Contrasts](results/methyl_tri_main_public_effects.tsv) · [Matched changes](results/methyl_tri_main_public_comparisons.tsv) · [Weights](results/methyl_tri_main_public_weights.tsv.gz) | [Contrasts](results/methyl_tri_genes_public_effects.tsv) · [Matched changes](results/methyl_tri_genes_public_comparisons.tsv) · [Weights](results/methyl_tri_genes_public_weights.tsv.gz) |
| Hypothetical subtraction | [Contrasts](results/methyl_tri_main_component_effects.tsv) · [Matched changes](results/methyl_tri_main_component_comparisons.tsv) · [Weights](results/methyl_tri_main_component_weights.tsv.gz) | [Contrasts](results/methyl_tri_genes_component_effects.tsv) · [Matched changes](results/methyl_tri_genes_component_comparisons.tsv) · [Weights](results/methyl_tri_genes_component_weights.tsv.gz) |


## Requiring both H3K27me1 and H3K36me3 to decrease

In a [follow-up restricted to these two declines](residue.md), the presence of a verified H3K36me2 rise distinguished a more negative adult RNA response even after matching the strengths of both decreases. This result involves fewer genes than the four-way comparison and a different selection. The controls do not establish a mechanism. [Figure](figures/three_marks.pdf)

