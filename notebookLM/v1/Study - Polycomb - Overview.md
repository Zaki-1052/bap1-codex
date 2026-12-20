# Study - Polycomb - Overview

<!-- investigations/polycomb/README.md -->
# Which active H2AK119ub gains acquire H3K27me3?

**In Bap1-mutant cerebellum, H3K27me3 increases at many more sites than acquire a called peak.** Among 4,752 active adult H2AK119ub gains outside control H3K27me3 peaks, the fragment-count analysis supports an increase at 1,897 sites and a decrease at 13. Only 54 sites overlap a new H3K27me3 peak. Two measurements concentrate 41 of those 54 in a group of 694 sites. They are a relatively large P12 H3K27me3 increase and a relatively small adult H3K36me2 response. Even in that group, **653 of 694 sites lack a new peak**.

**The relation to transcription is more complicated.** At comparable active sites, a larger increase in H3K36me2 accompanies a smaller increase in H3K27me3 and a larger reduction in nuclear RNA. This distinction occurs across genes. Within individual genes, the redistribution of H3K27me3 between two positions is modest and its size depends on how the positions are chosen. [Fixed-position evidence](position_profiles.md) · [Dependence on ranking](position_profiles.md#does-the-direction-hold-when-positions-are-chosen-by-rank)

The comparisons below concern bulk Math1-Cre mouse cerebellum, with mutant minus control as the genotype contrast. They distinguish genomic associations from mechanistic explanations. H3K36 methylation was measured in adults, so the data do not establish whether it determines the earlier or later H3K27me3 pattern.

**A three-mark subgroup has a high rate of RNA loss.** Of 760 unique genes represented by an active intragenic H2AK119ub gain, 44 have a verified fall in H3K27me1 and H3K36me3 together with a rise in H3K36me2. The adult RNA analysis supports decreases in 35 of 44, versus 213 of the other 716. All 44 have low H3K27me3 endpoints at the selected site, even though 21 increase significantly. [Three-mark study](residue.md) · [Figure](figures/three_marks.pdf) · [Genes](results/residue_genes_initial_locations.tsv)

[Closeout and execution state](closeout.md) · [Scale, position and paired references](scale_check.md)

## Where to start

| Question | Figure | Evidence and interpretation |
|---|---|---|
| What counts as H3K27me3 acquisition? | [Peak frequency and continuous change](figures/joint.pdf) | [Mapped reads](adult.md), [P12](early.md), [reference visibility](reference_check.md) |
| How local is the H3K36me2 association? | [Age and position](figures/timing_raw.pdf) | [Summit flanks](timing.md), [control-active sites without a gain call](cross.md), [normal development](regional.md) |
| How much does each position’s share change? | [Changing contributions of genes](figures/redistribution.pdf) | [Within-gene comparison](within.md), [relative fractions](position_profiles.md), [local intronic RNA](within_rna.md) |
| Which genes lose nuclear RNA? | [Gene locations](figures/gene_effects.pdf), [four methylation groups](figures/methyl_groups.pdf) | [Gene assignment](genes.md), [separation of methylation and RNA](joint_methyl.md), [DNA and RNA](readouts.md) |
| Do the two K27 marks predict each other? | [Long genes](figures/methyl_genes.pdf) | [Gene length and resolution](methyl_states.md), [control and mutant H3K27me1](substrate.md), [both K36 marks](k36_states.md) |
| Which conclusions about Fig. S5 need revision? | [Genotype and library design](figures/me1_design.pdf) | [Merged intervals](manuscript.md), [PCA source](me1_design.md), [other marks](marker_context.md), [examples](examples.md) |
| What do RING1B and contacts add? | [P12 and RING1B](figures/ring_history.pdf), [Zic1–Zic4](figures/zic_map.pdf) | [RING1B](ring.md), [locus](zic.md), [promoter partners](pif.md), [independent spatial data](takei.md) |
| Does normal H3K27me1 development predict the phenotype? | [P12 to P94](figures/normal_course.pdf), [published data](figures/normal_source.pdf) | [Age and control level](normal.md), [Fig. 8C and 9C worksheet checks](normal_source.md) |
| Does the conditional comparison transfer to mESCs? | [Direct comparisons](results/conway_ev_joint_checks.tsv) | [Empty-vector experiment](conway_results.md), [technical review](conway_record.md) |
| Which measurements require caution? | [H3K36me3 assay comparison](figures/specificity.pdf) | [Assay checks](specificity.md), [historical analyses](legacy.md), [sample overlap](../cohorts/README.md) |

[Full test record](questions.md) · [Reproduction](reproduction.md) · [Current work](closeout.md) · [Proposed entries for the main investigation](index_updates.md)

## Main observations

**H3K36me2 marks where the H3K27me3 response diverges with age, including on opposite sides of the same H2AK119ub gain.** The side with the larger adult H3K36me2 change generally gains less H3K27me3. The contrast is strongest when both marks are measured in the same interval. It remains after matching the local H2AK119ub and H3K27ac changes and restricting to regions inside a single coding gene.

**Greater loss of RNA can accompany the smaller local H3K27me3 increase.** I compared 760 expressed genes at one active intragenic site each. The upper versus lower quarters of H3K36me2 change differ by −0.100 in the early RNA log₂ fold estimate and −0.276 in adults, with an adult-minus-early difference of −0.176 [−0.256, −0.077] across chromosomes. The H3K27me3 difference is strongest inside the gene. At gene starts, acetylation and accessibility distinguish the two groups. Matching on the wider chromatin response narrows the RNA difference.

**The K36 ordering is also present at active sites without a called H2AK119ub gain.** Matching H2AK119ub response groups for the size of their H3K36me2 differences, starting marks, acetylation change, sequence and reference visibility gave a distinction of −0.722 log₂ at the called gains and −0.610 at the other sites. The difference is −0.113 [−0.379, +0.153]. **A separate quantitative comparison at H3K27ac summits gives a larger difference.** When the unused H2AK119ub preparations confirm little average change, H3K27me3 differs by −0.377. Where they confirm an increase, the corresponding difference is −0.752. The direct comparison is −0.376 [−0.523, −0.229]. This supports an association even with little measured H2AK119ub change and a larger association where it rises. It does not identify the source of that amplification. [Four-group tests](cross.md) · [Quantitative comparison](figures/flat.pdf)

**The laboratory reference genome influences which peaks can be detected.** Direct reconstruction of the Bowtie index found additional N bases at 42.53% of all autosomal positions. The affected fraction within 4,001 bp averages 6.40% at the 54 new peak centers and 17.55% at the other 4,698 sites. The 18.44-fold frequency contrast below becomes 13.95 after matching these reference differences, and 3.32 [1.26, 8.76] when also matching chromatin, genomic and sequence properties. [Reference and call sensitivity](reference_check.md)

**H3K27me1 and H3K36me2 separate the RNA response in different ways.** A [four-group check](joint_methyl.md) balances active sites for both measured methylation changes, H2AK119ub, H3K27ac and starting RNA. Higher H3K27me1 and higher H3K36me2 change both accompany smaller H3K27me3 increases. In nuclear RNA their associations have opposite signs. The same comparison at 760 intragenic landmarks predicts the RNA change of the corresponding genes. The lower H3K27me1, higher H3K36me2 group has a response 0.225 log₂ units more negative than the converse. The separation is already 0.099 units at P11–12.

**The H3K27me1–H3K27me3 relationship depends strongly on the genomic unit.** The [gene analysis](methyl_states.md) reproduces the weak overall anticorrelation (r = −0.194). Within 1,471 expressed long coding genes it is much stronger (r = −0.596). The lowest versus highest H3K27me1 change quarters have 211/368 versus 12/368 significant increases in H3K27me3. Larger read counts explain some of the difference from short genes. The same mark predicts much less of the variation among 25 kb regions of one gene. [Prediction figure](figures/methyl_genes.pdf)

**Within individual genes the positional shift is smaller than the pooled ratios suggest.** I chose two [internal positions per expressed long gene](within.md) independently of H2AK119ub. In 1,451 genes, the higher H3K36me2 response predicts a smaller share of the paired H3K27me3 signal in mutants. The share falls by 1.23 percentage points in adults and 0.59 at P12, with genomic weights held fixed. Different genes also contribute different amounts of H3K27me3 after Bap1 loss. This accounts for most of the corresponding pooled log-ratio difference, even when each gene has the same assigned weight on the two sides.

The [new comparison of spatial preferences](position_profiles.md) asks how much H3K27ac contributes to the relative shift. At actual pairs of positions in the same gene, the mutant H3K27me3 share falls by 1.05 points on average. The difference remains 1.09 points after matching on the measured high-side fractions of H3K27ac and H3K27me1 in each individual preparation. Only 225/1,451 genes show the three average directions in their own data. See [the figure](figures/redistribution.pdf). The [H3K36me3 sensitivity](k36_states.md) distinguishes a marker associated with nuclear RNA from one informative for H3K27me3 position.

A [scale check on 1,449 common genes](position_profiles.md#does-the-direction-hold-when-positions-are-chosen-by-rank) gives a smaller adult difference of −0.31 percentage points when positions are chosen by H3K36me2 percentile change within each library. Choosing by the ordinary log ratio gives −0.92 points. The apparent strengthening from P12 to adult does not survive the percentile definition.

The [Fig. S5 audit](manuscript.md) reproduces the counts of H3K27me1 gains and losses. The plot contains 20,526 merged RefSeq spans. Its label counts the 20,519 nonmitochondrial spans, including 2,519 with only noncoding transcripts. The main intervals for Lsamp and Zbtb20 are absent from the archived test. The [collection and plot checks](me1_design.md) identify differential-region selection before the displayed PCA. An analysis of all intervals still detects genotype. The [transcript boundary comparison](marker_context.md) finds low H3K27me3 and considerable H3K27ac and H2AK119ub near starts within the H3K27me1 gain intervals.

**Normal development does not give one common ordering of the H3K27me1 response.** In a [separate normal age series](normal.md), the slope of the Bap1 H3K27me1 response on P94-minus-P12 change is −0.015 [−0.099, +0.069] across 1,471 expressed long genes. Among the 4,752 active H2AK119ub gains, there is a more substantial inverse association, −0.394 [−0.563, −0.225]. Matching on mature levels weakens this separation. The early genotype effect on H3K27me1 is unmeasured.

**In mouse ESCs the prespecified active-window test did not recover the cerebellar pattern.** In a separate [Bap1 knockout study](conway_results.md), measured H3K27me3 log₂ response differences between high and low H3K36me2 changes were −0.005 [−0.072, +0.062] in active 50 kb windows and −0.179 [−0.255, −0.103] in the secondary intergenic analysis. Repeated measurements of H3K36me2 response had weak agreement. A negative answer to this measurement question cannot exclude the neuronal association.

The main laboratory findings concern Math1-Cre cerebellar measurements. Genotype effects are mutant minus control. Mark signals are relative within a library. Individual animal overlap is documented in the [cohort review](../cohorts/README.md), particularly between H3K36 assays and adult evoC batch 2. The first [technical comparison with depleted antigens](specificity.md#input-dna-accounts-for-much-of-the-apparent-separation) uses the laboratory reference. The [alternate-index comparison](specificity.md#what-changes-under-the-alternate-alignment-reference) covers two inputs and one IP from that six-library study. The adult H3K27me3, H3K27ac, H3K27me1 and H3K4me3 reads have been processed. One H3K27me1 library used the SRA Normalized archive. For case selection and the H2AK119ub adjustment, I used the delivered normalized signals and pre-existing peak sets. No partial subset of the newly realigned H2AK119ub libraries was substituted. [Assays and final coverage](closeout.md)

**The H3K36me3 antibody tracks require special caution.** Their relationship to transcribed genes is clear, but they also track H3K27me3 at sites without detectable nuclear RNA. A normal granule cell ChIP dataset has a different profile at the same genomic positions. This complicates the interpretation of the H3K36me3 contrast below. The main H3K36me2 and P12 H3K27me3 result does not require H3K36me3 measurements.

## The distinction between more H3K27me3 and a called peak

The manuscript asks why only some euchromatic loci with higher H2AK119ub acquire H3K27me3. We can distinguish several senses of acquisition. At 5,037 adult H2AK119ub gain summits inside adult control H3K27ac peaks, 4,803 have a positive change estimate over ±2 kb and 4,318 have positive estimates in each half of the H3K27me3 libraries. Just 55 gain a new H3K27me3 consensus peak directly over the summit. Baseline H3K27me3 is low. A large fold change can leave a site far below the signal at an established trimethylated region.

The primary comparison includes 4,752 of those summits, excluding control H3K27me3 peaks and requiring suitable flanks, CG measurements, compartment scores and RNA coverage information. In the median site, signal changes from 2.5% of a historical late H3K27me3 reference level in controls to 6.8% in mutants, using the median of the site values in each group. More than half of the H3K27me3 reference level was needed to reach the reference's lower decile. Only 122/4,752 sites crossed that value, and 54/4,752 entered a new H3K27me3 peak. These are overlapping criteria.

[Counts](results/joint_groups_all.tsv) · [Independent late reference thresholds](results/joint_references_all.tsv) · [Peak reconstruction](results/consensus_coverage.tsv) · [Earlier manuscript comparison](legacy.md)

## Two measurements identify where the largest increases occur

I divided 14 training chromosomes into thirds by the P12 H3K27me3 genotype difference and separately by the adult H3K36me2 difference. Both use the mean of log₂(1 + track signal) within each genotype at 4,001 bp windows. I then fixed those thresholds and tested the same definitions on five reserved chromosomes. Within the 4,752 sites, 694 have a relatively high early shift in H3K27me3 and low adult shift in H3K36me2. The remaining 4,058 are the comparison set.

| Adult outcome at H2AK119ub gain summit | High early H3K27me3 change and low adult H3K36me2 change | Remaining sites | Relative frequency and chromosome interval |
|---|---:|---:|---:|
| New H3K27me3 peak at the summit | 41/694 (5.9%) | 13/4,058 (0.32%) | 18.44 [9.54, 39.82] |
| Crosses the lower decile of reference signal | 78/694 (11.2%) | 44/4,058 (1.08%) | 10.37 [7.80, 13.94] |
| Passes that reference in both library halves after starting below it | 61/694 (8.8%) | 29/4,058 (0.71%) | 12.30 [8.21, 18.93] |
| Δlog₂(1 + signal) greater than 1 | 250/694 (36.0%) | 362/4,058 (8.9%) | 4.04 [3.48, 4.78] |
| Significant increase within the historical H3K27ac interval, when measured | 301/640 (47.0%) | 755/3,777 (20.0%) | 2.35 [2.06, 2.66] |

The original adult H3K27me3 reads corroborate the distinction between change and eventual signal. The date-adjusted model supports increases at 1,897/4,752 sites. At 1,685 of those 1,897, the endpoint is still lower than a reference value with separate statistical support. At 49 of the 54 sites that become peaks, the mutant endpoint clears the reference value with statistical support. [Raw counts and endpoint model](adult.md)

The two features concentrate 41/54 new peaks (76%) in 14.6% of the sites. **Most sites in this group still do not acquire a peak.** On reserved chromosomes alone the counts are 6/115 versus 5/730, relative frequency 7.62 [4.91, 21.83]. The small event count and five chromosomes limit precision. Intervals resample chromosomes with the libraries and score thresholds held fixed. The model selection search is documented. These are new genomic locations within the same experiments.

The pattern extends to the active set defined by an independent P60 H3K27ac study (69/1,000 vs 23/4,852, ratio 14.56 [8.51, 28.77]). Excluding sites within 10 kb of any control H3K27me3 peak retains 41/684 versus 10/4,017 (24.08 [11.93, 58.10]). Simple extension from adjacent strong control peaks seems inadequate. A low undetected precursor, cell mixture, chromatin contacts or a combination of processes could still matter.

[All definitions and frequencies](results/event_rates.tsv) · [Individual acquired sites](results/acquired_peaks.tsv) · [Chromosome counts](results/event_chromosomes.tsv) · [Fixed thresholds](results/joint_thresholds.tsv) · [Selection and testing history](questions.md)

## How much separates sites with similar H2AK119ub gain?

I also compared the 694 sites with 657 at the opposite extreme, low early H3K27me3 change and high adult H3K36me2 change. I weighted both groups to balance the level and genotype difference of local H2AK119ub and H3K27ac, starting accessibility, initial P12 H3K27me3, chromosome, sequence and genomic position. The effective numbers of sites were 246 and 258. The balanced groups have the same mean H2AK119ub DiffBind fold of +0.805 and the same mean H3K27ac Δlog₂(1 + signal) of −0.736.

Within each H3K27me3 library I took the log₂ ratio of the two groups' weighted mean signal. This ratio cancels a uniform library scale. The ratio increased by **1.47 log₂ units [1.07, 1.87]** in mutants. After subtracting the same difference in the 11–50 kb flanks, 0.92 [0.52, 1.31] remained. The intervals use four paired comparisons across age-matched adult libraries. In the smaller reserved population, the fully weighted difference was +0.90 [0.59, 1.22] with limited support (effective sizes 22 and 28). A smaller matching model gave +1.19 [0.85, 1.52].

In the same weighted comparison, the local 5mCG + 5hmCG increases were +6.61 and +7.04 percentage points, a difference of −0.43 [−2.50, +1.93] in the chromosome analysis. The mean 25 kb nuclear RNA difference between genotype effects was +0.076 log₂ CPM [−0.038, +0.182], despite a larger local H3K27me3 increase and a more negative PC1 change in the first group. A tight correspondence between local H3K27me3 and expression is not guaranteed at these sites.

Adding the two candidate measurements to a simpler model containing local H2AK119ub, H3K27ac, ATAC, location, sequence and P12 control H3K27me3 raised Q² on reserved chromosomes from 0.395 to 0.555. The product term raised Q² further to 0.567. A broader model with 120 features reached 0.667. There is little need to invoke a sharp biochemical switch.

[Weighted contrasts](results/joint_ratio_all.tsv.gz) · [Other assays](results/joint_effects_all.tsv.gz) · [Balance and support](results/joint_support_all.tsv.gz) · [Reserved comparisons](results/joint_ratio_holdout.tsv.gz) · [Held-out metrics](results/joint_model_holdout.tsv)

## Why H3K36me2 change deserves a closer look

At higher H3K36me2 change, matched sites had a smaller increase in local H3K27me3 but a larger loss of nuclear RNA signal in the surrounding 25 kb. The two outcomes differ in resolution. I separated H3K36me2 libraries for selection, balance and checking the difference, then measured RNA in four age- and sex-matched pairs excluded from baseline matching.

| Upper minus lower quarter of measured change | H3K27me3 log₂ ratio contrast | 25 kb RNA difference in log₂ CPM |
|---|---:|---:|
| H3K36me2 | −0.85 [−1.17, −0.53] | −0.241 [−0.285, −0.197] |
| H3K36me3 | +0.36 [+0.15, +0.56] | +0.127 [+0.096, +0.157] |

These intervals describe variability across the outcome libraries, conditional on the selected sites. The H3K36me2 directions recur on reserved chromosomes with estimates of −0.67 and −0.262. The measures in the split comparison are relative changes. More H3K36me2 can reflect reduced conversion to H3K36me3 during transcription, or other processes affecting either state.

[All split estimates](results/k36_all_library.tsv) · [Reserved chromosomes](results/k36_holdout_library.tsv) · [Alternative peak count estimates](results/k36scale_all.tsv) · [Within-gene comparisons](results/within_gene_all.tsv)

In 291 genes with at least two disjoint active landmarks inside the same gene, selecting the two most dissimilar H3K36me2 changes using part of the data gave a +0.177 difference in unused H3K36me2 tracks and a −0.134 difference in H3K27me3 on the log₂(1 + signal) scale. Reversing the split gave +0.205 and −0.125. The same-gene contrast weakens an explanation based solely on which gene contains the site.

A separate gene-level model suggested that the H3K36me2 shift measured elsewhere in the gene mattered more for RNA than the extra local component did. The same-gene analysis had only 173 eligible expressed genes on the reserved chromosomes, where this distinction was unresolved. The relative importance of broad and local components remains exploratory.

[Gene scale estimates](results/scales_all.tsv) · [Reserved gene scale estimates](results/scales_holdout.tsv) · [Earlier H3K36me2 and H3K36me3 interpretations](legacy.md)

## What else changes at these sites?

**RING1B.** Among the 54 summits newly covered by H3K27me3, 19 have a significant RING1B gain versus 75 of the remaining 4,698. That is a 22.0-fold difference [14.2, 31.5] across chromosomes. In 17/54 versus 36/4,698, the differential call and stringent support from multiple fragment-count comparisons coincide. An expanded match for starting chromatin state and activity considerably weakens the contrast of arithmetic mean signals. The lab manuscript describes a subtle average RING1B gain and some large exceptions. This analysis identifies a subset of those exceptions. [Evidence and limits](ring.md)

**Zic1–Zic4.** Two H2AK119ub gain summits near the same promoter-capture partners have DiffBind folds of +1.56 and +1.62. Their H3K27me3 changes are +2.41 and +0.18 in log₂(1 + signal). The associated contact clusters around 90.69 and 91.96 Mb differ by −0.535 [−0.731, −0.339] in the adult mutant change in log₂ observed/expected Hi-C signal. Neither summit gains an H3K27me3 consensus peak. The two new peaks closer to the promoters are a separate event inside Gm29478. [Map](figures/zic_map.pdf) · [Locus study and direct strand-specific RNA](zic.md)

**Promoter contacts.** On the other 18 chromosomes, I found little average preferential loss of contacts with the partner gaining more H3K27me3. The adult change in relative contact is −0.009 log₂ units [−0.029, +0.012] for 1,801 promoter bins with multiple P7 granule-cell precursor contacts. A small effect with H3K27ac losses recurs, with important uncertainty about its magnitude. [Comparisons and distributions](pif.md)

## What changes when all six H3K36 pairs are included?

The primary analysis omitted pair 4 from H3K36me2 because the filename and count matrix disagreed. The [later cohort evidence](../cohorts/README.md) supports S8 as the mutant. Using all six nominal pairs, and redefining the K36 thirds on the original training chromosomes, gives 41/700 versus 13/4,052 new H3K27me3 peaks. The difference in relative H3K27me3 gain between matched joint extremes is +1.46 log₂ units [1.05, 1.87]. The two marks were measured in the same animals. I therefore separated the six H3K36 pairs into three disjoint groups, each with one male and one female pair, for assignment, baseline matching and verification. Across the 36 ways to do this, the upper and lower quarters of H3K36me2 change still differ in H3K27me3 response (−0.834 [−1.149, −0.520]) and held nuclear RNA (−0.234 [−0.272, −0.196]). After matching, the difference in total modified-CG change was only +0.18 percentage points in independent adult batch 1 and +0.20 in batch 2, which includes the K36 animals.

[Six-pair rates](results/six_joint_rates.tsv) · [Outcomes](results/six_outcomes.tsv.gz) · [CG changes by batch](results/six_cg_by_batch.tsv) · [Unsupported comparison](results/six_unsupported.tsv) · [Signal identity and assay interpretation](specificity.md) · [Technical figure](figures/specificity.pdf)

## Limits

The affected sites were chosen from H2AK119ub gains in H3K27ac-positive regions. K36 signal and methylation were not used to define that broad population. The finer comparisons followed an exploratory search, with assignments and failures in [the test record](questions.md). The [exact count comparison](readouts.md#direct-remeasurement-from-the-adult-count-export) reproduces the key CG estimates first made from the BigWig fractions. The histone and DNA measurements come from enriched bulk cerebellar nuclei. Neither coexistence in one cell nor a reaction order is established. H3K36me2 was measured in adults, so its decline might be a consequence of H3K27me3 accumulation. The contact observations are consistent with several mechanisms. Different cell proportions, changes in transcription, correlated chromatin marks, local visibility and limited detection could all contribute. [Paired mapping of the adult H3K27me3 libraries](reference_check.md#the-eight-adult-h3k27me3-measurements) recovered many additional fragments and similar directions for the original contrasts. The [paired P12 check](scale_check.md#what-is-changed-by-an-alternate-alignment-reference) includes the first complete collection only. The paired-reference checks use the original positions and weights, with new H3K27me3 measurements at the same positions.

[Final scope and limits](closeout.md) · [Reproduction guide](reproduction.md) · [Independent mESC study plan](conway_plan.md) · [Laboratory analysis audit](legacy.md) · [Code](code/) · [Quantitative results](results/) · [Execution logs](logs/)
