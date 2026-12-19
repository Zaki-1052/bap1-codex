<!-- investigations/polycomb/README.md -->
# Why only some active H2AK119ub gains become H3K27me3 peaks

**The combination of an early H3K27me3 increase and an adult H3K36me2 decrease identifies most of a small group of new H3K27me3 peaks.** It also separates much more common changes in continuous trimethylation signal among sites with comparable H2AK119ub gain and H3K27ac loss. The data support a relationship with developmental history and local H3K36 methylation. They leave the order of events open.

[Main figure](figures/joint.pdf) · [RING1B](ring.md) · [Zic1 and Zic4](zic.md) · [Independent promoter partners](pif.md) · [H3K36me3 assay warning](specificity.md) · [Historical comparisons](legacy.md)

The findings concern Math1-Cre cerebellar measurements. Genotype effects are mutant minus control. Mark signals are relative within a library. Individual animal overlap is documented in the [cohort review](../cohorts/README.md), particularly between H3K36 assays and adult evoC batch 2. Independent read-level checks of adult H3K27me3 and a public technical comparison are still in progress.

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

The affected sites were chosen from H2AK119ub gains in H3K27ac-positive regions. K36 signal and methylation were not used to define that broad population. The finer comparisons followed an exploratory search, with assignments and failures in [the test record](questions.md). The histone and DNA measurements come from enriched bulk cerebellar nuclei. Neither coexistence in one cell nor a reaction order is established. H3K36me2 was measured in adults, so its decline might be a consequence of H3K27me3 accumulation. The contact observations are consistent with several mechanisms. Different cell proportions, changes in transcription, correlated chromatin marks, local visibility and limited detection could all contribute. Additional read-level verification is in progress.

[Current scope and outstanding checks](checkpoint.md) · [Laboratory analysis audit](legacy.md) · [Code](code/) · [Quantitative results](results/) · [Execution logs](logs/)
