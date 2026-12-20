# Study - Polycomb - Pif

<!-- investigations/polycomb/pif.md -->
# Is the larger trimethylation gain at a promoter's less frequently contacted partner?

**On average the contact difference is small.** For 1,801 promoter bins with several previously detected partners, I compared the partner with the largest adult H3K27me3 increase to that with the smallest. The mean H3K27me3 contrast between the chosen locations is 0.392 log₂(1 + signal). In adult Hi-C the corresponding mutant/control shift in relative contact is −0.009 log₂ units, or about 0.6% lower [−0.029, +0.012 log₂]. This is a test of the relative distribution of contacts within the set of published partners. A loss of all contacts equally, or changes at one unusual locus, could still occur.

The [Zic study](zic.md) suggested a much larger difference in some cases. I excluded its chromosome, chr9, from this extension. The primary test used locations determined in independent normal cells. A second, smaller comparison restricted the partners to the active H2AK119ub gains. These populations have some of the same pairs and use the same lab samples.

## What the comparison measures

1. [Riegman et al., reviewed preprint](https://doi.org/10.7554/eLife.111003.1), reported promoter-capture Hi-C from P7 granule progenitors. I read supplementary tables 2 and 3 of the corresponding [bioRxiv v2 release](https://doi.org/10.1101/2024.08.22.609103) via Europe PMC PPR898286. The 106,589 published protein-coding promoter bait to nonbait interactions have unique IDs. The 13,650 with reported ATAC, H3K4me1 and H3K27ac support use shorter bait names. Matching by ID gives exact agreement on both sets of coordinates. All 73,651 distinct autosomal fragments have the expected HindIII motif at both boundaries on interpreting the published positions as one-based inclusive. Shifting by one base in either direction gives no matches. [Sources](results/riegman_sources.tsv) · [Boundary checks](results/riegman_boundaries.tsv) · [Extraction](code/riegman.py)
2. For each bait containing a GENCODE vM25 protein-coding TSS, I selected the TSS nearest the fragment midpoint, breaking a tie by symbol. The primary panel requires a reported marked partner containing a clean 501 bp [Sarropoulos atlas site](../lineage/methods.md) by center. Where several qualify, the one with the highest mean accessibility in the four normal P4 and P7 granule progenitor libraries represents that fragment. The narrower alternative requires an exact H2AK119ub gain summit from the 4,752-site panel in a published partner with or without the three-mark support. Within a partner it retains the one with greatest control H3K27ac. [Selection code](code/pif_frames.py)
3. The Hi-C observations are from the laboratory's 5 kb maps at P13 and in adults, three libraries per genotype per age. I combined TSSs sharing a Hi-C bin. A physical promoter bin need not identify a particular gene or transcript. Center distances are 50 kb to 1 Mb, and both 3 × 3 windows and shifted controls must be usable in both stages. I removed overlaps among the partner windows within each promoter in order of the same accessibility or acetylation priority. The primary panel has 5,312 pairs at 1,801 bins with multiple partners. The secondary comparison has 519 pairs at 203 bins. [Flow and counts](results/pif_flow.tsv) · [Site measurements](results/pif_sites_all.tsv.gz)
4. Each 3 × 3 window is an average of observed/expected contacts. I used cis ICE normalization and measured the expected value separately in each chromosome, distance and library, including usable zero-count pixels. The [construction code](code/pif_maps.py) checks central and averaged values against the earlier implementation wherever possible. This covered 5,626/5,628 unique training pairs and 2,969/2,970 reserved pairs, including singly linked promoters. [Training checks](results/pif_verified_training.tsv) · [Reserved checks](results/pif_verified_holdout.tsv) · [Shared Hi-C methods](../contacts/hic_methods.md)
5. Within each promoter bin I ranked partners by their H3K27me3 genotype differences in adult CUT&RUN in ±2 kb windows. The highest and lowest measurements give one pair per promoter. A given partner can contact more than one promoter. For each Hi-C library I took the mean observed/expected across the high members divided by that for the low members and transformed the ratio by log₂. The genotype difference in this statistic estimates a mean shift in contact preference. A second calculation averages differences of log₂(1 + observed/expected) across promoter bins. This places less weight on very strong contacts. Regressions subtract the promoter mean from every quantity and give each promoter bin equal total weight. [Methods and calculations](code/pif_test.py) · [Selected pairs](results/pif_selected_all.tsv.gz) · [All library measurements](results/pif_library_all.tsv.gz)

## A modest association with H3K27ac

This table orders the sites toward higher H3K27me3 change or lower H3K27ac change. All pointwise 95% intervals in the table use the Hi-C libraries as the units. The final column is a direct difference between those two ranking tests within each Hi-C library.

| Promoter bins | Larger H3K27me3 change | Lower H3K27ac change | Acetylation ordering minus trimethylation ordering |
|---|---:|---:|---:|
| 13 training chromosomes, 1,140 bins | −0.010 [−0.038, +0.018] | −0.036 [−0.062, −0.010] | −0.026 [−0.038, −0.014] |
| 5 reserved chromosomes, 661 bins | −0.007 [−0.020, +0.007] | −0.025 [−0.033, −0.017] | −0.018 [−0.039, +0.003] |
| 18 chromosomes, 1,801 bins | −0.009 [−0.029, +0.012] | −0.032 [−0.052, −0.013] | −0.023 [−0.033, −0.013] |
| Active H2AK119ub gains only, 203 bins | −0.007 [−0.060, +0.046] | −0.030 [−0.088, +0.028] | −0.023 [−0.076, +0.029] |

An additional leave-one-chromosome-out interval is [−0.026, +0.008] for H3K27me3 in the full P7 panel. In the reserved set alone that interval is [−0.047, +0.033]. The size of the estimated effect remained below the prespecified 0.05 log₂ margin there. Using only half the H3K27me3 libraries to pick the partners gives similar estimates. These are new contact comparisons on five chromosomes that had been examined for other questions in these same cohorts. There is less precision in the H2AK119ub subset. None of the intervals adjusts for the exploratory search over alternative marks and thresholds.

The two prioritizations nominate the same partner in 795 of 1,801 promoter bins. The small difference between their overall effects is less certain across genomic regions (chromosome interval −0.048 to +0.002). Keeping the promoter fixed and shifting only its partner by 25, 50 or 75 kb in either direction also weakens the acetylation comparison to −0.015 [−0.037, +0.007] after subtracting the difference in these nearby controls. Some of the observed association may reflect the surrounding chromatin. Changes in PC1 are associated with changes in these contacts in adjusted models. Both derive from related Hi-C measurements, so that association does not establish an independent structural explanation.

A stronger version of the result did not transfer clearly. After a [training screen](results/pif_large_training.tsv.gz), I selected promoters having any eligible partner with H3K27ac change below −0.5. Within this group the acetylation-ranked contrast was −0.097 [−0.173, −0.021] on the training chromosomes (287 bins) but −0.027 [−0.103, +0.048] on the reserved chromosomes (161 bins). In the latter group, the P13 effect was −0.031. The magnitude and the prediction of a stronger adult shift remained unresolved.

[Training estimates](results/pif_direct_training.tsv.gz) · [Reserved estimates](results/pif_direct_holdout.tsv.gz) · [All estimates](results/pif_direct_all.tsv.gz) · [Direct comparisons](code/pif_compare.py) · [All other marks and controls](results/pif_pairs_all.tsv.gz) · [Within-promoter models](results/pif_regressions_all.tsv.gz)

## Individual sites vary considerably

Using a within-promoter difference of log₂(1 + observed/expected), 922/1,801 bins have an estimated decrease for the partner with higher H3K27me3 change and 879 have an increase. For 208 bins the difference is below −0.25 and for 172 it exceeds +0.25. Complete ordering of the six libraries occurs in both directions (137 lower, 108 higher). In the acetylation ranking there are 992 decreases and 809 increases. Limited coverage and three libraries per group make many individual estimates noisy. Among all 20 allocations of the six Hi-C libraries to two groups, 14/20 give a directional imbalance at least as great as the observed H3K27me3 result and 2/20 as great as that for acetylation. This comparison keeps all positions and shared anchors together and assumes exchangeability of genotype labels. Two-sided evidence from six libraries alone cannot be very precise.

The absence of a large group-average contact preference does not refute a local mechanism at Zic1/4 or at individual targets. The measured promoter-capture partners were defined at P7. Contacts could have formed or disappeared later. Neither a measured contact nor the ranking of its chromatin marks by itself identifies a necessary enhancer or establishes a causal effect on transcription.

[Site-level changes](results/pif_variation_sites.tsv.gz) · [Sign, magnitude and permutation counts](results/pif_variation.tsv) · [Calculation](code/pif_spread.py) · [Selection and findings over time](questions.md)


---

# Study - Polycomb - Substrate

<!-- investigations/polycomb/substrate.md -->
# Does abundant H3K27me1 identify a propensity for H3K27me3 acquisition?

**Adult control H3K27me1 is higher at many sites that gain less H3K27me3.** This is the reverse of a simple model in which abundant H3K27me1, as measured across this tissue, favors accumulation of H3K27me3 after Bap1 loss. Larger genotype responses in H3K27me1 also accompany smaller H3K27me3 responses in the same 4,001 bp regions. The latter comparison gives a different and less stable result for new peaks, which are rare in these regions.

The early developmental state remains a separate question. The control H3K27me1 samples used here were collected at P63 and P78. H3K27me3 comes from different material at P12 or at P50–68. This study cannot trace H3K27 methylation on an individual nucleosome, determine the H3K27me1 amount available at the time of trimethylation, or assess H3K27me2. The [long-gene and regional evidence](methyl_states.md) and [four-group comparison](joint_methyl.md) distinguish the H3K27me1 and H3K36me2 associations.

## Equating local histone changes

I used the [4,752 H2AK119ub gain summits](README.md#the-distinction-between-more-h3k27me3-and-a-called-peak) in regions with control acetylation and no control H3K27me3 consensus peak. I selected the upper and lower quarters of H3K27me1 in one collection and checked their ordering in the other. This ranking uses the mean of log₂(CPM + 0.25) for proper paired fragments at MAPQ ≥30. I repeated the calculation with the collections reversed, averaging the two resulting genomic weights before comparing H3K27me3 in each library. Each H3K27me1 collection has two controls and two mutants. Spearman correlation between the two collections is 0.816 for controls, 0.812 for mutant minus control and 0.916 for mutant levels.

The local comparison balances H2AK119ub and H3K27ac control levels and changes at 1,001 and 4,001 bp, H2AK119ub calling-interval measures, P12 control H3K27me3, initial accessibility, the fraction of reference CpGs covered across DNA samples, gene and promoter annotation, sequence features and chromosome. The extended comparison also includes initial RNA in three controls, starting H3K36me2 and H3K36me3 levels, PC1, H2A.Z, P12 H2AK119ub and H3K27ac and their flanking control levels, the P12 H3K27me3 response, P12 H3K27ac and H2AK119ub changes, and the adult H3K36me2 response. Both comparisons below also balance the mean and mean square of the fraction of the region masked in the laboratory Bowtie index. The [original analysis before adding that mask](results/me1_me1_effects.tsv) gives similar directions.

### Adult H3K27me3 genotype response in higher minus lower H3K27me1 regions

The table shows adult mutant minus control in the mean of log₂(CPM + 0.25). Each comparison uses all four adult H3K27me3 controls and four mutants. I fitted the known collection and sex effects when estimable. The reported 95% intervals use Student t over the experimental libraries. A second interval resamples 19 autosomes with site weights and libraries fixed. Both are conditional on the selection of sites and analysis.

| H3K27me1 ranking | Local adjustment [library interval] | Extended adjustment [library interval] | Extended, chromosome interval |
|---|---:|---:|---:|
| Control level | −0.383 [−0.533, −0.232] | −0.155 [−0.236, −0.074] | [−0.247, −0.068] |
| Mutant minus control | −0.423 [−0.585, −0.261] | −0.353 [−0.525, −0.181] | [−0.527, −0.185] |
| Mutant level | −0.595 [−0.788, −0.401] | −0.480 [−0.597, −0.363] | [−0.618, −0.342] |

The upper and lower groups by control H3K27me1 differ by +1.12 and +0.76 in the unused collection after extended adjustment. Their effective sizes in the two rotations are 366 versus 365 and 333 versus 341. By change in H3K27me1, the validation differences are +0.59 and +0.56 with sizes 217 versus 189 and 75 versus 65. The latter particularly restricted comparison has less support than the 1,188 initial assignments per tail suggest.

Weighting each site's signal before taking the logarithm gives weaker evidence for an extended **control level** difference. The estimate becomes −0.179 [−0.361, +0.004], with chromosome interval [−0.343, −0.011]. In the original extended comparison without the extra reference mask, matching also on half of the adult H3K27me3 controls then assessing the other half gives mean-log estimates of −0.171 [−0.325, −0.017] and −0.165 [−0.781, +0.451]. There are only two controls and two mutants in each half. The starting level has a weaker association than the H3K27me1 difference under these specifications.

[Measured data and assignment checks](results/me1_me1_splits.tsv) · [Marker agreement](results/me1_me1_agreement.tsv) · [Visibility matching](results/substrate_me1_balance.tsv) · [Collection-adjusted effects](results/substrate_me1_effects.tsv) · [Individual sample contrasts](results/substrate_me1_samples.tsv.gz) · [Exposure definitions](code/me1_forecast.py) · [Reference and inference checks](code/substrate.py)

## Detectable change and rare peaks

The adult H3K27me3 [site-count model](adult.md) supports more gains at lower control H3K27me1. The table uses the **extended** match. Counts indicate sites with any positive weight over the two rotations. Rates and ratios use the actual weights, including unequal contribution among those sites. The chromosome intervals compare weighted rates. The mutation effects in the two H3K27me1 collections can disagree about assignment of a site to a given group.

| H3K27me1 ranking | H3K27me3 outcome | Upper group count and weighted frequency | Lower group count and weighted frequency | Relative frequency [chromosome interval] |
|---|---|---:|---:|---:|
| Control level | Increase at FDR <0.05 | 513/1,506 (30.0%) | 705/1,584 (43.1%) | 0.70 [0.59, 0.81] |
| Control level | New consensus peak | 9/1,506 (0.70%) | 28/1,584 (2.17%) | 0.32 [0.02, 0.94] |
| Mutant minus control | Increase at FDR <0.05 | 275/1,582 (28.8%) | 994/1,529 (47.3%) | 0.61 [0.47, 0.80] |
| Mutant minus control | New consensus peak | 6/1,582 (2.16%) | 37/1,529 (1.13%) | 1.90 [0.13, 18.07] |

Supported decreases are rare. For the control-level ranking there are 3/1,506 in the upper and 7/1,584 in the lower group. For the change ranking there are 4/1,582 and 1/1,529. The remaining 990/1,506 and 872/1,584 in the first comparison and 1,303/1,582 and 534/1,529 in the second meet neither differential-call criterion. A failure to enter a peak is compatible with an increased measured H3K27me3 level.

The H3K27me1 change ranking is particularly sensitive for new H3K27me3 peaks. Before matching, there are 4/1,188 versus 23/1,188 when using P63 to assign groups and 3/1,188 versus 30/1,188 when using P78. The weighted contrast after matching goes in the **opposite direction**. One event accounts for 51% of the upper group's event weight and one for 67% of the lower group's. The effective numbers of events are 3.0 and 2.1 respectively, calculated as the reciprocal sum of squared weights after renormalizing on events. Dropping just one position can erase the adjusted difference (range −0.06 to +1.78 percentage points). Its chromosome interval is −1.91 to +4.74 percentage points. The weighted change ranking is therefore a poor guide to rare peak acquisition here. The separate continuous responses and more frequent increases are better characterized.

The **mutant** H3K27me1 ranking has 0 new peaks among 1,378 sites with positive upper weight and 42 among 1,474 with lower weight. It explicitly uses a measurement in the perturbed tissue. A low level and previous depletion have different meanings. A region with very low initial H3K27me1 could have little further decrease even if it enters a new H3K27me3 peak.

[Raw event counts by collection](results/me1_me1_events.tsv) · [Weighted rates, support and sensitivity](results/substrate_me1_events.tsv) · [All 54 events with contributions](results/substrate_me1_new_peaks.tsv.gz) · [Site weights after adding reference masking](results/substrate_me1_weights.tsv.gz)

## What happens to the H3K36me2 comparison?

I also returned to the [36 rotations of H3K36me2 samples](timing.md). Adjusting the original weighting model for the H3K27me1 control and response from the P63 collection, the adult H3K27me3 contrast on log ratios is −0.997 [−1.281, −0.714]. Using P78 gives −1.024 [−1.312, −0.737]. The same-library changes versus the original comparison are +0.026 [−0.018, +0.070] and −0.001 [−0.067, +0.065]. On mean logs the original contrast of −0.498 falls to −0.449 and −0.445. The held H3K36me2 separation remains +0.438 and +0.430.

The adjustments do not impose equality of H3K27me1 in other samples. After balancing the P63 measurements, the P78 change still differs by −0.090 on the mean-log scale. After balancing the P78 measurements, P63 differs by −0.006. In the original comparison the differences were −0.146 and −0.066 respectively. The adult H3K36me2 ordering of H3K27me3 responses therefore persists under these adjustments. The [same-site four-group study](joint_methyl.md) and [disjoint internal positions](within.md) consider the neighboring marks in more detail.

[Conditional fit](code/me1_condition.py) · [H3K27me1 check in the other collection](results/conditional_me1_me1_effects.tsv) · [Recomputed library intervals and direct differences](results/substrate_me1_effects.tsv) · [Execution](logs/substrate_bap.log)
