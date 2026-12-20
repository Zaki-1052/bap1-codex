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
