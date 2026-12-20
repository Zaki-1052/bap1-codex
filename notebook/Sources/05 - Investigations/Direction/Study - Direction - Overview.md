<!-- investigations/direction/README.md -->
# The preferred strand of a CpG depends on how the region developed

**Update.** The pilot below led to a prediction in the [deep adult EM-seq pools](../em_strands/README.md) and a subsequent [evoC test at both ages](../evoc_strands/README.md). Both held. The external [cerebellar](../cerebellar_dnmt/README.md) and [cortical](cortex.md) writer deletions ask a different question. This page records what was known *before* those follow-ups.

**A strand that looks like a good substrate for both methylation and oxidation carries more modified CG than the opposite strand where total modification normally rises. It carries less where the total falls.** This comparison holds between the same sequences in independent mouse cerebellar methylomes. It also occurs when the two measurements come from a single normal granule nucleus.

An [exploratory Bap1 result](#the-bap1-pilot) follows from the normal comparison. At sites of normal gain, the strand preference associated with the DNMT3A biochemical measurements is weaker in both pilot mutant mice. The normal effect is much better established. In particular, the pilot has four mice, uneven coverage and uncertain cell composition.

![Matched strand signals in published normal cerebellum](figures/orientation.png)

[PDF](figures/orientation.pdf) · [Individual mice](results/figure_normal_mice.tsv) · [Granule source groups](results/figure_source_groups.tsv) · [Conditional comparisons](results/figure_discordance.tsv) · [Code](figure_normal.py). [Definitions and procedures](reproduce.md) · [Predictions and changes of direction](predictions.md) · [Independent criticism](../../reviews/direction/assessment.md).

## How to read this comparison

Consider a genomic CpG. Its two possible target cytosines sit on opposite strands, with reversed and complemented flanking sequences. The [biochemical measurements](../sequence/methods.md) give each orientation a relative preference score, determined independently of the neuronal experiments. DNMT3A can add methylation. A TET substrate can undergo oxidation from 5mC through 5hmC. The two reactions can have opposing effects on the total amount of modified CG. The biochemical measurements identify neither the enzyme present in a particular nucleus nor the local rate of a reaction.

Orient each CpG toward the strand favored by DNMT3A. Require a difference of at least one single-strand score SD. Separate the sites where a TET oxidation preference of at least half its own SD points the same way or the other way. Take the difference in the modified fraction between strands of that CpG. T here includes 5mCG and 5hmCG. Conventional bisulfite sequencing measures them together. This is separate from the [between-CpG comparison](../sequence/README.md), which gives each CpG a score averaged over orientations.

The [normal directions](../acquisition/README.md) come from the lab's independent P12 and adult control pools, in 500 bp windows with at least five common CpGs and a change of at least 20 percentage points. Four screens exchange which control pools define each group. The DNA exports provide one estimate per CpG dyad. Strand measurements come from other sources.

| Where both biochemical preferences favor the same strand | Normal gain | Normal loss | Difference |
|---|---:|---:|---:|
| Whole cerebellum, seven weeks, WGBS mouse 1 | +7.67 | −1.22 | +8.89 [8.06,9.72] |
| WGBS mouse 2 | +7.74 | −1.03 | +8.78 [8.19,9.36] |
| Whole cerebellum, eight weeks, nanopore CBM2 | +4.13 | −3.08 | +7.21 |
| Nanopore CBM3 | +4.47 | −2.86 | +7.33 |
| Whole cerebellum, 79 weeks, WGBS mouse 1 | +1.14 | −1.05 | +2.19 [1.62,2.77] |
| WGBS mouse 2 | +1.07 | −1.12 | +2.19 [1.58,2.80] |

These are **percentage points**, averaged across discovery assignments on all autosomes. Brackets quantify genomic variation by omitting chromosomes, holding the mice fixed. [Every WGBS comparison](results/strand_WGBS.tsv.gz) · [Nanopore](results/strand_nano.tsv.gz). The [original nanopore analysis](../nanopore/README.md) was first to test this prediction and gives +7.15 [6.76,7.54] on chromosomes 5–19 reserved after its pilot. I used an independent implementation for all 19 autosomes. It [agrees on 120 estimates](results/check_nanopore.tsv). The [Halliwell et al. study](https://doi.org/10.1038/s42003-025-07681-0) includes two technical preparations per female. I combined those within each mouse. [He et al.](https://doi.org/10.1126/sciadv.aba0521) have two males per age and two TAB runs per mouse. Their ordinary bisulfite data provide the prediction test without nanopore base calling or TET-based protection.

For each estimate I matched the exact oriented 8-mer across gain and loss sites. Within each 8-mer I also matched ten-point bins of total modification and 5hmCG in the other mouse. This helps with baseline differences. It does not remove them. For example, the evaluated seven-week mice still have 5.26 and 11.10 points more total modification in the normal gain set. The matched mass per arm is at least 16,127 and 17,218 sites respectively. The corresponding effective sizes are larger because I distribute each stratum's mass over all its observations. When the two biochemical preferences **oppose**, both groups have more total modification on the DNMT3A-favored strand, about +12.2 and +5.1 at seven weeks. The ordering remains clear and the sign reversal disappears.

## Within granule nuclei

In [391 previously profiled nuclei](../composition/README.md), the largest class-average separation of the two directions at aligned preferences is in granule cells, +10.33 points. It is +6.39 and +7.84 for the two molecular layer interneuron groups and below three for the other classes. These cells differ in depth, and the site definitions use bulk tissue enriched for granule nuclei. The same held-out experiments have not been performed in each neuronal lineage.

Of 1,019,291 CpGs in either age tail in any assignment, 129,678 have at least one granule nucleus with both strands represented. Across 96 granule nuclei there are 139,757 such observations. A given CpG can enter more than once. At aligned preferences, the average difference within a nucleus is **+8.99 vs −1.96** in gain and loss windows. Their difference is +10.95 [9.12,12.79] across chromosomes. Each of the 14 contributing dissection and collection groups gives a positive difference, ranging from +3.54 to +17.01. Those 14 groups can share animals. They are not independent mice. [All classes](results/atlas_orientation.tsv.gz) · [Windows and call counts by screen](results/atlas_orientation_counts.tsv.gz) · [Individual nuclei](results/same_nucleus.tsv.gz).

A further test uses only CpGs with exactly one call on each strand in the nucleus. In the first screen the gain set has 14,194 such observations. In 3,828 of them exactly one call is modified. Of those, 2,578 (67.3%) are on the favored side. In normal loss there are 2,885 total, 579 discordant and 249/579 (43.0%) modified on the favored side. Splitting the sources and comparing within identical 8-mers gives a 1.42 [0.98,1.85] log₂ difference in orientation odds across the four screens. [Counts](results/discordant_granule_counts.tsv.gz) · [Full analysis](results/discordant_granule.tsv.gz). The corresponding estimate across the two seven-week WGBS mice is +0.84 and across the nanopore mice +0.82. The 21 bp shifted scores give much less separation.

This addresses a specific alternative in which a fixed strand bias for each sequence accompanies arbitrary mean differences. It does not identify paired molecules. Two calls from one nucleus can originate from different homologs. Bulk libraries supply strand averages, not the number of molecules in each possible joint state. Neither the exact fraction of hemimodified duplexes nor the cause of the asymmetry is observed.

## What changes with age?

![Age comparison on the same normal-gain CpGs](figures/chemistry_age.png)

[PDF](figures/chemistry_age.pdf) · [Individual ages and chemistry](results/figure_age_chemistry.tsv) · [Code](figure_age.py) · [All controls](results/channels.tsv.gz).

At identical CpGs in all four He mice and both assays, the aligned-preference group in normal-gain regions has a total strand difference of **+8.35 at seven weeks and +1.88 at 79 weeks**. The favored strand gains 4.73 points and the opposite strand 11.20. Over that period the two sides gain similar amounts of 5hmCG (+4.61 and +4.87). The WGBS-minus-TAB component therefore changes from +2.45 to −3.76. On sites also measured by nanopore, the younger contrast in this component is +2.38, and nanopore itself gives +1.35 at eight weeks. No older nanopore comparison is available here. Estimates of WGBS minus TAB can be negative at individual positions. I retained them. In the first age group, 8.12% and 8.46% of site-by-mouse estimates are negative on the favored and other sides.

The reduction in absolute strand separation at the older age could be partly mechanical near saturation. A [direct cross-product test](results/same_WGBS.tsv.gz) gives −0.481 [−0.506,−0.456] log₂ on ≥104,834 CpGs with both strands represented in every WGBS sample, compared to −0.025 with shifted sequence. A time-constant odds offset specific to each CpG predicts zero. This distinguishes the observed response from one saturation model. Age, preparation, cell composition and other aspects of DNA recovery remain confounded with only two males at each age. The mice are different individuals. The comparison cannot establish a gradual change at any particular age.

## The Bap1 pilot

**The association with a directional DNMT3A score is weaker in both adult mutant comparisons.** This is an exploratory observation in four mice. The original merged evoC export could not test a strand difference directly. The much larger group of normally gaining sites, including moderate scores, is useful because a subset defined by two strong score thresholds has few paired calls in the pilot.

![Pilot WGBS estimates and negative controls](figures/pilot.png)

[PDF](figures/pilot.pdf) · [Mice and paired-site support](results/figure_pilot_samples.tsv) · [Effects](results/figure_pilot_sources.tsv) · [Code](figure_pilot.py).

Within normal gains, regress the forward-minus-reverse difference in total modification on the forward-minus-reverse differences in DNMT3A, DNMT3B, TET and an ordinal DNMT1 preference. Include a constant and DNMT3A and TET scores shifted 21 bases away. A unit is one SD of the oriented score across 4,096 possible 8-mers, before subtraction. Coefficients compare DNA measurements to the known sequence at a position. They cannot assign an enzyme to it.

| Pilot comparison | Control slope | Mutant slope | Difference [chromosome interval] |
|---|---:|---:|---:|
| 3139 and 3391 | +4.02 | +2.15 | −1.87 [−2.55,−1.19] |
| 3200 and 3201 | +4.11 | +2.39 | −1.71 [−3.79,+0.36] |
| Average | +4.06 | +2.27 | **−1.79 [−2.91,−0.68]** |

Only sites measured on both strands within the given mouse enter this calculation. The genotype effect for the 21 bp shifted DNMT3A predictor, −0.58 [−1.51,+0.35], is also negative. The two pairs contribute equal weight, despite far fewer shared-strand observations for 3201. With at least 26,217 and 31,328 positions in the first pair, the comparison is more precise there than in the second (15,260 and 1,894). A restriction to one call on each strand gives −1.93. [Per-donor values](results/pilot_mice.tsv.gz) · [All estimates](results/pilot_effects.tsv.gz) · [Individual pair contrasts](results/pilot_genotypes.tsv.gz). All four contributed to the adult DNA pools. The other adult DNA batch and either early suffix determine the normal direction for each pair. The observed genotype difference in a continuously estimated slope arose after inspecting several discrete subsets.

**Does the result survive changes in coverage?** The pilot measurements support an association but do not remove every concern.

* The measured positions can differ across mice. Applying each sample's paired coverage to the **normal** seven-week and 79-week data gives apparent differences of +0.02 and −0.17. The pilot estimate over those same sites is −1.54 [−2.66,−0.42]. Requiring *all four calls* across two pilot mice leaves as few as 1,421 sites in the better measured pair and only 49 in the other. The estimate becomes −1.41 [−8.50,+5.69], inconclusive. 
* Requiring the **same strand** measured in both members of a pair gives 71,216–72,374 and 15,898–16,059 sites. With one common strand I subtract the independently measured genotype difference in the dyad mean, orient the residual and double it. This gives −1.97 [−2.66,−1.27], or −1.33 [−2.02,−0.65] without the subtraction. Applying each mask to the same underlying normal measurements gives +0.02 at seven weeks and +0.03 at 79 weeks. A [saturation model](results/pilot_shared_effects.tsv.gz) using empirical strand odds from seven-week controls or eight-week nanopore data gives −0.01 and −0.08 compared to −1.88 on their common pilot positions. This is a check of assumed reference offsets. Neither the true per-site offset nor the cell composition of the four pilot mice is established.
* Including singly observed CpGs with the opposite adult batch supplying an estimate of the dyad mean gives −1.46 [−1.78,−1.14] and a shifted coefficient of −0.03. The estimates depend on the centering choice. A fixed 50% reference gives −1.02. Where coverage depends on orientation and DNA level, this calculation can be biased. The two-strand results do not use this centering. Restriction to the same sites and strands does not guarantee equal conversion or read quality.
* The [allocation analysis](results/pilot_allocation.tsv.gz) compares the strands conditional on drawing one modified and one unmodified call at the same position. The DNMT3A coefficient is lower by −0.168 [−0.284,−0.051] log₂ units per score SD in mutants and −0.186 [−0.309,−0.064] at one observation per strand. Allocation rather than frequency of discordant calls contributes most of the point difference in the opposed subset, but exact-motif comparisons in several subsets including aligned preferences remain imprecise. The shift of the DNMT1 coefficient and the [independent critique](../../reviews/direction/assessment.md) argue for avoiding enzyme-specific claims.
* A change in mature cell representation could weaken this slope. Using reference cell averages and allowing an arbitrary shift between them, the point estimate of −1.54 for the paired normal-study support needs redistribution of about **26% of the DNA weight** on the observed class profiles. Allowing a smaller shift in the coefficient lowers that bound. The classes may be inappropriate and no cell proportion has been measured. In a [different comparison](mixture.md), simple mixture of these references has much more difficulty accounting for opposite shifts in the amount of modified CG.

These results do not tell us whether Bap1 loss accelerates or delays a particular enzymatic reaction. The direction for one aspect of the phenotype resembles the comparison of seven- with 79-week mice. Lower total modification at regions that normally acquire it can accompany a smaller strand difference, while in the external mice a smaller difference accompanies a higher total. The simultaneous changes deserve separate tests.

[Methods, limitations and reproduction](reproduce.md) · [Independent nanopore and ACE-seq study](../nanopore/README.md) · [Prior sequence evidence](../sequence/composition.md) · [Exploration order](predictions.md) · [Proposed small extension](external_check/README.md).
