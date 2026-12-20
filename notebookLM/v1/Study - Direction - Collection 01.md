# Study - Direction - Overview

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


---

# Study - Direction - Cortex

<!-- investigations/direction/cortex.md -->
# What does Dnmt3a loss do in cortex at the two ages?

**The sequence-associated difference between strands grows with age in normal cortical neurons. It is already weaker in Dnmt3a mutants at P0, and the separation widens substantially by P39.** The effect at P39 is clearest at sites where cortical DNA normally acquires modification. The total amount of modification in these regions is also far lower after Dnmt3a deletion.

This is an external genetic control. It asks whether perturbing a specific writer can disrupt the association we measure, in a defined neuronal population. It cannot identify the enzyme responsible for a Bap1 effect. See the [cerebellar Dnmt3a deletion](../cerebellar_dnmt/README.md), [technical issue in a different cortical assay](../sequence/gu_results.md) and [Bap1 data](../evoc_strands/README.md).

## Comparison

The [Li et al.](https://doi.org/10.7554/eLife.66909) methylomes are from male Neurod6-lineage cortical excitatory neurons. [The 12 samples](../valleys/results/li_all_sources.tsv) comprise six P0 controls and two P0 cKO libraries with one contributor each, two P39 control and two P39 cKO pools of two each. All values here come from these **cortical** observations. The first column changes which tissue supplied the independent selection of genomic positions.

| Sites selected for normal T gain | P0 control | P0 cKO | P39 control | P39 cKO | P0 effect | P39 effect | Change in effect |
|---|---:|---:|---:|---:|---:|---:|---:|
| Cortex | +0.306 | −0.167 | +1.133 | −0.057 | −0.473 | −1.190 | **−0.717 [−0.749,−0.685]** |
| Cerebellum | +0.140 | −0.219 | +0.841 | −0.019 | −0.359 | −0.860 | **−0.501 [−0.549,−0.453]** |

Each number is the A coefficient on a within-CpG strand difference in bisulfite protection, in percentage points per single-orientation DNMT3A score SD. The genotype contrast is cKO minus control. I estimated the interaction within a tissue-defined selection on exactly the same sites. The change in the genotype effect is 0.216 points more negative [0.173,0.259] with cortical selection. The cortical gain vs stable interaction difference is −0.449 [−0.481,−0.418]. These are genomic intervals. [Measurements and controls](results/cortical_effects.tsv.gz) · [Contrasts](results/cortical_contrasts.tsv) · [Counts by screen](results/cortical_splits.tsv.gz).

Several qualifications matter.

* At sites of cortical gain the mean T change in controls is +36.54 points, from 35.79% to 72.34%. In mutants it is **−7.51**, from 34.73% to 27.22%. The P39 genotype difference in T is −45.11 [−45.35,−44.87]. Cortical controls and mutants are far apart in amount. Relative to this the strand difference is small. T falls 31.84 points [31.49,32.19] in the P39 genotype comparison using the cerebellar selection. The chemical shifts are not a quantitative replica of the Bap1 phenotype.
* At strong A difference (≥2 single-orientation SD), the strand gap changes by −2.40 [−2.51,−2.30] at P39 in the cortex-defined gains and −1.12 at P0. Preferences for A and TET pointing in opposite directions give −3.29 at P39, and when aligned −1.28. The P39 log₂ odds of a favored-only versus other-only modified call from different strands, formed after summing site probabilities for the strong A rule, fall by 0.231 [0.220,0.242]. This is conditional on apparent discordance. Varying the total can still change which sites enter such a ratio.
* Requiring ≥3 calls for every strand in every sample gives −1.169 in the P39 A coefficient and a −0.694 interaction. Shifting the flanking bases by +21 bp in the original model gives a nonzero interaction of −0.133 [−0.157,−0.108] at depth one. Nearby context is an imperfect negative control. Different sequence effects can be correlated. The [additional basis model](results/flank_basis.tsv.gz) uses the earlier cerebellar labels and a different support rule. The P39 cKO also weakens the part of A carried by additive flank preferences.

## Construction and recovery

For each CpG having the required laboratory coverage I read the Li allC records, restored the two strand positions from the published positive and negative strands and required that their counts add back to the [earlier collapsed files](../ring_dna/results/li_counts.tsv). The [P39](results/files_li_P39.tsv) and [P0](results/files_li_P0.tsv) ledgers include input, parsing and output hashes. These are mm10 data. Use zero-based coordinates of the C on the plus reference.

Use the [cortical classifier](../nanopore/cortex_plan.md) with ≥2 calls at P0 and ≥5 at P39 in all controls, combined across strands. Require five such CpGs in each clean 500 bp window, with the usual flanking exclusions. Estimate the normal difference using one P39 pool and three P0 controls (alternating indices). Use the opposite P39 pool and other three P0 controls for estimation together with the cKO samples. Rotate both choices, retaining ±20 and ±5 point gain, loss and stable rules. The cerebellar labels were defined on the same regions in the original lab study. The two definitions can overlap. The column `tissue` indicates this label source. All outcomes come from Li et al.

For the primary estimate require each strand to be observed in every Li sample on these sites. This gives 805,835–871,766 cortical-gain sites and 613,129–647,273 cerebellar-gain sites. Within a definition all outcomes use the same sites. Fit the linear model in [the EM analysis](../em_strands/methods.md), equalizing the contributions of the two members of a cKO group at the level of per-library fractions. Average over the four overlapping assignments. The chromosome intervals retain all observations of the repeated control pools together. The separate `P39only` comparison relaxes the P0 requirement on outcome measurement only. The assays are cross-sectional, with distinct biological and chronological exposures.

From [the strand preparation](reproduce.md) and [Li reference](../valleys/methods.md), use the private environment and the following commands. The archived contact and alignment conventions are unchanged.

~~~bash
source research/code/activate.sh
d="$RESEARCH/investigations/direction"
"$PY" -u "$d/li_strand.py" P39
"$PY" -u "$d/li_strand.py" P0
"$PY" -u "$d/cortical.py"
"$PY" -u "$d/cortical_check.py"
~~~

[First P0 run and interruption](../../logs/ori_li0_status.tsv) · [Final P0 library after release of staging space](../../logs/li_finish_p0_part1.log) · [Main model](../../logs/cortex_p0_p39_part1.log) · [Checks](../../logs/li_rebuild_status.tsv). The previous stage stops before reusing an incompletely joined archive. The new check recomputes chromosome contrasts with the archived cross-products, then rebuilds the age screens separately with grouped observations in pandas and estimates individual-library coefficients on the two complementary assignments. The [individual samples](results/cortical_libraries.tsv) are available for the complementary 11 and 22 assignments. Each of the 19 autosomes' eligible counts and each group mean agrees with the primary calculation. The P39 cKO A estimates for the two libraries on cortical gains are −0.052 and −0.060 on the first assignment, −0.058 and −0.058 on the second. [Per-chromosome inputs to the fit](results/cortical_design.tsv.gz) · [Oriented numerators](results/cortical_numerators.tsv.gz) · [Implementation](cortical.py) · [Direct check](cortical_check.py).


---

# Study - Direction - Mixture

<!-- investigations/direction/mixture.md -->
# Two kinds of sites that normally acquire modified CG pull apart in Bap1 mutants

**The contrast between two chromatin responses is larger than any shift produced by exchanging the measured mature cell types.** This test uses two groups of 500 bp regions that both normally gain over 30 percentage points in modified CG. At sites with higher H3K4me3 and RING1B the mutants acquire substantially less than controls. Where H3K27ac falls they acquire more. The mutant difference between the two groups grows with age. The absolute bound on a cell mixture helps explain why a general dilution of granule nuclei is an inadequate account of this particular contrast. It does not identify the initiating event.

This is a new analysis suggested by [the strand comparison](README.md). I saw the initial dyad-weighted results before [recording the disjoint and common-coverage tests](../acquisition/predictions.md#a-mixture-test-within-the-normally-gaining-regions). This distinction is consequential. The references constrain some explanations for the **amount** phenotype more strongly than for the **orientation** phenotype.

## Regions and outcomes

Start with the [lab's normal developmental comparison](../acquisition/README.md). Separate control pools select sites with an increase of at least 20 points in modified CG. In the first split, among those clearing the 4 kb neighborhood filters, 3,259 windows had higher adult H3K4me3 and RING1B under the read criteria. Another screen identified 7,158 with lower adult H3K27ac. They shared 121. Here I exclude those 121 from **both** and repeat in all four splits. This gives at least 3,032 and 6,988 windows per assignment. The cutoffs are a log₂ relative change larger than 0.5 in the specified direction and at least ten pooled fragments for each mark in that screen. These are observed changes, without requiring significance in the chromatin data.

The first group can include lower H3K27ac estimates below the cutoff. Sites in the second group can meet either of the two other marker criteria alone. The three sets of histone and occupancy measurements do not all come from one cohort. These groups use adult mutant as well as control chromatin. I call them markers of the response. There is no evidence that the marks caused the DNA patterns.

| Average over four assignments, % of CG | P12 control | Adult control | P12 mutant | Adult mutant | Control age change | Mutant age change |
|---|---:|---:|---:|---:|---:|---:|
| Higher H3K4me3 and RING1B | 27.3 | 60.9 | 26.5 | 50.5 | +33.6 | +24.0 |
| Lower H3K27ac | 38.6 | 70.1 | 40.2 | 76.9 | +31.5 | +36.7 |

Each estimate uses the same dyads in each measured pool and equal weights for regions. The first minus second contrasts of genotype effects are **−2.28** [−2.53,−2.06] at P12 and **−17.10** [−17.77,−16.51] in adults. The difference between them is **−14.82** [−15.47,−14.28]. The four selections exchange pools. Only four distinct library observations per stage and genotype enter. The intervals resample chromosomes holding measured DNA and selected groups fixed. [Every arm and split](results/mature_observed.tsv.gz) · [Contrasts](results/mature_contrasts.tsv.gz) · [Coverage](results/mature_sizes.tsv.gz). These large normal increases are similar in magnitude. Their starting and ending levels differ substantially. The issue of separation at more closely matched control states is distinct.

## The bound

For each reference cell population j, let dⱼ be its mean modification in the first group minus its mean in the second. A mixture with the same DNA weights at all those loci has contrast equal to a weighted average of dⱼ. The greatest possible difference of this contrast between any two mixtures is the maximum dⱼ minus the minimum. It does not matter how different the proportions are, even if they go from all of one type to all of another. A constant offset affecting both groups in the same sample cancels. This bound requires the profiles to be appropriate for the tissue and assay, and requires a common set of effective mixture weights over the two groups. Locus-dependent changes in recovery, differences in cellular states and unmeasured cell types remain possible.

I used the [Liu et al. adult cerebellar atlas](../composition/README.md), 391 nuclei from 12 classes. I used a seven-class subset with relatively high coverage to retain more common positions. The seven used here are granule cells, Purkinje cells, Golgi cells, the two molecular layer interneuron groups, oligodendrocytes and Bergmann glia. All seven must have at least one call at the same genomic CpG, which must also occur in every lab library. A window contributes if it has at least one such CpG. Pool counts within each class at that CpG, then average across the same CpGs and windows as the laboratory values. This uses the same strand-merged outcome in each group.

| Coverage and eligible references | First / second windows at minimum | Observed magnitude | Largest reference shift | Excess [95% chromosome resampling] |
|---|---:|---:|---:|---:|
| Seven, identical CpGs | 2,926 / 6,682 | 17.25 | 7.03 | **10.22 [8.53,11.80]** |
| Seven, source half 1 | 1,830 / 3,904 | 17.04 | 5.85 | 11.19 [8.43,12.56] |
| Seven, source half 2 | 1,427 / 2,984 | 18.13 | 7.20 | 10.93 [7.52,13.78] |
| All twelve, identical CpGs | 357 / 702 | 17.04 | 8.13 | 8.91 [1.67,9.87] |
| All twelve, same windows, allow different CpGs | 1,337 / 2,895 | 16.90 | 8.61 | 8.28 [5.51,10.89] |
| Seven plus P12, normal WGBS at both ages and nanopore | 2,744 / 6,100 | 17.56 | 9.71 | 7.85 [5.93,9.73] |

Units are percentage points. In the primary seven-class comparison, the largest contrast was −11.19 for granule cells and the smallest −18.22 for Purkinje cells. Adult control nuclei gave −9.33 and mutants −26.58. A second calculation joins the earlier strand-merged HDF5 products to the original positions and recomputes the genomic averages with grouping by window. [Verification](results/mature_verified.tsv). The normal profiles added in the last row come from the lab's control animals at P12 and the other lab's 7-, 8- and 79-week cerebellar data. They represent examples of ages and preparations. They cannot stand in for every immature or mature neuronal state.

* The seven-class bound still falls short by 10.78 points at distal sites, 10.92 after excluding windows touching annotated repeats, and 11.23 when requiring each chromatin measurement to agree in direction across the additional library subsets. In each case the comparison excludes the overlapping group. [All specifications and extremal classes](results/mature_limits.tsv.gz).
* Some comparisons with 12 classes are poorly supported. With all the extra assays covered, only 308 and 584 windows remain at minimum. The excess of 5.29 has a chromosome interval of [−2.00,+8.07]. Using common windows in just one of the two source halves can leave only 126 and 228, likewise inconclusive. [Insufficient sets](results/mature_skipped.tsv.gz). The broad claim is limited to the observed profiles. The 5,000 bootstrap estimates sample entire chromosomes with replacement and recompute the extremal references, conditional on those measured profiles. Varying the source nuclei can further change the bound.
* The effect also appears in [pilot WGBS](results/mature_pilot.tsv). Pair 1 gives −11.18 in 1,553–1,565 windows with both marks higher, versus +5.56 in 3,526–3,643 with lower H3K27ac, a contrast of **−16.74** [−18.64,−14.84]. Pair 2 gives −3.56 in 470 versus +6.57 in 1,024–1,057, a contrast of **−10.14** [−13.78,−6.49]. Corresponding evoC contrasts on the same positions are −17.23 and −15.12. Each pair uses the other adult batch for the trajectory criterion and both P12 splits. Require support at the same CpGs in both pilot animals, then equal weight per covered window. Both male pairs also contributed to evoC. They supply a second chemistry and only two pilot comparisons. [All coverage and sign counts](results/mature_pilot_splits.tsv.gz).

## What about the apparent change in strand preference?

The strand contrast is smaller relative to the reference range. I used the same forward-minus-reverse genotype slope and biochemical score units as the [four-mouse study](README.md#the-bap1-pilot). The measured CpGs in the pilot and reference classes differ in their coverage. I restricted all to sites with both strands covered in the four external WGBS mice. On that support the pilot difference is −1.54 and the estimated range among classes is 5.78, from −0.07 in endothelial cells to +5.71 in granule. The point estimates require redistribution of at least 26.6% of the DNA, computed as 1.54 divided by 5.78. Including just the seven on their common sites gives 25.9%. Estimating the needed reference support using the external WGBS means gives 26.7–27.2%. Allowing an error of one point per score SD in the pilot target lowers the first bound to about 9%. I would **not** rule out a contribution from mixture to this smaller pilot result. No measured change of those sizes in actual cell proportions is known.

The [optimization](atlas_bounds.py) allows completely different weights on the reference cell profiles in each condition and separately tests replacing granule DNA alone. It minimizes half the sum of absolute changes in weights. If this minimum exceeds one, no pair of nonnegative mixtures has the requested difference. For example, the strand slope plus the means of modified CG at all gains and all losses taken as two broad sets can be fitted with a total change of 0.36 when arbitrary weights are allowed. Adding the additional marker groups above makes exact representation infeasible. These are compatibility tests with observed reference values. Their tolerances are sensitivity choices. [Class estimates](results/mixture_profiles.tsv.gz) · [All bounds](results/mixture_bounds.tsv.gz) · [Input levels](results/mixture_inputs.tsv.gz) · [Coverage alternatives](results/atlas_slopes.tsv.gz).

[Measurements and reproduction](reproduce.md) · [Original mature-cell comparison at ATAC peaks](../composition/README.md) · [An independent test using developmental ATAC profiles](../state_mixture/README.md).
