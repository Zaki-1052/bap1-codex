# Study - Valleys - Overview

<!-- investigations/valleys/README.md -->
# RING1B gains identify a deficit in the normal acquisition of modified CG

**About one fifth of the adult RING1B gain sites account for over half of the net decrease in DNA modification at those peaks.** These sites lie in regions with low modified CG in young controls that are no longer classified as low in adults. At the same sites, independent control pools gain 27.1 percentage points of modified CG from P12 to the adult cohort. Mutants gain 12.8 points.

That deficit is larger than at other tested RING1B sites with similar normal trajectories and H2AK119ub shifts. The same positions are sensitive to DNMT3A loss in two independent cortical studies. So are many comparison sites where Bap1 loss has a much smaller effect. This distinction helps separate a normal requirement for DNA methylation machinery from the selective effect of this mutation.

![Normal and mutant trajectories, matching, and external cortical contrasts](figures/acquisition.png)

[Vector figure](figures/acquisition.pdf) · [Source table](results/panel_data.tsv) · [Plot code](figure.py) · [Methods and reproduction](methods.md) · [Test history](predictions.md) · [How the question arose](../ring_dna/README.md)

## Which sites make the difference?

In the initial survey the 756 RING1B gain summits had a mean adult decrease of 4.52 points in total modified CG. We found striking differences near [Eomes](../cell_identity/README.md), including apparent under-acquisition of modified CG in flanking DNA. I predicted that the effect would often occur near the boundaries of larger regions with low modification.

To test this, I used **only controls** to classify regions by their normal developmental pattern. One female and one male pool from each age defined the regions. I measured change using the remaining control pools and corresponding mutant pools at both ages. There are four ways to assign the two early halves and the two adult batches. Each reported estimate averages those four correlated results. The two ages are distinct cohorts, and the nominal P12 and adult measurements have different preparation and sequencing histories. No change was observed longitudinally within a mouse.

The main definition uses a 30% cutoff on a smoothed profile of total modified CG, a minimum run size of seven CpGs, and no minimum physical length. I ask whether the central base of a tested RING1B peak lies within one of these regions. This is a **regional** rule. Individual CpGs can have values above the threshold. “Early only” below describes the control segmentation. It does not require either an individually significant age change or a zero signal in adults. I measure DNA in a 401 bp window at the summit.

| Control state of the RING1B gain summit | Number across splits, of 756 | Normal age change | Mutant age change | Adult mutant − control |
|---|---:|---:|---:|---:|
| In a low region only at P12 | 143–145 | +27.06 | +12.79 | −13.67 |
| In low regions at both ages | 334–336 | +3.67 | +1.94 | −1.36 |
| In a low region only in adulthood | 11–13 | −18.44 | −19.61 | −1.16 |
| Outside low regions at both ages | 264–266 | +4.10 | +0.14 | −3.68 |
| All | 756 | +7.93 | +3.04 | −4.52 |

[Per-split results](results/fate_splits.tsv.gz) · [All effects and uncertainty](results/fate.tsv.gz) · [Individual assignments](results/fate_assignments.parquet). All values are percentage points. “Outside” admits near-boundary and intermediate modification. At the early-only sites the P12 genotype difference is +0.60 [−0.02,+1.22], the adult difference −13.67 [−15.98,−11.36], and the **difference of genotype effects** −14.27 [−16.72,−11.82]. These intervals vary genomic composition by dropping one chromosome at a time, holding each of the tested pools and segmentation calls fixed. They are not mouse confidence intervals. The four genomic definitions give adult estimates of −14.22 to −13.28. The corresponding effects on 5mCG and 5hmCG are −10.36 and −3.29 separately. Most of the result is local. The 501–2,000 bp flanks change by −2.65 points, giving −11.02 for center minus flanks [−12.97,−9.07].

For the first split, 105/144 early-only sites fall by over five points in the held-out adult comparison, and 6/144 rise that much. The other 33 have smaller differences. Among all tested RING1B peaks below the differential cutoff, 557/14,669 are early-only in this split, and 190 of the 557 fall by over five points. All four splits appear in the [frequency table](results/early_frequency.tsv). Each has 129–131 early-only RING1B gain sites that rise by over five points in the separate normal comparison.

Across the four assignments, early-only status occurs in about 19.0% of RING1B gains (143–145/756) versus 3.7% of tested peaks below cutoff (533–557/14,669). The frequency ratio is 5.14 [3.93,6.71] over chromosomes. The first group contributes **−2.60 points to the −4.52 mean**, or 57.7% [46.4%,69.0%] of the *net* decrease across RING1B gains. This is a signed contribution to a mean. It is not a fraction of the entire cerebellar DNA phenotype or a measure of causal attribution. Moving the smoothed cutoff to 50% reduces membership to 102–113/756 and the contribution to 45.1%, with a mean effect among those selected of −14.36. [All denominators](results/early_frequency.tsv) · [Intervals](results/early_intervals.tsv) · [Threshold comparison](results/strata_summary.tsv.gz).

### The prediction about large valleys mostly failed

This finding does not require a large, deep DNA methylation valley. I used the [Li et al. definition](https://doi.org/10.7554/eLife.66909) of a low region classified as an unmethylated region by MethylSeekR with a length of at least 5 kb and at most 15% mean modification. At the primary cutoff, only 2/756 RING1B gain summits lie within 500 bp of a young valley edge in either control split. Within 2 kb there are about 17–18. Some clusters of gains are near these boundaries, but this explains little of the total. Among RING1B gains *and* H2AK119ub gains without a control Ac peak there are **zero** within 500 bp and only 2–3 within 2 kb, out of 384 H2AK119ub centers.

The important distinction among the smaller regions is that **many disappear completely**. For 86–94 early-only RING1B gain sites the P12 region has no overlap with an eligible adult low region. The adult effect there is −13.58 points. At the 51–57 where part remains but the summit is outside, it is −13.81. The large effect is not confined to loss at the edge of a surviving region. Individual affected sites are broadly distributed. The 143–145 are in 142–144 separate 25 kb bins. [All boundary definitions](results/strata.tsv.gz) · [Region counts](results/region_counts.tsv) · [Large regions](results/long_low.tsv.gz).

## Is this just where more DNA modification is normally added?

This is a serious alternative. Across the early-only sites, control modification rises by 27.06 points at RING1B gains, compared with 14.54 at RING1B peaks that tested below cutoff. In mutants both groups rise by about 12 points. The RING1B gain classification therefore starts with far more room for incomplete acquisition than its comparator.

I balanced the groups using the control DNA values in a separate set of pools. Adding starting chromatin and the H2AK119ub shift retained effective sample sizes of at least 109 and 175 sites after rounding. I assessed the changes in the held-out pools. When weighted to resemble one another, control changes now differ by **0.76 points** and mutant changes by **−6.28 points**. The adult comparison is −12.37 at RING1B gains versus −5.22 at the other sites. The difference of −7.15 [−9.96,−4.33] includes a stronger change at the center than in the flanks. The smaller P12 difference between groups is −0.11 [−0.81,+0.59]. The direct difference across ages is −7.03 [−10.03,−4.04].

| Matching information | Additional adult effect at RING1B gains, points [95% chromosome interval] |
|---|---:|
| None | −10.75 [−13.36,−8.14] |
| Control DNA, both ages | −5.92 [−7.90,−3.95] |
| Also sequence, position and starting chromatin | −6.35 [−8.19,−4.51] |
| Also H2AK119ub control and change | −7.15 [−9.96,−4.33] |
| Also changes in H3K27ac, ATAC, H3K27me3 and H3K36me2 | −5.02 [−7.52,−2.53] |

[Effects](results/conditional.tsv.gz) · [Support](results/conditional_support.tsv.gz) · [Weighted means](results/conditional_balance.tsv.gz) · [Chromosome refits](results/conditional_omissions.tsv.gz). These are distinct overlap-weighted populations. Their differences do not estimate mediation. In the H2AK119ub-adjusted analysis, the 5mCG contribution is −5.73 points and the 5hmCG contribution is −1.43. The other signals may lie on the same biological pathway. In the 50% sensitivity, the corresponding estimate for total modification is −5.77.

The result also occurs **without requiring H2AK119ub gain**. At early-only RING1B gains inside and outside the H2AK119ub gain calls the mean adult differences are −13.20 and −14.66 points, respectively. Outside can include small positive changes and sites without a tested H2AK119ub interval. This weakens a rule requiring a significant H2AK119ub increase at every site susceptible to this phenotype.

## What do the independent perturbations add?

The relevant sites are strongly sensitive to the loss of a DNA methyltransferase in two independent cortical studies. In [Li et al.](https://elifesciences.org/articles/66909), deleting Dnmt3a in the Neurod6 lineage reduces modified CG by 28.51 points at P39 at the 143–145 RING1B sites with the P12-only low state in the Ferguson data. The same estimate at comparison sites is −25.90 points. This comparison uses the identical set of measured CpGs for every group within a summit. Applying the additional requirement of coverage in all eight [Gu et al.](https://doi.org/10.1038/s41588-022-01063-6) libraries reduces the number of usable sites but lets us compare isoforms.

| Effect in each experiment on its own control background | RING1B gain sites, 126–127 | RING1B below cutoff, 450–469 | Difference [95% chromosome interval] |
|---|---:|---:|---:|
| Bap1 loss, adult cerebellum | −13.98 | −2.78 | −11.19 [−14.19,−8.20] |
| Dnmt3a cKO, P39 cortical excitatory neurons | −28.41 | −27.07 | −1.34 [−5.90,+3.23] |
| Dnmt3a1 loss, P21 neuronal nuclei | −24.03 | −22.10 | −1.93 [−5.00,+1.14] |
| DNMT3A1 N-terminal deletion, P21 | −10.09 | −9.11 | −0.98 [−3.66,+1.70] |
| Dnmt3a2 loss, P21 | −0.62 | −0.32 | −0.31 [−1.95,+1.34] |

[Li-only coverage](results/external_P39.tsv.gz) · [Positions shared by all studies](results/external_P39Gu.tsv.gz) · [External chromatin](results/external_chromatin.tsv.gz). Each external comparison has two measured libraries per condition. The shared wild-type samples among Gu contrasts are not independent controls for each isoform. The experiment-specific estimates use different mice, regions of brain, ages, genetic alleles, cellular preparations and chemistries. These comparisons cannot establish whether the cerebellar response is caused by impaired recruitment of DNMT3A1.

The key distinction is between **a site that normally needs DNMT3A and a site whose response to Bap1 loss is explained by that requirement**. Both groups have strong evidence for the former in cortical neurons. They do not separate the Bap1-sensitive sites well. Even balancing the two cortical control methylomes and the three most relevant perturbation effects gives an adult cerebellar difference of −10.00 [−13.04,−6.96]. Adding the lab's control DNA to that balance reduces it to −5.66 [−8.11,−3.21]. This helps explain why overlaying Dnmt3a-loss targets alone would be insufficient.

## Remaining questions

The [new raw fragment analysis](chromatin.md) shows a focal increase of H3K4me3 and accessibility at these sites, alongside a broader H3K27me3 increase. The current [predictions](predictions.md) address the specificity of this response.

One interpretation is that control DNA normally acquires modification as early regulatory sites close, while both accessibility and newly detectable PRC1 persist at a subset after Bap1 loss. Another is that a primary change in DNA modification alters recruitment of Polycomb complexes. Histone remodeling, TET-dependent turnover, a different mixture of cell states, and assay recovery can lead to similar observations. The regulatory sites are selected from an adult RING1B experiment. The direction of the causal sequence is open. [Current tests](predictions.md) address broad genomic prevalence, histone signal, control age dependence and the separate roles of reference alignment and local state.

## Cortical time course at the same dyads

The [full comparison](results/external_both.tsv.gz) now includes all 12 published Li et al. libraries. Restricting to ≥2 observations in all eight P0 libraries, ≥5 in all four P39 libraries and the common laboratory grid leaves 17,904,028 autosomal CpG dyads. Among 143–145 early-only RING1B gain sites, normal cortical modification rises from 15.14% at birth to 36.44% at P39. The conditional Dnmt3a mutants go from 14.02% to 7.93%. At the 532–556 RING1B-below-cutoff comparison sites, controls go from 18.97% to 36.61% and mutants from 18.22% to 10.70%. The change in the genotype difference in cortex is −27.39 points in the first set and −25.16 in the second. The direct contrast is −2.23 [−6.64,+2.19] over chromosomes. In the Bap1 data on that same set of CpGs, the direct contrast is −11.14 [−13.82,−8.46].

The cortical result provides a substantial developmental change and a perturbation response at the same positions in independent animals. It still does not explain why the two groups differ so much after Bap1 loss. The large fall below the P0 level in the Dnmt3a conditional knockout differs from the positive, reduced gain in the cerebellar Bap1 experiment. Age, tissue, cellular selection, assay and perturbation all differ. We cannot infer a quantitative fraction of enzyme impairment from these comparisons. [Adding Gu support](results/external_bothGu.tsv.gz) retains 10,728,291 CpGs and gives similar separation of the two experiments.
