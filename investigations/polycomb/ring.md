<!-- investigations/polycomb/ring.md -->
# RING1B gains concentrate at a small set of new H3K27me3 peaks

[Coverage, early history and RING1B figure](figures/ring_history.pdf) · [P12 analysis](early.md)

**Nineteen of the 54 H2AK119ub gain summits newly covered by H3K27me3 also fall in a significant RING1B gain.** The comparable fraction at the other active gain summits is 75/4,698. This is a 22-fold difference. Just 19 of 781 clean autosomal RING1B gains belong to the first group. Both the strong local association and the limited reach of this pattern matter.

This is an exploratory extension of the manuscript in `repos/astra-sources/research/bap1-paper.md`, lines 130 and 217–219. The authors report a modest aggregate RING1B increase at H2AK119ub gains and a larger effect at selected loci including Hist1. They propose that residual H3K27ac and limited accumulation of H3K27me3 may restrict canonical PRC1 recruitment. The new comparison helps identify some of the exceptions. RING1B CUT&RUN cannot identify a specific form of PRC1 or measure residence time. The observed co-occurrence cannot establish recruitment by H3K27me3. A repeated site response in different experiments is also compatible with a shared chromatin change.

## What agrees across the assays?

All 4,752 summits are inside control H3K27ac, outside control H3K27me3, in autosomal regions with coverage and complete primary covariates. Each of the 54 newly marked positions maps to a different adult mutant H3K27me3 consensus interval. A RING1B gain or loss means the **summit base** lies in a peak with an adult three-replicate DiffBind call at FDR below 0.05. The primary raw-data check counts proper paired fragments in a fixed 4,001 bp window using MAPQ ≥30 on both mates. A positive raw change means that the mean fragment count per million autosomal qualifying pairs is greater in mutants. These analyses use the same three RING1B libraries per genotype. I kept the single earlier pair from the four-replicate sheet separate.

| Adult RING1B outcome | Newly marked sites | Other active gain sites | Ratio of frequencies [95% chromosome interval] |
|---|---:|---:|---:|
| Tested peak spans summit | 46/54 | 2,958/4,698 | 1.35 [1.18, 1.54] |
| Significant gain at the summit | 19/54 | 75/4,698 | 22.04 [14.21, 31.46] |
| Significant loss at the summit | 0/54 | 72/4,698 | No losses observed in first group |
| Significant gain among tested peaks | 19/46 | 75/2,958 | 16.29 [10.83, 22.52] |
| Positive raw change | 40/54 | 1,935/4,698 | 1.80 [1.52, 2.04] |
| Negative raw change | 14/54 | 2,763/4,698 | 0.44 [0.27, 0.64] |
| Positive in both primary and earlier data | 32/54 | 838/4,698 | 3.32 [2.73, 3.85] |
| All three primary mutants above all three controls, earlier pair positive | 17/54 | 119/4,698 | 12.43 [7.25, 17.76] |
| Same ordering, also after collapsing duplicate endpoints, and a significant peak gain | 17/54 | 36/4,698 | 41.08 [23.23, 67.08] |

The rows overlap. Treat the last row as a way to define stringent examples. It combines a differential peak call with two quantifications of the same alignments and a comparison using an additional pair of libraries. The earlier run is one additional measurement per condition, with uncertain animal independence. The raw measurements do not supply several independent biological replications.

[Frequency calculations](results/ring_rates.tsv) · [Combined criteria and alternative subsets](results/ring_overlap_sensitivity.tsv) · [Distinct RING1B peaks](results/ring_peak_denominators.tsv) · [Every new site](results/ring_new_sites.tsv) · [All 4,752 sites](results/ring_site_support.tsv.gz) · [All sites with a significant RING1B gain or new H3K27me3 peak](results/ring_events.tsv)

### Does the result depend on one locus?

Removing chr9, which contains the strongest new sites near Zic1/4 and Eomes, leaves 16/51 versus 71/4,572 significant RING1B gains, frequency ratio 20.20 [12.30, 28.81]. Keeping one summit per 25 kb bin by highest control H3K27ac gives 16/43 versus 51/3,900, ratio 28.45 [19.24, 40.18]. Excluding every summit within 10 kb of a control H3K27me3 interval leaves 19/51 versus 74/4,650, ratio 23.41 [15.10, 33.66]. The comparison away from CpG islands and farther than 2 kb from any gene start gives 11/30 versus 60/3,122, ratio 19.08 [12.99, 27.79]. Intervals resample chromosomes with the enrolled sites, peak calls and libraries fixed.

Among new H3K27me3 sites, 29 retain an adult mutant H3K27ac consensus peak. Seven of those retainers also show a significant RING1B gain versus 56/3,560 other retainers (15.34 [6.74, 24.69]). The other 25 lose coverage by an H3K27ac peak, and 12/25 gain RING1B versus 19/1,138 in the comparison (28.75 [16.22, 58.41]). Detection of all marks in the bulk assays does not imply that a single histone tail is both acetylated and trimethylated, or that the marks belong to the same cell. The cluster around Hist1 is a separate illustration of limitations of the exact-peak criterion. Three sites near 23.5–23.8 Mb on chr13 have convincing RING1B gains and ΔH3K27me3 above 1.9 log₂(1 + signal) without a consensus peak spanning the exact base. The same is true of an H2AK119ub gain around chr9:90.69 Mb in the Zic study.

### How large is the RING1B response?

In the 54-site group, the mean rises from 30.2 to 69.7 fragments per million, with group medians of 24.0 and 35.8. Among the other 4,698 sites, the means are 11.38 and 11.37. The median site-level log₂ mutant/control ratio, with 0.25 CPM added to each group mean, is +0.52 versus −0.08. There is substantial variation from site to site. Most of the 54 sites did not have a significant peak gain.

For the next comparison I calculated log₂(mean signal at the new sites / mean signal at the other sites) separately within each library. This ratio cancels a uniform change in library scale. I then subtracted the control-group average of those log ratios from the mutant-group average. The unadjusted contrast was +1.15 [0.47, 1.83] log₂ units across the three primary libraries per genotype (Welch interval). The earlier pair gave +1.30. Excluding chr9 leaves +0.82 [0.12, 1.52]. Removing the five most influential new sites, as identified by leaving each out, leaves +0.72 [0.01, 1.42]. The two most influential summits, near Gm29478 and Eomes, together supplied 29% of the mean mutant signal at the new sites. Capping all site signals at each library's 95th percentile leaves +0.13 [−0.14, 0.40]. **A small number of very high signals accounts for much of the contrast of arithmetic means.**

The comparison also depends on which sites can be matched. Weighting by overlap in H2AK119ub and H3K27ac, initial P12 H3K27me3, accessibility, CpG count and gene-start distance yields +0.78 [0.45, 1.12]. Adding local H2AK119ub change, fraction GC, initial PC1, H3K36me2, H3K27me1 proxy, H2A.Z and RING1B from the earlier control yields +0.16 [−0.03, 0.35]. The effective numbers were 45 and 205, with high weight on some comparison sites. The amount of attenuation is similar if the primary controls are used for matching. Conversely, holding one pair out of baseline matching at a time gives effects of +0.25, +0.13 and +0.09. These three selections overlap and are a sensitivity check only.

The arithmetic mean gives more influence to high-intensity positions. Giving equal importance to each site's log₂(CPM + 0.25) before averaging gives +0.46 [0.37, 0.54] after the extended match with the earlier control, and +0.69 [−0.01, 1.39] before matching. The extended model leaves an excess in the fraction of significant peak gains (weighted 31.8% vs 7.8%, ratio 4.07, chromosome jackknife [0.97, 17.11]). Adding initial adult H3K27me3 gives 32.8% vs 6.3%, ratio 5.21 [1.19, 22.74]. The uncertainty across genomic populations remains important. Logistic overlap models match selected covariate means. They cannot control all differences in detection power, initial chromatin, nuclear composition, local recovery or related assays.

[Site distributions](results/ring_distribution.tsv) · [Influence of individual sites](results/ring_influence.tsv) · [Assay and match sensitivities](results/ring_robustness.tsv.gz) · [Signals by library](results/ring_effect_libraries.tsv.gz) · [Match support](results/ring_match_support.tsv) · [Rates with refitted chromosome omissions](results/ring_matched.tsv) · [Additional fragment conditions](results/fragment_effects_ring.tsv.gz)

## Interpreting the apparent connection to H3K36me3

At the 17 most consistently corroborated sites, the adult H3K36me3 track also rises by an average of 0.71 log₂(1 + signal) while H3K36me2 falls by 0.65. My [assay check](specificity.md) raises a concern that some of the observed increase in the trimethylation track may reflect the H3K27me3 pattern. It would be premature to report biochemical conversion or co-occupancy at the affected nucleosomes.

[Data retrieval](code/bam_sources.py) · [Count construction](code/fragment_quant.py) · [Preliminary contrasts](code/raw_stats.py) · [Peak concordance and sensitivity](code/ring.py) · [Case and adjusted frequency estimates](code/ring_rates.py) · [Selection history](questions.md)
