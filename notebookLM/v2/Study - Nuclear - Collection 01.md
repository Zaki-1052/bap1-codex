# Study - Nuclear - Overview

<!-- investigations/nuclear/README.md -->
# Are the affected long genes in the same parts of the nucleus?

**Start with [the two DNA trajectories](timing.md) and [altered contact preferences](trans.md).** The first 100 kb trans results and the comparison against public Etv1 maps are ready. The [25 kb comparison](trans.md#the-comparison-at-25-kb) and [same-gene follow-up](../long_genes/README.md) test that interpretation. [Reproduction steps](reproduction.md). [Predictions before examining overlap](../../memory/hypotheses.md). The central scientific opportunity here is to place methylation, chromatin and transcription at loci defined in separate measurements of normal cerebellar development and perturbations of Etv1 and Brd4. The laboratory already knows that many of the longest genes and strongest enhancers are affected.

## Prior work in the lab

The earlier EC2 study, now at `/data2/rs_256/hic/cool/exploratory/megaenhancer_report/`, tested trans contact changes among large enhancer domains, links with RNA and peak changes, and gene length. I checked the README, the interpretation in scripts/08_make_report.py, the motif analysis and its output, the current Figure 5 README and normalization note in `/data2/rs_256/hic/cool/paper/`. The report used control peaks from this lab and a 25 kb stitch distance to define 171 domains spanning at least 100 kb. The current methods distinguish broad changes in regional contacts from discrete pairwise enrichments. These are related but distinct endpoints.

The README and `scripts/14_testJ_etv1.py` record that the exact enhancer-dense coordinates and Etv1-dependent lists were unavailable to that analysis. The motif test instead compared summits showing lower H3K27ac with nonsignificant summits, using a subsample of the latter and the presence of high-scoring sequence matches. The ETV1 result in `results/testJ_etv1_enrichment.csv` was weak (odds ratio 1.076, nominal P = 0.102). I have not independently replicated that motif test. A weak sequence-motif enrichment need not predict the answer to a direct comparison of two loss-of-function datasets. The earlier report is the laboratory's result, and the current [Hi-C analysis](../contacts/README.md) also supplies methods and competing explanations for interpretation.

## Material now available

[Zhao et al., 2026](https://doi.org/10.1038/s41556-026-02043-2) reported enhancer-dense nuclear neighborhoods in mouse cerebellar granule cells supported by Hi-C, SPRITE and imaging. In their system, both Brd4 and Etv1 affected transcription. Only a subset of perturbations altered long-range contact patterns. The [public article workbooks](results/nature_files.tsv) and [GEO series](results/series_sources.tsv) now provide data for a more direct test. Distinguish normal development between P6 and P22 from the series of days 2–28 after granule cell labeling at P6. Day 8 in this series corresponds to P14.

- [Supplement inventory](results/mega_sheets.tsv). In source workbook 4, Fig. 4e gives 195 enhancer-dense windows on the left and the same coordinates next to the post-labeling data on the right. Every interval is 105 kb and endpoints are multiples of 5 kb. Figure 4f is a different, variable-width enhancer list with H3K27ac measurements. In workbook 5, Extended Data Fig. 7e gives 261 gene-dense windows of length 100 kb. These are the paper's plotted regions. Do not identify them uncritically with the 500 kb bins used for subcompartment learning or every mega-enhancer. Some figure sample sizes differ from the number of spreadsheet rows. Check the numeric cells per time point before comparing means.
- Workbook 3, Supplementary Table 3 has three tables of **selected transcripts**. Their zero-based starting columns are 0 (Top1/2b), 20 (Etv1), and 40 (Brd4). The Brd4 title appears over column 42 but the IDs start at 40. I found 244, 1,662 and 656 transcript rows, reducing to 145, 779 and 344 unique nonmissing gene symbols. All reported logFC signs matched the difference of mean log₂ CPM between perturbed and control libraries in these rows. Match by gene, preserve repeated transcript results, inspect conflicting directions and avoid treating the absent rows as stable. The present arrays do not establish a full tested transcript universe. The RNA assay and its selection rules require attention, particularly nuclear versus ribosome-associated RNA.
- Extended Data Fig. 9c includes time-matched H3K27ac differences in the Etv1 perturbation. I retrieved the [six relevant H3K27ac or Brd4 signal tracks](results/external_marks.tsv), with genotype-level rather than per-replicate coverage. These can test effect distributions outside the selected regions. Mixed chromosome coverage, matched preparations and missing bases still need checks.
- [GEO sample inventory](results/public_samples.tsv.gz) and [available files](results/series_sources.tsv). Several processed files are at the **series** level even when a sample-level supplementary field says NONE. The first metadata pass missed numbered supplementary fields. The corrected version explicitly handles them. The files include d8 and d14 perturbation Hi-C maps and normal P6 and P22 maps. These can support contact-based tests if matched controls and depth are suitable. They are not all present on EC2 yet.
- Separate [reference workbooks](results/other_sheets.tsv) contain the gene-dense coordinates and developmental lists from [Scrutton Alvarado et al.](https://doi.org/10.1242/bio.062005) and additional supplementary tables from [Tan et al.](https://doi.org/10.1126/science.adh3253). The [mouse 1 Mb color files](results/external_dip.tsv) are being analyzed in the [architecture investigation](../architecture/).

## Retrieval

From the workspace, run

```bash
source research/code/activate.sh
n="$RESEARCH/investigations/nuclear"
"$PY" "$n/sources.py" nature
"$PY" "$n/sources.py" geo
"$PY" "$n/sources.py" supplements
"$PY" "$n/download.py" --task dip
"$PY" "$n/download.py" --task marks
```

[Retrieval](sources.py) · [Large files](download.py) · [Publisher log](../../logs/nuclear_nature.log) · [Corrections to source inventory](../../logs/nuclear_geo_urls.log) · [Additional tables](../../logs/nuclear_supplements.log) · [Dip-C](../../logs/nuclear_dip.log) · [ChIP tracks](../../logs/nuclear_marks.log). Reading copies and public coverage tracks remain in work/downloads/nuclear.


---

# Study - Nuclear - Trans

<!-- investigations/nuclear/trans.md -->
# Are enhancer-rich regions less likely to contact each other?

**Yes, by a similar fraction at P13 and in adulthood in the 100 kb maps.** The normal increase in contact preference is largely preserved. A mutant brain with a weaker adult contact signal can have undergone most of the same increase. This comparison also distinguishes availability of contacts across chromosomes from preference for a particular group of partners.

![Public perturbation check and lab estimates](figures/lab100.png)

[Vector PDF](figures/lab100.pdf) · [Original source selection](README.md) · [Library estimates](results/lab100_contrasts.tsv.gz) · [Counts and expectations](results/lab100_enrichment.tsv.gz) · [Contrasts and intervals](results/lab100_effects.tsv.gz)

### A test from a separate study

The previous lab analysis found high self-association of large enhancer domains and a smaller signal in Bap1-mutant adults. It used 171 stitched domains in the lab's own H3K27ac data. We retrieved the external enhancer-dense and gene-dense contact windows of [Zhao et al., Nature Cell Biology (2026)](https://doi.org/10.1038/s41556-026-02043-2). Of 195 enhancer-dense windows, 78 overlap a lab domain. The 261 gene-dense windows merge into just 66 contiguous blocks. We combined covered bases within each class before mapping them onto each contact grid. The labels come from external data. The lab comparisons share the original Hi-C cohorts.

The primary analysis considers how often one of the external regions contacts another **on a different chromosome**. The baseline model preserves the number of contacts that each bin makes with each partner chromosome. For example, it permits a region to have many more contacts than its neighbor while asking whether those contacts disproportionately reach enhancer windows. A value of 2 indicates twice the contacts expected under that model. It does not locate the region within the nucleus.

With the same mask in all 12 maps, 350 of 388 bins touched by the enhancer reference are usable. Those retain 18.355 of the original 20.475 Mb. The gene-dense panel retains 23.8 of 26.1 Mb, 238 of 261 bins. A control example shows how the denominator matters. In adult control M1 we observed 46,010 weighted, oriented raw counts between enhancer-dense windows. Spreading contacts uniformly within each chromosome pair would predict 7,192, yielding 6.40-fold enrichment. Preserving marginal counts instead predicts 19,732, yielding 2.33-fold preference. The two directions of a pair are both represented, and fractional bin overlap makes the counts non-integer. [All 12 raw and balanced calculations](results/lab100_enrichment.tsv.gz) include the actual denominators and a second version of the uniform model averaging chromosome-pair normalized ratios.

### What changes with age?

| Comparison of enhancer self-preference | Geometric mean before | Geometric mean after | Difference, 95% interval |
|---|---:|---:|---:|
| P13 mutant vs control | 1.570 | 1.469 | −6.42% [−11.99, −0.50] |
| Adult mutant vs control | 2.425 | 2.264 | −6.62% [−10.24, −2.86] |
| Adult vs P13, controls | 1.570 | 2.425 | +54.47% [+45.29, +64.23] |
| Adult vs P13, mutants | 1.469 | 2.264 | +54.13% [+47.60, +60.96] |
| Ratio of developmental fold changes, mutant vs control |  |  | −0.22% [−6.05, +5.98] |

The contrast is clear in these libraries. Inference beyond them is limited by only three biological replicates per group, and by age being confounded with the experimental series. The smallest possible two-sided fraction among genotype allocations within either age is 2/20 = 0.10. Both age comparisons reach this limit. These are Welch-type intervals on log₂ estimates. We cannot establish that the interaction is exactly zero or resolve small changes in trajectory.

The adult preference result also holds for raw contacts (−6.06% [−11.09, −0.74]) and in each chromosome omission. Using the laboratory's own domains gives −5.50% [−9.87, −0.92]. The uniform reference gives a larger adult loss at the external regions (−9.77%), with another −3.37% in the part attributable to the regions' marginal trans contacts. The factors combine by multiplication. The larger result from the uniform reference should not all be read as loss of partner selectivity. The [25 kb cross-resolution test](#the-comparison-at-25-kb) gives similar genotype effects.

### Is this a specific failure of the Etv1-dependent process?

The current evidence does not establish that. It makes a strong prediction possible. Zhao et al. show regions that depend especially strongly on Etv1 for forming trans contacts. We asked whether these regions show a disproportionate loss after Bap1 deletion.

I mapped their Fig. 5j groups to genomic coordinates using the unique high-precision control values in Fig. 4e at day 8 after labeling. All 195 have one and only one match within 5.1 × 10⁻¹⁰, and every other candidate is more than 10⁻⁷ away. The assigned day 14 response values give the three published counts and the expected threshold for the strongest group. The day 14 *control* data vary between panels. The inferred correspondences yield within-class correlations of 0.94–0.97. The count labels in Fig. 5k differ (34, 107 and 54), and the source workbook does not identify which other criteria changed them. I do not use those counts to assign positions. [Assignment and source values](results/enh_loci.tsv.gz) · [Parsing log](../../logs/nuclear_panel_ids.log).

I tested the map using the four merged public datasets in [GSE339018](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE339018). In the 25 kb KR-balanced matrices the recalculated vs published contact scores have Spearman correlations ≥0.990 in each condition. The actual log₂ changes have correlations of 0.872 at day 8 and 0.841 at day 14. We recover a day 14 decrease at 41/41 of the strong, 103/104 of the weak, and 34/50 of the comparison group. These groups were selected by those same data. The check validates the correspondence and approximate procedure. It cannot supply independent evidence of Etv1 biology. [By locus](results/public_by_locus.tsv.gz) · [All score correlations](results/public_check.tsv) · [Sign counts](results/public_directions.tsv) · [Direct pixel verification](results/public_pixels.tsv).

For the strong versus comparison groups, the recalculated difference in log₂ contact preference with enhancer-rich regions after Etv1 depletion at day 14 is −0.168. It is −0.017 at day 8. In the lab's adult Bap1 contrast at 100 kb the ratio of these preferences changes by just −0.97% [−4.38, +2.56]. The corresponding early effect is +2.18% [+0.40, +4.00]. The genotype-by-age estimate is −3.09% [−6.39, +0.32]. These comparisons differ in cell selection, perturbation, resolution, masks and time of measurement. They argue against singling out this particular Etv1 ranking as the obvious explanation of the Bap1 network change.

### A second comparison gives a different result

The [published long-transcript lists](results/long_transcripts.tsv.gz) distinguish genes that lose expression after Etv1 knockdown from genes that gain expression, and genes that lose expression upon Brd4 knockdown. These are selected by RNA response. I tested contacts **in Bap1** between the genomic regions spanned by each list and the 195 external enhancer-dense windows. A bin contributes according to the fraction of bases spanned by the transcript union. The estimate is weighted toward longer loci. Twenty similar transcripts of one gene do not contribute the same region twenty times.

| External comparison | Transcripts / gene symbols | Adult control preference | Adult mutant preference | Adult mutant change, 95% interval |
|---|---:|---:|---:|---:|
| Lower after Etv1 knockdown | 105 / 53 | 1.327 | 1.313 | −1.05% [−3.55, +1.52] |
| Higher after Etv1 knockdown | 334 / 146 | 0.636 | 0.714 | +12.36% [+8.73, +16.11] |
| Lower after Brd4 knockdown | 165 / 92 | 1.324 | 1.210 | −8.62% [−10.23, −6.97] |

The first two sets illustrate a pitfall. A large contrast between groups can come from the *opposite* group. Here the set with higher expression following Etv1 knockdown shows a large increase in Bap1 contact preference and still has fewer contacts than expected. We cannot attribute the entire relative change to loss from the Etv1-dependent genes. A general weakening of segregation between very different chromatin states could produce this pattern.

The two groups with reduced expression after knockdown have similar **mean** preference in controls and different responses to Bap1 loss. The ratio of the first row to the last rises 8.29% [3.57, 13.22] in adults and 2.73% [1.26, 4.21] at P13. Direct interaction +5.41% [1.18, 9.82]. This comparison is exploratory. The perturbation assays distinguished FANS nuclear RNA from ribosome-associated RNA. Gene length, the distribution of baseline states, developmental change and overlap with the partner windows could differ despite these near-identical means. The [gene-by-gene comparison](../long_genes/README.md) subsequently found that which partners appear most affected depends on the masks and resolution. The difference does not show that Brd4 causes the contact change or that transcription drives compartmentalization.

## The comparison at 25 kb

At this resolution the 195 regions overlap 975 bins. The common filter retains 941 bins and 19.74 of the 20.475 Mb, compared with 18.355 Mb at 100 kb. Starting with the original 5 kb maps, I independently coarsened and balanced all 12 libraries. The six adult files match 60,000 sampled pixels per library from a separate cooler implementation. Among >100,000 common finite bins in each file, the 99th percentile absolute log₂ weight difference after removal of the median scale is <8 × 10⁻¹¹. All 12 maps have converged ICE weights and agree on raw totals with their source libraries. [Exact checks for each map](results/lab25.tsv) · [Mask support](results/lab25_support.tsv) · [Pixel counts](results/lab25_depth.tsv) · [Plot](figures/lab25.pdf) · [All effects](results/lab25_effects.tsv.gz).

| 25 kb data | P13 | Adult | Adult versus P13 |
|---|---:|---:|---:|
| Control self-preference | 1.736 | 2.876 | +65.63% [53.72, 78.46] |
| Mutant self-preference | 1.605 | 2.657 | +65.57% [57.00, 74.61] |
| Mutant versus control | −7.58% [−14.09, −0.58] | −7.61% [−13.64, −1.16] | Interaction −0.04% [−7.19, +7.67] |

The raw common-mask comparison at 25 kb also has negative point estimates, −7.29% [−17.32, +3.97] early and −6.50% [−13.09, +0.60] late. The intervals include zero. The two resolutions use the same source libraries. Thus the data favor an offset in enhancer-dense preference with most developmental strengthening retained. They provide limited evidence on the size of a small genotype-by-age interaction.

The difference between Bap1 effects at the strong vs NC Etv1 groups is −0.91% [−5.53, 3.94] in adults, consistent with the weak 100 kb result. The published Brd4-loss and Etv1-loss transcript regions start with almost identical adult preference (1.4155 vs 1.4158). Bap1 effects are −10.06% vs −0.62%, respectively. The ratio of the *Etv1 to Brd4* groups changes +10.50% [6.85, 14.27], with a +6.78% [3.56, 10.11] genotype-by-age interaction. These are the original span-weighted comparisons. The [balanced gene scores](../long_genes/results/resolution_summary.tsv) show why they do not by themselves establish a mechanism specific to a particular class of trans partners.

### What did the other perturbations do in their own Hi-C experiment?

I retrieved three additional public merged maps for Brd4 at day 8 and day 14, and Top1/2b at day 8. In the gene windows, the calculated versus published day-14 log₂ response ranks for Brd4 and Etv1 loss groups correlate at .863 and .878, respectively. The corresponding correlations of the underlying control and perturbation scores exceed .99 in both groups. The Etv1 gain set is less well recovered (change ρ = .600). Its panel provides only day 14. The day-14 Brd4 map has a different sequencing set label (B) than the released control (A). Use as a check on the public scores, with no new individual biological variance estimate.

In a shared 88,023-bin mask, the day-14 Brd4 perturbation changes preference of the Brd4-loss transcript regions for enhancer-dense partners by +.010 log₂, even though the selected RNA changes are negative. The corresponding comparison of Etv1 perturbation at Etv1-loss genes is −.080 log₂. At day 8 those changes are −.028 and −.030. This illustrates a limitation of treating changes in RNA as proof of a particular contact shift. Experimental timing, assay, cohort and perturbation differ from those in Bap1. [Control and perturbation comparisons](results/transcript_checks.tsv) · [Individual transcript values](results/transcript_scores.tsv.gz) · [Seven-map comparisons](results/public_seven.tsv.gz) · [Reproduction](reproduction.md).

## Methods

[Panel definition](panels.py) · [Coverage](results/lab100_support.tsv) · [Per-library contact totals](results/lab100_depth.tsv) · [Source files](results/lab100_sources.tsv) · [Streaming counts](network.py) · [Statistical comparisons](contact_effects.py).

Let i, j be bins on distinct chromosomes a, b, with raw or balanced counts Cᵢⱼ. Let fᵢ, gⱼ give the fraction of the bin spanned by the respective target groups. The observed count O equals the sum of Cᵢⱼ fᵢ gⱼ across all ordered trans bin pairs. Let Tₐᵦ equal their chromosome-pair total before applying the regional weights, and let nₐ, nᵦ count valid bins.

* The uniform expectation U replaces each count by Tₐᵦ/(nₐ nᵦ). The columns `uniform` and `block_mean` are, respectively, O/U and the fractional-pair-weighted mean of Cᵢⱼ divided by its block expectation. These differ in how they weight chromosome pairs.
* The conditional expectation M replaces each count by the product of its row and column trans totals **within this chromosome pair**, divided by Tₐᵦ. The `preference` estimate is O/M. The `supply` column is M/U. Their product equals O/U. This benchmark allows each bin to have a different overall contact rate with each chromosome. Conditioning on those totals removes some potentially biological change. Neither quantity is an absolute molecular abundance.
* The lab 100 kb primary maps use the same filtered set of 19,606 autosomal bins across 12 libraries, excluding partial bins and blacklist overlaps, requiring finite balancing weights within fivefold of each library's autosomal median. The alternative in the same files uses raw counts with identical masks. The public check retains all autosomes with finite positive weights separately within each file. Public scores use divisive KR. The lab matrices use multiplicative ICE weights. The code checks the HDF5 weight semantics and matches the count totals to the independent 5 kb source audit or converted map identity. Block matrices recover all incident counts from both endpoints. Empirical checks cover symmetry of the block sums, equality to the directly accumulated group counts and exact recovery of conditional marginals.
* We use one log₂ estimate per sample. Genotype, development and direct interaction contrasts use Welch–Satterthwaite limits across the corresponding independent libraries, exponentiated for percent changes. These describe model-based uncertainty with very small n. The `omit` series removes a chromosome and all its incident pairs. The minimum and maximum in `min_jk` and `max_jk` are log₂ sensitivity values. They do not represent a further set of animals. A within-stage two-sided allocation check uses all 20 assignments. There is no search-wide multiplicity correction. See [all comparisons](results/lab100_effects.tsv.gz), including those that did not look promising.
* Public maps are aggregates. The comparison with the public figure uses the mean of balanced, block-normalized scores over valid bases of each source region. The scoring and placement differ slightly from the authors' Matlab analysis. Small numerical differences remain. Day 8 and 14 after electroporation at P6 correspond to P14 and P20. The lab age labels P13 and adult refer to separate cohorts.
* See [the reproduction steps and logs](reproduction.md). I inspected the rendered figure for axis direction, mark labels and uncertainty intervals.


---

# Study - Nuclear - History Methods

<!-- investigations/nuclear/history_methods.md -->
# Comparing three independent normal chromatin profiles

[Interpretation](history.md) · [Earlier time-course analysis](timing.md) · [Public granule-cell sources](reproduction.md) · [Prediction history](../../memory/hypotheses.md)

## Independent reference processing

1. [Frank et al.](https://doi.org/10.1038/nn.3995) measured H3K27ac in whole mouse cerebellum at P7 and P60. [Deposited records](../development/results/GSE60731_samples.tsv) and [run crosswalk](results/frank_h3k27ac_runs.tsv) identify two single-end ChIP libraries per age, with 50 or 51 sequenced bases. The original study used mm9. I aligned the actual FASTQs to mm10. [single.py](single.py) checks ENA sizes, MD5s and exact sample and run membership against GSE60731 and PRJNA259371. The four successful runs have 13.87–27.90 million reads, of which 8.30–18.38 million map to autosomes at MAPQ ≥30. These are existing strata and samples in the original ChIP study, distinct from the laboratory genotypes. [Alignment counts](results/frank_realignments.tsv).
2. Bowtie2, end-to-end, sensitive, seed 311, and the same mm10 index as the [fragment analysis](../fragments/README.md). The [reader](single.cpp) checks primary single-end status, positions, bounds and full stream termination. Each output recovers the exact number of sequenced reads and bases. We do not infer actual fragment lengths from a single read. [frank_reads.py](frank_reads.py) uses the sequenced 5′ end shifted inward 75 bp to approximate the middle of a short fragment. It requires MAPQ ≥30 and one representative per 5′ position and orientation. I used counts per million qualifying autosomal endpoints in ±500 bp for the primary comparison. A common multiplicative library factor cannot be interpreted as a difference in histone abundance across the tissue.
3. I repeated the calculation without the shift and with 125 bp, kept all qualifying high-quality endpoints including repeated positions, and separately kept all mapped autosomal endpoints. [Read totals and verification](results/frank_valid_reads.tsv) include 190 checks against direct interval counts per library. The [spacing of reverse ends relative to sampled forward ends](results/frank_strand_spacing.tsv) differs substantially between the two numbered replicate sets, with no sharp shared fragment length. I used 75 as a working offset, not a measured insert length. Across shifts of 0, 75 and 125 the ranked groups' adult core DNA differences in the main analysis were 4.96, 4.93 and 4.96 points. The adult H3K27ac differences were 0.003, 0.000 and 0.003. In the 22,217 P14-active Frank sites, the medians of the P60 vs P7 log₂ score in the **old calls** classified as early and late were −2.425 and +2.237. The original call overlap is an identity check on the same study.
4. The shorter developmental comparison uses the [Zhao controls](results/external_marks.tsv). Each is a normalized ChIP BigWig from labeled cells, summarized in 1,001 bp intervals. I used the [earlier scores](trajectory.py) at days 4, 8 and 14 after labeling at P6. The [Laas tracks](../polycomb/results/laas_original_files.tsv) are P7 granule progenitors and P21 granule cells, H3K27ac and separate inputs. I verified full-coordinate and interval correspondence, including agreement with the repeated P20 extraction from [the second integration](../progression/independent.py). I calculated log₂ ratios with 0.1 added to both average Frank CPMs, 0.05 for Zhao and 0.01 to each Laas value. The Laas score subtracts log₂ change in input. These constants apply to different units and do not equalize the assays.
5. The main starting population is the [lineage atlas](../lineage/methods.md), requiring the all-TSS distance exclusion, a clean region, and both center and flank represented in all 16 original BigWig sets. No measured Bap1 response determines these positions. I restricted to P14 ChIP ≥0.15 because the [earlier study](timing.md) showed sensitivity to intensity. The same analysis on the Frank DNase anchors permits a direct check on the original population. The atlas, DNase and ChIP sources are independent of the Bap1 cohorts. The cohorts are reused across all such contrasts.

## What a conditional ranking means

[history.py](history.py) takes the upper and lower fifth of a score in each decile of P14 intensity. It also takes extreme fifths of one change within each of 100 strata, defined by P14 intensity and deciles of another score in each intensity group. Each comparison uses sites ranked above the 80th or at or below the 20th percentile with average ranks for ties. Crossed groups require membership in both extremes, and a calculation requires ≥30 loci per side. The [first run](../../logs/normal_age_alignment.log) identifies the comparisons set aside. In particular, the actual Frank and Zhao extreme tails are nearly never opposite. A comparison within strata is not a comparison of regions known to activate only in one age window. Study-specific noise and preparation remain potential determinants of receipt of a high or low rank.

Per library I calculated a log₂ ratio of high and low group arithmetic means in the Bap1 chromatin tracks. I also measured the difference of the means after adding 0.25 and taking log₂, which puts less emphasis on the strongest sites. The DNA measure is the difference of group means of common-CpG fractions. Core denotes ±200 bp. Spatial 5hmCG is the within-element difference between core and both 501–2,000 bp flanks. A contrast compares each of these quantities in mutant and control libraries. Within a mark and condition, group memberships can overlap across rankings. [Direct tests](history_direct.py) subtract one measurement from the other **within the same library** before applying the original genotype model. The estimates use the [existing library design](phenotypes.py) and [test implementation](../development/code/external_contrasts.py). In adult H3K27ac, the plotted tracks have a single analysis label, so the initial statistic uses two independent five-library groups and a Welch interval. For DNA the four sex-and-batch strata account for the direct comparison, with three residual degrees of freedom. These intervals condition on reference selection. They do not estimate variation among all possible histories or replicate cohorts.

## Orthogonal accessibility and control checks

* [refine_history.py](refine_history.py) reuses the original aggregated Sarropoulos snATAC matrix. Within each mouse source library I sum its age-matched cell-class counts, divided by all counted CRE observations from that library and class, times one million. P7 progenitors, P7 and P14 differentiating, and mature granule cells separately at P7, P14 and P63 are the principal states. The pooled other cells group excludes GCP and granule classes, low-quality and apoptotic labels. This is a comparison group with changing composition. Separate female and male groups are age-specific samples. The earlier [broad label check](../../logs/refined_history.log) failed at P63 because two nuclei there carried the P14 mature label. The final version consistently excludes off-stage labels. Only 17 nuclei were excluded for that reason across the six sources. [Final source counts](results/history_access_sources.tsv) · [Initial counts](results/history_access_sources_pooled.tsv). The mature columns of the new calculation now reproduce the original matrix. The normal accessibility comparison is conditional on the positions originally selected from that atlas.
* Overlap weights use logistic regression for upper vs lower group including standardized terms and their squares. A ridge penalty of 10⁻⁵ times the squared coefficient norm is used on a total log likelihood scale for stability. Each treated observation receives one minus the fitted probability, each comparator receives the probability. I normalized within each group and checked absolute imbalance on the standardized terms below .001. [Models and weights](results/history_weights.parquet) · [Balance diagnostics](results/history_balances.tsv.gz). The sequence model includes log₂ signals from both endpoints of the opposite study, the Zhao P14, the mean log₂ endpoint strength of the target study, local GC and log₂(1 + CpG count), and log₂ distance to TSS. The later specifications add Laas scores and reference cellular measurements in the indicated combinations, using log₂(CPM + 1) for cell profiles. The verification includes [chromosome jackknives](results/history_chromosomes.tsv.gz) on fixed weights and [separate rank and assessment replicates](repeat_history.py). The latter inspect every combination of a P7 and a P60 Frank source sample, with the other two withheld. Four combinations are not four independent experiments.
* [temporal_split.py](temporal_split.py) separates controls used to estimate additional weights from those used to evaluate the genotype effect. [Chromatin split table](results/temporal_split_samples.tsv). The two P12 batches, adult ATAC collections and pre-2025 vs 2025 nominal collection strata for H2AK119ub, H3K27ac and H3K27me3 form the two control groups within each mark. The adult date assignments for the numbered plotting tracks are operational, based on public names. The plotting-track provenance can only be checked directly as new fragment counts become available. The two adult DNA batches and the two sex-balanced partitions by P12 suffix provide an independently variable split. I added the control means of the seven early and adult chromatin measurements on the log₂(mean + 0.25) scale where available, and separately the eight control DNA levels (both forms in both windows at both ages). Every measurement at an individual track is held out from its own evaluation. We do not know all animal matches across assays and have not claimed more than this separation. [Four weight combinations](results/temporal_split_weights.parquet) · [Details](results/temporal_split_summary.tsv).

## Reproduction

Follow the [normal age processing](reproduction.md), [original-site comparisons](../development/methods.md), [atlas](../lineage/methods.md), [core preparation](../../code/core/README.md) and [independent genomic acetylation means](../progression/methods.md) first. Source the shared environment from the workspace and keep the exact map and annotation assemblies. A cached run requires input and output hashes to agree. Use an independent retained directory when intentionally changing input files or implementations.

~~~bash
source research/code/activate.sh
d="$RESEARCH/investigations/nuclear"
mkdir -p "$WORK/retained/nuclear/single" "$WORK/scratch/nuclear"
g++ -std=c++17 -O3 -Wall -Wextra -I"$MARINER/include" "$d/single.cpp" -L"$MARINER/lib" -Wl,-rpath,"$MARINER/lib" -lhts -o "$WORK/retained/nuclear/single/single"
"$PY" "$d/single.py" --threads 3
"$PY" "$d/frank_reads.py" --resume
"$PY" "$d/history.py"
"$PY" "$d/refine_history.py"
"$PY" "$d/temporal_split.py"
"$PY" "$d/repeat_history.py"
"$PY" "$d/history_direct.py"
"$PY" "$d/history_figure.py"
~~~

[Build](../../logs/nuclear_single_build.log) · [Original reads](../../logs/nuclear_healthy_reads.log) · [Range transfers](../../logs/nuclear_healthy_ranges.log) · [Resume before restart](../../logs/frank_continue_status.tsv) · [Final alignment](../../logs/frank_resume_part2.log) · [Counts](../../logs/frank_counts.log) · [First comparisons](../../logs/normal_age_alignment.log) · [Matching](../../logs/refined_history_age.log) · [Withheld lab controls](../../logs/history_laboratory_controls.log) · [Normal replicates](../../logs/history_replicates.log) · [Direct comparisons](../../logs/normal_age_direct.log) · [Plot](../../logs/normal_age_plot.log). I inspected both versions of the plot after moving the legend and clarifying the density scale.
