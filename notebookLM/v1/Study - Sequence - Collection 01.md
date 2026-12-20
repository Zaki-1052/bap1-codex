# Study - Sequence - Overview


<!-- investigations/sequence/README.md -->
# Nearby CpGs respond differently to Bap1 loss

**Where H3K27ac decreases, the DNA excess in Bap1 mutants favors sequence contexts that DNMT3A methylates more efficiently in vitro.** The distinction looks very different if we simply plot the amount gained. A CpG already modified in most cells has little room to gain. The levels in controls at both ages help separate this limitation from the underlying association.

The sequence effect is small. It can constrain models for *which CpGs* change. It explains little of the large regional phenotype. In particular, using H2AK119ub gain to select sites recovers substantially less of the sequence pattern than selecting sites of lost acetylation or accessibility. Whether those marks have separate contributions is an open question. None of the sequence comparisons measures recruitment or flux.

[Order of predictions](predictions.md) · [Measurements and statistical approach](methods.md) · [Run procedures](reproduce.md) · [An important problem in one external study](em_check.md)

## Why compare sequences within 500 bp?

Neighboring CpGs within one region share much of their chromatin environment. The flanking bases differ. We can therefore ask whether a biochemical measurement made in another lab predicts a difference in genotype response **within** an element. That is a different question from whether DNA modification changes more at one type of regulatory element than at another. The data here cover 11,838,557 CpGs in 1,486,012 nonoverlapping autosomal windows outside the primary artifact and gap intervals, with at least five dyads measured in every DNA pool. The windows are fixed units, and need not sample one nucleosome or regulatory element. A fourth of a kilobase can span more than one regulatory state.

The individual enzyme scores come from [Gao et al.](https://doi.org/10.1038/s41467-020-17109-4) and [Adam et al.](https://doi.org/10.1038/s42003-022-03033-4). I used substrate measurements from the published tables, with explicit checks of their numerical limitations. The main result below uses the DNMT3A activity score for three flanking bases on each side. An effect is in percentage points of all modified CG per one reference standard deviation of the score. The control age groups and independently measured genotypes are as in [the developmental comparison](../acquisition/README.md). Region sets with rising or falling normal modification use a 20 point threshold. Comparisons explicitly conditioning on normal direction use additional 4 kb neighborhood exclusions and the [read-based histone screens](../acquisition/activation.md).

## What happened to the original reversal?

When acetylation falls in mutants, the DNA phenotype looks qualitatively different depending on the normal direction of development. The adult mutant excess of modified CG is +17.99 points in regions of normal loss, +6.61 in regions of normal gain. The within-window slopes on the DNMT3A score even have **opposite signs**. Here is how that contrast changed.

| Analysis of the adult genotype difference | Normally losing CG modification, lower H3K27ac | Normally gaining, lower H3K27ac |
|---|---:|---:|
| All eligible sites, no control DNA adjustment | +0.95 | −0.29 |
| Retain only windows allowing a two-age match | +0.86 | −0.17 |
| Also retain only the dyads in matched bins | +0.57 | +0.34 |
| Also give equal weight to each occupied matched bin | +0.67 | +0.22 |
| Compare within each window and joint bin of control levels | +0.56 | +0.53 |
| Separate estimator with crossed pools and quadratic control terms | +0.82 [0.63, 1.00] | +0.91 [0.82, 1.00] |
| Same, requiring ≥8 calls per held-out library | +0.83 [0.60, 1.05] | +0.78 [0.68, 0.88] |

The first comparison has 2,952–3,075 windows in the left column and 7,114–7,250 on the right. Minimum support after binning is 1,899 and 4,580. A large part of the shift comes from selection. The alternative estimator uses at least 2,948 and 7,094 windows. The initial raw gap of +1.24 [0.95, 1.53] changes to **−0.09 [−0.32, +0.13]** after quadratic adjustment, or +0.04 [−0.18,+0.27] at the higher depth. All brackets here quantify genomic uncertainty by chromosome omission. Batch, sex and pool measurements have separate limitations. The quadratic comparison is a sensitivity analysis chosen after seeing the reversal. Linear adjustment leaves a larger difference (+0.26 [0.06,0.46]). A less identifiable model including all quadratic and interaction terms for 5hmCG sometimes fails. The result supports similar directions after controlling for chemistry. Precise equality is not established.

[First results by pool](results/lab_effects.tsv.gz) · [Paired group contrasts](results/lab_contrasts.tsv.gz) · [Selection steps](results/selection_effects.tsv.gz) · [All matching schemes](results/match_effects.tsv.gz) · [Crossed-pool results](results/cross_effects_3.tsv.gz) · [Direct differences](results/cross_differences_3.tsv.gz) · [High depth](results/cross_effects_8.tsv.gz) · [Higher-depth differences](results/cross_differences_8.tsv.gz).

**Is the effect specific to losing activity?** With the same quadratic estimator, the slope is +0.71 at all H3K27ac loss peak overlaps versus −0.15 at gains. With lower versus higher ATAC it is +1.02 versus −0.16. The direct ATAC difference is +1.18 [1.01,1.36]. For H2AK119ub gain versus tested peaks below cutoff the corresponding difference is just +0.06 [0.02,0.10]. The comparisons use different, partly overlapping genomic populations. They need a joint test. In the normally gaining regions where both H3K4me3 and RING1B increase the adjusted slope is −0.08 [−0.25,+0.09]. It is lower than the slope where neither rises by −0.46 [−0.62,−0.30]. A negative association in the first group by itself is less certain.

Even with a reproducible average slope, the **additional predictive information is small**. In held-out chromosomes, adding the six sequence predictors to the two-age quadratic model reduces the cross-pool residual product by 0.66 out of an original 110.94 squared percentage points in the normal-loss group with lower H3K27ac, and 0.73 out of 52.52 in normal gain. Control DNA terms alone reduce the original values to 47.46 and 35.28. These results refer to *variation among sites around their own 500 bp means*. They do not estimate the fraction of Bap1 effects caused by DNMT3A. [Prediction table](results/cross_prediction_3.tsv) · [Unstable fits](results/cross_fit_3.tsv).

## A separate test of saturation

If the genotype effect were the same multiplier on the odds of CG modification at every position in a window, the high- and low-scoring sequences would satisfy an exact [cross-product identity](methods.md). A positive value here favors a larger multiplier at high-scoring sites. We compare sites at least half a reference SD above and below the score mean, and count each eligible window once. Disjoint pools contribute the two terms.

| Windows with both score groups | Eligible windows | Log₂ ratio of opposing products [chromosome interval] |
|---|---:|---:|
| Lower H3K27ac in normal loss | 2,471–2,553 | +0.190 [0.149,0.230] |
| Lower H3K27ac in normal gain | 5,844–5,992 | +0.061 [0.030,0.091] |
| Higher H3K4me3 and RING1B in normal gain | 2,748–2,882 | −0.086 [−0.123,−0.049] |
| Lower ATAC, no age selection | 3,401 | +0.189 [0.130,0.247] |
| Higher ATAC, no age selection | 9,723 | −0.092 [−0.116,−0.068] |
| H2AK119ub gains, no age selection | 44,287 | +0.010 [−0.001,0.021] |
| H2AK119ub below cutoff, no age selection | 72,238 | +0.036 [0.027,0.046] |

At lower H3K27ac the corresponding signal after shifting the flanks by 21 bases is −0.003 and −0.020. Filtering at five calls in all libraries gives +0.204 and +0.031, and moving the score threshold to one SD gives +0.243 and +0.066. This challenges a single local odds multiplier in these samples. The ratio weights the locations by their opportunity to contribute products. It is not a mean individual-site odds ratio. [All products](results/pairs_main.tsv.gz) · [Full split estimates and counts](results/pairs_main_by_split.tsv.gz) · [Depth](results/pairs_depth5.tsv.gz) · [Stronger preferences](results/pairs_strong.tsv.gz).

### Positive control in an independent genetic experiment

In [Li et al.](https://doi.org/10.7554/eLife.66909), loss of Dnmt3a in cortical excitatory neurons at P39 produces a more negative modified CG difference at DNMT3A-favored sites. Across 1,468,622 windows, the slope is −0.87 for the P39 effect (mean effect −13.38 points), versus −0.08 at birth (mean −0.21). These same CpGs were covered at both ages in all twelve libraries. In independent control and knockout libraries held out of a screen for a ≥20-point loss, the P39 slopes range from −1.98 to −1.87. The odds diagnostic at P39 is −0.176 and −0.184 over the coordinates of the two Bap1 acetylation-loss groups above. The cohorts, brain region and genetic perturbation differ. This supports sensitivity to the perturbation. **It is not specific to DNMT3A.** The response in that study also has a substantial slope on the TET M-substrate score. Sequence alone does not isolate one protein.

A second external dataset is much harder to interpret. The [Gu comparison and technical investigation](em_check.md) include an apparent problem in the sorted-neuron libraries. Cortex and sorted nuclei agree in direction on many genotype differences. I would set aside attempts to interpret absolute levels or sequence signatures from the sorted series without the controls below. [Public estimates](results/published_effects.tsv.gz) · [Library-level evidence](results/published_observed.tsv.gz) · [Paired tests](results/pairs_external.tsv.gz) · [Within-study comparisons](results/tissue_effects.tsv.gz).

## What does a preferred TET substrate look like in controls?

**Its 5hmCG abundance can be higher or lower.** In regions that normally lose ≥20 points of total CG modification, the TET M-substrate score has an adult control 5hmCG slope of −3.62 points. In regions selected for a normal change of at most five points it is +1.29. These signs and their ordering recur in whole cerebellum in a separate [7-week and 79-week study](../acquisition/outside.md), with −2.94 vs +0.86 at seven weeks and −3.69 vs +1.14 at 79 weeks. The same reference genome and region definitions enter both studies. The latter measurement of 5hmCG uses TAB-seq, which also involves an enzymatic step.

At normal-loss sites, a direct high-versus-low sequence comparison in the same windows gives −8.18 points of 5hmCG, alongside −15.70 points in the total. The high-score sites have less modified substrate left. The **share** in the two groups differs by just +0.18 points [−0.20,+0.56] for the ratio of means, while an opportunity-weighted comparison puts the H-to-M ratio modestly higher. With another score the share difference becomes negative. These differences of scale qualify any simple interpretation of the hydroxymethylation level. The [separate nanopore analysis](../nanopore/README.md) now confirms the difference in direction between amount and share in a normal cerebellar cohort.

The data favor an association between the observed DNA phenotype, substrate preferences and activity loss. They still allow changing access to either class of enzyme, altered transcription, cell composition, changes in normal timing, or features of the underlying sequence other than the measured enzyme preference. The group-specific observations deserve independent criticism and tests after matching local chromatin. They do not establish new deposition at an individual previously unmodified genomic base.


---

# Study - Sequence - Composition

<!-- investigations/sequence/composition.md -->
# Why a preferred TET substrate can have less 5hmCG

The direction of the relationship depends on the normal development of the region. In adult controls, a sequence that favors oxidation in vitro tends to have **more** 5hmCG than its neighbors in stable DNA and **less** than its neighbors in regions that normally lose modification. Both relationships recur in measurements by another laboratory. A large part of the reversal is explained by how much modified CG remains. This matters when interpreting excess 5hmCG after Bap1 loss.

![Local associations in controls, other animals, and Bap1 mutants](figures/composition.png)

[PDF](figures/composition.pdf) · [Values and intervals](results/figure_composition.tsv) · [Four adult control pools](results/figure_control_pools.tsv) · [Figure code](plot_composition.py) · [Original predictions](predictions.md#after-the-written-review) · [Written criticism](../../reviews/sequence/assessment.md).

## Separate the local amount of modified CG from its composition

Consider nearby CpGs within a single 500 bp region. Suppose the fraction of modified DNA assigned to 5hmCG is the same everywhere in the region. Then any difference in the amount of 5hmCG would be explained by a difference in total modification. We can calculate the slope expected from this idea and subtract it from the measured slope, without assuming that the common fraction is true.

I use the [in vitro M-substrate score](methods.md) as a predictor of oxidation preference. The measurement requires oxidation through the hydroxymethylated state. It does not measure the first oxidation step separately. Controls in this table were kept out of the definition of each region's normal course. Numbers are percentage points of 5hmCG for one reference standard deviation of the score, with other predictors including DNMT3A, DNMT3B, DNMT1, GC content and additional CpGs in the flanking sequence. A more positive slope means more 5hmCG at favorable sequences relative to nearby sites in the same regions.

| Normal course | Tissue and assay | Observed | From total modification | Remainder [95% genomic interval] |
|---|---|---:|---:|---:|
| Loss | P12 enriched nuclei, evoC | +0.06 | −1.37 | +1.43 [1.37,1.50] |
| Loss | Adult enriched nuclei, evoC | −3.62 | −3.94 | +0.32 [0.25,0.39] |
| Loss | 7 weeks whole cerebellum, WGBS and TAB | −2.94 | −3.56 | +0.62 [0.55,0.68] |
| Loss | 79 weeks whole cerebellum, WGBS and TAB | −3.69 | −3.86 | +0.16 [0.10,0.22] |
| Stable | P12 enriched nuclei, evoC | +0.50 | −0.24 | +0.73 [0.72,0.75] |
| Stable | Adult enriched nuclei, evoC | +1.29 | −0.42 | +1.70 [1.65,1.75] |
| Stable | 7 weeks whole cerebellum, WGBS and TAB | +0.86 | −0.45 | +1.31 [1.27,1.35] |
| Stable | 79 weeks whole cerebellum, WGBS and TAB | +1.14 | −0.49 | +1.64 [1.59,1.69] |

For the adult loss-minus-stable contrast of −4.91 [−5.09,−4.72], the amount contributes −3.52 and the remainder −1.39. The favored CpGs have lost more total modification relative to their neighbors. They also have less residual 5hmCG enrichment in normally losing regions than in stable regions. The remainder averaged within each of those sets is positive. The pattern persists far from annotated transcription starts. Inside uniquely assigned gene bodies in the highest fifth of normal P20 H3K27ac and >2 kb from starts, the observed slope is −4.49 in loss versus +2.44 in stable regions, with remainders +0.14 and +3.73. These last groups have at least 4,687 and 28,791 windows. The tissue and age labels for [He et al.](../acquisition/outside.md) matter. Those mice provide a second series of cross-sectional measurements. They do not extend the lab's cohorts longitudinally.

**A qualification from the full range of control levels.** The positive average remainder in normal loss conceals a negative value near the lower end. Where adult control pools used for the screen put a window at 20–30% modified CG, the loss group's remainder in the other controls is −0.31 [−0.43,−0.20]. At 60–70% the value is +1.62 [1.42,1.81]. A separate calculation using different pools on each side of a product gives −0.31 and +1.63. These estimates use at least 2,488 and 1,494 windows. The sign of this measure of local composition also depends on the observed state.

[Lab estimates, opportunities, and typed-only alternative](results/decomposed_lab.tsv.gz) · [Direct contrasts](results/decomposition_contrasts_lab.tsv.gz) · [External estimates](results/decomposed_He.tsv.gz) · [External differences](results/decomposition_contrasts_He.tsv.gz).

## Where does Bap1 loss change this relationship?

At 40–50% total modification in the discovery pools, the three groups have distinct patterns even within this broad range. Normal gain and stable regions have adult control slopes of −1.13 and −1.10. The normal loss group has a slope of −4.96. Adult mutants differ from controls by +0.27, +0.13 and **+1.12** respectively. At 10–20% the normal loss group's genotype difference is instead −0.40. Binning is a descriptive comparison. The held-out values can differ from each other and those in the discovery pools.

A useful example comes from regions with lower H3K27ac in the adult mutants. These regions have a large average excess of modified DNA in [both normal directions](README.md). The 5hmCG slope on substrate preference also rises by a similar amount, by +1.11 with normal loss and +0.92 with normal gain. The direct difference is +0.19 [−0.07,+0.46]. But the components differ. In loss regions, +0.57 points come from the total and +0.55 are left over. In gain regions the corresponding estimates are +0.94 and −0.02. The difference in residuals is **+0.57 [0.41,0.72]**, and its change relative to P12 is +0.58 [0.35,0.81]. The two-sample product gives +0.68 [0.49,0.88] in adults. This describes the arrangement of DNA modifications on the assayed sequences. Initial chemical states were far from equal, and the choice of substrate, regions and comparison was exploratory. It is insufficient evidence of a change in TET activity.

## Calculation and verification

For window w, use the mean of two held-out libraries at each dyad i. Define T as the total percentage modified and H as the percentage hydroxymethylated. The identity is

    Hᵢ = s_w Tᵢ + (Hᵢ − s_w Tᵢ),  where  s_w = sum(Hᵢ) / sum(Tᵢ).

I fit the same [within-window regression](methods.md#within-window-model) to both terms. For a window with no observed T, the first term vanishes. Any H observations from a separate chemistry appear in the remainder. Separate WGBS and TAB measurements are noisy. For example, 10–12 of the 15,529–16,322 loss windows at seven weeks have H calls despite no measured T. At 286–293 of those windows the mean H exceeds the mean T. I did not clip the measurements. The lab calculation uses H as an observed subset of T. The assigned-only comparison replaces T by the sum of typed M and H. The resulting remainders differ by under 0.006 point in the two main groups and both acetylation-loss sets at the sampled ages. Remainders are on the scale of H, not H/T.

**An alternative with separate animals or pools.** Weight the predictor covariance within each window by its average T. For the observed H term, replace the response by the average of H at this CpG in one library times the window's average T in the other, and the reverse assignment. Use T at this CpG times the other library's average H for the amount term. This avoids dividing by a small T and avoids using a fluctuating count in both factors. It estimates a differently weighted relationship. A sex difference in the expected within-region profile, common preparation artifact or heterogeneity across the two external mice can still matter.

The four control splits and chromosome intervals follow the [original approach](methods.md). With definitions of normal direction I require the full 4 kb neighborhood to clear the artifact filters. The interval around the 500 bp window extends 1,750 bp on each side. Low and high 5hmCG share can occur at the same total in the lab. Actual T and H in each group and assignment are retained in the [evoC](results/decomposition_profiles_lab.tsv.gz) and [WGBS/TAB](results/decomposition_profiles_He.tsv.gz) tables.

[Calculation](decompose.py) · [Summaries and verification](decompose_report.py) · [Explicit regression check](../../logs/sequence_dec_verified.log) · [Counts and all previous slopes checked](../../logs/seq_dec_lab_results.log) · [Independent series](../../logs/seq_dec_he_results.log). Initial table calculations rejected differences in integer storage width for the same BED starts. I compared each exact coordinate instead. A [rank warning](../../logs/sequence_dec_check.log) arose for zero-weight intercepts only in the synthetic comparison. The final check removes those columns and verifies full rank and the direct intercept regression. In a synthetic example with constant share, both residual slopes vanish to numerical precision. Original and repeated T and H estimates, genomic intervals and support agreed in 2,160 lab and 720 external comparisons. No new Bap1 measurements enter the analysis. See [reproduction](reproduce.md#separating-amount-and-composition).


---

# Study - Sequence - Gu Results

<!-- investigations/sequence/gu_results.md -->
# Which observations survive the external control problem?

**The large losses after Dnmt3a1 or N-terminal deletion recur in both cortical series. The absolute methylation level in the sorted series is questionable.** Its nominally methylated control and the genomic reads share a strong sequence association absent or much weaker in whole cortex. These are Gu et al.'s P21 experiments, separate from the Ferguson Lab data. The small Dnmt3a2 effects are especially sensitive to which material we compare.

![Positive control and genomic sequence dependence in every library](figures/gu_controls.png)

[PDF](figures/gu_controls.pdf) · [Plotted results and denominators](results/gu_display.tsv) · [Checks and code](gu_report.py) · [Earlier observations and predictions](em_check.md) · [Independent review](../../reviews/gu_critique/README.md) · [Methods](reproduce.md).

## What the data show

Both series in [Gu et al.](https://doi.org/10.1038/s41588-022-01063-6) include two WT, two Dnmt3a1 KO, two Dnmt3a2 KO and two Dnmt3a1 N-terminal deletion libraries. Whole tissue and isolated cortical neuronal nuclei can differ in biology and preparation. GEO and the paper identify EM-seq in both. In the [source audit](results/gu_sequencing.tsv), `emseq_protocol` refers to whether the kit name was recovered from the extraction description. The processing field additionally identifies the method for the sorted material. A conversion statistic on unmethylated bases does not quantify the recovery of pre-existing modification. The EM-seq detection method uses [TET2 to protect methylated cytosines](https://doi.org/10.1101/gr.266551.120).

I used four disjoint blocks of the public sequencing records per library. Two million pairs at the start and ten million each beginning at 25%, 50% and 75% of the run. This totals 512 million read pairs across all samples. I looked separately for protected C at known CGs on pUC19 and at CGs on lambda, without inferring the original state of every molecule. The table presents physical fragments and CG observations on them. Adjacent calls on one fragment and reads at the same position are dependent. These are denominators, not sample sizes for a binomial test.

| Measurement in the P21 study | Sorted nuclei libraries | Whole tissue libraries |
|---|---:|---:|
| pUC19 fragments with CG calls | 2,811 | 552 |
| pUC19 CG retained, all sampled blocks | 32,663 / 44,723 | 7,998 / 8,069 |
| Mean per library and full range | 73.05% (72.00–73.95) | 99.13% (98.15–99.90) |
| pUC19 CG retained, excluding initial 2M pairs | 30,908 / 42,259 | 7,429 / 7,498 |
| Lambda CG retained, all sampled blocks | 4,506 / 528,248 | 284 / 318,704 |

Removing the anomalous segment seen in the Ferguson Lab control with a 20-base margin gives 73.62% and 99.13% means in these **external** samples. Within the same dyad, pUC19 exhibits a slope of +20.95 to +25.65 percentage points per single-orientation score SD for the independent TET substrate score in every sorted library, versus −0.87 to +1.21 in the whole-cortex libraries. Higher scores predict more apparent retention. Technical controls with a range of effects in one experiment cannot supply a correction in another. The Ferguson Lab positive controls outside their own suspect segment show a much smaller slope. [All sensitivity choices](results/gu_spike_final.tsv) · [Slopes](results/gu_spike_slopes_final.tsv) · [Per-position counts](results/gu_positive_final.tsv.gz) · [Later blocks](results/gu_spike_late.tsv).

**The direction predicted from the controls recurs in mouse DNA.** In a separate analysis of genomic sequences in the first eight million pairs from each of the same 16 libraries, I required an unambiguous sequence match, a compatible mate, Q20, filtered duplicates and coverage on opposite strands of the same CpG. There are 41,056–43,450 retained dyads per sorted sample and 45,735–47,539 in whole tissue. Exact sites differ among the samples. The simple slope of plus-minus strand difference on the external TET score difference ranges from +10.76 to +13.81 in sorted nuclei and −1.57 to −0.61 in whole cortex. Shifting the control sequence by 21 bases gives a mean +0.19 in sorted and +0.07 in whole tissue. At |score difference| ≥1 the range of gaps on the higher-scoring strand is +13.76 to +18.55 points versus −1.60 to −0.56. The comparison persists on either mate, in later and earlier read segments, with a fragment-length limit and without deduplication. [Every sample and check](results/genomic_strands_complete.tsv.gz) · [Counts](results/genomic_strands_complete_sums.tsv.gz) · [Implementation](strand_signature.py). The initial two-million control block overlaps that genomic sample. The measurements concern different DNA sequences.

## An important alternative

The plasmid could have started with incomplete modification. A genuine biological difference between sorted and whole tissue might coexist with that technical difference. The independent reviewer observed that control **site-to-site** differences in mutant libraries predict the WT genomic discrepancy even at the same central six bases and after using previously unused control blocks. Ten additional points of plasmid recovery predict 2.45 points of sorted-minus-whole difference across 41,039 independently high-modification positions with matching 8-mers, compared with 0.05 across 12,953 low positions. The control doesn't contain all sequence contexts. A [2024 study](https://doi.org/10.1186/s12864-024-10605-7) found no comparable consequential TET2 motif bias in its human material. These data support a likely measurement contribution in this cohort. They do not prove the specific failing reaction or estimate the biological fraction of the discrepancy.

## Implication for Bap1

At sites selected for normal T gain in cerebellum, the same CpGs in sorted nuclei and whole cortex lose 24.52 and 21.31 points respectively under Dnmt3a1 deletion. The N-terminal effects in the group gaining H3K4me3 and RING1B are −8.99 and −8.51. The earlier observation of susceptibility is still informative. A larger selective loss at RING1B gains than at other normally gaining positions was weak in both. The new [independent summit calculation](../../reviews/gu_critique/summit_effects.tsv) and [sequence-stratified review](../../reviews/gu_critique/README.md) show why absolute levels, small changes and apparent genotype-by-sequence interactions deserve different caution. The estimate for Dnmt3a2 across the common grid is +0.31 in the sorted series and −0.73 in whole cortex in the reviewer's equal-site calculation. I would not use those small differences to distinguish mechanisms. The [unrelated Dnmt3a cerebellar study](../cerebellar_dnmt/README.md) and [Li cortical WGBS](../direction/cortex.md) add independent measurements. None directly assays where DNMT3A binds in Bap1 mutants.
