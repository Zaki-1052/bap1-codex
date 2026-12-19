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
