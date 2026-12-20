# Study - Polycomb - K36 States

<!-- investigations/polycomb/k36_states.md -->
# Do the two H3K36 methylation states account for the same signal?

**At two positions within a long gene, a higher H3K36me2 response often accompanies a smaller H3K36me3 response. The latter does little to explain where H3K27me3 accumulates.** By contrast, the H3K36me3 response carries information about adult nuclear RNA differences across genes, including genes without detected H3K27me3 peaks.

This comparison uses shared animal identities across H3K36 assays, and [the H3K36me3 assay has a specificity concern](specificity.md). I address sample overlap by selecting and checking positions in different animal groups. A sensitivity analysis asks how the findings change after subtraction of a hypothetical H3K27me3-like signal. Neither adjustment establishes the actual amounts of the two K36 states or whether one has been converted to the other.

[Two positions within a gene](within.md) · [Paired fractions](position_profiles.md) · [Separate 4,752-site and 760-gene sensitivities](joint_methyl.md#does-h3k36me3-explain-the-separation) · [Earlier historical comparison](legacy.md#section-40-paired-different-genomic-positions) · [Prediction history](questions.md#does-k36me3-change-the-interpretation-within-genes-0155-utc)

## The opposing changes are small and recur in unused samples

For the internal 25 kb regions of 1,451 expressed genes, I used the original 36 disjoint assignments of the six nominal H3K36me2 strata. Each assignment uses one male and one female control and mutant to select the highest and lowest H3K36me2 responses within each gene, two other controls for balance and the last two controls and two mutants for checking. The individual H3K36me3 profiles in the last four samples are from **the same animals** as the corresponding H3K36me2 checks. They were unused for choosing positions and balancing the main contrast.

For each index in turn, I averaged only the 12 assignments in which its control and mutant were reserved. I then measured the difference on the two sides of the pair in the genotype response, expressed in log₂(1 + normalized track signal). Using the same index links the measured animal group to the region choice. It does not imply pairwise matching of individual animals. Because the 36 assignments overlap extensively in their other roles, I show the range of the six checks and intervals from resampling the 19 autosomes. Each interval conditions on observed weights and biological samples.

| Contrast at the higher minus lower H3K36me2 position | Mean [chromosome interval] | Range over six checks |
|---|---:|---:|
| H3K36me2 | +0.108 [+0.100, +0.117] | +0.104 to +0.113 |
| H3K36me3 | −0.022 [−0.026, −0.018] | −0.027 to −0.014 |
| H3K36me3, hypothetical subtraction A | −0.011 [−0.017, −0.005] | −0.014 to −0.003 |
| H3K36me3, hypothetical subtraction B | −0.013 [−0.017, −0.008] | −0.015 to −0.004 |

A and B use the two respective halves of adult H3K27me3 in the [30% sensitivity calculation](specificity.md#how-sensitive-are-the-associations-to-an-extra-signal-component). On the same scale, restricting to the 1,048 genes lacking an adult H3K27me3 consensus peak over **all retained bases** in either genotype gives +0.082 for H3K36me2 and −0.018 for H3K36me3 [−0.021, −0.015]. After hypothetical subtraction the H3K36me3 difference is −0.016 in A or −0.017 in B. This secondary subset uses absence of a peak as a filter. It can still have H3K27me3 signal. It retains 71.5% of the weight. Another analysis in [the position study](within.md) excludes a peak specifically over the selected blocks. That less restrictive criterion retains more genes.

The transcriptional interpretation is uncertain. The H3K36me3 shift in these same positions is modest, and the local [host-strand intron analysis](within_rna.md) found little change in RNA shares. Opposite motion in mean H3K36 results must not be interpreted as a stoichiometric exchange. The two signals are on unrelated relative scales.

[All six checks for each assignment design](results/tri_within_initial_validation.tsv) · [Support and raw marker differences](results/tri_within_initial_support.tsv.gz) · [Weight vectors](results/tri_within_initial_weights.tsv.gz) · [Analysis](code/tri_within.py)

## Does matching the H3K36me3 response remove the H3K27me3 contrast?

I kept the same pairs of 25 kb blocks and changed the weighting within each assignment. I added the mean and mean square of the log-transformed H3K36me3 control level and, where specified, the change. I used either the two reserved strata that already supplied the control measurements for matching or all six strata together. Using all six removes differences in the measured average by design and reuses the H3K36me2 selection and verification samples. The choice of measurement does not imply that H3K36me3 is upstream of either other mark.

The outcome is mutant minus control at the high versus low H3K36me2 position. The share uses the [fixed gene weighting](position_profiles.md#three-ways-to-average-a-positional-difference) and averages positions within genes before taking the fraction. The pooled ratio gives more influence to genes contributing more H3K27me3 in a library. The intervals in this table are over the four adult controls and four mutants, adjusting for collection.

| Additional adjustment | H3K36me2 validation | Adult H3K27me3 share (pp) | Pooled log₂ ratio |
|---|---:|---:|---:|
| None | +0.108 | −1.23 [−1.74, −0.73] | −0.406 [−0.484, −0.327] |
| Control H3K36me3, two strata | +0.109 | −1.22 [−1.74, −0.71] | −0.410 [−0.491, −0.329] |
| Control and change, two strata | +0.105 | −1.19 [−1.72, −0.65] | −0.381 [−0.468, −0.295] |
| Control and change, all six strata | +0.101 | −1.14 [−1.70, −0.59] | −0.353 [−0.441, −0.265] |

With adjustment in two reserved strata, the **other** verification strata still have an H3K36me3 contrast of −0.012. Including all six strata changes the adult H3K27me3 effect on the share by +0.089 points [−0.031, +0.208] across libraries and [+0.012, +0.174] across chromosomes. In the 1,048 genes without adult H3K27me3 peaks, the unadjusted and all-six adjusted shares differ between genotypes by −0.81 and −0.81 points, respectively. The direct change in estimates is −0.003 [−0.150, +0.144]. The estimates limit a model in which the measured K36me3 difference alone explains the observed placement of K27me3.

[Effects and direct adjustment differences](results/tri_within_initial_effects.tsv) · [Individual library measurements](results/tri_within_initial_samples.tsv.gz) · [Run](logs/tri_location_initial.log)

## What does H3K36me3 contribute across entire genes?

I repeated the [chromosome prediction exercise](methyl_states.md#how-much-do-gene-expression-and-the-other-marks-explain). For each test chromosome, I fitted on the others. Here the comparison uses the original control and additional response measurements, plus H3K27me1 and H3K36me2 responses, with or without additional H3K36me3 terms. The estimate is Q², one minus the ratio of squared prediction error to error from the corresponding training means. Adding one mark's response compares the full model to a reduced fit including the *control level* of that mark and all the other model features. The gains can overlap or oppose each other across correlated markers. The intervals use 5,000 matched chromosome draws of the prediction errors. These models are descriptive across genomic locations within the same experiments.

| Prediction target | Q², all three methylation responses | Change from adding H3K27me1 response | Change from adding H3K36me2 response | Change from adding H3K36me3 response |
|---|---:|---:|---:|---:|
| H3K27me3 in 1,471 expressed long genes | 0.631 | +0.0376 [+0.0274, +0.0475] | +0.0096 [+0.00001, +0.0188] | −0.0004 [−0.0020, +0.0011] |
| RNA in those genes | 0.691 | +0.0050 [+0.0006, +0.0100] | +0.0031 [−0.0017, +0.0076] | +0.0169 [+0.0059, +0.0279] |
| Within-gene H3K27me3, 11,509 internal blocks | 0.136 | +0.0145 [+0.0062, +0.0228] | +0.0050 [+0.0012, +0.0084] | +0.0004 [−0.0009, +0.0017] |

Restricting to the 1,067 of 1,471 genes lacking an H3K27me3 consensus peak anywhere in the retained analysis span, the gain in predicting RNA from adding H3K36me3 change is 0.0338 [+0.0223, +0.0465]. Its difference from the gain in all long expressed genes is +0.0169 [+0.0064, +0.0274] under the same chromosome draws. The marginal improvement from adding the H3K36me2 change is also greater in the subset (0.0148 versus 0.0031, difference +0.0117 [+0.0031, +0.0221]). This is a difference between two overlapping **prediction problems**. The target variance, gene sizes and selected chromatin profiles differ. It cannot be taken as a direct interaction at the molecular level.

[Models and uncertainties](results/tri_prediction_initial_summary.tsv) · [Differences in Q²](results/tri_prediction_initial_increments.tsv) · [Differences between populations](results/tri_prediction_initial_selection.tsv) · [Fitted coefficients](results/tri_prediction_initial_coefficients.tsv.gz) · [Fold errors](results/tri_prediction_initial_folds.tsv.gz) · [Subtraction diagnostics](results/tri_prediction_initial_profile.tsv) · [Code](code/tri_prediction.py)

## A missing H3K27 state could matter

[Padilla et al., Nature Communications 2025, Fig. 3](https://doi.org/10.1038/s41467-025-66365-9) used mass spectrometry and genomic profiles in mouse mesenchymal stem cells. In Setd2-deficient cells, strong H3K36me3 loss came with higher gene-body H3K36me2, less H3K27me1 and more H3K27me2. H3K27me3 changed comparatively little. Removing NSD1 and NSD2 in addition to SETD2 produced much stronger gene-body gains of H3K27me3. This gives an important alternative interpretation of falling H3K27me1, particularly where H3K36me2 is retained.

One testable possibility in the cerebellum is greater H3K27me2 gain where H3K27me1 falls and H3K36me2 is relatively preserved, even if H3K27me3 changes little. The [normal granule-cell imaging](takei.md#h3k27me2-at-normal-granule-cell-dna-locations) records a very different quantity at 200 kb and cannot test a genotype difference in H3K27me2. A position-resolved measurement in matched mutant and control cerebellar cells would test the pattern. A higher H3K27me2 level could reflect several routes, including reduced further methylation, increased supply or altered turnover. The present observations do not establish a conversion reaction.

There are reasons to avoid treating the H3K36–H3K27 relationship as instantaneous or exclusive. [Sun et al., Molecular Cell 2023, Figs. 4–6](https://doi.org/10.1016/j.molcel.2023.06.007) observed rapid loss of H3K36me2 and early transcriptional effects after acute NSD1 degradation in mouse embryonic stem cells. H3K27me3 accumulation appeared later. A catalytically inactive form of NSD1 could rescue early transcriptional attenuation in that setting. The mechanism and timing in dividing stem cells may differ from developing granule neurons. Biochemical tests by [Finogenova et al.](https://elifesciences.org/articles/61964) and structural work by [Cookis et al., 2025](https://doi.org/10.1038/s41594-024-01452-x) address the interaction of PRC2 with modified histone substrates. A sequence of independent nucleosomes across a 25 kb region, sampled in many nuclei, cannot reveal whether these marks meet on the same tail.

## Measurement checks

I integrated the 50 bp plotting grids over the original retained coding segments, preserving partially masked or overlapping genes only as specified in [the original gene comparison](methyl_states.md#what-was-compared). Measurements of H3K36me2 match the previous tables on every eligible block and gene. For 14,424 intact genes, all 32 measurements agree with the unsegmented genomic calculation to within 2 × 10⁻⁶ absolute signal. In a separate set of 7,872 interval-by-track integrals, a direct overlap-length calculation agreed with the cumulative-sum method to better than 5 × 10⁻¹⁰ signal × bp. I used the same H3K27me3 plotting-library order in each subtraction half as the original comparison after checking the recorded swap of the first two preparation indices. [Measurement code](code/tri_positions.py) · [Gene signals](results/tri_positions_genes.tsv.gz) · [Block signals](results/tri_positions_blocks.tsv.gz) · [Window checks](results/tri_positions_checks.tsv) · [Input hashes](results/tri_positions_inputs.tsv) · [Run](logs/tri_position_arrays.log)

## Coexistence in neurons and the proposed EZH1 explanation

The stronger adult anticorrelation of **responses** does not imply that H3K36me2 excludes H3K27me3 from those neurons. [Laas et al., 2026 preprint, Fig. 2C–D](https://doi.org/10.64898/2026.05.05.722847) reported an increased fraction of H3 peptides bearing both K27me3 and K36me2 between P7 cerebellar granule progenitors and P21 granule neurons. The H3 27–40 peptide assay concerns two modifications on the same tail, a different measurement from overlap of two genomic tracks. Their regional analysis (Fig. 2E–F) identified H3K27me3 gains both where H3K36me2 was already high in earlier cells and where it was not. The peptide assay does not assign those combinations to a genome location or put the two methylation events in time order. Colocalization over a genomic interval does not say whether two marks share a tail.

In Fig. 5F–H, Laas and colleagues propose that a naturally occurring valine in EZH1 reduces sensitivity to methylated K36. The evidence for a functional residue difference and the evidence for its proposed structural explanation need separate treatment.

* In [Jani et al., PNAS 2019, Fig. 4D–G and Table 1](https://doi.org/10.1073/pnas.1819029116), the M700V substitution in **EZH2** made its PRC2 complex less sensitive to H3K36 methylation in an in vitro activity comparison. Their interpretation involved a binding pocket around EZH2 E579. A substitution in a purified enzyme does not measure the corresponding activity of EZH1 in neurons.
* In [Finogenova et al., eLife 2020, Fig. 1, supplementary panel 4F](https://elifesciences.org/articles/61964), the proposed E579 pocket is about **19 Å** from H3K36 in the captured state. Their structure places H3K36 at the interface of the EZH2 CXC domain and DNA. This challenges the specific geometry of the earlier proposal and leaves the reported enzyme response intact. A structural change in the catalytic subunit could influence activity indirectly.
* In [Cookis et al., 2025, Fig. 1](https://www.nature.com/articles/s41594-024-01452-x), EZH2-containing PRC2 can engage the H3 tail even with H3K36me3. The same structural study also resolves a state without that contact. Here K36 is **trimethylated**. These states cannot settle sensitivity to K36 dimethylation in EZH1-containing neuronal PRC2.

An attractive interpretation is that a developmental change in PRC2 composition contributes to regional overlap of the marks. Whether that mechanism matters for Bap1-dependent redistribution, whether K36 methylation directly determines the response, and which chromatin contexts allow it all remain open. The current age comparison uses different animals at the two stages and measures the H3K36 genotype response only in adults. [Literature checks and search scope](workflow_notes.md#additional-checks-planned-at-0255-utc-dec-19)


## Do genomic levels and genotype changes have the same relationship?

**No.** In the 11,509 internal 25 kb blocks of 1,451 expressed genes, I subtracted each gene's mean from the log densities of its own internal blocks. H3K36me2 and H3K27me3 then have **positive** Spearman correlations of +0.273 in controls and +0.372 in mutants. The *changes* correlate −0.103 [−0.143, −0.063] by chromosome omission. The same pattern appears more weakly at the 4,752 H2AK119ub-gaining active centers for the two levels (+0.112 and +0.072), but more strongly for their changes (−0.202 [−0.257, −0.148]). A relative increase of one mark can accompany less gain of the other even at places with appreciable levels of both.

The measured levels are sensitive to reference visibility. I held the H3K36me2 data fixed and changed only the alignment index for a [two-million-spot sample](reference_check.md) in each adult H3K27me3 library. Using the full index reduces intragenic correlations in control and mutant by −0.073 [−0.087, −0.059] and −0.053 [−0.065, −0.041]. The change for genotype differences is only −0.013 [−0.027, +0.001]. At gain centers the changes in the correlations of levels have the other sign, +0.016 and +0.015.

| Population | Quantity correlated between the two marks | Laboratory index | Full index | Full at laboratory depth | Full with sequence adjustment |
|---|---|---:|---:|---:|---:|
| Gene interiors | Control | +0.204 | +0.131 | +0.117 | −0.002 |
| Gene interiors | Mutant | +0.307 | +0.253 | +0.236 | +0.153 |
| Gene interiors | Mutant minus control | −0.066 | −0.079 | −0.069 | −0.080 |
| Active centers | Control | +0.068 | +0.084 | +0.073 | +0.182 |
| Active centers | Mutant | +0.036 | +0.051 | +0.045 | +0.197 |
| Active centers | Mutant minus control | −0.206 | −0.216 | −0.201 | −0.246 |

For the depth test I thinned each full-reference library without replacement to its own number of passing laboratory-reference pairs. The table gives the mean of 20 trials, seed 632770. For the last column I removed the association of ranks with the masked fraction, GC and CpG content, position, length and chromosome. Control terms include cubics of continuous variables, a GC by masked fraction term, and gene centering of sequence and positional variables for blocks. The full-index gene-interior control estimate after adjustment is −0.002 [−0.040, +0.036]. Variation in alignment and sequence can account for much of the positive correlation there. The changes remain inversely associated. This procedure leaves uncertainty from H3K36me2 mapping, tissue composition and recovery in each antibody assay.

[Regional levels, changes and event counts](results/k36_overlap_levels.tsv) · [Chromosome intervals](results/k36_visibility_effects.tsv) · [Depth sensitivity](results/k36_visibility_thinning.tsv) · [All draw checks](results/k36_visibility_draws.tsv) · [Recount](code/k36_visibility.py) · [Execution](logs/k36_visibility.log)

### Sites with relatively high levels of both marks in the normal reference

For [the independent granule-cell ChIP data](specificity.md), I ranked 4 kb windows rounded to the nearest 1 kb center, comparing IP to input. At the 4,752 active positions, normal P21 H3K27me3 and H3K36me2 have a rank correlation of −0.175 [−0.217, −0.134]. There are 1,075 positions above the median in both and 3,677 others. A median in this selected population does not imply high absolute abundance. The relative rank shifts between P7 and P21 correlate +0.149 [0.114, 0.183]. The sample isolation and developmental populations differ between ages. Conclusions are specific to these sites and do not challenge the direct peptide observation in the preprint.

I compared upper and lower quarters of the adult H3K36me2 change within these two P21 contexts. The cutoffs are those of the full active set, so all four arms use the same cutoffs in an assignment. Across contexts, the matching balances the assigned H3K36me2 differences. Within each context, it balances both P21 ranks and their squares across H3K36me2 response groups. All four arms share balanced H2AK119ub, H3K27ac, starting accessibility, genomic position, sequence and masking, initial RNA and the separate control measure of H3K36me2. All 36 fits passed the final constraints, with minimum effective size 98.8 in an arm. The other H3K36me2 samples give a response gap of +0.475 in positions above both medians and +0.479 elsewhere.

The adult H3K27me3 genotype contrast in log₂ ratios is −1.158 [−1.446, −0.870] within the 1,075 and −1.164 [−1.475, −0.852] elsewhere. The direct difference is +0.006 [−0.058, +0.069] by library, with a less precise chromosome interval [−0.222, +0.278]. In the group above both medians, there are supported adult H3K27me3 increases at 224/542 positions with positive weight in the high H3K36me2-response arm and 306/486 in the low arm. Weighted rates are 34.7% and 60.0%, ratio 0.58 [0.45, 0.72]. Corresponding decreases occur at 4 and 2 positions. These comparisons support an inverse association of responses in both settings. They leave the mechanism and the exact dependence on P21 levels unresolved.

[P21 status](results/k36_overlap_context.tsv) · [Denominator and formula checks](logs/k36_profile_counts.log) · [Support](results/k36_overlap_support.tsv) · [Verification samples](results/k36_overlap_held.tsv) · [Events](results/k36_overlap_events.tsv) · [Direct contrasts](results/k36_overlap_effects.tsv) · [Assignments and analysis](code/k36_overlap.py)

