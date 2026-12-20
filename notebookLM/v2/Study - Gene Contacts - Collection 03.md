# Study - Gene Contacts - Scale

<!-- investigations/gene_contacts/scale.md -->
# Where the normal 5hmCG contrast grows after Bap1 loss

**Averaging across a gene can reverse the answer.** In normal granule cells, some genes carry much more H3K27ac than others. Adult mutant cerebellum has less 5hmCG in these highly acetylated genes relative to weakly acetylated genes. Yet within the highly acetylated genes, the positions richest in normal H3K27ac lose **less** 5hmCG than their surroundings.

The distinction matters because even those relatively spared positions lose a larger *share* of 5hmCG among modified CGs. They also gain enough modified CG to offset much of that loss. A decrease in hydroxymethylation at a gene gives little reason to assume that a regulatory element inside the gene lost the most.

[Open the local gene viewer](../../synthesis/genes.html) · [Per-gene values](../../synthesis/data/gene_index.tsv.gz) · [PDF](../../synthesis/figures/scale_contrast.pdf) · [Design and prior exposure](scale_plan.md) · [Independent calculation](../../reviews/synthesis_scale_check/README.md) · [Methods and rerun](scale_methods.md)

![The 5hmCG gap in adult controls and mutants across genes and positions, the local changes in every gene fifth, and the two chemical measurements in the highest fifth](../../synthesis/figures/scale_contrast.png)

## The same ranking, two questions

I took [62,567 eligible 5 kb intervals](activity.md#put-the-measurements-on-the-same-grid) at 2,922 nonoverlapping mouse protein-coding genes. They are the subset with at least six intervals and an external expression identifier from the equal-distance study. All positions have at least ten CGs measured in all 16 DNA pools. Long genes are easier to include. Neither genotype difference nor DNA significance determined which bins ranked high.

For a measure of normal activity I used control H3K27ac from [Zhao et al.](https://doi.org/10.1038/s41556-026-02043-2), in granule nuclei near P20. This is the most informative of three reference ages we had tried in the earlier [prediction study](activity.md). It tells us which regions were active in another laboratory's controls. It cannot tell us when the Bap1 effect began. I evaluated both the P12 and the adult genotype comparisons at these coordinates.

* **Between genes**, compare the 584 genes with the highest mean score to the lowest 584. Each contributes its average over all eligible intervals.
* **Within genes**, compare each gene's highest and lowest fifths of intervals. This uses 11,342 intervals per tail. Average these contrasts over genes. Each gene has one vote at each scale.

The table gives changes in the **high minus low** difference, in percentage points. Each entry is mutant minus control. H is 5hmCG as a fraction of all CGs. Its share is 5hmCG divided by 5mCG plus 5hmCG. Total includes untyped modified CGs as well. Brackets give nominal 95% intervals over the measured pools.

| Measurement | Between genes | Within all genes | Within the highest fifth of genes |
|---|---:|---:|---:|
| P12 H | −0.307 [−0.554, −0.060] | −0.012 [−0.123, +0.098] | −0.080 [−0.256, +0.097] |
| Adult H | **−2.685** [−3.097, −2.272] | **+0.352** [+0.306, +0.399] | **+1.792** [+1.554, +2.030] |
| Adult H share | −4.410 | −0.621 | −1.451 |
| Adult total | +1.902 | +1.718 | +5.132 |
| Adult H effect minus P12 H effect | −2.378 [−2.771, −1.985] | +0.365 [+0.254, +0.475] | +1.872 [+1.633, +2.111] |

[Levels and slopes](results/scale_change.tsv) · [All four pool differences at each fifth](results/scale_fifths.tsv) · [All samples](results/fifth_samples.tsv.gz) · [Age and support checks](../../reviews/synthesis_scale_check/README.md). The highest fifth became a focus **after** seeing the contrast among extreme genes. The within-gene result for H was visible before the between-gene test. The independent reviewer knew my main results before reimplementing them.

In adult control DNA, the between-gene 5hmCG gap is 17.15 points. In mutants it is 14.47. Within genes, the average gap widens from 4.81 to 5.16. The two effects thus differ by **3.04 [2.58, 3.50]** points. That difference grows by **2.74 [2.31, 3.18]** points from P12 to adulthood. These are separate cohorts and assay series. Comparing the two ages cannot separate genotype by age from genotype by processing.

Neither the choice of tails nor a difference in which genes enter fully accounts for the signs. On a continuous scale, per log₂ unit of external signal with the same offset, the H response changes by −1.39 points between genes and +0.95 within them. Limiting the within-gene comparison to the same 1,168 extreme genes gives +0.90. [All populations](results/scale_change.tsv) · [Genomic uncertainty](results/scale_joint_range.tsv).

## What happens in the strongest genes?

In the top fifth, mean gene 5hmCG decreases from 24.91% to 22.63%. In the lowest fifth it rises from 7.76% to 8.16%. This is the between-gene result. Look more closely at the high group.

| Within those 584 genes, 2,441 bins per tail | Lower local H3K27ac | Higher local H3K27ac |
|---|---:|---:|
| Total modified CG, adult control → mutant | 86.47% → 85.89% | 61.23% → 65.78% |
| 5hmCG, adult control → mutant | 20.08% → 17.42% | 26.33% → 25.47% |
| Share, adult control → mutant | 23.97% → 20.95% | 44.72% → 40.26% |
| Change in 5mCG | +2.08 points | +5.40 points |

The high positions show a greater fall in the share, but they also gain 4.55 points of modified CG while the low positions lose 0.59. I separated the local H difference using the [exact identity](scale_methods.md#separating-the-two-terms) for a change in a product. Changes in the amount contribute +2.115 and changes in composition −0.323, net +1.792. The share and total terms are calculated in each bin and stratum before averaging. Multiplying the displayed averages won't reproduce the decomposition.

An [additional chemistry check](chemistry_check.md) supports this difference in total modified CG. Using the earlier random EM-seq sample at 621 shared CpGs across 147 of the 584 genes, the high-minus-low difference in total is +5.63 points by EM-seq and +6.65 by evoC. The same distinction using the whole 5 kb coverage is +5.13. The assays share donors. The small WGBS pilot supports the direction but gives smaller estimates in the two planned comparisons.

Over the other 2,338 genes, the H gap changes by −0.007 [−0.031, +0.017] points. The direct top-minus-rest comparison is +1.800 [1.554, 2.045] points. This is a comparison of averages. The median gap change in the top group is +1.49. In the remainder it is −0.01. [Top, other and all genes](../../reviews/synthesis_scale_check/top_summary.tsv) · [Local chemical terms](results/scale_fifths_terms.tsv) · [Direct tests](results/scale_overlap.tsv).

### How often do these changes occur together?

Here a positive H difference means the H change is larger in the more acetylated bins, including when both changes are negative. For the combined pattern, total and H change more positively at the high positions, while the share changes more negatively. These signs are mathematically related. They do not provide three independent pieces of evidence.

| Adult direction of point estimates | Top fifth | Remaining genes | Ratio of frequencies [chromosome interval] |
|---|---:|---:|---:|
| H difference positive | 447/584 (76.5%) | 1,166/2,338 (49.9%) | 1.53 [1.47, 1.60] |
| Same H direction in both batches | 360/584 (61.6%) | 735/2,338 (31.4%) | 1.96 [1.84, 2.09] |
| Combined pattern | 288/584 (49.3%) | 212/2,338 (9.1%) | 5.44 [4.66, 6.34] |
| Combined pattern in both batches | 169/584 (28.9%) | 60/2,338 (2.6%) | 11.28 [8.56, 14.85] |

The fully reversed combination occurs in 4/584 and 40/2,338 on average, 2 and 3 in both batches. At P12 the combined pattern occurs in 36/584 versus 65/2,338. More stringent recurrence also selects for precision, genotype effect size and the range of acetylation. The two batches each contain two DNA pools per genotype. These are observed signs, without a test of individual genes. [All directions and intervals](results/scale_counts.tsv) · [Per-gene differences by batch](results/scale_genes.parquet).

[Kirrel3](../../synthesis/genes.html#Kirrel3/Adult/H) and [Ank3](../../synthesis/genes.html#Ank3/Adult/H) illustrate why the fraction and share both matter. The high-minus-low genotype difference in total is +5.57 and +5.17 points respectively. The corresponding share differences are −1.56 and −5.91. The H differences are **+1.84 and −1.39**. I chose these examples after inspecting the gene results. Both genes are in the highest fifth using either reference. They do not establish transcriptional or functional consequences.

## Do the strongest genes have a special sensitivity?

I would be cautious. The local H3K27ac difference is much larger in the highest fifth. On the log₂ scale with offset, the mean high-minus-low values across the five groups are 0.22, 0.26, 0.38, 0.73 and **1.80**. In these top genes, local H2AK119ub shifts up by an additional 7.57 percentile points at the higher-acetylation sites. H3K27ac shifts down by an additional 3.92. [Normal and mutant chromatin contrasts](results/scale_fifths_terms.tsv). Neither ranking localizes a biochemical reaction.

I compared genes with similar high and low levels of local acetylation, keeping both differences below 0.1 log₂ unit within each matched stratum.

| Definition of the top 584 | H difference, top minus others | Genes in common support | Same genes before weighting | After matching [pool interval] |
|---|---:|---:|---:|---:|
| Mean normal P20 H3K27ac | +1.80 | 134 and 219 | +0.19 | −0.06 [−0.56, +0.45] |
| P21 H3K27ac relative to input | +1.00 | 423 and 2,131 | +0.26 | −0.14 [−0.27, −0.02] |
| Normal adult granule RNA | +0.73 | 506 and 2,039 | +0.50 | −0.04 [−0.20, +0.12] |

All three rows use P20 acetylation for the **local** comparison. The RNA rank comes from other normal granule nuclei in [Sepp et al.](https://doi.org/10.1038/s41586-023-06884-x). Selecting genes by that RNA gives a larger overlap and retains the same qualification. The additional local H increase in more active genes largely disappears once genes with comparable local acetylation are given the same weight. Selecting and matching on partly shared variables can leave very few informative genes. For the primary P20 comparison the effective counts are just 89 and 101.

[All matches and reference changes](results/scale_overlap.tsv) · [Gene-specific exposures](results/scale_exposures.parquet). Matching on **P21** local levels instead does not eliminate the contrast between the highest P20 genes and the rest (+0.86 [0.61, 1.10]). In that comparison the high P20 positions still differ by 1.00 log₂ unit between groups. The two references do not measure the same thing equally well. The [prior direct DNA matching](activity.md#what-changes-within-an-individual-gene) also shows that tighter control of starting chemistry changes which loci are comparable. This is a better way to locate the phenotype than to argue for a separate susceptibility threshold of an entire gene.

## Can one common attenuation explain the results?

I asked whether every measured control 5hmCG value could be transformed by one curve that keeps positions in order and never enlarges the gap between any two values in percentage points. This allows different local slopes and an arbitrary common shift. It includes a constant additive shift and a uniform reduction toward a fixed baseline. The question is narrower than whether one biological perturbation could account for the observations.

* **H alone.** At P20-ranked positions the largest attainable local gap across all genes is 4.812 points in the average control profile. The mutant gap is 5.164. The excess of +0.351 [0.287, 0.416 over chromosomes] persists when testing the control profiles separately. The lowest single mutant is 5.132, above the highest control ceiling of 4.826. Requiring the curve also to reproduce the between-gene gap reduces the ceiling to 4.484. The change in H is inconsistent with this simple account of the measured 5 kb values.
* **Share alone.** A narrower contrast at each scale does not guarantee the same rule fits both. A common straight line reproducing the between-gene change predicts a local gap of 8.17. A flexible curve meeting that same constraint reaches at most 9.04. The observed 9.31 exceeds that by +0.27 [0.13, 0.40 over chromosomes]. The four pool comparisons give +0.21 to +0.39. But on the highest fifth alone the share contrast inside genes is consistent with such a curve. The full P21 ranking also fits this joint test for the share.
* **Total.** The local contrast is 0.24 point more negative than the joint limit at P20, with a genomic interval of −0.02 to +0.50 for the size of the violation. One of the four sex-by-batch comparisons fits. I would withhold a general claim about total.

[All limits by stage, ranking and pool](results/scale_joint.tsv.gz) · [Chromosome ranges](results/scale_joint_range.tsv) · [Derivation and independent solutions](scale_methods.md#what-a-common-curve-can-fit). The boundary concerns 5 kb means in the observed preparations. A response operating on individual molecules, a curve using both starting quantities at once, differences between genes, measurement error or variable cellular contributions can escape it. Indeed, allowing even a different linear compression in every gene reproduces the **one** within-gene H contrast. The [independent calculation](../../reviews/synthesis_scale_check/README.md) also gives a necessary condition for a specific two-population mixture. It cannot estimate a cell fraction.

### What transfers to a different reference?

The second normal profile uses P21 granule H3K27ac relative to input from [Laas et al., preprint](https://doi.org/10.64898/2026.05.05.722847). Ranking both scales this way gives −1.60 [−1.75, −1.45] between genes and +0.31 [+0.25, +0.37] within genes. The local control gap is now **−0.03** and the mutant gap +0.28. The direction of the change transfers. A pre-existing positive local gap does not. The excess over the local ceiling is only +0.039 [−0.112, +0.191 over chromosomes]. Input alone gives a much smaller local effect (+0.029) and an appreciable between-gene effect (−0.569). Other normal ages, laboratory control acetylation, a higher minimum number of CGs and gene interior restrictions give the two main directions. [Reference comparison](../../reviews/synthesis_scale_check/README.md#what-the-second-ranking-adds) · [Other estimates](results/scale_change.tsv).

The different references select partly different genes, with different baseline levels. All outcomes use the same Bap1 cohorts. Neither the reference ages nor agreement across studies identifies the timing of a critical period. The most direct follow-up would measure the fixed high and low parts of the same genes in a new set of granule-lineage cells matched on state.


---

# Study - Gene Contacts - Methods

<!-- investigations/gene_contacts/methods.md -->
# Methods and rerun for the gene and Hi-C comparison

[Question and results](README.md) · [Normal state](activity.md) · [Decision record](plan.md) · [Independent reconstruction](../../reviews/synthesis_partner_check/methods.md)

## Populations

All positions are mm10 autosomal, zero-based, end-exclusive. I reused the [corrected protein-coding spans and uncapped ubiquitin peaks](../../reviews/final/coordinates/README.md) with the [additional masks](../discordance/reproduce.md) including chr8:30–72 Mb. “Nonoverlapping” means that the coding span overlaps no other protein-coding span in the reference. This cannot exclude noncoding RNA or alternative gene boundaries. The [panel](results/grid.parquet) includes all bins that enter at least one comparison. The [population counts](results/coverage.tsv) include the preceding eligibility steps.

* **Peak mirror.** The [fixed selection](../../reviews/synthesis_gene_check/plan.md#direct-distance-check) used a full H2AK119ub gain peak intersecting the focal gene. It selected non-gain CGs in that gene and another on either side of the average position of measured in-gene peak CGs, allowing 100 bp reflection error. There are 777 pairs before requiring typed calls and 746 with defined shares. I used the Hi-C bin containing the mean peak position. Both matched positions had to be 4–100 bins from it, with complete 3 × 3 contact support. I retained a peak if at least ten paired positions survived and remeasured all chemical outcomes on those positions. The primary peak measurement stays fixed. Of 653 peaks, 633 have defined adult shares throughout. No gene recurs in another pair in this analysis. [CpG coordinates](results/mirrors.parquet) · [Per-peak values](results/peak_contacts.parquet).
* **5 kb grid.** I used fixed 5,000 bp intervals that are at least 2,001 bp inside the gene at the annotated 5′ end. They must have at least ten common CGs and positive typed sums in every adult library. Among these bins I took all triplets at offsets of ±20 to ±500 kb in steps of 5 kb for which exactly one partner lies in the same annotated gene and the other belongs to a different eligible gene. The broad grid includes all eligible positions in these comparisons without selecting on histone response. It can include sites from the peak comparison. The [triplet table](results/triples.parquet) uses integer bin indices starting at 0 on each chromosome. Multiply by 5,000 to obtain starts.
* The underlying [evoC assignment](../discordance/code/same_gene.py) keeps CGs with support in all 16 libraries on the shared position grid. Each CG gets equal weight in a window and each adult pool equal weight in its sex and batch stratum. Total T uses all modified calls, and share F = 100 H/(M+H) uses averages of separately typed 5hmCG (H) and 5mCG (M) within a library and interval. The genomic agreement of these quantities is the target. The underlying measurements do not follow the same cells over time. [Cohorts](../cohorts/README.md) · [Library order](../acquisition/results/libraries.tsv).

## Contacts and quality filters

I used the [six 5 kb control maps](results/maps.tsv), with three biological libraries labeled P13 and three adult. Only these maps determine contact direction. The gene comparisons test whether *normal* contacts correspond to *genotype effects on adult DNA*. They do not compare genotype effects in Hi-C. For each chromosome and library, I calculated the mean contact count at each separation over all eligible autosomal bin pairs on that chromosome, including zeros. The reference must have positive mean. I separately calculated the corresponding mean for ICE-normalized values. The hictk outputs in the earlier [ICE check](../contacts/results/ice_marginals.tsv) are divisors. Apply them at both ends before estimating the expected value. The expression P13 control contact here always means mean observed/expected over the three control libraries.

To keep the tested sites common, I required finite positive divisors, total cis contacts at ≥20 kb between 0.2× and 4× the chromosome median in all six libraries, and both the old clean-bin rule and the expanded exclusions. I required the same of the immediately adjacent bins for the smoothing step. For every candidate pair, average the nine observed/expected measurements in its 3 × 3 neighborhood, with each pixel normalized for its actual distance. Also retain raw-count observed/expected and the individual central pixel. For a peak with several mirrored CpGs, use an equal average over those positions on each side. A frequently sampled Hi-C pixel can contribute repeatedly inside a peak. Thus a DNA position and a Hi-C bin remain distinct units.

[Population and checksums](results/sources.tsv) · [5 kb extraction](code/inputs.py) · [Calculation](code/pixels.py) · [Map hashes](results/sources_maps.tsv) · [Reference curves](results/reference.tsv.gz) · [Direct spot checks](results/direct.tsv). In addition to 4,104 direct pixel comparisons in the primary calculation, the [independent audit](../../reviews/synthesis_partner_check/results/contact_check.tsv) re-extracted the full study from the original HDF5 data.

To avoid division by zero I tested (same − other)/(same + other) against 0, ±0.2 and ±⅓ for the primary, >1.5× and >2× choices. Double zeros give a tie. The same tie rules apply to all three libraries. The [independent reviewer](../../reviews/synthesis_partner_check/methods.md) noted roundoff in raw single pixels at exactly 1.5×. I checked literal multiplication and a 10⁻⁷ exclusion margin. Neither changes selection for either 3 × 3 calculation or central ICE pixel. The raw single-pixel alternative differs by 2–8 rows with multiplication and by 15–40 with the exclusion. The single-pixel rank gap changes by less than .0001 in all cases. [Boundaries](results/thresholds.tsv) · [Impact](results/tie_sensitivity.tsv).

## Statistics

In each subset weight each triplet by the inverse number of triplets for that focal gene. In the peak test all weights are one. The weighted rank of x is the fraction of total weight below x plus half the fraction at x. Calculate the weighted Pearson correlation of these ranks for the focal and same-gene responses and for the focal and other-gene responses. Subtract the second from the first. For each assignment the two ends use separate adult DNA batches. Average the two assignments. The same focal gene can enter several groups. For a direct contrast, subtract the estimates within each chromosome omission before constructing the range. The 95% genomic interval uses the SD of the 19 omissions with divisor 19 multiplied by √18 and the t quantile with 18 df. If a secondary subset has fewer autosomes use its actual number instead. Withhold estimates below 40 focal genes or 10 chromosomes. These limits are implementation choices for small-group sensitivity. Treat all intervals as nominal, conditional on the measured samples and exploratory selection.

The [initial calculation](code/similarity.py) keeps ranks fixed on omission. [Full reranking](code/strength.py) for the principal results gives nearly the same intervals. For a complementary estimate take the same minus other covariance divided by the product of the focal SD and root mean square of partner SDs. Alternatively, estimate all three variances by covariance of the observed changes across distinct DNA batches, averaging the two assignments for each off-diagonal product. Report this adjusted correlation only if the joint covariance is positive definite in the full set and every omission. Interpret as a sensitivity to independent error in the two batches, conditional on a common underlying response. It does not remove repeated tissue composition, technical or colony effects. No within-library dyad product enters it.

For absolute closeness use the weighted fraction with smaller absolute difference in one partner than the other, assigning half to ties. For the observed changes, same-sex and crossed-sex comparisons, sex-by-genotype differences and within-genotype batch and sex comparisons, see [the technical tests](results/technical.tsv). A repeated sex or batch effect is possible. These are diagnostics rather than null permutations. [Individual assignments](results/estimates.tsv.gz) · [Contact validation](results/preference.tsv) · [Differences by selection](results/contrast_grid.tsv) · [Separate peak comparison](results/contrast_peak.tsv).

## Control profiles and alternative explanations

The [companion table](results/states.parquet) combines the nearest available spatial scale for each measurement. The same eligible genes and coding coordinates underlie the DNA and local controls. Histone tracks are means over five 1 kb bins, ranked within library on the represented grid, then averaged over libraries in each genotype. For H3K36me2 use the five unambiguous pairs. For RING1B use the three primary pairs. Exclude ATAC mutant 1 and its same-numbered control. PC1 and local and surrounding RNA measurements use the containing 25 kb bin from the earlier fixed [regional panel](../discordance/regional.md), with the expanded mask. I used measured RNA TPM in the seven adult controls and the adult genotype estimate from [the harmonized model](../rna/REPORT.md). A join of GENCODE vM10 to vM25 requires the same stable identifier, chromosome and strand, coding annotation and at least 80% overlap relative to the longer span. Exact version agreement is a sensitivity. [Source hashes](results/sources_states.tsv) · [Code](code/states.py).

For the regression sensitivity, each unique 5 kb bin gets one observation in training. Predict observations of a held chromosome using all 18 others. Fit standardized ridge regression with an intercept and penalty 0.02 times training size. Each DNA batch has its own prediction. Subtract the predicted responses, then recompute the two partner similarities in **different** batches. No model sees test chromosome outcomes in training. The `P12` adjustments include local control total and 5hmCG at P12, their squares and product, gene geometry, CG counts and coverage. No adult control in the outcome supplies its own baseline DNA. In the two single-sex analyses the other sex supplies control DNA in both adult batches. Some other predictors and the agreement of RNA measurements can themselves reflect common biology. The [full specification and Q²](results/models_all.tsv) and [single-sex alternatives](results/models_male.tsv) make the outcome selection and roles explicit. [Computation](code/residuals.py) · [Individual residuals](results/adjusted_all.parquet).

For the [external test](code/reference.py), I matched stable protein-coding IDs in the [Sepp donor data](../perturbation_rna/results/sepp_gene_reference.tsv.gz) and used log₂(mean donor CPM + .5) in the authors' defined granule-cell category and the remaining cells after excluding annotated granule and ambiguous GC/UBC classes. Each group has two donors per reference age. The other external predictors are the means over each 5 kb region in the [three Zhao control H3K27ac profiles](../nuclear/results/external_marks.tsv), transformed as log₂(mean + .05). I checked the input hashes, complete base-level coverage and 285 direct [BigWig summaries](results/external_qc.tsv). [All measurements](results/external.parquet) · [Inputs](results/sources_external.tsv) · [Models and strata](code/covariates.py). The comparisons using both external and lab predictors share 66,978 bins with recorded gene and local control RNA. A name and version sensitivity is included in the scale analysis. Normal granule reference cohorts, tissue composition and exact ages differ between studies. The profiles have no Bap1 genotype measurement.

## Two spatial scales

For each of the 3,020 genes with six or more bins, split every DNA batch response into its gene average and its departure from the gene average. Across all included bins the covariance of the two batches equals the covariance of the gene means plus the mean product of the two within-gene deviations. The mixed terms vanish because deviations sum to zero within a gene. Weight every interval by the reciprocal of its gene’s number of intervals, or by one in the bin-weighted analysis. The denominator in [the fraction between genes](code/anatomy.py) is the total covariance across loci, centered separately by batch. The code verifies additivity in every chromosome omission. Gene lengths, assay biases and the portions of each gene that are observable can all influence the estimates.

**Independent RNA recount.** I adapted [the 25 kb counting script](../contacts/code/count_rna.py) to 492,558 nonoverlapping 5 kb tiles, including chromosome ends. Count paired nuclear RNA in all 14 adult BAMs with featureCounts 2.1.1, both mates mapped, MAPQ ≥30 for at least one mate, unstranded, assigning to the largest overlap. Check the assigned totals, compare counts after returning to 25 kb and verify every source digest. [Implementation](code/rna.py) · [Raw assignments](results/rna_counts_qc.tsv) · [Per-bin counts](results/rna_5kb.parquet) · [Identity and agreement](results/rna_bams.tsv). I divided by the existing TMM-adjusted [effective library sizes](../contacts/results/rna_bin_libraries.tsv) from the same BAMs and used log₂(mean CPM + .1) within genotype. Read counts at individual genomic positions are not an estimate of nascent transcription. The high-count sensitivity requires ≥50 total assigned control reads at a bin and six qualifying bins per gene.

**Prediction.** In the 2,922 genes with external expression and ≥6 bins, I fit separate models on gene means and on within-gene deviations. For example, for an acetylation value and its square I subtract the mean of each feature individually from that feature. The same is done for the response. Constant gene features cannot aid prediction in this centered comparison. Training outcomes use one batch on the other 18 chromosomes, evaluation uses the other batch on the omitted chromosome. Fit the reverse assignment too. Each term uses the same measures and position sets for each outcome. Between-gene and within-gene Q² have separate denominators. The complete [feature list](results/scale_terms.tsv) names control variables with prefix `c_` and changes with `d_`. The weighted normal equations match independent standardized scikit-learn fits on the first holdout for every model. [Implementation](code/resolution.py) · [Position table](results/scale_input.parquet) · [All scores](results/scale_q2.tsv) · [Held errors and denominators](results/scale_blocks.tsv.gz).

For the [magnitude comparison](code/local_contrasts.py), retain floor(n/5) positions per tail within each gene. Remove overlapping assignments and require the weakest high score to exceed the strongest low score. Each position gets equal weight within a tail. Average differences over genes. The local RNA and acetylation definitions and masks can retain different populations. Rank on external H3K27ac at nominal P10, P14 or P20, and separately on lab control RNA and acetylation. The interior subset uses bin centers at least 20 kb from the coding start. The coverage subset requires ≥50 control RNA reads and ≥25 common CGs in each included bin.

The close match requires held-apart baseline total CG within 5 points and 5hmCG within 3 points at each age. The tight match halves both tolerances. Among eligible high–low pairs choose the smallest sum of squared differences scaled by those tolerances. Break ties by input row. Match using sex-balanced control pools in one adult batch and the same numbered pair of P12 controls. Test on the other pools. [Direct comparison holding genes fixed](code/qualification.py) · [Every retained pair](results/selection_pairs.parquet). Stored row numbers refer to the [scale input](results/scale_input.parquet). The high–low difference of averages equals the mean over the Cartesian product of the two equally weighted tails. Individual pairs are not countable experimental replicates.

## Rebuild the analysis

Use a separate research copy and the [private Python environment](../../environments/verified/). Begin in the workspace root. The [inputs](results/sources.tsv), [short-range matrices](results/sources_maps.tsv), [chromatin and RNA](results/sources_states.tsv), [external references](results/sources_external.tsv) and [RNA files](results/rna_bams.tsv) identify the starting products. Roots are the research folder, the sibling work directory or the lab `hic/cool` directory. The paths in the commands below assume these inputs have been prepared.

* For the first two stages, regenerate the [earlier contacts data](../contacts/reproduce.sh) including raw diagonals, coverage and divisive hictk weights. Retain `work/retained/contacts/bins.parquet` and `maps/`. Generate the [shared sequence and chromosome arrays](../discordance/reproduce.md) including the same-gene data under `work/retained/discordance/genic` and the [independent mirror measurements](../../reviews/synthesis_gene_check/methods.md). Run [inputs.py](code/inputs.py) and [pixels.py](code/pixels.py) together. They use scratch `work/scratch/gene_contacts`. All later analyses can start from the distributed contact and DNA tables.
* The companion data builder [states.py](code/states.py) requires the earlier [common tiles](../../code/core/README.md). The normal histone reference [reference.py](code/reference.py) uses the three public [Zhao control tracks](../nuclear/results/external_marks.tsv) under `work/downloads/nuclear`. [rna.py](code/rna.py) requires the 14 adult BAMs and the read-only lab cleave environment via `conda run`. Set `RNA_BAM_DIR`, `CLEAVE_PREFIX` and `LAB_2` if relocating the source assets. The supplied measurements allow downstream calculations without those BAMs, tracks or environments.
* [Model fitting](code/residuals.py), [external comparisons](code/covariates.py), [scale](code/resolution.py) and [local effects](code/local_contrasts.py) use the research folder. Each stage gets a new log name. The code regenerates named results, so preserve the original copy.

~~~bash
source research/code/activate.sh
cd research/investigations/gene_contacts
bash code/run.sh fresh_prepare code/inputs.py
bash code/run.sh fresh_pixels code/pixels.py
bash code/run.sh fresh_similarity code/similarity.py
bash code/run_strength.sh fresh_repeat
bash code/run.sh fresh_states code/states.py
bash code/run.sh fresh_residuals code/residuals.py
bash code/run.sh fresh_external code/reference.py
bash code/run.sh fresh_normal code/covariates.py
bash code/run.sh fresh_rna code/rna.py
bash code/run.sh fresh_partition code/anatomy.py
bash code/run.sh fresh_scale code/resolution.py
bash code/run.sh fresh_effects code/local_contrasts.py
bash code/run.sh fresh_support code/qualification.py
~~~

[Preparation](logs/prepare.log) · [Pixels](logs/pixels.log) · [Main study](logs/preference_checked.log) · [5 kb](logs/repeat_grid.log) · [Peak](logs/repeat_peak.log) · [Controls](logs/repeat_negative.log) · [Covariates](logs/states.log) · [Grid residuals](logs/residuals.log) · [External signals](logs/outside.log) · [External comparisons](logs/independent_reference.log) · [RNA](logs/rna_grid.log) · [Covariance](logs/variance.log) · [Scale](logs/resolution.log) · [Illustrative contrasts](logs/local_effects.log) · [Direct checks](logs/qualification_numeric.log).

The [first summary](logs/opposite.log) omitted a missing-value column for reserved-library tests in the nonprimary geometries, causing a width error. I made the missing value explicit and reran all eight groups. [Earlier code](logs/missing_column.py.txt). The [initial direct check](logs/qualification.log) passed a pandas row with mixed types to a numerical assertion. [After explicitly converting the numeric columns](logs/qualification_numeric.log), the matched comparisons agreed. [Earlier implementation](logs/qualification_types.py.txt). No incomplete calculation enters the report.

The most useful independent audit is [the partner review](../../reviews/synthesis_partner_check/README.md), including [a portable check](../../reviews/synthesis_partner_check/code/portable.py) for the manually matched and disjoint comparisons. Its checks concern DNA and Hi-C and do not independently establish the newer scale or reference models. [Principal numerical recheck](../../logs/synthesis_partner_primary.log).

## Mutant contact check

After the late critique I ran `bash code/run.sh mutant code/mutant.py` from this directory. The [implementation](code/mutant.py) uses the scratch weights from `inputs.py` for all control libraries and repeats the ICE, coverage and chromosome order checks on [all 12 Cooler sources](results/sources_mutant.tsv) and the first study’s retained diagonals. Require the same support for the 3 × 3 neighborhoods in all libraries and recalculate reference counts over the shared valid set. [Direct mutant pixel checks](results/direct_mutant.tsv) · [Old and new control geometry](results/control_restriction.tsv) · [Run](logs/mutant.log). For a downstream-only replay, after the full preparation stages use `bash code/run.sh replay_shared code/mutant.py measure` and [the supplied grid](results/shared_grid.parquet). The reported interval [check](../../synthesis/code/verify_mutant.py) recomputes the ranks for each chromosome omission. The primary sensitivity output keeps ranks fixed. Both use the same point estimate and retain candidate selection over omissions. The primary method and its independent check on the control contact sets preceded this post hoc sensitivity.
