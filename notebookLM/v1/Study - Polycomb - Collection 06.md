# Study - Polycomb - Normal

<!-- investigations/polycomb/normal.md -->
# Normal H3K27me1 development and the adult Bap1 phenotype

**Across 1,471 expressed long genes there is little overall alignment of the adult mutant effect with the normal age change in H3K27me1. At the 4,752 active H2AK119ub gains there is a substantial inverse association.** The sites that gain more H3K27me1 during normal development tend to lose more of it after Bap1 deletion. Matching mature levels weakens this relation. The data support an association at the selected sites. They do not establish a general reversal of development, timing of the H3K27me1 phenotype or the order of methylation changes within cells.

![Normal H3K27me1 age profile, adult genotype effects and age adjustment](figures/normal_course.png)

[PDF](figures/normal_course.pdf) · [Individual genes](results/normal_plot_genes.tsv) · [Deciles](results/normal_plot_deciles.tsv) · [Individual samples](results/normal_plot_individuals.tsv) · [Slopes](results/normal_plot_slopes.tsv) · [Plot](code/plot_normal.py) · [What the published source tables show](normal_source.md)

## How much does the adult H3K27me1 effect oppose the normal age change?

For each genomic unit I compared two separate mean differences on a log₂ scale. The first is H3K27me1 at P94 minus P12 in unperturbed cerebellum. The second is adult mutant minus control in the Bap1 study. A negative slope indicates that relatively larger H3K27me1 increases over normal development are associated with more negative changes in the adult Bap1 comparison. The last column holds P94 H3K27me1 constant in the regression.

| Genomic units | Number | Correlation of the two changes | Slope [95% Bap1 library interval] | Slope at fixed P94 |
|---|---:|---:|---:|---:|
| Eligible autosomal coding genes | 17,936 | +0.093 | +0.026 [−0.063, +0.116] | −0.097 [−0.187, −0.008] |
| Expressed, below 100 kb | 6,117 | −0.065 | −0.026 [−0.117, +0.064] | −0.236 [−0.395, −0.077] |
| Expressed, ≥100 kb | 1,471 | −0.042 | −0.015 [−0.099, +0.069] | −0.144 [−0.261, −0.026] |
| Interior 25 kb blocks within 1,451 genes | 11,509 | −0.154 | −0.085 [−0.178, +0.008] | −0.149 [−0.245, −0.054] |
| Active adult H2AK119ub gain windows | 4,752 | −0.319 | −0.394 [−0.563, −0.225] | −0.356 [−0.464, −0.249] |

These populations overlap and use different regional definitions. The rows are separate associations. They do not isolate an effect of measuring at a shorter distance, selecting H2AK119ub gain, or the underlying activity state. [All coefficients and intervals](results/normal_course_effects.tsv) · [Correlations](results/normal_course_correlation.tsv)

**Expressed long genes.** The overall slope is +0.036 in the P63 collection and −0.067 at P78. The correlation between the two disjoint estimates of the normal age difference is 0.961 or 0.983 after exchanging the P94 indices. The normal contrast itself is therefore reproducible. The slope on ordinary log densities changes little when using just one library from each normal age (−0.019 to −0.011). A half-fragment offset gives −0.015 [−0.100, +0.070]. Using percentile changes within each library gives a different result, −0.072 [−0.100, −0.043]. This last calculation gives up information about the scale of changes in density. It identifies an inverse shift in the rank ordering despite little overall linear projection on the log-density scale.

The slope conditional on P94 is more negative at both P63 and P78, −0.149 and −0.138. Interpretation is limited. The normal developmental difference and mature level correlate **0.957**. The standardized predictor covariance has condition number 45.2. Adjusting for error in the normal reference by the cross-replicate procedure below gives −0.166 or −0.163 at fixed P94. But the corresponding percentile-based conditional slope is only −0.044 [−0.093, +0.005]. More importantly, none of the four attempts to compare the extreme age-change quarters of long genes achieved support for a match to the other P94 measurement. Linear residualization can extrapolate here.

**Active H2AK119ub gains.** The slopes in the two Bap1 collections are both negative (P63 −0.277 and P78 −0.511). The chromosome interval for the overall −0.394 is [−0.442, −0.346]. The half-fragment and rank results are −0.389 [−0.550, −0.228] and −0.375 [−0.442, −0.308]. Either P94 profile gives much the same association when both P12 profiles are included (−0.352 and −0.352). All four choices of one library per normal age remain negative (−0.366 to −0.255). At fixed P94 their range is wider (−0.423 to −0.141), especially when changing which early library enters. The P12 libraries differ markedly in depth.

The normal age difference here has cross-replicate correlation only 0.559 or 0.580. Correcting for reference error gives overall slopes of −0.549 and −0.538. The corresponding slopes at fixed P94 are −0.692 and −0.665. I place more weight on the directly observed negative association than the scale of these corrections. The same measurement assumptions even change the sign of the coefficient of mature abundance at fixed age difference. [Each age and replicate combination](results/normal_reference_pairs.tsv) · [Conditioning](results/normal_course_diagnostics.tsv)

## What survives matching on mature levels?

I used the upper and lower quarters of normal age change estimated with one P12 and one P94 measurement, repeating all four choices at the same genomic locations. Matching on genome alone includes sequence and masking and either length or position covariates. At sites, I optionally matched the other normal P94 measurement and the controls in one Bap1 collection. I evaluated H3K27me1 in the other Bap1 collection when those controls were used. I averaged the four weight vectors for each supported comparison. The checking age difference averages the results on normal measurements outside the original assignment. When the second P94 measurement is used in the match, only the other P12 measurement in this check is fully unused.

| Adjustment at the 4,752 sites | Checking normal age difference, upper minus lower | Bap1 controls, upper minus lower, P63 / P78 | Adult genotype difference, upper minus lower [95% library interval] |
|---|---:|---:|---:|
| None | +0.867 | +0.576 / +1.059 | −0.488 [−0.689, −0.286] |
| Genomic | +0.857 | +0.562 / +1.016 | −0.462 [−0.650, −0.273] |
| Genomic and other P94 | +0.179 | +0.138 / +0.284 | −0.222 [−0.294, −0.149] |
| Also match P63, measure P78 | +0.212 | 0 / +0.201 | −0.267 [−0.285, −0.249] |
| Also match P78, measure P63 | +0.222 | +0.031 / 0 | −0.170 [−0.739, +0.399] |

The raw genotype contrast shrinks by 0.266 [0.134, 0.398] log₂ units with genomic and other-P94 matching. This also removes much of the checked normal separation, from 0.867 to 0.179. Residual imbalance in control levels remains. P63 after matching P78 provides the closest control balance. Its estimate has only one residual degree of freedom. The narrow P78 interval is based on two residual degrees of freedom. These estimates are consistent with an inverse association beyond mature levels, but there is little precision for separating this from baseline-dependent loss. At matched P94, the same H3K27me3 comparison is small, −0.048 [−0.143, +0.047] at P12 and −0.028 [−0.106, +0.051] in adults, with adult-minus-P12 +0.021 [−0.083, +0.124]. There is no clear reciprocal H3K27me3 response in this test.

In the 1,471 long genes, genomic matching alone gives a Bap1 H3K27me1 difference of −0.055 [−0.280, +0.170] and an adult H3K27me3 difference of +0.151 [−0.196, +0.498]. Mean nuclear RNA responses give +0.024 [−0.017, +0.066] at P11–12 and −0.005 [−0.058, +0.047] in adults. The change of this contrast is −0.030 [−0.090, +0.030]. The mean alone does not describe the whole distribution. Among genes receiving any weight in the high and low groups, the full RNA model calls 101/463 and 53/419 increases. Weighted frequencies are 25.5% and 11.1%, ratio 2.30 [1.55, 3.54] over chromosomes. The corresponding decreases are 58/463 and 48/419, weighted frequencies 12.3% and 8.7%, ratio 1.40 [0.79, 2.40]. The groups may overlap across choices of normal libraries. This is one of many exploratory event comparisons, with large mature-level differences between groups.

Across the two populations, three scales, seven adjustments and four choices each, 50 of 168 fits were unsupported. All failures concern the long genes. I retained no four-choice average for any incomplete adjustment. The overlap procedure requires standardized differences below 10⁻⁵, at least 20 effective members per group and maximum weight at most 0.15. The [failed-fit table](results/normal_matched_unsupported.tsv) records 45 separations, three remaining imbalances and two support-limit failures. Overflow warnings occurred in the logistic fits on long-gene ranks. Every site comparison met the support criteria.

[Assignment and balance](results/normal_matched_support.tsv) · [Estimated effects](results/normal_matched_effects.tsv) · [Individual measurements](results/normal_matched_samples.tsv.gz) · [RNA](results/normal_matched_rna.tsv) · [Calls](results/normal_matched_events.tsv) · [All weights](results/normal_matched_weights.tsv.gz) · [Code](code/normal_matched.py) · [Log](logs/normal_matched.log)

## What was measured

[Parmar et al., PLOS Genetics 2025, Figs. 8–9](https://doi.org/10.1371/journal.pgen.1011843) described redistribution of H3K27me1 during normal cerebellar development. For the present comparison I used the four H3K27me1 CUT&RUN libraries from [PRJNA1150596](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1150596). The [BioSample attributes and raw sequence metadata](results/parmar_libraries.tsv) identify C57BL/6J male cerebellum, two P12 and two P94, with a common collection date. The four SRA experiment titles resemble spreadsheet formulas. The checks instead use the run aliases, original FASTQ names, ages, sexes and BioSample identifiers. The [published antibody list](results/parmar_reagents.tsv) specifies Active Motif 61016. The [reagent controls](workflow_notes.md#normal-h3k27me1-reference) do not supply an independent calibration of H3K27me1 here.

The Bap1 H3K27me1 panel contains four controls and four mutants in separate P63 and P78 collections. The [P63 mice](me1_design.md#what-was-collected) include both sexes. At P78 all four are male. The Bap1 H3K27me1 libraries have different BioSamples and collection dates from the normal study. Both experiments measure bulk tissue. Their relative levels can differ due to age, cellular composition, preparation, depth and recovery. There is no early Bap1 H3K27me1 measurement in this comparison.

I used all paired spots from each normalized SRA archive, verified the archive, checked the order of every spot and mate, trimmed the reads and aligned them to the same laboratory mm10 index used for the principal Bap1 counts. The [additional masking of this reference](reference_check.md) affects coverage. The main quantity is the midpoint density of proper autosomal fragments, requiring both mate MAPQs ≥30. I used log₂(fragments per kb per million + 0.025) in genes and blocks, or log₂(CPM + 0.25) in the equally sized 4,001 bp windows. Checks use an offset of half a physical fragment before depth and length adjustment and, separately, within-library percentile ranks. These operations differ from the authors’ 50 bp coverage and 99th percentile scaling.

[Raw input check](results/parmar_integrity.tsv) · [All four alignments](results/parmar_complete.tsv) · [Age and sex labels](results/normal_course_sources.tsv) · [Methods and first failures](workflow_notes.md#normal-h3k27me1-reference) · [Alignment](code/parmar_align.py) · [Counting and summaries](code/marker_stages.sh) · [Whole-gene data](results/coding_normal_counts.tsv.gz) · [Block counts](results/me1_blocks_normal_counts.tsv.gz)

## How I separated developmental change from mature signal

For each gene define the normal age difference as D = P94 − P12. Each age is the mean over the two normal libraries after transformation. Define L = P94. I fitted a slope on D for each adult Bap1 H3K27me1 library and compared the slopes between genotypes, adjusting for collection and sex. The ordinary slope uses an intercept. With L also in the model the D slope asks about genes with different P12 levels and the same observed P94 level. Algebraically, it is the negative of the P12 coefficient conditional on P94. This is a different association. Neither coefficient measures a fraction of chronological development completed.

I used all 17,936 disjoint coding-gene regions retaining at least 1 kb and at least half of their original spans. Among the [expressed genes](methyl_states.md), the main group contains 1,471 with length ≥100 kb and RNA base mean ≥100. Those genes were chosen using the Bap1 nuclear RNA model. The within-gene comparison uses 11,509 interior 25 kb blocks in 1,451 genes, with ≥80% coverage of each block, at least two blocks per gene, centering within each gene and giving every gene equal mass. The additional 4,752 active H2AK119ub gain centers already underwent selection on the adult mutant comparison. 

The library intervals condition on the measured normal profiles. The chromosome intervals leave out one autosome at a time, keeping the actual libraries. To examine attenuation by reference error I estimated the covariance of D and L from two disjoint normal measurements, one library per age, then exchanged the two P94 indices. I kept the observed covariance with the independent Bap1 panel. This diagnostic assumes that errors in the two normal measurements are independent and uses symmetric cross-covariance. Related normal animals or shared preparation effects could violate that assumption. I require a positive variance for the D-only correction. For the two-predictor correction I require a positive definite matrix and a condition number below 100 after diagonal standardization. Each omission also has to pass. These checks cannot identify or remove systematic errors. 

[Design recorded before the analysis](questions.md#is-the-normal-h3k27me1-developmental-pattern-attenuated-in-bap1-mutants-0231-utc) · [Projections](code/normal_course.py) · [Contrasts](results/normal_course_effects.tsv) · [Normal reliability and conditioning](results/normal_course_diagnostics.tsv) · [Failed projections](results/normal_course_unsupported.tsv) · [Individual libraries](results/normal_course_samples.tsv.gz) · [Locations](results/normal_course_sites.tsv.gz)

## Computational checks and remaining limits

Of 112,595,482 paired spots, 109,177,479 survived trimming and 43,461,290 produced proper autosomal alignments. The four passing MAPQ ≥30 depths are 8.00 and 17.70 million at P12, and 6.52 and 6.62 million at P94. I verified source aliases, all archive checksums and validators, every chunk and subchunk boundary, and the final file hashes. [Last alignment](logs/parmar_step_139.log) · [All files](logs/parmar_step_140.log) · [Source check](logs/normal_source_proof.log) · [Readout driver](logs/normal_marker_stages.log) · [Blocks](logs/normal_blocks.log)

Using the gene count tables, a [separate R calculation](code/normal_verify.R) recovered 180 projections and 18 matched estimates and their library intervals with maximum discrepancy 1.2 × 10⁻¹⁴. The [active-site calculation](code/normal_site_qc.py) returned to the per-sample counts and independently reconstructed all 27 principal and matched estimates and intervals with maximum discrepancy below 7.3 × 10⁻¹⁴. It retained the assigned matching weights. The [published-table audit](normal_source.md) verifies the source worksheet rows and compares both individual and combined samples. Agreement of these calculations cannot establish that Bap1 acted on the normal developmental program or that the two cohorts had equivalent cell composition.

[R check log](logs/verify_normal_gene.log) · [Site checks](results/normal_site_verification.tsv) · [Site count matrix](results/normal_site_counts.tsv.gz) · [Site check log](logs/normal_site_reconstruction.log) · [Plotting log](logs/normal_plot.log)



---

# Study - Polycomb - Position Profiles

<!-- investigations/polycomb/position_profiles.md -->
# How much of the H3K27me3 contrast is a change in local preference?

**The higher-H3K36me2 side of a gene loses about one percentage point of its share of H3K27me3 after Bap1 deletion. This remains true when both sides have equal average shares of H3K27ac and H3K27me1 in each library.** The shift is modest compared with the change in a pooled H3K27me3 ratio. The larger pooled change depends strongly on **which genes contribute the signal**.

The share on one side is the measured chromatin density on that side divided by the sum at both positions in the same library. If the higher side has a falling share, either its amount falls relative to the other side or the other side rises more. No uniform scaling normalization is needed for this comparison. A fixed position or gene weighting then prevents the contribution of a region to the reported average from changing across libraries.

![The two sources of the pooled effect and the change in local shares](figures/redistribution.png)

[Figure PDF](figures/redistribution.pdf) · [Pooled terms](results/redistribution_plot_parts.tsv) · [Individual libraries](results/redistribution_plot_samples.tsv) · [Estimates with fixed weights](results/redistribution_plot_fixed.tsv) · [Code](code/plot_redistribution.py)

## Three ways to average a positional difference

I used two distinct sets of positions. One compares the left and right intervals flanking [4,437 active H2AK119ub gains](timing.md#the-two-sides-of-one-summit). The other compares [internal 25 kb blocks of 1,451 expressed genes](within.md) without requiring gain of H2AK119ub. Higher always denotes the side of the pair with the more positive **adult mutant-minus-control H3K36me2 difference**. Each of 36 assignments uses a different split of these measurements before selection, adjustment and checking. The four adult H3K27me3 controls and four mutants provide the outcome separately from four P12 controls and four P12 mutants.

1. **Pool the signal.** Take the log₂ ratio of the mean H3K27me3 densities on the high and low sides. Both the relative amount from each gene and the local share matter. Panels A and B of the figure separate them using the [symmetric decomposition](within.md#how-a-change-across-genes-affects-a-position-comparison). This distinction is an accounting identity and its two terms do not necessarily correspond to different biological processes.
2. **Fix the gene weights.** Average the 36 assignments in each gene, take its high-side share in each library and use the same gene weights across all libraries. Panels C and D use this definition. Where both sides of a summated interval have zero counts the share is 50%. The earlier [two-position report](within.md#how-a-change-across-genes-affects-a-position-comparison) also uses an alternative assignment for the zero-count cases. Summits have just two flanks at a given scale. Averaging orientations then taking a share gives the same answer as first taking the shares at that summit and then averaging them.
3. **Fix the weights of the actual pairs.** A long gene can have more than two eligible blocks. Different H3K36me2 assignments can select different pairs on that gene. I took the high-side fraction separately for each selected pair and sample **before** averaging assignments and genes. The difference between this and step 2 reflects the influence of the different pairs' signal totals on their contributions within one gene.

Each method addresses a different summary. The pooled log₂ ratio and the difference in percentage points have different units. All effect estimates below are mutant minus control. The library intervals use collection and sex when independently estimable. The chromosome intervals resample whole autosomes with location choices and libraries fixed. Every assignment of a given locus remains on the same chromosome. The repeated assignments do not create additional animals. These estimates follow an extensive exploratory search and are not selection-adjusted.

## What else shifts at the same positions?

In the table below, every chromatin mark is measured at the same positions and with the same fixed genomic weights, using method 2. Each entry is the percentage-point change in the weighted mean share on the higher side, with a 95% library interval. H3K27me1 has four controls and four mutants, H3K27ac five and five. The peak-centered groups overlap one another and the gene comparison. Their denominators count regions with any assignment weight.

| Position | P12 H3K27me3 | Adult H3K27me3 | Adult H3K27me1 | Adult H3K27ac |
|---|---:|---:|---:|---:|
| Flanks at 1–2 kb, 3,330 summits | −0.63 [−2.00, +0.75] | −1.91 [−2.96, −0.86] | −0.06 [−0.50, +0.38] | +0.12 [−0.07, +0.31] |
| 3–10 kb, 3,068 summits | −1.41 [−2.21, −0.61] | −2.34 [−3.78, −0.91] | −0.63 [−0.83, −0.43] | +0.33 [+0.09, +0.58] |
| 11–50 kb, 2,418 summits | −2.26 [−3.53, −0.98] | −2.80 [−4.15, −1.45] | −1.07 [−1.35, −0.79] | +0.46 [+0.23, +0.68] |
| Gene interiors, 1,451 genes | −0.59 [−0.83, −0.35] | −1.23 [−1.74, −0.73] | −0.59 [−0.82, −0.35] | +1.63 [+1.31, +1.95] |

The 95% chromosome intervals for the three acetylation flank differences include zero. Within gene interiors this interval is [+1.33, +1.96]. Different mappability, antibody recovery and normalization hinder comparisons across marks. These are relative spatial effects within an assay. They cannot be added to yield a common H3K27 residue balance. The contrast in the share of [host-strand intronic RNA](within_rna.md) was much smaller in the eligible intronic subset.

[Observed high- and low-side fractions, contrasts and robustness](results/position_marks_initial_effects.tsv) · [Libraries](results/position_marks_initial_samples.tsv.gz) · [Age contrasts](results/position_marks_initial_age.tsv) · [Implementation](code/position_marks.py)

## Does acetylation account for the H3K27me3 shift?

I applied method 3 to all 52,236 assignments of position pairs, 36 for each of 1,451 genes. This preserves the same biological observations. Compared with controls, the H3K27me3 fraction on the higher side falls by 1.05 points in adults and 0.56 points at P12. With this definition the corresponding H3K27me1 and H3K27ac changes in adult tissue are −0.53 [−0.75, −0.31] and +1.43 [+1.10, +1.76] points.

The manuscript discusses residual acetylation as a possible barrier to trimethylation. I tested whether the mean position preferences in the other two H3K27 assays suffice to explain the high-versus-low contrast. Within each original H3K36me2 assignment, I added constraints to the [position and sequence balance](within.md#region-assignment-and-checks). The two sides must have equal average raw densities, log densities and **shares of the paired density** of the indicated assay in **each actual library**. In particular, every matched library has a weighted mean share of exactly 50%, within 10⁻⁷ points. All 288 adjustments retained support. The ordering of H3K36me2 still recurs in the separate H3K36me2 verification samples, at reduced magnitude.

| Additional constraints | Verification H3K36me2 difference | Effective genes after averaging | Adult H3K27me3 share change [library interval] | Change versus original [library interval] |
|---|---:|---:|---:|---:|
| None | +0.108 | 1,368 | −1.05 [−1.53, −0.57] | Reference |
| H3K27ac | +0.091 | 1,240 | −1.00 [−1.60, −0.39] | +0.05 [−0.31, +0.41] |
| H3K27me1 | +0.099 | 1,317 | −1.19 [−1.70, −0.68] | −0.14 [−0.19, −0.09] |
| Both | +0.081 | 1,191 | −1.09 [−1.69, −0.48] | −0.04 [−0.32, +0.24] |

The last column tests the change of the estimate within the same libraries. The verification marker uses log₂(1 + normalized signal), and the two H3K27me3 columns give percentage points. After the joint adjustment, the adult H3K27me3 chromosome interval is [−1.47, −0.67]. The adult-minus-P12 difference is −0.63 [−1.23, −0.04] by library. Keeping only 51,412 pairs with measurable H3K27me3 in every library at both ages leaves 1,439 genes and gives an adult estimate of −1.04 [−1.61, −0.48]. Filtering after matching can disturb the balance. The complete measurement table retains all pairs.

I also split the H3K27me3 libraries and matched the control profiles from one half at each age on top of the two other H3K27 marks, then measured the other halves. This gives adult estimates of −0.83 [−2.08, +0.41] and −1.31 [−3.80, +1.18]. Here each comparison has only two controls and two mutants. Thus average spatial differences in H3K27ac alone seem inadequate to explain the relative H3K27me3 effect. The result cannot exclude effects within an individual region or nucleus. It could also reflect differences in transcription, nucleosome recovery or histone turnover that affect the three marks differently. Adjusting for other mutant responses does not establish which mark acts first.

[Pair-specific weights](results/pair_shares_initial_positions.tsv.gz) · [Assignment diagnostics](results/pair_shares_initial_support.tsv.gz) · [Every forced share](results/pair_shares_initial_constraints.tsv.gz) · [Results and alternatives](results/pair_shares_initial_effects.tsv) · [Library values](results/pair_shares_initial_library.tsv.gz) · [Code](code/pair_shares.py)

## How much variation remains across genes?

Under the original position and sequence balance, I averaged the actual pairs within each gene before estimating directions at that gene. Of 1,451 genes, 806 show a lower H3K27me3 share on the high side in mutants, 644 show a higher share and one has the same value. In **322** the lower share occurs in each of the three adult collections, in **194** the higher share does. The remaining 935 have mixed directions or a tie across collections. Two of the three adult H3K27me3 collections have only one control and mutant. The estimates contain substantial sampling variation.

H3K27me1 has a lower share in 801/1,451 and a higher share in 650/1,451. H3K27ac has a higher share in 889/1,451 and a lower share in 562/1,451. **Only 225/1,451 (15.5%) have all three average directions** in their own signals. The weighted frequency is 15.8% [13.9%, 17.7%] by chromosome. The largest single group is the 327/1,451 with smaller H3K27me3 share and larger shares of both H3K27ac and H3K27me1. The 322 genes with the same H3K27me3 direction in all collections and the 225 with all three mark directions are distinct criteria. This heterogeneity limits prediction of an individual gene.

[Per-gene estimates and collection splits](results/pair_shares_initial_genes.tsv.gz) · [All directions, counts and intervals](results/pair_shares_initial_frequencies.tsv) · [Execution](logs/pair_fraction_initial.log)

## Numerical validation

A [separate R implementation](code/pair_verify.R) read the H3K36 tables and original raw count tables. It reconstructed all 52,236 choices of higher and lower positions from the recorded selection-library numbers, checked the disjoint verification groups for both H3K36 marks and repeated the H3K27 share calculations using counts divided by the retained base pairs. The independent mean H3K36me2 and H3K36me3 differences were +0.10815 and −0.02179. It applied the fixed weights from the original analysis, checked the imposed 50% constraints, and obtained agreement within 2.3 × 10⁻¹³ for all 20 reported unfiltered share estimates and their library intervals. This test checked selection, calculation and estimation. It neither re-estimated the weights nor supplied new biological samples.

[Verification results](results/pair_verify_initial_out.tsv) · [All 36 assignments](results/pair_verify_initial_held.tsv) · [Execution](logs/pair_verify_initial.log)


## Does the direction hold when positions are chosen by rank?

**The size and apparent age dependence of the contrast are sensitive to how we choose the position.** In each H3K36me2 library, I compared the usual log₂(1 + normalized signal), the logarithm without an offset and the percentile of the signal. Percentiles compare all eligible internal blocks in that library before computing the genotype difference. The ordinary logarithm is insensitive to a uniform positive multiplier for that library in this within-gene comparison. The percentile is insensitive to any increasing transformation of the measured block averages. Neither change affects the H3K27me3 outcome or its library preparation.

All three methods were applied to a common set of 1,449 genes. One gene had a nonpositive H3K36me2 block in at least one library and could not be scored on the log scale without an offset. Four of the 36 assignments tied on both eligible positions of another gene after ranking. I excluded that gene after establishing its rank in the positive population. I repeated the original position and sequence fit, including the corresponding held control H3K36me2 level, within each method and assignment. Both the original and alternative comparisons use a fraction at each actual pair before averaging.

| H3K36me2 measure for choosing positions | Same pair as usual, average of 1,449 | P12 H3K27me3 share difference (pp) | Adult difference [95% library interval] | Adult minus P12 [library interval] |
|---|---:|---:|---:|---:|
| Log₂(1 + signal) | 1,449 | −0.57 | −1.05 [−1.51, −0.60] | −0.48 [−0.93, −0.03] |
| Log₂(signal) | 1,114 | −0.57 | −0.92 [−1.23, −0.61] | −0.35 [−0.67, −0.04] |
| Percentile | 964 | −0.45 | −0.31 [−0.59, −0.03] | +0.14 [−0.15, +0.42] |

The verification libraries confirmed the higher side's ordering in 72.7%, 70.6% and 72.5% of the total weighted comparisons, respectively, on each definition's own scale. Under the percentile assignment the adult share difference has a chromosome interval of [−0.68, +0.04]. The direct change of the adult estimate when using percentiles is +0.74 points [+0.55, +0.92] across libraries and [+0.44, +1.03] across chromosomes. The adult-minus-P12 contrast shifts by +0.61 points [+0.38, +0.84] across libraries. With the ordinary logarithm the adult estimate shifts only +0.13 points [−0.18, +0.44].

I also scored the higher side as one when its H3K27me3 density exceeded the lower side's, one half when tied and zero when lower. This reduces the influence of extreme imbalances at individual positions. In adults the mutant-minus-control probability differences were −1.18, −0.83 and +0.27 points, respectively. The latter has a library interval of [−0.26, +0.80]. There is little evidence for a systematic change of this ordering with age under any of the three methods. The strong adult shift in the pooled ratio and the smaller mean fraction change at these selected positions cannot be assumed to reflect a widespread switching of the more enriched position in each gene.

[Exact positions](results/position_scales_pairs.tsv.gz) · [Selected and verification differences](results/position_scales_support.tsv) · [Tied assignment diagnostics](results/position_scales_ties.tsv) · [Age, scale and measurement effects](results/position_scales_estimates.tsv) · [Individual samples](results/position_scales_samples.tsv.gz) · [Implementation](code/position_scales.py) · [Run](logs/position_scales_final.log)

