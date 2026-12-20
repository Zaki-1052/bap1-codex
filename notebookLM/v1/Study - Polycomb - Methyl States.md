# Study - Polycomb - Methyl States

<!-- investigations/polycomb/methyl_states.md -->
# H3K27me1 change predicts H3K27me3 change in many long genes

**Across 1,471 expressed coding genes at least 100 kb long, the H3K27me1 change predicts about 35% of variation in the H3K27me3 change on chromosomes left out of the fit.** Across all co-measured coding regions, that number is about 4%. The weak overall association in the Fig. 3G discussion is reproducible. The broader statement that changes in one mark cannot predict the other at individual loci deserves qualification.

In particular, the quarter of expressed long genes with the lowest H3K27me1 changes contains 211/322 (66%) of the H3K27me3 increases supported at FDR <0.05. Individual genes remain difficult to classify. Greater precision in longer regions accounts for some of the difference from shorter genes. Within genes, some of the same association occurs between individual 25 kb regions, with much less predictive power.

This concerns adult bulk cerebellar chromatin from the Math1-Cre Bap1 conditional mutants and controls. H3K27me1, H3K27me3 and RNA measure different molecular populations. The signals could reflect concurrent changes in gene activity, chromatin context or cellular composition. They cannot identify conversion of H3K27me1 into H3K27me3.

![Prediction, gene length and differential calls](figures/methyl_genes.png)

[Figure PDF](figures/methyl_genes.pdf) · [Plots and numeric checks](code/plot_methyl.py) · [Observed values](results/coding_methyl_forms.tsv.gz) · [Decile means](results/methyl_plot_deciles.tsv) · [Quarter sizes and counts](results/methyl_plot_quarters.tsv) · [Prediction intervals](results/methyl_plot_prediction.tsv)

[Figure S5 interval definition](manuscript.md) · [Collections, normalization and reliability](me1_design.md) · [Distribution within other peaks](marker_context.md) · [RNA and chromatin at H2AK119ub sites](genes.md) · [H3K27me1 at active summits](substrate.md) · [H3K36me3 and predictive information](k36_states.md) · [Historical predictions and analysis sequence](questions.md)

## What was compared?

The source manuscript describes weak inverse association of the two log₂ mutant/control effects in Fig. 3G. I did not find the exact table behind Fig. 3G. Fig. S5 uses merged RefSeq intervals including noncoding regions. I therefore evaluated both this historical region set and a separate set defined by protein-coding genes from GENCODE vM25. Neither requires a differential call.

For the GENCODE analysis I removed gaps, the Cre and merged artifact masks, and bases assigned to more than one coding gene on either strand. Of 20,741 autosomal protein-coding records, 17,936 retain at least half the annotated span and at least 1 kb. This includes introns. Gene lengths refer to the original spans. I classified a gene as expressed if it had a unique matched protein-coding vM10 Ensembl ID and strand with at least 80% overlap in both directions, usable adjusted RNA estimates at both ages and their interaction, and an RNA base mean of at least 100 over all 24 libraries. This definition uses both genotypes for availability. I also checked all long genes and a threshold on young controls alone.

The main comparison uses proper autosomal read pairs with minimum mate MAPQ ≥30, assigning the lower of the two central bases for even-length fragments. For each mark, the edgeR robust quasi-likelihood model retains genes with ≥15 counts altogether. It uses collection, sex where independently estimable and genotype, with the log passing autosomal depth as offset. There are four controls and four mutants for each mark. The H3K27me1 samples are from P63 and P78. The H3K27me3 samples are from P50, P61 and P68. These differences cannot be interpreted as following methylation states through time in the same cells. The significance calculations include all eligible units of the corresponding analysis in their Benjamini–Hochberg denominator.

I predicted the continuous H3K27me3 log₂ effect from the H3K27me1 log₂ effect with an intercept and a slope. For each autosome I estimated the line from the other 18 and scored its predictions on the withheld genes. The table gives one minus the ratio of total squared prediction error to that of the corresponding training means (Q²). The intervals for correlations use a delete-one-autosome jackknife. Measurements on the same biological samples and the initial exploration of gene sets limit out-of-sample interpretation.

| Population | Measured / eligible | Pearson r [interval] | Spearman ρ | Q² | Opposite signs |
|---|---:|---:|---:|---:|---:|
| Historical autosomal spans | 18,141/19,633 | −0.220 [−0.272, −0.168] | −0.149 | 0.047 | 9,490/18,141 |
| Disjoint coding spans | 17,332/17,936 | −0.194 [−0.256, −0.132] | −0.121 | 0.036 | 8,924/17,332 |
| Expressed | 7,470/7,588 | −0.262 [−0.315, −0.210] | −0.162 | 0.067 | 3,468/7,470 |
| Expressed, <100 kb | 5,999/6,117 | −0.185 [−0.230, −0.139] | −0.110 | 0.033 | 2,560/5,999 |
| Expressed, ≥100 kb | 1,471/1,471 | −0.596 [−0.653, −0.538] | −0.495 | 0.353 | 908/1,471 |

Negative correlation here describes a shift across genes. The two marks still move in the same direction for more than half the expressed genes considered together. The observed difference between the long and short correlations is −0.411 [−0.469, −0.348] in a paired resampling of chromosomes. In the long group Q² ranges from 0.342 to 0.359 across TMM, one fragment per endpoint pair, mononucleosome-length fragments, all proper pairs and alternative designs. The 100 kb cutoff follows the laboratory's earlier long-transcript comparisons. I investigated length after noticing how often the historical H3K27me1 analysis excluded long genes. It should be treated as an exploratory subgroup.

[Disjoint-gene construction](code/coding_units.py) · [Annotation and paired RNA](results/coding_genes.tsv.gz) · [Actual pieces](results/coding_segments.tsv.gz) · [Count model](code/coding_models.R) · [Effect estimates](results/coding_methyl_forms.tsv.gz) · [Gene-set comparisons](results/coding_methyl_associations.tsv) · [Held folds](results/coding_methyl_omissions.tsv.gz) · [Analysis](code/coding_joint.py)

## What happens to individual genes?

In the 1,471 expressed long genes the average H3K27me3 change is +0.304 log₂, with median +0.255. An estimated 1,136 increase and 335 decrease. The model supports 322 increases and 139 decreases at FDR <0.05. H3K27me1 has 706 positive and 765 negative estimates, with 384 increases and 422 decreases supported. The density normalization matters for magnitudes and signs. The following comparison uses unmodified detection thresholds, then separately asks about direction and magnitude regardless of the significance call.

| Adult H3K27me3 outcome | Lowest H3K27me1 quarter (≤−0.231) | Highest H3K27me1 quarter (≥+0.186) | Relative frequency [chromosome interval] |
|---|---:|---:|---:|
| Positive estimate | 352/368 (95.7%) | 229/368 (62.2%) | 1.54 [1.42, 1.66] |
| Estimate above +0.5 log₂ | 220/368 (59.8%) | 23/368 (6.3%) | 9.57 [6.51, 14.76] |
| Estimate below −0.5 log₂ | 2/368 (0.5%) | 43/368 (11.7%) | 0.05 [0, 0.11] |
| Increase at FDR <0.05 | 211/368 (57.3%) | 12/368 (3.3%) | 17.58 [10.88, 38.60] |
| Decrease at FDR <0.05 | 4/368 (1.1%) | 53/368 (14.4%) | 0.08 [0.02, 0.14] |

Mean H3K27me3 estimates in the low and high quarters are +0.812 and +0.013. Thus the higher H3K27me1 quarter has a much lower chance of a large increase. A negative H3K27me3 estimate is still a minority outcome in this quarter. Of the 368, 303 meet neither significance criterion. In the opposite quarter, 153 meet neither. These comparisons use fixed observed quantiles and 10,000 chromosome resamples. The fold-change cutoff is applied to estimates and does not establish that the true change exceeds 0.5 log₂.

The distinction matters particularly when including short genes. Across all 17,332 co-measured loci, the two extreme quarters differ in the frequency of supported increases by a factor of 10.09 [8.31, 12.48] (1,100/4,333 versus 109/4,333). The difference in estimates above +0.5 is far smaller at 1.49 [1.32, 1.69] (1,698/4,333 versus 1,136/4,333). These sets differ in power as well as effect size.

[H3K27me3 distribution](results/coding_adult_subsets.tsv) · [H3K27me1 distribution](results/coding_me1_subsets.tsv) · [All counts and cutoffs](results/coding_methyl_rates.tsv)

## Is the length result explained by read depth?

Long genes accumulate many more fragments. The median per-gene count averaged across eight libraries is 1,858 for H3K27me1 and 178 for H3K27me3. Among the 5,999 shorter genes meeting count requirements it is 363 and 11.5. The correlation of separate H3K27me3 effects estimated from the two library halves is 0.852 versus 0.246, using mean log counts with a half-fragment offset. The corresponding H3K27me1 correlations are 0.880 and 0.738.

I split H3K27me1 by collection, A at P63 and B at P78. H3K27me3 split A is P68 and P50, and B contains the two P61 preparations in each genotype. Correlating one half of H3K27me1 with the opposite half of H3K27me3 gives −0.529 and −0.582 in the long genes. Dividing the mean of these two *covariances* by the geometric mean of the two within-mark cross-half covariances estimates an underlying correlation **if** the half-specific errors are independent deviations from a common signal. This estimate is −0.653 versus −0.290, difference −0.363 [−0.436, −0.286]. Differences between collections, ages and preparations could violate the assumptions.

Two additional tests limit a biological interpretation of gene length.

* I thinned each library independently within each long gene, sampling each counted fragment with probability 25,000 divided by the retained length. The overall correlation fell from −0.597 in the original mean log-count analysis to −0.530 over 150 thinnings. In 1,301 genuinely shorter genes retaining 18.75–31.25 kb, the observed correlation was −0.180. Thinning retains the long gene's signal density and mixes positions across its entire extent. The median H3K27me3 count after thinning averaged 20.3, twice the 10 in the short group.
* I balanced **initial control counts in both marks** in one half of each assay and compared changes in the unused half. This uses all 6,117 expressed shorter genes and 1,471 longer ones, irrespective of detection cutoffs. Balancing in A gives correlations −0.549 versus −0.511 in B, a difference of −0.038 [−0.149, +0.086]. Balancing in B gives −0.359 versus −0.211 in A, a difference of −0.148 [−0.258, −0.016]. Mean retained lengths shift from 258 and 32 kb to 122 and 75 kb, or 133 and 70 kb. The weighted groups have different compositions from the full cohorts. The effective numbers of genes are 478 versus 626 and 582 versus 787.

Precision matters. Other differences that contribute to control counts, including initial chromatin state, can also explain the attenuation. Length itself has not been established as the determinant.

[Split and noise comparisons](results/me1_size_overview.tsv) · [Random thinning](results/me1_size_thinning.tsv) · [Matched contrasts](results/me1_size_matches.tsv) · [Support](results/me1_size_support.tsv) · [Weights](results/me1_size_weights.tsv.gz) · [Implementation](code/me1_size.py)


## Does the signal vary within one gene?

The first check compares a pair of observed regions on the same transcription unit. I divided each long gene into consecutive, non-overlapping 25 kb blocks in transcript direction. I discarded the incomplete remainder and any full block retaining less than 20 kb of unambiguous, unmasked coding-gene span in the original segmentation. This resolves gene overlaps and artifact masks. Bases hidden in the lab's alignment reference are tracked separately. I repeated the analysis after also setting aside the first and last complete blocks. Of 14,815 full blocks on expressed long genes, 14,369 meet the length requirement and 11,527 are internal by this definition. There are 1,451 genes with at least two such internal blocks. The assay-specific medians for H3K27me3 among these blocks range from 11 to 28 fragment midpoints per library.

For each gene I chose the largest and smallest H3K27me1 changes in the P63 collection and asked about the **unused P78 collection**, then reversed the assignments. This uses mean genotype differences in log₂ count with a half-fragment offset. In 1,152/1,451 genes selected at P63, the higher block still had a larger H3K27me1 change at P78. In the reverse comparison the count was 1,157/1,451. The two checks share the same genes and libraries.

For each library individually, I calculated the log₂ ratio of average density in the upper versus lower blocks, giving each gene equal weight. I compared genotypes using the known collection and sex strata. For the P63 selection the P78 contrast is +0.392 [0.355, 0.429] log₂. For the P78 selection the P63 contrast is +0.332 [−0.146, 0.810]. There are only two samples of each genotype per validation collection. The P63 comparison has only one residual degree of freedom after adjusting for sex.

For the other marks, I averaged the two sets of assignment weights and used each outcome library once. The contrast is again the difference between mutant and control in the log₂ ratio of average densities at the higher versus lower H3K27me1 change blocks. The chromosome intervals are conditional on these selected positions and weights. The collection and sex model uses Student t intervals. The cross-age comparison is a difference of effects with variances added across ages and Welch–Satterthwaite degrees of freedom.

| Outcome | Difference [library interval] | Chromosome interval |
|---|---:|---:|
| P12 H3K27me3 | −0.087 [−0.120, −0.053] | [−0.136, −0.039] |
| Adult H3K27me3 | −0.102 [−0.127, −0.077] | [−0.148, −0.052] |
| Adult minus P12 | −0.015 [−0.050, +0.020] | [−0.062, +0.037] |

The same signal occurs at both ages. The adult contrast remains −0.095 [−0.124, −0.065] after balancing the two possible orientations (higher block nearer to the transcription start or farther away), sequence, genomic visibility and position. With the first and last blocks allowed the unadjusted contrast is −0.096 [−0.119, −0.073] in 1,470 genes.

The size of the age interaction depends on the summary. If I take the mean of log₂ densities after adding 0.025 fragments per kb per million to each density, high-signal regions have less influence. This gives −0.080 [−0.113, −0.046] at P12, −0.142 [−0.149, −0.134] in adults and a difference of −0.062 [−0.095, −0.029]. Some typical regions may have a stronger adult association. The total signal ratio offers less evidence for this. The P12 measurement predates the H3K27me1 collections used to select the regions.

[Window counts and eligibility](results/me1_blocks_support.tsv) · [Positions and masks](results/me1_blocks_positions.tsv.gz) · [Source pieces](results/me1_blocks_parts.tsv.gz) · [Counts and direct checks](code/me1_blocks.py) · [Observed read depths](results/me1_within_initial_depth.tsv) · [Pair counts and directions](results/me1_within_initial_support.tsv) · [Contrasts](results/me1_within_initial_effects.tsv) · [Libraries](results/me1_within_initial_samples.tsv.gz) · [Assignment and inference](code/me1_within.py)

## How much do gene expression and the other marks explain?

The first comparison above used edgeR estimates. To include disjoint halves, markers with low reads and the within-gene windows I repeated the prediction using the mean log₂ read-density difference with a half-fragment offset. The corresponding H3K36me2 measurements are the differences in mean log₂(1 + normalized plotting signal) among six samples per genotype. The H3K36me2 predictor is recomputed on exactly the retained bases in these genes. The independent shared-grid calculation agrees within 10⁻⁶ in all 14,424 coding genes retained in full, across 12 tracks. [H3K36me2 label evidence](../cohorts/README.md) supports keeping the fourth mutant for this comparison.

The first model with several features includes GC and CpG density, laboratory reference masking, retained and total size, fraction retained, control RNA at both ages, young and adult RNA responses, P12 H3K27me3 control and response, and adult H3K27ac control and response. It includes control H3K27me1 and H3K36me2. It excludes adult H3K27me3 and all measurements of H3K36me3. This initial version precedes the complete H2AK119ub and normal H3K27me1 counts.

For RNA as the outcome, I used the independently estimated adult nuclear RNA log₂ fold change from the [joint Salmon analysis](../rna/REPORT.md). I removed all adult RNA features and added adult H3K27me3 control and response. For the within-gene H3K27me3 predictions, I removed the gene-constant predictors (including whole-gene RNA), added position in the gene and centered all measurements within the same gene. Weights sum to one per gene before normalization. These are predictions of which segments tend to differ from the gene average. The model cannot use that average to predict the amount in a new gene.

| Predictors included | Adult H3K27me3 across genes | Adult nuclear RNA across genes | H3K27me3 within gene interiors |
|---|---:|---:|---:|
| H3K27me1 response alone | 0.355 | 0.357 | 0.037 |
| H3K36me2 response alone | −0.001 | 0.037 | 0.003 |
| Both responses | 0.385 | 0.364 | 0.044 |
| Other measurements listed above | 0.580 | 0.647 | 0.117 |
| Other measurements + H3K27me1 response | 0.616 | 0.655 | 0.129 |
| Other measurements + H3K36me2 response | 0.592 | 0.671 | 0.121 |
| Other measurements + both responses | 0.632 | 0.675 | 0.136 |

Values are Q² on held-out autosomes. The first two columns have 1,471 genes and the third has 11,509 internal blocks from 1,451 genes. For the full-gene comparison of H3K27me3, H3K27me1 alone also gives 0.351 in all 2,260 eligible long genes and 0.357 in the 1,481 long genes with a matched RNA estimate and a young-control expression threshold alone. The latter threshold is a mean of log₂(normalized count + 0.5) at least log₂(100.5).

The H3K36me2 result is useful for interpreting the [intragenic summit contrast](genes.md). Its average change alone gives essentially no prediction of H3K27me3 in these long expressed genes. However, it adds 0.030 [0.010, 0.048] alongside the H3K27me1 response alone, improving predictions on 14 of 19 autosomes. It also adds 0.015 [0.003, 0.027] on top of the other measurements including the H3K27me1 response. In the model with these controls the H3K36me2 response coefficient for H3K27me3 is −0.680 [−0.962, −0.397], and its coefficient for RNA in the corresponding model is −0.514 [−0.687, −0.341]. In contrast, the H3K27me1 response coefficients are −0.439 [−0.504, −0.373] for H3K27me3 and +0.103 [+0.048, +0.159] for RNA. Units are log₂ response per unit of the corresponding predictor. Mark-specific scales and measurement error limit a direct comparison of coefficient sizes.

In the H3K27me3 model the H3K27me1 response adds 0.040 [0.031, 0.048] after the other predictors including the H3K36me2 response. In the RNA model the corresponding increment is only 0.004 [−0.0002, 0.0086]. Thus the substantial correlation between H3K27me1 and nuclear RNA (r = 0.597 using fitted changes) carries little additional information for RNA once the other measurements are known. This does not exclude a role for H3K27me1 in ongoing transcription.

Intervals for changes in predictive Q² resample chromosome-specific prediction errors 5,000 times, holding the fitted cross-validation predictions fixed. Coefficient intervals use a delete-one-autosome jackknife. They capture regional variability conditional on fitted measurements and this model. Several assays share tissue ages and preparation dates and may share animals. The predictive comparisons do not establish biological replication of the full model. Conditioning on another feature altered in the mutant can remove a pathway of interest or induce a relationship between otherwise unrelated variables.

[Initial sequence and H3K36me2 measurements](results/me1_predictor_basis.tsv.gz) · [Computation and checks](code/me1_predictors.py) · [Gene measurements](results/me1_gene_initial_features.tsv.gz) · [Prediction models](code/me1_prediction.py) · [Performance](results/me1_prediction_initial_summary.tsv) · [Nested comparisons](results/me1_prediction_initial_comparisons.tsv) · [Coefficients](results/me1_prediction_initial_coefficients.tsv) · [Predictions](results/me1_prediction_initial_predictions.tsv.gz)

## Independent numerical checks

A separate [R implementation](code/me1_verify.R) recovered the two extreme 25 kb selections directly from the sample counts for all 1,451 genes, as well as all the threshold counts above. Starting from the per-gene and per-block predictors, the R model used ordinary weighted least squares in the original units, with each chromosome withheld in turn. It reproduced the 21 principal prediction comparisons above to within 10⁻¹² for every Q², slope and held prediction checked. A separate reconstruction of the omitted-collection and H3K27me3 contrasts from the raw counts reproduced the Python estimates and library intervals to within 10⁻¹². These are implementation checks using the same inputs.

[Prediction discrepancies](results/me1_validation_initial_scores.tsv) · [Region contrasts](results/me1_validation_initial_regions.tsv) · [R log](logs/me1_fit_recheck.log) · [First verification attempt](logs/me1_fit_verify.log)

## Biological interpretation

The three K27 methylation states can redistribute for several reasons. In mouse ESCs, [Ferrari et al. (2014), Figs. 5–6](https://doi.org/10.1016/j.molcel.2013.10.030) associated high intragenic H3K27me1 with active genes. Their Setd2 knockdown experiment combined loss of H3K36me3 with reduced H3K27me1 and increased H3K27me2 at selected transcribed regions. This makes a change in transcription-associated K36 trimethylation a plausible contributor to H3K27me1 differences. It does not directly test K36 dimethylation. The [specificity concerns](specificity.md) here limit that inference from the neuronal H3K36me3 tracks.

In a distinct mouse ESC perturbation, [Chen et al. (2022), Fig. 1 and Results](https://doi.org/10.1101/gr.276383.121) found that removing Nsd1 depleted H3K36me2 preferentially in intergenic chromatin, where broad H3K27me3 signal increased. They also measured lower bulk H3K27me1. Their intervention changes a writer with major effects outside active genes. Interpreting a smaller measured K36me2 response at an intragenic site as the same intervention would require additional evidence.

[Højfeldt et al. (2018), Figs. 2–3](https://doi.org/10.1038/s41594-018-0036-6) studied formation of K27 methylation patterns from depleted states in mouse ESCs. The authors observed transient H3K27me1 in regions that preferentially accumulated higher methylation states, with the usual H3K27me1-rich regions recovering more slowly. Hence a high *standing* H3K27me1 signal need not mean rapid local conversion to H3K27me3. The normal reference and the adult control measurements address standing levels. None measures methyl-group transfer in an individual cell.

