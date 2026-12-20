# Study - Contacts - Cg Response

<!-- investigations/contacts/cg_response.md -->
# Similar gains in 5mCG + 5hmCG can look very different in 5mCG alone

In adult cerebellum, the change in H2AK119ub tracks **the sum of classified CpG modifications**. The change in compartment score tracks **the share of that sum classified as 5hmC**. The distinction matters when H2AK119ub and the A-compartment score both increase. We see little average change in 5mCG there, yet the classified sum rises. Much of the extra signal is 5hmCG. The compartment association overlaps substantially with local and nearby changes in nuclear RNA. Both broad relationships persist after excluding the 2 kb around called ATAC peaks.

**Measurement scope.** The two evoC tracks provide 5mCG and 5hmCG fractions. I call their sum the *classified sum* and their ratio 5hmCG / (5mCG + 5hmCG) the *5hmC share*. The pipeline has a separate tally for modified calls whose type it could not resolve. The sum omits those calls. It estimates aggregate modification and can differ from the assay's full modified count. Tables and code use `total` for this sum. The WGBS pilot independently measures combined protection and cannot resolve the two species.

![CG response by chromosome compartment and H2AK119ub](figures/cg_axes.png)

[Vector PDF](figures/cg_axes.pdf) · [Editable SVG](figures/cg_axes.svg) · [All 25 groups](results/axis25_grid.tsv) · [Data by bin](results/axis25_minimal.tsv.gz) · [Data by sample](results/axis_grid_samples.tsv) · [Plot code](code/plot_axes.py)

## Why this helps interpret the genotype response

Across 87,797 autosomal 25 kb bins, the change in mean H2AK119ub signal rank correlates with the change in the classified sum (Spearman ρ = 0.420) and weakly with the change in the 5hmC share of that sum (−0.054). The PC1 change shows the complementary pattern, ρ = 0.085 with the classified sum and 0.437 with share. The two chromatin changes have ρ = 0.069 with each other. A/B movement here means a continuous PC1 difference. A bin can move toward A without crossing zero.

The table gives the estimated changes in percentage points of measured CpGs in the four corners of the heatmaps. Intervals summarize uncertainty among adult evoC libraries using the model described below.

| H2AK119ub change | PC1 change | Bins | 5mCG + 5hmCG | 5hmCG | 5mCG |
|---|---|---:|---:|---:|---:|
| Top fifth | Toward B, lowest fifth | 4,285 | +1.17 [1.06, 1.27] | −1.59 [−1.89, −1.29] | +2.75 [2.55, 2.96] |
| Top fifth | Toward A, highest fifth | 5,153 | +0.92 [0.67, 1.18] | +0.82 [0.64, 1.01] | +0.10 [−0.06, 0.26] |
| Bottom fifth | Toward B, lowest fifth | 3,689 | −0.80 [−1.00, −0.60] | −0.80 [−1.01, −0.59] | +0.00 [−0.13, 0.13] |
| Bottom fifth | Toward A, highest fifth | 2,744 | −0.83 [−1.03, −0.62] | +0.37 [0.17, 0.57] | −1.19 [−1.28, −1.11] |

The upper-left group has the familiar 5mCG gain and 5hmCG loss. In the upper-right group, 4,078 of 5,153 bins (79.1%) have positive estimated changes in the classified sum and 4,057 (78.7%) have positive 5hmCG changes. But only 2,754 (53.4%) have a positive 5mCG estimate, compared with 3,735 of 4,285 (87.2%) in the upper-left. Small estimates include measurement noise. Using a one-point cutoff, 1,009 of 5,153 upper-right bins gain over one point of 5mCG and 799 lose over one point, compared with 2,833 gains and 95 losses in the upper-left. [All directions, magnitudes and denominators](results/axis25_grid.tsv) · [Library estimates](results/axis_grid_models.tsv)

The lab had already asked related questions. Adult Biomodal [Section 90](source/90_pc1_regression_coefficients.tsv) found opposing gene-body gradients in 5mCG and 5hmCG against **control** PC1. [Section 91](source/91_shift_methylation_summary.tsv) found mean 5hmCG gains and 5mCG losses among 427 genes with a large significant positive PC1 change, versus the converse among 202 with a negative change. Those labels do not require crossing zero. Only 112/427 and 45/202 show the indicated sign switches. The remaining “stable” group numbered 15,465, including 199 A-to-B and 74 B-to-A changes of sign. [Reconstruction of the historical categories](../../reviews/audit_methylation/results/compartment_shift_sign_crosswalk.tsv). The present calculation uses continuous **mutant minus control** PC1 at the same fixed coordinates as H2AK119ub and the cytosine measurements. It includes intergenic bins and does not select differential sites. [Prior tables and script hashes](results/prior_files.tsv)

## What changes when the starting regions are comparable?

The raw groups differ in many ways. Within the top fifth of relative H2AK119ub change, mean control PC1 is +0.68 in the group moving toward B and −0.43 in the group moving toward A. Initial chromatin could generate much of the apparent separation.

I repeated the extreme-group comparisons while balancing the distributions of starting chromatin, sequence and the other genotype contrast. For example, when comparing PC1 movement toward A versus B within the top fifth of relative H2AK119ub change, I balanced the measured H2AK119ub difference as well as its control level. The table shows mean **differences between genotype effects**, with high minus low throughout. These comparisons use different weighted populations.

| Comparison | Effective high / low bins | 5mCG + 5hmCG | 5hmCG | 5mCG |
|---|---:|---:|---:|---:|
| Higher vs lower H2AK119ub shift at low ΔPC1 | 921 / 1,051 | +1.39 | −0.03 | +1.42 |
| Higher vs lower H2AK119ub shift at high ΔPC1 | 823 / 830 | +1.33 | +0.60 | +0.72 |
| Toward A vs B at low ΔH2AK119ub | 1,878 / 2,209 | −0.07 | +0.60 | −0.66 |
| Toward A vs B at high ΔH2AK119ub | 2,079 / 2,243 | +0.07 | +1.07 | −1.00 |

The last row helps explain why an apparently weak 5mCG response merits attention. With similar changes in H2AK119ub, bins moving toward A gain 0.74 points in the classified sum and those moving toward B gain 0.67. But the respective 5hmCG estimates are +0.18 and −0.90. The difference in the classified sum has a 95% library interval of −0.01 to +0.15 and a chromosome bootstrap range of −0.17 to +0.27. The 5hmCG difference has intervals of +1.02 to +1.13 and +0.91 to +1.27. This limits the plausible scale of a difference in the classified sum. Exact equality has not been established.

Further balancing *changes* in H3K27ac, ATAC, H3K27me3, H3K36me2, H3K36me3 and Ring1B reduces the 5hmCG contrast to +0.79 and raises the contrast in the classified sum to +0.21. Conversely, the H2AK119ub contrast for the classified sum remains +1.00 in the low-ΔPC1 population and +0.92 in the high-ΔPC1 population. This more restrictive comparison loses support and conditions on possible intermediates. Either chromatin measure can covary with several processes. A strict division of biological roles is unwarranted.

[Weighted effects and both sources of uncertainty](results/balance_effects.tsv) · [Support](results/balance_support.tsv) · [Per-library contrasts](results/balance_samples.tsv) · [Every split](results/balance_splits.tsv.gz) · [Balance diagnostics](results/balance_checks.tsv.gz) · [Code](code/balance.py)

## Independent checks

**A second assay for combined modification.** I used the lab’s shallow WGBS pilot to compare the same sites within each mutant–control pair, and also evaluated the pooled subset with coverage from at least one library per genotype. The high-minus-low H2AK119ub contrast in WGBS protection was +1.31 points in the pooled WGBS comparison. The four pairwise contrasts ranged from +0.83 to +1.94. Restricting to CpGs covered in all four pilot libraries gave +1.14. After balancing starting chromatin as above, the pooled comparison gave +1.04 and +1.34 across low and high ΔPC1, close to the +1.29 and +1.26 in the same-site evoC subsets. The pilot alone cannot distinguish 5mCG from 5hmCG.

**Non-CG cytosines.** The high-minus-low H2AK119ub comparison also gives a 2.38-point larger change in the CAC context by pilot EM-seq (four pairwise estimates +2.30 to +2.48) and 2.13 points by pilot WGBS (+1.91 to +2.32). The mean CC contrasts are much smaller, +0.04 and −0.07. In the two PC1 extremes, the baseline-balanced CAC contrasts were +1.77 and +2.04 by EM-seq, +1.76 and +1.77 by WGBS. This pattern is compatible with regional differences in methylation deposition. The evidence also leaves room for differential retention or cellular composition. The pilot reads measure protected cytosines in these contexts.

These comparisons reuse the same four male mice in two chemistries. [Pooling records](../cohorts/README.md) assign two to batch 1 and two to batch 2 of the adult evoC study. Coverage is uneven, and WGBS control 3139 behaves differently near active sites in the companion study. The paired comparisons are sensitivity checks on direction and effect size. Treating them as four independent replications would inflate precision. The [non-CG study](../noncg/technical.md) describes the control and cohort checks.

[Pilot methods](code/orthogonal.py) · [All pair comparisons](results/pilot_contrasts.tsv) · [Pilot grid](results/pilot_grid.tsv) · [Balanced comparisons](results/balance_pilot.tsv) · [Counts and effect directions](results/pilot_groups.tsv) · [Pilot inputs](results/pilot_files.tsv)

**Chromosomes held out.** I fit standardized ridge models, leaving out one chromosome at a time. A common comparison included sequence and genomic context, pooled chromatin state, H3K27ac, accessibility, H3K27me3, Ring1B and H3K36me3 changes, and the other two of H2AK119ub, PC1 and H3K36me2. The numbers below show how much the last variable improved squared-error prediction relative to the overall outcome variance (ΔQ²).

| Last added | Classified sum | 5hmCG share | 5hmCG | 5mCG |
|---|---:|---:|---:|---:|
| H2AK119ub change | +0.0407 | −0.0001 | +0.0033 | +0.0119 |
| PC1 change | +0.0028 | +0.0500 | +0.0620 | +0.0179 |
| H3K36me2 change | +0.0065 | +0.0012 | +0.0011 | +0.0073 |

H2AK119ub added information for the classified sum on all 19 chromosomes. PC1 added information for 5hmCG share on all 19. The gains persist in tests restricted to CpGs over 2 kb outside the union of called ATAC and H3K27ac intervals and CpG islands. In 87,356 bins retaining ≥10 such sites, the ΔQ² for H2AK119ub and the classified sum was +0.0295, and for PC1 and 5hmCG was +0.0561. This weakens an explanation confined to changes right at called regulatory elements.

**The limits are informative.** At the 1,366 DNA-measured bins marked by control H3K27me3 at both ages and moving from A to B in controls, the added information for the classified sum shifts toward PC1 (+0.0493) and H3K36me2 (+0.0328). H2AK119ub adds +0.0022. Here the chromatin changes are correlated, and the model’s attribution is less stable. The switcher analysis examines this group separately. The pooled trend across the genome does not describe every type of chromatin.

[All model and region choices](results/axis25_models.tsv) · [Increments, chromosome counts and intervals](results/axis25_deltas.tsv) · [Crossed batch validation](results/axis_split_models.tsv) · [Rank sensitivity](results/axis25_rank.tsv) · [Models](code/axes.py)

**Replicate labels and normalization.** The relative H2AK119ub association with the classified sum is similar using library log ratios (ρ = 0.422). Within the 22,877 bins containing a full-peak DiffBind summit, ρ = 0.551 by track ranks and 0.536 by mean DiffBind Fold. The PC1 association with 5hmC share remains positive in every individual adult mutant–control library comparison (ρ = 0.387–0.441). The corresponding range for H2AK119ub and the classified sum across 36 comparisons is +0.217 to +0.410. Only the observed and sign-reversed assignments reached the observed absolute association among 924 H2AK119ub labelings and 20 Hi-C labelings, respectively. Unmodeled batch or litter structure could limit exchangeability. The resolution for Hi-C is especially low. These are descriptive calibration checks. [Label checks](results/assay_relabel.tsv) · [evoC sex-by-batch comparisons](results/evoc_relabel.tsv) · [Sample pairs](results/assay_pairs.tsv)

## Does transcription explain the compartment association?

The **change in nuclear RNA** carries much of the same information as ΔPC1. RNA abundance alone makes little difference to the added value of ΔPC1 after controlling for the other chromatin measurements. After incorporating abundance *and change*, ΔPC1 still helps, by a smaller amount.

![Incremental prediction, matched effects and sensitivity to RNA precision](figures/rna_axes.png)

[PDF](figures/rna_axes.pdf) · [SVG](figures/rna_axes.svg) · [Plot code](code/plot_rna.py) · [Contrasts by batch and sex](results/rna_plot_paired.tsv)

I counted nuclear RNA fragments from the 14 adult BAMs in 25 kb bins, normalized by TMM and compared average log CPM between the seven mutants and seven controls. This gives a local estimate that includes intronic and intergenic RNA without having to choose a gene. I also measured expression in neighbors within 100 and 500 kb, in genes overlapping the bin and at the closest annotated transcription start. The two gene quantifications draw on the same animals. I added early nuclear RNA and the control developmental contrast as a final sensitivity analysis. The [RNA study](../rna/REPORT.md) establishes the sample relationships and ambiguity of the early releases. Across the 15,367 bins wholly in one measured workbook gene with ≥500 assigned fragments, the bin estimate correlates with the workbook log fold change at ρ = 0.918. [Gene agreement](results/rna_gene_agreement.tsv) · [Fragment assignment](results/rna_bin_qc.tsv) · [Libraries](results/rna_bin_libraries.tsv)

**How much is shared?** The model for 5hmC share has Q² = 0.516 with sequence, genomic context and the rest of the chromatin measurements. Adding ΔPC1 raises Q² to 0.566. Adding the full RNA set to that model brings Q² to 0.696. If RNA enters *before* ΔPC1, the gain from ΔPC1 is +0.0089, about one-sixth of its original +0.0500. The chromosome bootstrap range is +0.0068 to +0.0111 and all 19 chromosomes improve. Restricting RNA to adult measurements gives +0.0098. Including only the local bin's RNA level and change leaves +0.0121. Putting RNA levels alone into the model leaves +0.0466. The nonlinear model also shows attenuation, from +0.0204 to +0.0062. Q² is an out-of-sample measure of squared prediction error relative to variance among bins. Differences in Q² do not estimate a mediated fraction.

[Model fits](results/rna_adjust_models.tsv) · [Changes in Q²](results/rna_adjust_gains.tsv) · [Subsets of RNA measurements](results/rna_ablation_gains.tsv) · [Nonlinear models](results/rna_tree_gains_all.tsv) · [Residual association](results/rna_adjust_residual.tsv) · [Covariates](results/rna_adjust_variables.tsv)

**Support in the original units.** In the matched comparison with high ΔH2AK119ub, moving toward A versus B gives a +1.07-point 5hmCG contrast. Matching RNA levels as well yields +0.96. Matching RNA changes reduces it to +0.49 [0.42, 0.56] in the library model, with effective group sizes 1,641 and 1,644 bins. The fitted mean responses are +0.01 and −0.48. Matching other chromatin changes as well leaves +0.35 [0.29, 0.42]. The corresponding differences in the classified sum are +0.07, +0.11, +0.08 and +0.17 points. The weights and therefore the target populations change. The direction of these 5hmCG contrasts persists after adjusting for control 5hmC share and classified sum in the *other* adult batch, +0.52 in batch 1 and +0.49 in batch 2. H2AK119ub remains informative for the classified sum. Its last-added ΔQ² is +0.0346 with full RNA, and the high-minus-low contrast remains +0.99 and +1.21 points at the two ΔPC1 extremes after balancing RNA changes.

[Weighted comparisons](results/balance_RNA_effects.tsv) · [Support](results/balance_RNA_support.tsv) · [Fold estimates](results/balance_RNA_folds.tsv) · [Balance checks](results/balance_RNA_checks.tsv.gz) · [Library data](results/balance_RNA_samples.tsv)

**Sensitivity to imperfect RNA measurement.** The RNA experiments span P50 to P126 and measure relative abundance in nuclei. They cannot isolate rates of transcription, processing or turnover. I used a simple error model as a sensitivity check. I calculated transcription-associated covariates separately in seven control–mutant pairs matched by recorded sex and age. After projecting out the other chromatin and sequence covariates, I estimated the common RNA covariance matrix using cross-products between distinct pairs. This removes the expected contribution from independent measurement errors under a common true signal. The assumption can fail when real heterogeneity tracks age or sex, or when normalization or tissue effects are shared.

The partial Pearson correlation between ΔPC1 and Δ5hmC share is 0.322 before RNA adjustment, 0.320 after adjusting for RNA level, 0.177 after including local and neighboring RNA changes, and 0.167 under this precision model. Omitting one pair at a time gives 0.160 to 0.174. For H2AK119ub and the classified sum the corresponding values are 0.244, 0.246, 0.242 and 0.242. The observed attenuation is among the 8 largest of 128 within-pair sign assignments for the local-plus-neighbor RNA model and the 2 largest for local RNA alone. These checks use measured RNA. Some relabelings make the cross-pair variance estimate negative, precluding an analogous test with the precision adjustment. The remaining association appears too large for this particular error model to explain. Unmeasured RNA or a common cell-state effect are still possible.

[Projection and correction](code/rna_precision.py) · [Pair and chromosome omissions](results/rna_precision.tsv) · [Reliability estimates](results/rna_precision_terms.tsv) · [Relabeling and invalid estimates](results/rna_precision_summary.tsv)

## Do the broad trends persist outside active peaks and genes?

**Outside peaks.** I removed CpGs in or within 2 kb of 74,435 full adult ATAC intervals. There were 14,059,220 common CpGs left in 87,788 bins with at least ten sites. ΔH2AK119ub still tracked the classified sum (ρ = 0.394) and ΔPC1 still tracked 5hmC share (ρ = 0.425). With RNA included the held-out gains remained +0.0273 and +0.0079, respectively. Removing the expanded intervals from H2AK119ub as well, and requiring at least half of each bin left, gives 83,730 bins with ρ = 0.405 and 0.429 and gains of +0.0311 and +0.0087. The same two associations persist after also masking H3K27ac, CpG islands and protein-coding gene bodies (58,026 bins, ρ = 0.324 and 0.347). These signals extend farther than the [focal ATAC effects](../spatial/). Masking called peaks cannot exclude uncalled elements.

[Alternative masks](results/atac_mask_summary.tsv) · [Effects in four corners](results/atac_mask_corners.tsv) · [Adjusted comparisons](results/atac_mask_adjusted.tsv) · [Nonlinear model after masking](results/rna_tree_gains_no_ATAC.tsv)

**Between genes.** In 14,320 bins with no assigned fragments in any adult library and no overlap with annotated GENCODE vM25 genes, ΔPC1 still added +0.0094 to prediction of Δ5hmC share after accounting for RNA, with a chromosome range of +0.0034 to +0.0152. At sites more than 100 kb from any annotated gene, the estimate of +0.0103 was less precise [−0.0019, +0.0214]. Zero reads cannot establish absence of transcription. The PC1 contribution also varies by context. In 27,047 bins with ≥500 assigned fragments and at least one measured workbook gene, it drops from +0.0504 to +0.0055 after RNA adjustment. At 1,366 H3K27me3-marked A-to-B bins the corresponding change is small, from +0.0236 to +0.0224. The latter drops to +0.0112 [−0.0041, +0.0233] after also including the early DNA and Hi-C response. [All subsets](results/rna_adjust_gains.tsv)

**Inside individual genes.** I compared non-overlapping 25 kb bins wholly contained within the same protein-coding gene and touching no other coding gene. There are 20,452 bins in 2,495 genes with at least three usable bins. I removed each gene's mean and gave each gene equal weight. After adjusting for position, local and neighboring RNA, sequence and other chromatin features, the residual correlation between ΔPC1 and Δ5hmC share is r = 0.103 [0.062, 0.147] and between ΔH2AK119ub and the classified sum r = 0.250 [0.223, 0.271]. Among 1,417 genes with at least five bins, 862 have positive residual covariance for the first and 1,064 for the second. Variation between entire transcription units cannot account for this alone. The chromosome ranges describe spatial variability with fixed fitted models. [Within-gene analysis](results/within_gene.tsv) · [Values by gene](results/within_gene_values.tsv.gz) · [Code](code/within_gene.py)

## What this does and does not establish

There is a useful distinction between the amount and composition of modified CpGs at a fixed regional scale. The classified sum and 5hmC-share changes are only weakly correlated here (ρ = 0.031). The 5mCG change is the difference between change in the classified sum and 5hmCG change. Opposing contributions to that subtraction can produce little apparent change in 5mCG even when methylation at a locus has shifted substantially.

A [companion comparison](k36.md) pinpoints a particular setting with frequent increases in both the classified sum and CAC. Even within this setting, compartments help distinguish whether the larger signal is mainly 5mCG or 5hmCG. An [independent implementation](../composition/results/lab_check.tsv) by the primary investigator reproduces the classified-sum means of the 25 groups.

These data do not identify reaction rates, establish a shift at the same DNA molecule or distinguish recruitment of a methyltransferase from changes in oxidation, removal or the mixture of nuclei. A bulk compartment change could result from altered transcription or maturation. Histone redistribution, compartment behavior and cytosine composition could all respond to a common process. Conditioning on additional marks tests statistical specificity, and cannot place those marks on a causal path.

[Bai et al.](https://link.springer.com/article/10.1186/s13059-026-04351-0) reported an analogous distinction between 5hmCG and 5mCG in A/B compartments across brain cell types. Their data strengthen the alternative that a changing cellular mixture contributes to the compartment association here. They did not study cerebellar Bap1 loss. See [literature and scope](reading.md).

The cohort and subgroup choices arose during an exploratory search. Estimates are most useful as a quantitative model of these data and as predictions for further experiments. Separate the testable expectation of **a larger classified sum** at relative H2AK119ub gain from the expectation of **a particular 5mCG direction** at that locus. A model that explains the latter must also account for the 5hmCG response.

[Methods and reproduction](README.md) · [Analysis history](plan.md) · [Literature](reading.md)
