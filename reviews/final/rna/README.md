<!-- reviews/final/rna/README.md -->
# Does transcriptional dysregulation become more pronounced in adults?

**The stronger evidence concerns the size of recurring RNA changes. The total number of significant genes depends heavily on sample number and what was tested.** Comparing equal-sized groups still indicates more large adult changes among the same well-measured genes. Several hundred genes also have evidence of a difference in genotype effect with age. These data do not show uniform progression or establish that a specific histone change caused the RNA change.

[Figure PDF](rna_comparison.pdf) · [Complete design](../../../investigations/rna/REPORT.md) · [My verification plan](plan.md) · [All 46 model fits summarized](equal_n.tsv) · [Cross-products](cross_products.tsv) · [Counts of direct age interactions](interactions.tsv).

![Gene counts after using equal numbers of animals and product of effects estimated in different strata](rna_comparison.png)

## What the manuscript compared

The supplied `bap1-paper.md` lines 181 and 310–319 cite increasing separation in PCA and more transcripts passing a threshold in adults. Figure 5B specifies an adjusted P below .05 and fold change above 1.5. I use a magnitude above 1.5 in either direction, equivalent to absolute log₂ fold change above 0.585. These are genes measured in nuclear-enriched preparations. Their signal can include incompletely processed RNA.

From the [original workbooks](../../../investigations/rna/tables/workbook_audit.tsv) the adult counts are 295 up and 671 down among 16,572 released rows. Early they are 177 up and 583 down among 15,220 rows using the TAD release, and 223 up and 578 down among 15,704 with the alternate mutant library. Both comparisons support more decreases and more adult hits under that rule. The ratio of decreases to increases is 2.27 in adults versus 3.29 or 2.59 in the two early versions. These workbooks have missing genes and the original unfiltered count and model choices were not all identified. I would avoid giving a single twofold rate across ages.

## What changes with equal numbers of mice?

I verified all 24 Salmon output hashes and re-imported the per-transcript results. The [four full age-specific fits](full_refit.tsv) reproduced gene-level estimated counts, effects and adjusted P values. I selected every combination of five of the seven adult control-mutant suffix pairs. Within each pair, age, sex, date of birth and collection match in the public metadata. That does not establish litter pairing. Each subset includes five control and five mutant libraries, the same biological sample size as the early group. I refit from the imported counts and effective length offsets, including size factors and dispersion, in each subset. Covariates are sex and age at P11–12 and adult age/sex/birth/collection strata. I also ran both complete and subset analyses without covariates. The 21 choices reuse the same seven pairs. Their range describes sample selection, without estimating sampling precision in a population.

| Adjusted comparison | Early, 5+5 | Adult, 7+7 | Adult, 5+5 median [range] | Adult 5+5 exceeds early |
|---|---:|---:|---:|---:|
| q < .05, standard analysis | 1,099 | 1,543 | 984 [884,1,091] | 0/21 |
| Also require point magnitude >1.5 fold | 567 | 776 | 614 [565,650] | 20/21 |
| Test magnitude against 1.5 fold, q < .05 | 79 | 204 | 117 [104,142] | 21/21 |
| q < .05 on the same 10,333 genes | 766 | 1,275 | 831 [751,942] | 19/21 |
| Also require point magnitude >1.5 fold | 288 | 450 | 448 [407,470] | 21/21 |
| Test magnitude against 1.5 fold, q < .05 | 47 | 148 | 99 [85,115] | 21/21 |

The standard analyses use DESeq2's default independent filtering, with 17,462 finite adjusted P values among 22,196 early model rows and 18,079 among 21,398 adult rows for the adjusted zero-effect test. The common-family sensitivity requires an average ≥50 assigned fragments per sample across both genotypes at each age and an autosomal position. I applied BH over the same 10,333 genes each time. Untestable results stay at P=1 in this family. This filter also uses the pooled measurements and can affect composition of the set. Estimates from the original stage-specific data and this subset address different questions. The formal threshold test uses `lfcThreshold=log2(1.5)` and `greaterAbs`. The manuscript's point threshold alone cannot provide that test.

[All thresholds and directions](equal_n.tsv) · [Comparison across subsets](call_summary.tsv) · [Common gene IDs](common_counts.tsv) · [Input and DESeq2 model](equal_n.R). In the unadjusted analyses the same pattern is apparent for large changes. At the combined threshold, the adult subsets range 588–720 versus 571 early in the standard analysis, and 386–461 versus 255 on common genes.

## Do different animals show the same changes?

For each exact age, sex, birth and collection group with both genotypes, I subtract the mean control log₂(normalized count + 1) from the mutant mean at each gene. The early dataset supplies P11 males and P12 males and females. P11 females have no control. Five adult groups contribute. For every pair of distinct groups at a stage, I multiply the two gene-specific contrasts and average over genes. Average these products across pairs. A shared, consistently signed response increases this value. Random sampling errors independent between groups with mean zero make no expected contribution to the two-group product. By contrast, squaring a single noisy estimate adds its measurement variance. Group differences can be genuinely heterogeneous. Technical effects shared within a genotype, litter or library protocol can also produce agreement.

* On the 10,333 common genes the average product of two differences is +0.0299 in early samples and +0.0685 in adults, a difference of +0.0386 [0.0248,0.0524] in squared log₂ units. Omitting one group at a time leaves +0.0273 to +0.0605. With 8,768 genes also matched to both historical releases, the workbook differences give +0.0402 and +0.0786. Stratum pair effects, including the low agreement of the two P12 sex groups, are visible in the figure. [Every product](cross_strata.tsv) · [Omissions](stratum_influence.tsv).
* The direction holds with expression cutoffs from 10 to 500, genotype differences centered over genes, effects clipped to ±1, and clean coding intervals. Uncentered log₂(TPM + 0.1) is more sensitive. Its value for the squared difference between ages after subtracting twice the cross-age product is negative (−.0173 vs +.0199 on normalized counts). A negative value can occur when the group differences are heterogeneous. I would not interpret this statistic as a literal squared biological change. [All outcomes](cross_products.tsv).
* These intervals omit one autosome at a time. They are conditional on the original few matched groups and normalization, not confidence intervals over biological replication. Group comparisons share some estimated scaling factors, and gene selection may also introduce dependence. Re-quantifying the same mice does not provide another cohort.

Finally, the [direct adjusted interaction](../../../investigations/rna/tables/salmon_joint_adjusted_genotype_age_interaction.tsv) gives 398/17,692 genes with finite adjusted P below .05, out of 23,654 in the model. Of these 398, 279 have larger absolute estimates in adults and 119 in early animals. At 212 the signed estimates differ in direction. Individual stage effects need not both be clear. Conditioning on a large difference encourages opposite estimates, so those 212 cannot be called established reversals. The interaction and the whole-transcriptome product answer different questions. The RNA shifts also combine possible changes in cell abundance and state.

**Suggested conclusion.** Larger changes of nuclear RNA are more frequent in the adult comparison and the direction and size of the genotype response agree more strongly across the measured adult groups. How many genes pass a significance cutoff depends on the number of libraries and gene eligibility. These results allow substantial developmental regulation and some early effects that attenuate.

## Reproduction

Start with [the RNA study](../../../investigations/rna/REPORT.md), including all 24 quant.sf outputs and count matrices. The full data check also verifies the original and revised workbook assignments. A complete new run writes the per-model gene-level tables under `work/scratch/review_rna`. Replication of the figure and cross-product calculation uses the retained summary tables and does not require those scratch files.

~~~bash
set -e
source research/code/activate.sh
d="$RESEARCH/reviews/final/rna"
bash "$d/fit.sh" 6
"$PY" -u "$d/amplitude.py"
"$MARINER/bin/Rscript" --vanilla "$d/verify.R"
"$PY" -u "$d/plot.py"
~~~

[Fit and versions](../../../logs/rna_audit_balanced.log) · [Disjoint groups and quantification checks](../../../logs/rna_strata_magnitude.log) · [Independent R confirmation](../../../logs/rna_magnitude_review.log) · [Figure](../../../logs/rna_audit_plot_final.log). [Group identities](strata.tsv). The full gene calculations use the 24-sample tximport data including the all-library early import. The [code](amplitude.py) and [R check](verify.R) agree on the three key cross-products and direct age contrasts. The figure uses standard plotting settings and the plotted quantities in the linked tables. This is an audit on pre-existing observed effects. It does not reproduce the original PCA or determine how much of the phenotype stems from RNA processing.
