# Review - Final - RNA - Overview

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


---

# Review - Final - GST

<!-- reviews/final/gst.md -->
# Which DNA changes accompany an increase of MeCP2-GST?

**The association at measured genes persists, but the original odds ratio of 5.16 is unusable.** Comparing gene bodies containing a GST gain with other measured gene bodies, the clearest difference is greater 5mCG gain. Mean 5hmCG changes are similar. These observations concern an exogenous affinity reagent in CUT&RUN. The assay cannot on its own tell us which molecular feature it recognizes.

[Independent methylation review](../audit_methylation/README.md) · [Affected plots](../audit_methylation/impact.md) · [Tested R replacement for the gene tables](../audit_methylation/correct_gene_handoff.R) · [My Python reconstruction and stricter alternatives](legacy_gene_eligibility.py) · [My R verification](gst_local_check.R) · [Local CAC results](../../investigations/noncg/README.md)

## Two different fivefold estimates

The figure notes and legacy code belong to the adult Biomodal project. They address at least two questions that have been easy to conflate.

1. Section 11 and Figure 4C in §83 compare gene-body intervals with significant 5mCG gains versus losses. A gene can hit GST peaks of **both** directions. The old Fisher table treats 76 such records as separate events and leaves out those with neither. This gives OR 5.13. The frequency of any GST gain is 538/7,513 versus 166/3,262, OR 1.44 [1.20,1.73]. Among genes with exactly one GST direction, gain only is 491/586 versus 137/333, OR 7.38 [5.36,10.20]. The [four categories](../audit_methylation/results/overlap_categories.tsv) retain both legitimate comparisons. These ordinary conditional intervals assume independent rows. [Autosomal intervals by chromosome deletion](../audit_methylation/results/overlap_odds.tsv) give the same broad interpretation.
2. Section 74 asks about GST gains and **both** higher 5mCG and lower 5hmCG (here, “joint calls”). Section 11 exports a 9,824-entry GST table only after selecting significant 5mCG findings. Sections 59 and 74 carry this restriction into a much larger universe. They also count missing GST assignments in the comparison group, use the nearest peak's FDR with a different sign statistic, and take a DNA list already restricted to GST-assigned genes. Only 6,069 of 6,589 historical joint calls enter. These errors can manufacture or inflate associations. The [first R audit](../../logs/review_background_names.log) reproduced the original table, including missingness. The direction of change in each methylation test comes from mutant minus control.

## Rebuilding §74

First pair the two original DNA tracks on symbol, chromosome and interval. Of 20,991 records, 42 have a repeated symbol. I exclude those 42 in symbol comparisons. A remaining 16,886 symbols appear in both the complete GST annotation and the H2AK119ub table that defines the original list. I checked the complete R handoff starting from the raw GST and DMR exports. All 16,886 classifications, both DNA effects, both q values, genomic positions, the neuronal list indicator and both GST gain indicators agreed. This check retains the archived DNA model with its [inadequate sampling variance](../../investigations/assay_model/README.md) for diagnosis.

| Population and GST definition | Joint calls / gains | Joint calls / others | Conditional odds ratio [ordinary 95% interval] |
|---|---:|---:|---:|
| Original §74, including unmeasured rows | 51/79 | 6,018/23,071 | 5.16 [3.19,8.51] |
| Measured, nearest to an annotated TSS, legacy tie order | 48/96 | 6,014/16,790 | 1.79 [1.17,2.73] |
| Measured, nearest, ties by genomic position | 42/90 | 6,020/16,796 | 1.57 [1.01,2.42] |
| Measured, any significant assigned gain | 790/1,559 | 5,272/15,327 | 1.96 [1.76,2.18] |

These odds concern different definitions. Their ratios do not isolate the impact of a single change. [All combinations, including the neuronal list](eligibility_joint.tsv) · [Handoff values](../audit_methylation/results/portable_correction/74_pairwise_associations_corrected.tsv) · [Original stepwise comparisons](../audit_methylation/results/coordinated_GST_enrichment_revisions.tsv).

I found an additional source of selection in the “nearest” rule. The peak table is sorted by FDR. For 1,503 of 16,886 symbols more than one assigned peak has the minimum absolute distance to a TSS. Ten have mixed gain status among tied peaks. Taking the leftmost genomic position in each tie removes six gains, **all six with joint DNA calls**. Also, the assigned transcript and DNA interval are disjoint for 19 symbols using this position rule. Four have different chromosomes. Alternative isoforms can contribute. These are reasons to check individual assignments before using a locus. Among the 90 nearest gains only 52 peak intervals physically intersect the measured gene interval. [Rows requiring scrutiny](eligibility_exceptions.tsv) · [Log](../../logs/audit_eligibility_masks.log).

## The comparison I would use for a gene-body claim

**Update after restoring the GENCODE terminal base.** The detailed checks below use the original release intervals. The [subsequent complete endpoint audit](coordinates/README.md) added Slx1b to the comparison group and changed the joint DNA call list. On restored intervals the counts are **298/574 vs 4,397/13,989**, OR 2.36 [1.93,2.88] by chromosome deletion. Balancing the updated widths, covered CpG counts and local peak opportunities gives 289/558 vs 3,762/11,197 on common support, weighted proportions 50.83% vs 32.92%, common odds ratio 2.13 [1.71,2.67]. The contrast is +1.89 points for 5mCG, −0.09 for 5hmCG and +1.80 for total. [Latest estimates](coordinates/gst_confirmed.tsv) · [Per gene](coordinates/gst_genes.tsv.gz) · [Pool comparisons](coordinates/gst_pools.tsv).

### How the historical coordinates were checked

I required unique symbols, agreement of chromosome and interval overlap between the different gene annotations, autosomal DNA passing the lab and Cre exclusions, and at least one **assigned GST peak also directly overlapping the tested DNA interval**. I used the original interval widths, including wider merged peaks. I applied the two exclusions to peaks as well. The remaining 14,562 genes have 84,870 such assignments. The GST gain set includes a gene if at least one of those peaks gains signal, even if another loses it. These are relative peak differences at DiffBind FDR < .05. The DNA calls use the [eight-pool edgeR comparison](../../investigations/counts/methods.md) with sex and batch adjustment. Each of the two tests must pass its genome-wide q threshold of .05 with the specified sign. This intersection does not have a separate controlled q value.

* **298/574 (51.9%)** of genes with at least one local GST gain have joint DNA calls, versus **4,398/13,988 (31.4%)** of other genes with local GST measurements. OR 2.35 [1.93,2.87], difference 20.48 [15.63,25.32] percentage points. Intervals here omit each autosome from the same data. Conversely just 298/4,696 (6.3%) of the joint DNA calls coincide with such a GST gain. Neither direction establishes local biochemical coupling.
* Gene length, number of measured CpGs and number of locally assigned GST peaks affect the opportunities for a call. In shared powers-of-two bins for these three quantities, the retained counts are 289/558 and 3,764/11,198. Giving the two groups the same distribution across the 74 shared bins yields 50.83% versus 32.92%, a difference of 17.91 [12.80,23.02] points, Mantel–Haenszel OR 2.13 [1.71,2.67]. For each bin with n and m observations I give each group total mass nm/(n+m) before normalizing. This exploratory adjustment followed inspection of peak opportunity and call frequencies. It can change the population and cannot remove all differences in detection. Balancing just width and CpGs yields a smaller 13.77-point difference. See the [full set of comparisons](eligibility_count_sensitivity.tsv), including assignments outside the measured DNA.
* Without any DNA significance threshold, the mean 5mCG changes are +2.88 versus +0.98 points, the 5hmCG changes −1.21 versus −1.12 points, and the total changes +1.67 versus −0.14 points. The substantial change in total includes a small untyped contribution. This comparison averages equally over eligible gene intervals. The 5mCG contrast is +1.89 [1.47,2.31] points across chromosome omissions. The corresponding 5hmCG contrast is −0.09 [−0.34,+0.16]. The four observed sex-by-batch differences in the 5mCG contrast range from +1.69 to +2.10. [Sizes and signs](eligibility_magnitudes.tsv) · [Individual pools](eligibility_pools.tsv) · [Intervals across four observed comparisons](eligibility_pool_intervals.tsv).

I verified the assignments separately using GenomicRanges across the full peak file and checked the odds against the base R Mantel–Haenszel calculation. An initial width assertion failed. The “401” label is approximate as [already noted](../../investigations/noncg/METHODS.md). Of 145,339 assigned peak rows in the 15,348 clean genes before the local requirement, 252 are wider. The Python calculation uses recorded coordinates for every peak. The [corrected check](../../logs/audit_gst_width_checked.log) kept 155 wider local assignments, one a gain. It recovered every gene indicator, the same stratified OR and all 12 pool differences. The unmodified [failed check](initial/gst_local_check.R.txt) and [its log](../../logs/audit_gst_local_recount.log) are available.

The [peak-level CAC relationship](../../investigations/noncg/README.md) is a separate, more local question. Even among §67's 359 symbols described as lacking methylation, median control 5mCG is 75.26%, 181 have an archival 5hmCG call and 949/972 measured GST gain peaks have a positive change in modified CAC. These latter positions are *assigned* peaks, including distal ones. They were selected for GST gain. A local ligand contribution and chromatin-dependent access remain compatible.

## Rerun

Start from [the corrected handoff](../audit_methylation/reproduce.md), [lab files](../audit_methylation/sources.tsv) and the [adult counts](../../investigations/counts/methods.md). The Python program reads tested DNA symbols and the archive independently, then validates against the saved R versions. Its measured [autosomal table](eligibility_analyzed.tsv.gz) supplies all 15,348 eligible genes and labels. `GST_by_position` resolves equal nearest distances by lower genomic start. `GST_local_clean_gain` and `any_local_clean` define the last comparison. The full gene count release is in the research directory. Run under a new output copy to preserve this revision.

~~~bash
source research/code/activate.sh
d="$RESEARCH/reviews/final"
bash "$d/backgrounds.sh"
"$PY" -u "$d/legacy_gene_eligibility.py"
"$MARINER/bin/Rscript" --vanilla "$d/gst_local_check.R"
~~~

The [first run](../../logs/audit_joint_eligibility.log) preceded the additional masks and per-pool comparisons. Its [source](initial/legacy_gene_eligibility.py.txt) and [summary checksums](initial/eligibility.sha256) preserve that state. The comment about the initial bins in that copy is inaccurate. I had already inspected the old rates and their relationship to the number of peaks. The [final run](../../logs/audit_eligibility_masks.log) shows all filters, versions and source hashes. The main gene, strand and fixed-location analyses do not depend on the filtered GST cache.
