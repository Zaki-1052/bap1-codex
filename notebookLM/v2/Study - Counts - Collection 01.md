# Study - Counts - Overview

<!-- investigations/counts/README.md -->
# How often does DNA modification follow H2AK119ub?

**At sites that gained H2AK119ub, 74% had more total modified CG in adult mutants, and 65% had more 5mCG.** Those fractions include every positive estimate. Requiring a genotype effect at q < .05 with a method that allows variation between DNA pools lowers the fractions to 33% and 30%. Where H2AK119ub fell, both DNA measures usually fell, but the enrichment for statistically supported decreases is weaker.

The regional counts strengthen the case for looking at the total amount of modified CG separately from its composition. A change in 5mCG can accompany net modification, loss of 5hmCG, or both. Even at genes with convincing opposite changes, the amount that remains constant depends on the precision we require.

**Final coordinate check.** The numbers in this report reproduce the regions from the laboratory release. [Restoring the DiffBind and GENCODE endpoints](../../reviews/final/coordinates/README.md) changes one adult peak's increased 5mCG and total calls. The revised counts are **4,967/16,471 vs 2,243/19,085** and **5,466/16,471 vs 2,219/19,085**. Both odds ratios are unchanged at the precision shown. The number of gene intervals with higher 5mCG and lower 5hmCG changes from 5,560 to 5,559. There are still 179 within ±1 point under the equivalence test. Use the [updated peak figure](../../reviews/final/coordinates/peak_changes.pdf) and [gene figure](../../reviews/final/coordinates/equivalence.pdf) for new work. Keep the historical comparison below for tracing earlier results.

[Methods and commands](methods.md) · [Investigation plan](plan.md) · [Checks of the original analysis](../assay_model/README.md) · [Coverage audit](versions.md) · [Spatial comparison](../dyads/README.md)

![DNA changes at all 40,497 autosomal peak intervals](figures/peak_changes.png)

[PDF](figures/peak_changes.pdf) · [Underlying counts and treatment effects](results/plot_peaks.tsv) · [Distributions and intervals](results/peak_effects.tsv) · [Code](figures.py)

## Jai's question, using all the peaks

These are full adult H2AK119ub intervals, not 401 bp summits. The comparison set contains peaks tested for H2AK119ub change but below the significance cutoff. It may include smaller changes in either direction. Each of the eight evoC libraries measured a pool of three animals. Each genotype has a male and a female pool in each of two batches. Positive means mutant greater than control.

| DNA result at H2AK119ub gains | At gains | Below the H2AK119ub cutoff | Difference in frequency, points | Odds ratio |
|---|---:|---:|---:|---:|
| Any 5mCG increase | 10,781/16,471 | 8,592/19,085 | +20.4 | 2.31 [2.14, 2.50] |
| Any increase in all modified CG | 12,134/16,471 | 9,126/19,085 | +25.9 | 3.05 [2.84, 3.27] |
| 5mCG increase, q < .05 | 4,968/16,471 | 2,243/19,085 | +18.4 | 3.24 [3.01, 3.52] |
| Increase in all modified CG, q < .05 | 5,467/16,471 | 2,219/19,085 | +21.6 | 3.78 [3.44, 4.21] |
| 5hmCG increase, q < .05 | 2,374/16,471 | 1,683/19,085 | +5.6 | 1.74 [1.53, 2.00] |
| 5mCG decrease at **H2AK119ub losses**, q < .05 | 784/4,941 | 2,420/19,085 | +3.2 | 1.30 [1.12, 1.47] |
| Total decrease at **H2AK119ub losses**, q < .05 | 848/4,941 | 2,252/19,085 | +5.4 | 1.55 [1.36, 1.72] |

The [complete results](results/enrichment.tsv) give all directions and intervals, including smaller differences. Here and below q-values refer to edgeR with sex and batch unless specified. Odds ratio intervals resample chromosomes and condition on the pools and calls. In particular, the other 11,503 H2AK119ub gains without a 5mCG increase call include **1,291 supported decreases**. The remaining 10,212 lack decisive evidence of either direction in this test. The point estimates of 5mCG span −3.90 to +9.99 percentage points from the 10th to the 90th percentile, with a median of +1.75 and mean +2.52.

The mean difference in the genotype effect between gained and comparison peaks is +2.67 points for 5mCG, +0.52 for 5hmCG and +3.20 for all modified CG. The [four within-sex and batch comparisons](results/peak_pools.tsv) give a t interval of +3.05 to +3.36 for the last difference. An interval over chromosomes gives +3.02 to +3.41. Loci vary substantially even where the average is well estimated. The small fraction of modified calls that lacked a type contributes +0.008 points to the +3.20 difference.

### Is the frequency difference actually greater for all modified CG than for 5mCG?

Yes for moderate thresholds in the present data. Comparing the two measures on the **same peaks** and resampling the same chromosomes, the extra frequency contrast is +5.42 points [3.89, 6.86] for any positive estimate, +5.47 [4.17, 6.69] for changes exceeding one point, and +3.16 [2.44, 3.92] for the q < .05 increases. With changes exceeding five points, the estimate is −0.45 [−1.23, +0.40]. The additional reach depends on how large a change matters. The q-value comparison also depends on measurement variance. The two outcomes share most of their input calls.

Among peaks gaining H2AK119ub, 3,934 have a supported increase in both 5mCG and total modification. A further 1,533 have the total increase call without the 5mCG increase call, and 1,034 have the reverse combination. [Overlap and paired contrasts](results/paired_risks.tsv). On the other side of the distribution, the genotype effect on *mean* 5hmCG at H2AK119ub losses is −0.13 points, with a median of +0.10. Only 354 losses show a supported 5hmCG decrease and 337 an increase. Both the centering and the tails matter.

This updates a [previous estimate](../spatial/legacy/legacy_odds.tsv). The original odds ratio of 3.115 used the archived binomial test and a broader testing family including other chromosomes. On the 40,497 autosomes-only records the original method gives 3.103. The sex-only edgeR comparison gives 4,940 vs 2,209 increases, OR 3.27 [3.03, 3.55]. The similar enrichment despite fewer calls makes this an unusually clear case where the relative and absolute estimates answer different questions. The peak categories, genomic neighborhoods and baseline chemistry already differ, so these are descriptive associations.

## Can a gene gain 5mCG and lose 5hmCG without a substantial change in their total?

**Yes for population averages. The evidence is mixed for individual genes.** Of 20,109 autosomal gene intervals, 6,726 have a supported change in each form. Among these, 5,560 have an increase in 5mCG and a decrease in 5hmCG. Within the 5,560, **1,253** also show a supported increase in all modified CG and **309** a decrease at q < .05. The other 3,998 do not pass either test of the total. Failure to detect a change does not establish that it is small. [Joint results](results/joint.tsv) · [Individual intervals](results/genes_sex_batch_equivalence.tsv.gz).

![Estimates and uncertainty for genes with opposing changes](figures/equivalence.png)

[PDF](figures/equivalence.pdf) · [Distribution](results/plot_gene_counts.tsv) · [Margin results](results/equivalence.tsv) · [Unmoderated comparison](results/unmoderated.tsv)

I asked how often the all-modified difference can be placed inside a specified margin using one observation per pool. I used a moderated linear model on percentage points for this separate question. Each test family spans the 20,109 intervals, before selecting the 5,560.

| Margin | Point estimate inside | Supported inside | Supported above | Supported below | Unresolved |
|---|---:|---:|---:|---:|---:|
| ±0.5 point | 2,321 | 0 | 758 | 42 | 4,760 |
| ±1 point | 3,627 | 179 | 534 | 9 | 4,838 |
| ±2 points | 4,656 | 3,150 | 290 | 1 | 2,119 |

The intervals in the table are genes, and the margins are analysis choices. None is a known biochemical tolerance. Without variance moderation, the numbers placed inside ±1 and ±2 points fall to 0 and 2,559. The conservative **joint** test of a lower hydroxymethylated share *and* a difference inside the total margin gives 38 at one point and 2,717 at two points within this set. These tests show why a claim of precise one-for-one exchange would be premature. At the much shorter H2AK119ub peaks, almost none of the tests has the precision needed for equivalence. The 1,471 peaks with significant higher 5mCG and lower 5hmCG include 610 significant increases of total modification and four decreases.

### The distinction is clearer in groups chosen without adult DNA differences

I revisited the [1,221 early responders](../progression/README.md) ordered by normal P20 H3K27ac from another study. The group with the highest P20 activity has a mean adult increase of 1.26 points in 5mCG, a decrease of 1.19 in 5hmCG and a total change of **+0.07 [−0.25, +0.40]**. In the lowest group the estimates are −1.49, +1.19 and **−0.30 [−0.62, +0.02]**. The high-minus-low contrast in total change is +0.37 [−0.02,+0.77], against +2.75 [2.07,3.44] for 5mCG and −2.38 [−2.74,−2.02] for 5hmCG. Each 95% interval comes from four sex-by-batch comparisons. The total intervals fit inside ±1 point.

Using the new count-based model to assess adult effects, 100/244 genes at the high end and 0/245 at the low end reverse both of the original significant P12 directions. Selecting with edgeR **also at P12**, then forming new fifths within that smaller population, gives 15/49 vs 0/50. In this more selective sensitivity the mean difference in total effect is −0.25 points [−0.65,+0.14], that in 5hmCG is −2.64 [−2.97,−2.31]. This is evidence of distinct composition at similar average total response. It does not say that all genes have the same total, that acetylation directs this response, or that a cytosine in a particular cell changed state. The P20 marker was selected in a wider exploration.

[Gene definitions and membership](results/early_screen_membership.tsv.gz) · [Laboratory pools](results/early_screen_pools.tsv) · [All three early screens and contrasts](results/early_screen_effects.tsv) · [Comparison with alternative adult tests](results/quintiles.tsv).

## Additional checks

* The [export audit](versions.md) explains the two adult source versions and the effect on the results. The [cell-mixture analysis with all modified calls](../composition/exact.md) shows close agreement with the earlier classified sum.
* [Comparing the two forms at identical CGs](../dyads/README.md) shows that shared counting noise can even change the sign of the association. The new counts predict most of that bias quantitatively. [Per-pool and coverage checks](results/site_results.tsv).
* The [early model reassessment](../assay_model/README.md) is critical before interpreting changes in the number of reported hits with age.


---

# Study - Counts - Versions

<!-- investigations/counts/versions.md -->
# Which adult DNA release is this?

**The new export matches the peak analysis and the developmental release. There is a small but reproducible version difference from the adult gene analysis.** It has little effect on the overall results. Use a single explicit source for each calculation, especially at individual sites.

Zara supplied [the adult export](../../memory/communications.md) at `repos/quant_CG_adult/`. It is a modality 1.0.0 quant export from the `late-output` Zarr under the Bap1 project, with zero-count rows omitted. [Export command](../../manifests/adult_quant_command.json) · [Source checksums](results/sources.tsv) · [Biological QC documents and Zarr paths](results/previous_coverage.tsv). Compare the [original gene-body command](../spatial/legacy/adult_genes_commands.json) (`duet-1.5.0_evoC_Bap1_run_6bp`) and [adult H2AK119ub command](../spatial/legacy/adult_peaks_commands.json) (`late-output`). Those two names alone cannot establish different data.

## Verifying identity

I multiplied the exact mean coverage recorded in the four relevant biological QC reports by the number of CG contexts, 21,908,008. This recovers integer totals within rounding error. The new export supplies exactly those numbers of modified and unmodified cytosine calls for **all eight** late-output libraries across all contigs. Its totals in batch 2 also agree exactly with the older gene-body release. In batch 1, in order of female control, female mutant, male control and male mutant, the new data have +178, −684, −365 and −754 calls relative to that older release. These are totals out of 307–423 million. The difference is small and it does exist. The export preserves the library identifiers and matches the intended groups.

[Eight totals](results/source_check.tsv) · [Complete accounting](results/coverage_ledger.tsv) · [Rechecked from packed counts](results/source_check_packed.tsv) · [Code](provenance.py)

## The site-by-site check

I checked every autosomal position against the reference CG and the [original BigWig fractions](../../code/core/README.md). The count denominator is num_modC + num_C. It excludes some reads included in num_total. The [first comparison](../../logs/adult_exact_export.log) intentionally required identical coverage and was stopped on chr1. A new [audit](audit.py) enumerates discrepancies explicitly.

| Batch 1 library | Observed in both | Old only | New only | Either fraction differs by more than .000501 |
|---|---:|---:|---:|---:|
| Female control | 19,256,731 | 147 | 149 | 22,683 |
| Male control | 19,226,886 | 135 | 97 | 17,820 |
| Female mutant | 19,286,728 | 197 | 190 | 34,534 |
| Male mutant | 19,273,777 | 144 | 143 | 25,193 |

In the four batch 2 libraries, all coverage and both fraction checks agree to the BigWig precision. Among batch 1 sites measured in both, the discrepancy rate ranges from about 0.09% to 0.18%. A disagreement at a single low-coverage dyad can be large. The discrepancy in the absolute global estimate never reaches 0.0001 percentage point for either mark in any library. I have no basis for assigning a cause such as deduplication order to these differences.

[Library summaries](results/summaries.tsv) · [Chromosome audits and Tabix checks](results/comparisons_by_chr.tsv) · [Every discrepancy](results/fraction_mismatch.tsv.gz) · [Grid alignment and hashes](results/aligned.tsv). Positions are zero-based. In the discrepancy file, a minus-one old value means no track observation and numbers 0 to 1,000 are thousandths. New data have no measured fraction at depth zero.

Of the **18,698,755** sites in the original all-library grid, 27 are absent in at least one new adult library. The intersection is 18,698,728 dyads. A total of 18,982,450 have the required observations in the eight new adults alone. Across the intersection the mean absolute difference between new and old genotype effects was 0.0170 point for 5mCG and 0.0137 point for 5hmCG. At 24,090 and 14,354 positions, respectively, it exceeded one point. This includes the effect of rounding. The [coverage sensitivity](results/site_results.tsv) shows what changes at the level of entire regions.

## Relevance for DMR interpretation

The [regional re-count](regional_check.py) uses the original coordinates, coverage rule and sample means. Among all 40,497 adult autosomal H2AK119ub intervals the number of positions, mean coverage and effects of both marks match the archived results. The absolute effect discrepancies are below 0.000000001 point. Among 20,109 adult gene intervals, 60 have a different site count and 5,305 have a different mean coverage. A total of 8,053 differ by more than 10⁻⁸ on the fraction scale for the 5mCG effect, and 7,606 for the 5hmCG effect. In only **46 and 8**, respectively, do those differences exceed 0.1 percentage point. The maximum differences were 1.25 and 0.41 points.

I also **corrected my own description of the covariates** in the statistical reassessment. The two P12 models and the adult peak model include sex. The adult gene model also includes batch. The [initial peak reconstruction](../spatial/methods.md) recorded the different commands correctly. My initial [pool-model comparison](../assay_model/methods.md) used sex plus batch for adult pools and compared this to the supplied original p-values, changing both the model for variability and the covariates for peaks. Rerunning with both designs isolates the two changes.

On each fixed autosomal family, the re-estimated original fixed-variance logistic model changes 10 classifications for gene 5mCG, four for gene 5hmCG and **zero** for either mark at H2AK119ub peaks. Adding batch at peaks changes 373 and 314 classifications, respectively. These are differences in either direction, not increases in the total count. Sex-adjusted edgeR and sex-plus-batch edgeR give similar [effects at peaks](README.md). The difference between the adult and P12 results is much larger than this version sensitivity. Comparing stages still requires attention to cohort and pipeline changes.

[Original-versus-new effects and coverage, genes](results/adult_genes_records.tsv.gz) · [Peaks](results/adult_peaks_records.tsv.gz) · [By chromosome](results/adult_release_check.tsv) · [Classification check](results/wald_comparison.tsv) · [Statistics](results/wald_coefficients.tsv.gz) · [Methods](methods.md)


---

# Study - Counts - Methods

<!-- investigations/counts/methods.md -->
# Revisiting the adult CG measurements with counts

[Results](README.md) · [Version identity](versions.md) · [Questions and selection](plan.md) · [Earlier model details](../assay_model/methods.md) · [Exact data links](../../manifests/inputs.tsv)

## Which quantities are comparable?

The new count export has one row per measured CG dyad per library, merged over strands. The position is the 1-based C in the reference CG. For counts M, H, S and C the columns are num_mC, num_hmC, num_modC and num_C. Let N = S + C. M + H ≤ S. The regional methylation measurements use M/N, H/N and S/N. The untyped fraction is (S − M − H)/N. C here means the unmodified count. The quantity called share in this report is H/(M+H). It concerns typed modified calls and does not incorporate the undifferentiated calls.

* At a fixed dyad, M and H are mutually exclusive on a classified observation. At a fixed window, the regional statistics in the [release check](regional_check.py) sum counts over sites before computing each library's fraction. [Site analyses](exact_sites.py) use equal weight for individual CpGs, and also report pooled regional fractions as a sensitivity. Each locus has equal weight in the reported averages. An exact statistical comparison on full peak intervals can differ from an aggregate at the paired 401 bp cores.
* At the regional scale I used the autosomal intervals already tested by the laboratory. Each site has mean coverage ≥10 across the eight adult libraries for this reconstruction. I kept the recovered historical annotation endpoints as written and repeated the [matched annotation method](../assay_model/methods.md). Counts from 380 regions were checked without prefix sums. This fixes the testing universe to compare methods across the same records. It does not re-run every filter the software might apply if the universe were selected anew. Prior rounded and exact means from those commands remain available.
* For a direct biological-unit comparison of means, subtract the control from the mutant group in each sex-by-batch stratum and use the four resulting values for a t interval with 3 degrees of freedom. This accounts for the structure of the collections. There is no inferred animal correspondence between genotypes. For differences between sets of loci, first subtract within a library, then compare between genotype groups. Those intervals condition on the chosen genomic population.
* Every analysis reuses the same Bap1 cohort. The independent arms of a split contain different measured samples, but alternative splits are overlapping. The mouse source and cross-assay relationships are in the [cohort study](../cohorts/README.md).

## Differences between models

I fitted the [archived binomial analysis](exact_wald.py), including its one-count addition in each category per library, with both sex and sex plus batch models. The estimates for 256 randomly chosen regions per mark and model were checked against [statsmodels GLM](results/statsmodels_comparison.tsv.gz). A grouped binomial model measures differences in log odds using counts. Its variance formula can understate differences among the pools. See [the diagnostic on artificial assignments](../assay_model/README.md). All comparisons use the eight pools with four in each genotype, followed by a separate BH adjustment over each specified family of intervals and outcome.

[The R models](inference.R) use edgeR 4.4.0 with the paired success/remaining count design, one sample term per pair, a genotype term and the specified covariates. Quasi-likelihood uses the version 4 small-count calculations with robust estimation. I checked which success and other columns receive the genotype coefficient. See [Chen et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC5747346/) for the paired-count design. Using it on regional counts can mask heterogeneity in coverage and chemistry among the sites. For an alternative I used limma 3.62.1 on equally weighted pool-level percentages and on the arcsine square root of each fraction, with robust variance moderation and a trend in log₁₀(number of sites). Only the percentage model's coefficient is a difference in percentage points. When reporting direction by threshold I use the sign of the fitted coefficient and show disagreements with the raw difference. For descriptive effects I give the mean mutant minus mean control fraction. At genes and peaks, the edgeR calls for the two main measures were concordant in sign with the mean differences.

I restrict the share tests to regions with at least 10 typed modified calls and at least 20% typed modification in every library. This reduces low-denominator issues. It also conditions on the measured levels and can exclude informative positions, including low-methylation regions. Untestable rows inside an analysis family have p = 1. The models do not identify which samples may share tissue across different experimental assays.

[Aggregate tests and effect distributions](results/models.tsv) · [Sex, genes](results/genes_sex_models.tsv.gz) · [Sex and batch, genes](results/genes_sex_batch_models.tsv.gz) · [Sex, peaks](results/peaks_sex_models.tsv.gz) · [Sex and batch, peaks](results/peaks_sex_batch_models.tsv.gz) · [Input order](results/adult_samples.tsv). The q-value for a specific mark at a gene or peak comes from the full eligible population. Counts for smaller subsets condition on those decisions.

## How close is the total effect to zero?

The [equivalence test](interpretation.py) asks about the genotype coefficient of the raw percentage model for S/N. To test an effect strictly inside the interval (−d,+d), take the larger one-sided p-value for the two inequalities. Its unadjusted decision at 0.05 agrees exactly with containment of the 90% interval. To test both a lower share and an effect inside the interval, I take the maximum of that p-value and the one-sided p-value for a lower share. Missing, ineligible and nonestimable simultaneous tests remain in the family at p = 1. This is an intersection-union test. The complementary tests of values above +d or below −d each use a one-sided null. Separate BH adjustments use all 20,109 or 40,497 intervals, for each margin and test. They do not correct across exploratory choices or guarantee an error rate inside a selected subset. The full assay includes three descriptive margins. The [unmoderated OLS comparison](pools.py) shows the importance of shrinkage.

The comparison of quintiles uses the sample-level exact counts at the same gene intervals as in the [P12 sign analysis](../progression/methods.md), with the historical, arcsine or edgeR early screen. Each ranking uses a separate normal P20 acetylation study. The group membership is redefined for each early screen, with no threshold on adult DNA effects. The group intervals refer to the mean phenotype of the chosen genes. The tabulated one-sided equivalence tests here are descriptive and do not correct over this set of follow-ups.

The [peak comparisons](increase.py) operate on full intervals, with a gene-wise analogue in the equivalence study. I resampled all 19 chromosomes 8,000 times for the main risks (seed 88203), and used 10,000 chromosome resamples with the same draw for each comparison between DNA measures (seed 971511). For any raw mean direction I used a numerical tolerance of 10⁻⁷ percentage point. The comparative estimate is the difference between the two frequency differences. A significance cutoff tests both power and effect size. Resampling regions cannot measure uncertainty in these particular animal samples or the peak labels.

## Alternative coverage and the test at the same dyad

[exact_sites.py](exact_sites.py) uses the original [fixed region sets](../dyads/moments.py). Both windows at the same element require at least one position for the relevant comparison, genes and 25 kb bins at least 20. Each support choice uses the same positions in every contributing library. Comparisons include the intersection of the original 16-library grid with the new adult export, complete observations across new adults, and alternatives requiring mean depth ≥10 or minimum depth ≥2, 5 or 10 in all eight adults. The balanced alternative requires at least five observations, at most 60 and no more than a threefold difference between the maximum and minimum. Read weighting uses sum of counts before the ratio within each region and pool. Direct region summaries average the dyad fractions before comparing the groups.

At a fixed dyad, let m and h now denote fractions instead of counts. If reads are independent and categories exclusive, the multinomial sampling covariance of their estimates in one library is −mh/N. When N≥2, the observed product divided by N−1 estimates mh/N. The diagnostic computes the signed change product, adds the sum of these terms multiplied by 1/16 (the squared coefficient for each of eight libraries), and compares with the independent adult batches. A second calculation averages each same-genotype cross-product over distinct libraries, with all between-genotype products included. These tests share biological observations. Agreement supports the relevance of the counting effect. It cannot by itself establish a particular model of biological variation. The [dyad report](../dyads/README.md) interprets the results and compares the paired site effects. A [per-chromosome table](results/site_by_chr.tsv.gz) and [library values](results/site_pools.tsv.gz) underlie [the summary](results/site_results.tsv). The 95% intervals there are delete-one-chromosome t intervals with the observed libraries fixed.

## Reproducing the analysis

After the [common preparation](../../code/core/README.md), the [archived regional recovery](../spatial/legacy.py), the [P12 pool models](../assay_model/methods.md), the [progression study](../progression/methods.md) and the [dyad panels](../dyads/methods.md), run under the workspace. The tests operate on a fixed autosomal testing family. Use new output roots for alternative inputs. The accepted source bytes are checked against the original [parse log](../../logs/adult_exact_export.log) and the [recorded export](../../manifests/adult_quant_command.json). The loop creates one disposable raw matrix per sample and chromosome. Using the per-sample mode of pack_counts.py avoids requiring the adult export to be identical to older tracks. The separate audit tests that assumption and records departures.

~~~bash
source research/code/activate.sh
c="$RESEARCH/investigations/counts"
mkdir -p "$c/results" "$c/figures" "$WORK/scratch/quant" "$WORK/retained/quant/adult"
for id in $("$PY" -c 'from common import qc_samples; q=qc_samples(); print(*q.loc[q.stage.eq("adult"),"sample_id"])')
do
    "$PY" research/code/core/pack_counts.py --sample "$id" --folder "$REPOS/quant_CG_adult"
done
"$PY" "$c/audit.py"
"$PY" "$c/provenance.py"
"$PY" "$c/provenance.py" --from-packed
"$PY" "$c/regional_check.py"
"$PY" "$c/exact_wald.py"
for unit in genes peaks
do
    for cov in sex sex_batch
    do
        "$MARINER/bin/Rscript" --vanilla "$c/inference.R" "$unit" "$cov"
    done
done
"$PY" "$c/interpretation.py"
"$PY" "$c/increase.py"
"$PY" "$c/pools.py"
"$PY" "$c/exact_sites.py"
"$PY" "$c/figures.py"
~~~

The sample order above is also available from `qc_samples()` under [common.py](../../code/core/common.py). The originally executed packer used three workers up to the known identity check. The [recovery record](../../logs/count_recovery.md) explains the interrupted job, the first descriptive summary failure and the scope of the code correction. The completed [audit](../../logs/adult_release_summary.log) verifies the cached chromosome checksums, including the measurement stages in revision a4204d2. For a clean rerun the final script can regenerate all the blocks. I checked both figures after removing an overlap in the equivalence legend. All source files for those two figures are present here.

[Coverage totals](../../logs/adult_quant_provenance.log) · [Packed comparison](../../logs/adult_quant_identity.log) · [Regional counts](../../logs/adult_region_check.log) · [Wald](../../logs/adult_wald.log) · [Genes, sex only](../../logs/adult_genes_sex.log) · [Genes, both](../../logs/adult_genes_sex_batch.log) · [Peaks, sex only](../../logs/adult_peaks_sex.log) · [Peaks, both](../../logs/adult_peaks_sex_batch.log) · [Inference](../../logs/adult_model_estimands.log) · [Changes between effects](../../logs/adult_paired_risks.log) · [Pool-level analysis](../../logs/counts_pooled.log) · [Exact site comparisons](../../logs/exact_signs_part1.log) · [Plots](../../logs/count_figures_revision.log)
