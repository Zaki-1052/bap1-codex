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
