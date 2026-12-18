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
