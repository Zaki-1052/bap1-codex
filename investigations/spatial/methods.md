<!-- investigations/spatial/methods.md -->
# How to check the spatial result

## Analysis populations

The [shared preparation](../../code/core/README.md) is required. We used the adult ATAC full-peak DiffBind table in `repos/mariner_hi-c/peaks/diffbind/ATAC_allATAC_diffbind_results_summit_appended_ap.txt`. DiffBind Fold is positive for more accessibility in mutant. All significant autosomal rows with valid summits agree in sign with the mutant minus control log concentration. We used the historical FDR < 0.05 threshold for the labels, without calling other peaks invariant. Methylation did not enter this selection. These sites were selected for adult chromatin change and cannot estimate the frequency of change at random sites.

There are 75,867 original entries including non-autosomes. [Of 74,435 autosomal entries](../../logs/regions_initial.log), 69,836 have a valid unique summit. Among these, 3,925 are losses and 8,583 are gains. Removing full peaks and ±2 kb intervals that touch either blacklist leaves 3,901 and 8,526. Requiring at least one **common** CpG in each of the center and pooled flanks leaves 3,782 and 8,266. The retained losses have 21,241 center and 119,851 flanking CpG occurrences. Some neighboring windows can reuse CpGs. We preserve the number of loci and the number of CpG occurrences separately. The isolated subset removes windows with another valid ATAC summit within 4 kb.

The first screen was exploratory, examining several centered widths and full peaks at H2AK119ub, ATAC and H3K27ac. The [search record](../../memory/hypotheses.md) documents the narrower follow-up made after seeing the 401 and 4,001 bp comparisons. No genome-wide discovery significance is assigned to the spatial result. [First-pass table](results/first_pass.tsv) includes Ring1B and H3K27me3 as well.

## Quantification and statistical unit

The first pass used the mean fraction across common CG positions within each element. The paired analysis, [matched.py](matched.py), subtracts the CpG sums and counts in nested 401, 1,001 and 4,001 bp windows, yielding disjoint windows of absolute distance ≤200, 201–500 and 501–2,000 bases. It recovers integer sums of per-site thousandths before comparing signs. A preliminary floating-point version (Git `a95f96c`) assigned three near-zero differences to a quadrant at ATAC losses. The revised method leaves true ties unassigned. [geometry.py](geometry.py) uses the original thousandths directly. The direction counts refer to point estimates rounded to a precision finer than the input. The threshold analyses also require changes larger than 1, 2 or 5 percentage points.

For each library we average across eligible elements, then compute mutant minus control for the central window, flanks and paired difference. The adult model uses an intercept, genotype, sex and batch. The P12 model uses intercept, genotype and sex. Both are balanced. The unweighted differences equal the adjusted coefficients. The age interaction is the adult genotype contrast minus the P12 contrast, with separate residual variances and a Satterthwaite degrees-of-freedom approximation. These intervals assume independent library units and a linear model with common error variance across genotypes within a stage. Four observations per genotype cannot tightly establish the error distribution. The [stratum sign flips](results/adult_sign_flips.tsv) give all 16 within-sex and batch label assignments for the adult contrast as a sensitivity analysis. They are not a claim that genotype was randomized.

A separate bootstrap resamples 19 autosomes with replacement 5,000 times using seed 70124. Each draw recomputes the equal-locus mean over selected chromosomes, retaining all sites from a draw together. This gives a measure of sensitivity to which chromosomes enter. It holds libraries fixed. Whole-chromosome comparisons also limit the consequences of correlation between overlapping windows. The [batch reproducibility analysis](results/batch_concordance.tsv) estimates each adult contrast separately in each sequencing batch, with two control and two mutant libraries in each. It does not use an external cohort.

[site_panel.py](site_panel.py) enumerates actual reference CpGs in ±5 kb at each included element. [profiles.py](profiles.py) groups them directly by distance and checks the aggregate calculation, then constructs signed 100 bp profiles from −2,450 through +2,449 bp. For equal-peak profiles, each locus with at least one common site in a bin contributes its own mean. The contributing set can vary between bins. The definitive core and flank comparison fixes the set. The plotted sample intervals use group-specific means per library at each position, with the same covariates as above. Profile plots also have [an equal-CpG version in the source data](results/atac_profiles.tsv.gz), and [chromosome-level sums](results/atac_profile_sums_by_chrom.tsv.gz). The initial independent summation agreed within 0.000164 percentage points before rounding was tightened. The main conclusion is unaffected.

WGBS coverage files use 1-based cytosine positions, which can map to the reference G for reverse-strand calls. We merged both strands onto the reference C coordinate of each dyad. The four-library and pairwise analyses take each eligible dyad once per anchor and use its per-sample methylated fraction. They require actual coverage in both members or all four. The library analysis also reports read-weighted fractions and a coverage sensitivity calculation that subtracts expected signal under the pooled adult evoC mean at that library's observed sites. That sensitivity is not independent of evoC. The plain paired analysis is the principal chemistry comparison.

## Reproducing the earlier tables

[legacy.py](legacy.py) uses the upstream control-before-mutant DMR comparisons in the [recorded adult command](legacy/adult_peaks_commands.json) and [gene command](legacy/adult_genes_commands.json). The recent adult full H2AK119ub peak model specifies sex, whereas the gene-body run specifies sex and batch. All 40,987 tested adult peak coordinates match the original DiffBind table. The archived [enrichment table](earlier/102_k119ub_enrichment_fisher.tsv) is reproduced from the exact counts and a two-sided conditional odds-ratio calculation. The default exact intervals condition on the count table and ignore neighboring loci. Replicate-level checks should be used for biological inference.

The gene-body reconstruction follows the lab's [minimum q per symbol](earlier/adult_config.R) separately for 5mC and 5hmC. This can pair distinct coordinates under a repeated label. The genome-interval comparison avoids that join. All 20,969 genes by symbol, 10,775 and 11,484 individual calls, and 6,589 of 8,371 co-significant calls in the principal quadrant agree with the lab. The alternative interval-level count is 6,597 of 8,383. [Full comparison](legacy/legacy_genes.tsv) · [Raw per-library table](legacy/adult_genes.tsv.gz).

The adult H2AK119ub custom analysis was on full peaks. The P12 custom BED contains 401 bp summit windows with inclusive widths and a repeated record among the tested rows. [The log](../../logs/legacy.log) gives counts before deduplication. Do not use a direct cross-age comparison of those two separate selected sets as evidence for an interaction. Our primary analysis uses the same windows across both ages.

## Execution

Start from the workspace root after the [shared stages](../../code/core/README.md). Preserve the original inputs in [this list](legacy/sources.tsv). The first two commands need the persistent source repositories. Later stages read retained matrices or published tables. Run in order.

```bash
source research/code/activate.sh
s=research/investigations/spatial
"$PY" "$s/legacy.py"
"$PY" "$s/matched.py"
"$PY" "$s/site_panel.py" atac
"$PY" "$s/profiles.py" atac
"$PY" "$s/geometry.py"
"$PY" "$s/wgbs.py"
"$PY" "$s/figure.py"
```

[Legacy log](../../logs/legacy.log) · [Paired log](../../logs/paired_precision.log) · [Site generation](../../logs/split_site_atac.log) · [Profiles](../../logs/spatial_profiles.log) · [Composition](../../logs/geometry.log) · [WGBS](../../logs/wgbs_paired.log) · [Figures](../../logs/spatial_figure.log). The full calibration against the separately exported count matrices is a further check.
