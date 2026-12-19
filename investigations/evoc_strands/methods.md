<!-- investigations/evoc_strands/methods.md -->
# Measuring and checking strand-resolved DNA chemistry

[Results and figure](README.md) · [Changes over development](timing.md) · [Enzyme and transcription tests](specificity.md) · [Original panel preparation](source.md) · [Prespecified and subsequent tests](predictions.md).

## Input and eligibility

[Zara's transfer](../../memory/communications.md) contains only the selected CpGs from the two lab CG Zarr stores. It is 16,632,765 bytes. The checksum is b113e161a59f2407d977e097e885c60fc74efca8ce2b2aa3b5656a2a1fcc949d. The [manifest](results/export_manifest.json) identifies the source archive, reference, dimensions, read order and emitted data per sample. See the [binary format](extract/README.md) and [original control tests](source.md). The mock archive used in local tests was discarded. Only the measured [returned file](input/evoc_strands.zip) supplies outcomes here.

[Verification](verify.py) uses the library labels, control checks, coordinates, mm10 sequence, strand order, library order, previously recorded sums and hashes. The [test at all targets](../../logs/evoc_release.log) recomputes the SHA-256 of the independently summed array of five integer fields for each sample. It separately compares all the chemical counts at every site with [an earlier assembly of the same panel](../em_strands/join.py). The previous supplied positive-control archive and BAM tags agreed for every position and strand. These checks would not by themselves detect a genomic strand swap across the entire delivery. Agreement of signs with the independent pilot, sequence controls and EM at identical positions is additional evidence.

The 211,420 sites use the frozen [EM request](../direction/external_check/README.md) and [sampling rule](../direction/select_targets.py). The grouping is repeated per selection. The adult (P12) pair of controls with batch (suffix) 1 or 2 selects the normal change in a 500 bp window. The remaining batch or suffix supplies control and mutant observations in both sexes. Strong sequence exposure means absolute DNMT3A difference ≥2 in the original score units. The aligned and opposed classes use |A| ≥1 and |TM| ≥0.5. A 21 bp shift, a strong-TET rule and the unaligned plus-minus difference are controls. The disjoint marker groups and the exclusion of their intersection follow the [chromatin definitions](../direction/mixture.md).

A callable count n is num_modc + num_c. The T, M and H numerators are num_modc, num_mc and num_hmc. Their residual T−M−H is untyped. num_total can exceed n. A zero n is missing for that strand. For each site report each strand separately at 100 times numerator divided by n. The ordinary two-strand mean gives equal weight to each strand. It can differ from the previous unstranded ratio of total counts. Each location receives equal weight within a fit, unless explicitly comparing weighted models. The [summary](results/libraries.tsv) includes each count total and the number with both sides supported. The [cohorts](../cohorts/README.md) identify stage, sex, pool and animal overlaps.

* In [chemistry.py](chemistry.py), `each1` and `each3` require the named number of calls on each strand in a given sample. `within1` and `within3` require that in all four pools contributing to an age-by-genotype contrast within one assignment of sex and selectors. `all1` and `all3` require common evidence from every evoC library at that level. The fixed design, units and fit are in [the EM study](../em_strands/methods.md). I tested T, M, H, untyped, the M contribution minus half of T, M minus H, plus-minus log₂ depth ratio, and the difference in the fraction of uncalled observations. [All coefficients](results/estimates.tsv.gz) · [Samples](results/measurements.tsv.gz) · [Fit index](results/fit_index.tsv). In the compressed fit array the 8 orders are 11, 12, 21, 22, each female then male, then the named contrasts, full fit plus 19 omissions, terms, and fields.
* The [R confirmation](recount.R) uses the indexed mm10 FASTA, all 4,096 possible written motifs, the three original workbooks, [combined-strand screen measurements](../em_strands/results/reference_labels.tsv.gz), independent binary readers and QR fits. It agrees on all seven terms to <6 × 10⁻¹² for the 384 primary fits at three depth rules. [Independent comparison](reconcile.py).
* [Observed rates](observed.py) compare the favored strand, the opposite strand, their difference and their mean. Joint support has the same minimum on each strand of every EM and evoC pool. The [lookup of common donors](../cohorts/results/deep_EM_evoC.tsv) enforces the differing column orders. Exclude groups with fewer than 100 observations in any omission of an autosome. Report the average and actual measurements over four sex and batch comparisons after averaging repeated uses of each library. P12 uses the held-out suffix. There is no biological correspondence of suffix across ages. For contrasts involving both ages, show the eight estimates and genomic interval without using the eight as a biological sample size.
* Intervals with a genomic interpretation omit all positions on an autosome and repeat the calculation, including both groups for a difference. With 19 omissions use √18 times their population SD and a 97.5th percentile t multiplier with 18 degrees of freedom. These intervals condition on measured pools. Intervals across four pool pairs use the sample SD divided by two and a t multiplier with three degrees of freedom. Neither interval corrects for exploratory selection or strong departures from exchangeability.

## Products of observed frequencies

[Partition](partition.py) uses H/T, M/T, untyped/T and H/(M+H) where indicated. The common weighting uses the product of the relevant denominators across strands and genotypes. An alternative uses both ages in this product (`weight=both`). Derivatives of a product give the numerator in the absence of any division by small measured fractions. In the H/T case each weighted numerator has one T replaced by H. I verified the identities directly. A diagnostic of what would be expected if each control share is retained uses the residual T_control × H_mutant − H_control × T_mutant on each strand, multiplied by control T on the other strand, then divided by summed products of control T on the two strands. Differences between strands use the same weight. Further diagnostics compare the two strands to a common scaling of T or of 1−T. [Estimates by pool](results/partition_slots.tsv.gz).

[Matched products](weighted.py) and [timing](scale_test.py) require repeated use of a probability within a sample and strand. With b modified calls, h hydroxymethylated and n informative calls, estimate T² by b(b−1)/[n(n−1)] and TH by h(b−1)/[n(n−1)]. The latter identity follows from H being a subset of T. Use the same approach for M and residual. I checked these corrections by enumerating finite multinomials and compared with simple observed products. Opposite strands are treated as separately sampled. Non-independent fragments, genotype-dependent recovery, bias within a site and selection on depth can affect these estimates. The separate EM total removes one repeated measurement without assuming that the two technologies are identical. In that variant the split is of EM total by the evoC shares. [Data and formulas](timing.md).

The [two-variable time check](line.py) expands every determinant into terms between distinct samples and tests collinearity on synthetic data. The extended [rescaling check](scale_test.py) also allows a multiplier varying by CpG. Within the mutant mean T times a mutant gap G, the repeated-strand covariance correction is one half of G₊(1−T₊)/(n₊−1) minus G₋(1−T₋)/(n₋−1) for a measurement G on each side. I subtracted that correction. [Independent R checks](../../logs/evoc_timing_second.log) reconstruct the restricted set, use both archives and evaluate all three estimates. In the early [projected check](../../logs/evoc_scale_part1.log) an array subscript reordered the sample and site axes and stopped on a shape assertion. I separated the axis selection and checked all four columns against their sources. [Initial code](earlier/scale_test_initial.py) supplied the successful separate `flexible` stage. Its calculations are unchanged in the revision.

## Reproduction

Start in the workspace root. For extraction of the zipped data, [the original source note](source.md) describes preparation, version information and technical tests. Ordinary reproduction uses the included measured panel, its extraction specification and the previous [EM preparation](../em_strands/reproduce.md), through `labels.py`, `join.py P39`, the original biochemical tables, mm10, sample metadata and prior count grids. Preserve the included files when re-encoding inputs as binary hashes may change with compression. The two R checks can run from the distributed zip files, cohort and reference labels, indexed FASTA and original public workbooks with the listed private R environment. The additional sequence analysis needs the [independent enzymology tables](../../reviews/strand_biology/methods.md), [RNA analysis](../rna/README.md) and [gene definitions](../../code/core/README.md).

~~~bash
source research/code/activate.sh
d="$RESEARCH/investigations/evoc_strands"
"$PY" -u "$d/verify.py"
"$PY" -u "$d/chemistry.py"
"$MARINER/bin/Rscript" --vanilla "$d/recount.R"
"$PY" -u "$d/reconcile.py"
"$PY" -u "$d/observed.py"
"$PY" -u "$d/partition.py"
"$PY" -u "$d/weighted.py"
"$PY" -u "$d/line.py"
"$PY" -u "$d/scale_test.py" projected
"$PY" -u "$d/scale_test.py" flexible
"$MARINER/bin/Rscript" --vanilla "$d/check_timing.R"
"$PY" -u "$d/context.py"
for m in slopes sides other
do
    "$PY" -u "$d/specificity.py" "$m"
done
"$PY" -u "$d/figure.py"
~~~

[Verified release](../../logs/evoc_release.log) · [Primary](../../logs/evoc_prediction_part1.log) · [R](../../logs/evoc_R.log) · [Reconciliation](../../logs/evoc_matched.log) · [Strand rates](../../logs/evoc_sides_part1.log) · [Share](../../logs/evoc_partition_part1.log) · [Common weighting](../../logs/evoc_weighted_part1.log) · [Two-state test](../../logs/evoc_line_part1.log) · [Scaling](../../logs/evoc_scale_roles_part1.log) · [Joint chemicals](../../logs/evoc_scaled_chem_part1.log) · [R check](../../logs/evoc_timing_second.log) · [Sequence checks](specificity.md) · [Inspected PDF](../../logs/evoc_fig_duplex.log).

The `joblib` import warns that a read-only system path disables multiprocessing. These fits run serially. The R reader noted a patch version difference for Rsamtools, without a numerical discrepancy. Earlier renders and chronology are retained in the execution logs.
