# Study - evoC Strands - Source

<!-- investigations/evoc_strands/source.md -->
# Can the existing evoC data separate the two strands?

**The archived quant exports merge each CpG into a single frequency. The source format can preserve the separate strand measurements.** A cross-chemistry test could identify whether 5mCG, 5hmCG or both account for the adult [EM-seq result](../em_strands/plan.md), and whether that difference is already present at P12. [Predictions before receipt](predictions.md). At this checkpoint the local tests are complete on real controls and a vendor example. No genomic Bap1 strand estimates from evoC are claimed yet.

[Folder for Expanse](extract/README.md) · [Python extractor](extract/evoc_panel.py) · [Coordinates](extract/sites.tsv.gz) · [Checks expected from the previous analysis](extract/spec.json).

## What the source supports

1. The adult and P12 quant exports on EC2 show a single one-based C position with strand `.`. The instrument does not require the original genomic strands to have equal methylation. The [current modality documentation](https://software-docs.biomodal.com/projects/modality/en/latest/cli_tools.html) describes combining strand counts by default and explicitly describes retaining separate measurements. This documents a current product. I tested the stored arrays directly to check the data convention. I did not assume a newer command-line option was present in the previous installation.
2. The v1.5 lab control archive and bundled genomic example are both zipped Zarr v2 groups. Under `arrays` there is a sample vector, one value each for contig, strand and position per observation, and count arrays with dimensions positions by samples. Both stores have coordinate basis 0. In the lab control, all 346 pUC19 positions for each of eight samples agree with the [independently counted BAM tags](../assay_qc/README.md). In the genomic example the test selection contains 29,956 CpGs and recovers each of five counts on both strands for four samples. The E14 example filename says chromosome 19 but its own contig field is 1. The test uses that field. This example is never used for a biological comparison. [Test log](../../logs/evoc_panel_test.log).
3. I found only the control and example stores locally under the relevant synced and mounted directories. The previous exported count manifests point to the two Expanse locations in [spec.json](extract/spec.json). The extractor opens each file in read-only mode, checks the CG context and sample IDs, visits blocks and preserves only the original 211,420 positions, both strands and five counts. The [preparation](prepare.py) fixes a separate checksum for each sample of the merged counts at all target positions before this measurement. There is an exact integer reconciliation opportunity. Missing sites, duplicate strand records and unsuccessful extraction must be distinguished from a covered but unmodified cytosine.
4. The original and synthesized copy used in [duet evoC](https://biomodal.com/products/duet-evoc/) for base resolution do not supply a joint observation of both natural genomic strands. Comparing frequency estimates at two consecutive positions cannot identify which calls belong to one original genomic duplex.

## Reproduction on EC2

Install in a separate environment. The test uses the NumPy, Zarr and numcodecs versions recorded in the lab's modality environment file under `repos/mariner_hi-c/envs/modality.yml`. The local Python is 3.12.16, the original was 3.11.14. [Dependency list](../../environments/evoc-strand-packages.txt) · [Installation](../../logs/strand_zarr_install.log) · [Panel generation](../../logs/evoc_panel_inputs.log).

~~~bash
source research/code/activate.sh
d="$RESEARCH/investigations/evoc_strands"
"$PY" -m venv "$WORK/environments/evoc_strands"
z="$WORK/environments/evoc_strands/bin/python"
"$z" -m pip install -r "$RESEARCH/environments/evoc-strand-packages.txt"
"$PY" "$d/prepare.py"
"$z" "$d/check.py"
~~~

[The test](check.py) needs the [common count grids](../acquisition/reproduce.md), previously supplied [adult and P12 exports](../counts/versions.md), [pUC19 measurement](../assay_qc/puc19_cg.tsv.gz), the [EM-seq site panel](../direction/external_check/sites.tsv.gz) and the lab control and example archives named in the code. The final test uses an artificial split of the already known merged counts to check the whole export code. It includes alternate sample order, reversed rows, odd blocks that straddle dyad boundaries and both coordinate origins. It has no scientific meaning beyond this software test. The fixtures stay in temporary private scratch.


---

# Study - evoC Strands - Specificity

<!-- investigations/evoc_strands/specificity.md -->
# What else follows the strand direction?

**Several enzyme profiles reproduce the direction of the T change. A prediction about the ordering of TET-favored sequences failed. The association extends to intergenic DNA.** These [follow-ups](predictions.md#how-specific-is-the-sequence-association) use the already studied Bap1 measurements. The choice of additional enzyme data came from [an independent review](../../reviews/strand_biology/README.md).

## Related enzyme profiles

I repeated the original all-library, ≥1 call per strand analysis at 78,951–83,323 normally gaining CpGs per selection. The first five models below include a constant, three competing scores and +21 bp A and TET negative controls. The last two include separate TET3 loss and net gain scores. [All fitted terms](results/specific_slopes.tsv.gz) · [Counts](results/specific_slopes_support.tsv.gz).

| Alternative to the original fit | Change in total modification strand slope, points per SD |
|---|---:|
| Original | −1.444 [−1.539,−1.349] |
| Continuous DNMT1 rate with methylated opposite cytosine | −1.371 [−1.470,−1.272] |
| With hydroxymethylated opposite cytosine | −1.302 [−1.401,−1.203] |
| With unmodified opposite cytosine | −1.387 [−1.480,−1.295] |
| Alternate DNMT3A reaction and continuous DNMT1 | −1.365 [−1.483,−1.248] |
| Original DNMT3A with TET3 cellular responses and continuous DNMT1 | −0.996 [−1.077,−0.915] |
| Alternate DNMT3A with the two cellular responses and continuous DNMT1 | −1.079 [−1.189,−0.968] |

The M, H, T and depth outcomes are fitted separately. I preserved the original conditional model for comparison. In the table the response is T and the reported coefficient is always the one for the indicated DNMT3A profile. The reference SD differs between assays. The continuous DNMT1 values use the log of the published substrate rates. The alternative DNMT3A values use empirical means for an oriented six-base sequence. In [a DNMT3A-only preparation](../../reviews/strand_biology/enzymes.md), the opposing profile indicates strong sequence preference but the conditional fit *also assigns a positive coefficient to DNMT1*. That is direct counterevidence to treating the model as a list of enzyme contributions. The alternative preparation has an unresolved orientation and repeat discrepancy. It does not replace the original score.

Gao et al.'s [Supplementary Table 1 and Fig. S9](https://doi.org/10.1038/s41467-020-17109-4) clarify another limitation. The main high-coverage CG experiments used hemimethylated substrate. In Fig. S9 the sequence preferences on methylated-partner and unmodified-partner substrates at NNCGNN correlate at 0.83 for DNMT3A and 0.91 for DNMT3B. I inspected both the table and figure. The orientation in our analysis cannot tell us which side a writer targeted first.

At strong A, restricting to 2,860–2,993 sites where the two cellular TET3 score differences are each under 0.5 SD gives a decline of **2.48 points** [1.89,3.06] in the T gap. Requiring a strong preference by the alternate DNMT3A measurement alone gives −3.37 [−3.62,−3.13] in the independently defined group of 22,861–24,038 CpGs. The decline extends beyond a single lookup table.

## A sequence-specific prediction that did not transfer

[Ravichandran et al.](https://doi.org/10.1126/sciadv.abm2427) measured the response to induction of a TET3 catalytic domain in cycling mouse embryonic stem cells. [The separate reanalysis](../../reviews/strand_biology/tet.md) measured the difference in ACE protection after induction. ACGA and CCGA gained more than their reverse complements, whereas CCGT gained less. I asked about the same signed contrast in *observed adult control H* in neuronal regions of normal gain. These are different biological and chemical comparisons.

| Oriented central four bases vs reverse complement | CpGs per selection | Adult H gap, points | Mutant change in H gap |
|---|---:|---:|---:|
| ACGA vs TCGT | 9,013–9,446 | +1.10 | +0.38 |
| CCGA vs TCGG | 10,584–11,314 | +4.49 | −0.22 |
| CCGT vs ACGG | 12,315–13,028 | +2.30 | −0.52 |

The control CCGA gap exceeds CCGT by 2.19 [1.94,2.43]. The ACGA gap is **1.21 smaller** [0.81,1.60], the reverse of the prediction. CCGT has the opposite sign from the stem-cell change. These data do not support using the response to that induction as a direct readout of the normal neuronal H profile. Different sequences, total modified fractions and substrate availability can all affect the result. [Sequence measurements](results/specific_sides.tsv.gz) · [Denominators](results/specific_sides_support.tsv.gz).

## Gene direction and nearby CpGs

I annotated CpGs at least 1 kb inside a single GENCODE vM25 protein-coding gene and inside the corresponding vM10 gene used for our RNA analysis, with consistent chromosome and strand. The expressed set required an average ≥100 normalized counts across the seven control libraries. This threshold is a selection by RNA abundance, unrelated to a differential-expression threshold. I used <10 for a low-count sensitivity, with the remainder separate. The distant group required a distance of >10 kb from overlapping any vM25 gene interval, subject to BED endpoints. The original T slope shift was −1.21 [−1.36,−1.06] among 27,488–28,488 sites in 2,182–2,211 expressed genes, and −1.47 [−1.64,−1.30] at 23,866–25,464 intergenic sites. Some independent transcription and annotations may be missing.

I matched the same reference 8-mer under both gene orientations. Each occupied word contributes weight equal to the smaller count, divided equally within each side. Half of the difference between plus-minus strand gaps when genes point forward and when genes point backward estimates the mean coding-minus-template difference for this word-balanced group. The matched mass was 9,685–10,080 per orientation. This gave +0.10 [−0.12,+0.32] for T in adult controls and −0.18 [−0.41,+0.05] for the genotype difference. A small M contrast remained (adult +0.25, effect −0.29). These choices cannot settle the direction of expression-related H asymmetry in all genes.

[Emperle et al.](https://doi.org/10.1093/nar/gkab600) reported more co-modification of particular pairs of cytosines separated by nine or twelve *intervening* bases. At 11 or 14 bp between forward C positions, I contrasted nearest neighbor to the right with nearest neighbor to the left, excluding ties and matching the central 8-mer as above. The comparisons had 730–784 units of matched mass per direction. The expected inward preference was unclear. Half the difference between reference strand gaps in adult control T was +0.09 [−0.90,1.08] and the mutant effect was +0.03 [−0.74,0.79]. At offsets 7–8 the corresponding values were +0.08 and −0.08. Other distances, four-base matching and further matching on number of CpGs within 100 bp are in the [full results](results/specific_other.tsv.gz) and [support](results/specific_other_support.tsv.gz). `8gc` denotes the local CpG-count bins 0–1, 2–3, 4–7, 8–15 and ≥16 additional CpGs. Even an exact zero would not exclude cooperative methylation of both sites on individual molecules.

[Annotation](context.py) · [Per-position data](results/context.parquet) · [All scores](results/alternative_profiles.tsv) · [Implementation](specificity.py) · [First attempt with wrong column suffixes](../../logs/evoc_context_part1.log) · [Verified field names](../../logs/evoc_annotation_part1.log) · [Model](../../logs/evoc_specific_slopes_part1.log) · [Sequence classes](../../logs/evoc_specific_sides_part1.log) · [Alternative axes](../../logs/evoc_specific_other_part1.log) · [Reproduction](methods.md).


---

# Study - evoC Strands - Methods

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
