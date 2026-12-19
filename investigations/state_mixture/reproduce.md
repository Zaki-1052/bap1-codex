<!-- investigations/state_mixture/reproduce.md -->
# Reproduction and data guide

[Main report](README.md) · [Methods](methods.md) · [Execution record](progress.md) · [Inputs and hashes](results/inputs.tsv) · [Table and figure catalog](results/catalog.tsv) · [Retained products](results/retained.tsv)

## Starting material

From the workspace root, use [the shared activation file](../../code/activate.sh) and the [private environments](../../environments/). The executed Python versions were Python 3.12.16, NumPy 2.3.5, pandas 2.3.3, PyArrow 20.0.0, SciPy 1.18.1 (bundled HiGHS 1.12), Matplotlib 3.11.2 and pysam 0.24.1. The [R record](logs/fine_1.log) includes SummarizedExperiment 1.36.0, Matrix 1.7-4 and data.table 1.17.8 in the private mariner prefix. No new software was installed.

1. Recreate the [normal single-cell reference](../lineage/methods.md) through metadata and the archived matrix. The three public source files are in `$WORK/downloads/lineage`. The 466-group matrix `$WORK/retained/lineage/counts.i4` and `samples.tsv` are intermediate starting files. The [public file locations](../lineage/results/reference_sources.tsv) and [primary methods](references.md) identify the release. The atlas coordinate and filter table travels with the research record.
2. Prepare the original [ATAC fragment files](../fragments/README.md) at `$WORK/retained/fragments/original/ATAC{ctrl,mut}{1..6}.parquet`. I require the source column of [the ATAC rows](../acquisition/results/counts_base.tsv) to match these fragment hashes. The SHA-256 column for downstream 250 bp bins identifies a different product.
3. Prepare the [historical visibility masks](../masking/README.md) through the FASTA comparison, including `$WORK/retained/masking/chrN.npy` for each autosome and indexed `$WORK/reference_data/mm10_full/mm10.fa`. The [sequence manifest](../masking/results/sequence.tsv) tracks hashes for each packed mask and full-genome sequence. See [full FASTA hashes](../masking/results/reference_checks.tsv).
4. The source [candidate tiles and early-only summits](../acquisition/reproduce.md) are already in the downloaded research project. Regenerating these requires the upstream common grid, segment and assay stages. I check the saved screen values and histone flags independently, and use the earlier work as the source of the DNA measurements. No raw DNA processing is required to run this comparison on the supplied source tables.

A relocated project can set `ASTRA_ROOT`, `RESEARCH`, `WORK`, `PY` and `MARINER` before invoking the scripts. The raw fragment paths recorded under the original workspace root are remapped through `WORK`. Use a separate copy for regeneration. Analytical outputs use stable paths so a repeat will replace the output tables. The [stage runner](code/run.sh) creates a new numbered log on each attempt and records command, source checksums, working directories, available disk, time, warnings and exit status. It limits virtual memory to 17.5 GiB. The [project settings](code/common.py) and [environment](code/environment.sh) restrict native parallelism, cache and temporary locations. The actual runs used two logical CPUs in total, with single-threaded calculations. The R imports should run one at a time. Matrix extraction is the largest memory requirement.

## Commands

The [full script](code/rebuild.sh) gives the analytical order and exact stage arguments. I ran the component commands in this project, including independent checks after resolving failures. This grouping is supplied for a fresh rerun.

```bash
source research/code/activate.sh
d="$RESEARCH/investigations/state_mixture"
bash "$d/code/rebuild.sh" full
```

To draw all three figures from the distributed numerical results, the smaller command is sufficient. It does not read the original paired alignments or R object.

```bash
source research/code/activate.sh
d="$RESEARCH/investigations/state_mixture"
bash "$d/code/rebuild.sh" figures
```

For any individual stage, pass its script name and arguments to `run.sh`. For example, after the marker summaries exist, this runs the primary bound calculation with female selection and male profile estimation.

```bash
bash "$d/code/run.sh" bounds.py main F
```

## Navigation

The [catalog](results/catalog.tsv) lists every measurement table and figure, its generating script, corresponding log, size, dimensions and SHA-256. Gzip headers, PDFs and elapsed-time fields can change on rerun. Compare analytical values and memberships. If working with gzipped TSV in pandas, request `dtype={'split':str}` where applicable. The following are the most useful starting points.

| Stage | Input or index | Outputs to inspect |
|---|---|---|
| Source checks | [audit](code/audit.py), [count](code/count.py), [independent recount](code/audit_response.py) | [Bulk samples](results/bulk.tsv), [normal states](results/states.tsv), [coverage](results/support.tsv), [fragments](results/count_checks.tsv), [full recount](results/endpoint_recount.tsv) |
| Element assignment | [panels](code/panels.py), [source windows](code/source.py) | [Element index](results/elements.parquet), [membership](results/panels.parquet), [source mapping](results/source_mapping.parquet), [all group means](results/effects.tsv.gz), [contrasts](results/contrasts.tsv.gz) |
| Scope and regional influence | [scope](code/scope.py), [recurrence](code/recurrence.py), [refitting](code/refit.py) | [Original windows](results/source_ratios.tsv.gz), [site directions](results/element_signs.tsv), [ratios](results/recurrence.tsv), [influence](results/ring_influence.tsv.gz) |
| Distant markers | [model](code/model.py), [exchange](code/exchanges.py), [diagnosis](code/diagnose.py) | [Reference panel signals](results/normal.tsv.gz), [bulk counts](results/libraries.tsv.gz), [single substitutions](results/single_exchange.tsv.gz), [absolute fits](results/absolute.tsv) |
| Feasible mixtures | [linear programs](code/feasible.py), [bounds](code/bounds.py), [extra states](code/joint.py), [observed baseline](code/empirical.py), [control marker limits](code/marker_caps.py) | [F target limits](results/prediction_pairs_main_F.tsv.gz), [M target limits](results/prediction_pairs_main_M.tsv.gz), [additional profiles](results/joint.tsv.gz), [control template](results/control_predictions.tsv), [weak control constraint](results/level_weights.tsv) |
| Profile matching | [weighting](code/weighting.py), [comparisons](code/match.py), [held-out reference](code/heldout.py) | [Main](results/match_reference.tsv.gz), [with control ATAC](results/match_control.tsv.gz), [variants](results/match_sensitivity.tsv.gz), [limits](results/matched_range.tsv) |
| Joint within-library ratios | [product relaxation](code/paired_lp.py), [calibration](code/calibration.py), [independent check](code/certify.py) | [Main](results/paired_primary.tsv), [sensitivity](results/paired_sensitivity.tsv), [synthetic controls](results/ratio_calibration_counts.tsv), [inequality checks](results/proof_checks.tsv) |
| Shared signal | [projection](code/projection.py) | [Fractions](results/projection.tsv), [control scaling](results/projection_calibrated.tsv), [external transfers](results/projection_transfer.tsv) |
| Developmental markers | [age](code/age.py), [direct comparison](code/age_direct.py), [marker fit](code/distant.py), [feasible examples](code/witness.py) | [State markers](results/age_markers.tsv.gz), [direct effects](results/age_direct.tsv.gz), [disjoint markers](results/age_disjoint.tsv), [predictions](results/witness_predictions.tsv) |
| Cell weights and support | [quartiles](code/fine.R), [cell weighting](code/cell_design.py), [profiling](code/cell_profiles.R), [reselection](code/cell_recheck.py), [sparse subset](code/anchor_matrix.R), [reassignment](code/precision.py) | [Balance](results/cell_balance.tsv), [reselection](results/cell_reselection.tsv), [support sensitivity](results/reassigned_summary.tsv) |
| Opposite trajectory example | [direction](code/opposite.py), [four groups](code/crossed.py), [recovery](code/recovery.py) | [Observed](results/opposite.tsv), [normal](results/opposite_profiles.tsv.gz), [crossed](results/crossed.tsv.gz), [transfer thresholds](results/recovery_extremes.tsv) |
| Display and verification | [main figures](code/figures.py), [direction figure](code/counterfigure.py), [verification](code/verify.py) | [Figures](figures/), [final checks](logs/verify_1.log) |

## Column and file conventions

* `G` and `L` denote a normal gain or loss of total modified CG. `R` denotes the separate early-only RING1B design. In the first two designs `both` means both histone increases and `acloss` means reduced acetylation. A trailing `D` before the separator designates distal. In the four-way comparison the letters `B` and `A` replace `both` and `acloss`, with overlapping labels removed. `R_gain` and `L_both` each have 69 atlas elements in the first split. They share zero.
* `panel_id` joins the panel membership, libraries and reference profiles. In the raw count tables, `id` is the zero-based row of `elements.parquet` for an atlas panel, or of the corresponding source table for a tiles or ring panel. In source mapping, `row` is the zero-based row position in the source table. The field also named `row` in the original RING1B file has a different meaning. The full matrix index is `order`. All genomic positions here use zero-based mm10. For weighted results use `fit_id` or `fit` within that analysis. Weight files retain exact original indices and weights for the reported principal fits. Some intermediate held-out background weights are regenerated by the scripts.
* `train` is the normal series that selected or balanced elements. `ref`, `reference`, `test` or `normal_test` is the series used for estimating normal signals, depending on the table. `both` pools counts. `bulk_test` refers to the laboratory ATAC collection. `lo` and `hi` usually vary the laboratory biological libraries, `chr_lo` and `chr_hi` vary chromosomes. The recurrence table uses chromosome intervals throughout. See each method for the conditioning assumptions. A missing maximum due to zero reference support or a ratio outside an attainable range is not evidence for a zero effect.
* `permutations` counts assignments meeting the stated criterion. There are 400 with both collections and 20 in a single collection. The analysis is exploratory. The number of loci, alternative definitions, reference nuclei or model fits does not increase the biological sample size.
* The retained directory `$WORK/retained/state_mixture` holds [five regenerable arrays](results/retained.tsv). `fine.i4` has 24 rows of 261,642 little-endian int32 peak totals in [quarter order](results/pseudotime.tsv). `cell_profiles.f8` has 82 rows of 261,642 little-endian float64 normalized values in [cell-profile order](results/cell_profiles.tsv). The three `diff_*` files are the CSC pointers, row indices and one-byte counts for the 50,091 × 4,437 matrix used by the reassignment check. The [R extractor](code/anchor_matrix.R) identifies its rows and columns. These arrays need not accompany the project for reading or figure regeneration.

## Verification

The [first audit](logs/audit_1.log) checked the common reference order, masks, actual sample metadata and all nearest-element assignments. The [second raw calculation](logs/audit_response_1.log) independently reconstructed the histogram of shifted ends and reproduced all 3,096,624 autosomal element-by-sample counts. The [independent ratio calculation](logs/certify_1.log) read those counts and normal profiles, reconstructed the reported contrasts and checked the numerical certificates. [Known-mixture calibration](logs/calibration_1.log) addresses sensitivity under explicit assumptions. [Corrections and inspections](progress.md) preserve the errors encountered and the distinction between computational agreement and independent biological evidence.
