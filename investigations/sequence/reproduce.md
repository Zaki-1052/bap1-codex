
<!-- investigations/sequence/reproduce.md -->
# Reproducing the sequence studies

## Dependencies

Use the research root and [environment](../../code/activate.sh), with the [DNA grid and all 16 counts](../counts/methods.md), [control low regions and cortical series](../valleys/methods.md), [P20 gene ranks](../progression/methods.md), [genome-wide common windows, read profiles, He files and the windows panel](../acquisition/reproduce.md) and the [Purkinje counts and 40-mer index](../tet_reference/reproduce.md). The [lab EM-seq control data](../assay_qc/README.md) are needed only for the comparison with the published assay. Each step uses existing data products. It is unnecessary to remap a genome if these products exist and their hash checks pass. Keep working files outside the downloadable project.

Use the current checksums in the results folder when working with the synchronized inputs. The exact execution labels, successes, interrupted attempts, and individual stage commands are under [logs](../../logs/). The working cache entries in `work/retained/sequence` use the exported analysis stage as their key. Run on a new working root to regenerate with modified code. Resume checks for stages with checkpoints compare hashes and source metadata. Large public archives are not distributed.

## Source measurements and common coordinates

Obtain public article XMLs with [get_papers.py](../../literature/get_papers.py) if not already present. The identifiers used here are those in the [kinetics](../../literature/kinetics.tsv), [de novo](../../literature/dnmt_sequence.tsv), [maintenance](../../literature/maintenance_sequence.tsv) and [control methods](../../literature/emseq_bias.tsv) literature records, plus PMC9295050. The published TET and methyltransferase files are supplements to these specific XMLs. If an archive version changes, inspect it against the source tables and checksums before use.

~~~bash
source research/code/activate.sh
d="$RESEARCH/investigations/sequence"
mkdir -p "$d/results" "$d/figures" "$WORK/retained/sequence"
"$PY" "$d/sources.py"
"$PY" "$d/dnmt_source.py"
"$PY" "$d/dnmt1_source.py"
"$PY" "$d/preferences.py"
"$PY" "$d/grid.py"
"$PY" "$d/cross_assembly.py"
"$PY" "$d/lambda_control.py"
~~~

[Sources](../../logs/sequence_tables.log) · [Gao](../../logs/sequence_dnmt_tables.log) · [Maintenance](../../logs/sequence_maintenance_source.log) · [Scales and tests](../../logs/sequence_scores_v2.log) · [Grid](../../logs/sequence_grid.log) · [Sequences in the two assemblies](../../logs/sequence_assembly.log) · [Technical control](../../logs/sequence_lambda.log).

## Main outcomes and alternatives

~~~bash
for set in lab sensitivity
do
    "$PY" "$d/populations.py" "$set"
    "$PY" "$d/summarize.py" "$set"
done
"$PY" "$d/contrasts.py" lab
"$PY" "$d/published.py"
"$PY" "$d/summarize.py" published
"$PY" "$d/matched.py"
"$PY" "$d/summarize.py" match
"$PY" "$d/support.py"
"$PY" "$d/summarize.py" selection
"$PY" "$d/test_moments.py"
for depth in 3 8
do
    "$PY" "$d/cross_moments.py" "$depth"
    "$PY" "$d/moment_summary.py" "$depth"
done
"$PY" "$d/verify_pairs.py"
for contrast in main external depth5 strong
do
    "$PY" "$d/pairs.py" "$contrast"
    "$PY" "$d/paired_summary.py" "$contrast"
done
~~~

* [Lab coefficients](../../logs/sequence_lab_summ.log), [direct differences](../../logs/sequence_lab_contrasts.log), [sensitivity](../../logs/sequence_sensitivity_summary.log), [other studies](../../logs/sequence_public_summ.log), [control matching](../../logs/sequence_matched_summary.log), [selection audit](../../logs/sequence_support_summary_part1.log).
* [Cross-product validation](../../logs/seq_moment_validation.log), [depth 3](../../logs/seq_moment_report.log) and [depth 8](../../logs/seq_moment_report_deep.log). [Pair check](../../logs/sequence_pairs_verified.log), [primary pair effects](../../logs/seq_pairs_overview_part1.log), [public pair effects](../../logs/seq_pairs_public_overview.log). The first main and depth 5 pair summarizations of raw positions stopped with status 143 and resumed on verified complete chromosomes. [Main](../../logs/sequence_pairs_main_status.tsv) · [Depth 5](../../logs/seq_pair_depth5_status.tsv).
* The `*_support.tsv.gz` files give per-chromosome window and position counts. The corresponding `*_files.tsv` records identify retained sufficient statistics in `work/retained/sequence/<stage>/`. Each matrix contains centered predictor cross-products, products with the sample-by-outcome array, and weighted sums. [Functions and validation](slopes.py). The `*_effects` tables include both assay effects and coefficients. The model label `level` is the matched group mean. Fields `P12`, `adult` are mutant minus control. `normal` and `mut_age` are late minus early. The interaction subtracts early genotype from adult genotype. [Four lab groups and pool offsets](../acquisition/results/libraries.tsv).
* `published_observed` contains per-source raw levels or slopes. Order within each source is zero-based. For Li, P39 control 1,2 then cKO 1,2, then P0 controls 1–6 and cKO 1,2. Gu labels use WT, 3a1KO, 3a2KO and 3a1dN in that order with two measurements each. The combined panel lists Gu first then Li. He alternates WGBS and combined TAB, first mice 1 and 2 at 7 weeks then the same ordering at 79 weeks. Depth columns follow the same order. Purkinje cells alternate oxBS and BS for TKO, WT1 and WT2, then the six depths. The four-channel variants retain only the indicated WT. See [published.py](published.py) and [summarize.py](summarize.py).
* `pairs_<setting>_chrom` contains counts and every sum for the [paired diagnostic](methods.md#a-direct-test-of-the-odds-restriction). High and low refer to sequence class, 0 and 1 to the comparison's two states. The four early/adult assignments use the first and second character of the split field for control selection. `00` and `batch` are the sex and batch alternatives where no control screen is used. `depth5` requires at least five observations per CpG per lab library. `strong` uses one SD as the high or low threshold. [Omitted small groups](results/pairs_strong_unsupported.tsv).

## Gu whole-tissue extension and control audits

The [original series metadata](../ring_dna/results/external_files.tsv) and data in the other investigations must already exist. Indexing and short-read alignments use the private or shared packages indicated below. Verify the [shared environment prescription](../../setup/README.md) on another machine. All VDB and Bismark processes use the lab prefixes read-only via `conda run`, with scratch, HOME and temporary output pointed to the workspace. The initial PMC workbook lookup failed because the NIH manuscript data package lacked the supplement. Use the successful publisher lookup.

~~~bash
"$PY" "$d/gu_tissue.py" runs
"$PY" "$d/gu_supplement.py"
"$PY" "$d/gu_ena.py"
"$PY" "$d/gu_tissue.py" transfer
"$PY" "$d/tissue_matrix.py"
"$PY" "$d/tissue_compare.py"
"$PY" "$d/summarize.py" tissue
"$PY" "$d/gu_prefix.py" first
for target in check_em stream_controls
do
    g++ -O3 -std=c++17 -Wall -Wextra -I"$MARINER/include" "$d/$target.cpp" \
        -L"$MARINER/lib" -Wl,-rpath,"$MARINER/lib" -lz -o "$WORK/retained/sequence/gu/$target"
done
"$PY" "$d/gu_call.py" sorted_first
"$PY" "$d/gu_call.py" whole_first
bash "$d/bismark.sh" index
bash "$d/bismark.sh" SRR16892995
bash "$d/bismark.sh" SRR13360092
"$PY" "$d/stream.py" --slots prefix --only SRR16892995 SRR13360092
"$PY" "$d/gu_validate.py"
"$PY" "$d/em_bismark.py"
"$PY" "$d/stream.py" --slots prefix
"$PY" "$d/em_controls.py" prefix
~~~

[Run IDs](../../logs/seq_gu_metadata.log) · [Publisher supplement](../../logs/seq_gu_table.log) · [Cortical ratios](../../logs/seq_gu_transfer.log) · [Grid](../../logs/seq_gu_context_part1.log) · [Tissue results](../../logs/seq_tissue_summary_part1.log) · [Two independent exports](../../logs/seq_gu_exports_checked.log) · [Bismark audit](../../logs/seq_bismark_compare.log) · [Initial sample](../../logs/seq_gu_prefix_effects.log).

The following checks are complete. In this run, each material is a separate process with the prefix, quarter, half and last-quarter labels. Single-worker serial execution produces equivalent source ranges. The first chromosome-strand scan and first pair were checked before attempting the full cohort. The [finished measurements](gu_results.md) include 16 libraries and all four control blocks per library.

~~~bash
"$PY" "$d/stream.py" --slots quarter half last_quarter
"$PY" "$d/em_controls.py" quarter
"$PY" "$d/em_controls.py" late
"$PY" "$d/em_controls.py" final
g++ -O3 -std=c++17 -Wall -Wextra "$RESEARCH/investigations/tet_reference/code/full_map.cpp" \
    -lz -o "$WORK/retained/sequence/gu/genome"
"$PY" "$d/em_genome.py" all
"$PY" "$d/strand_signature.py" complete
"$PY" "$d/gu_report.py"
~~~

[Whole cortex status](../../logs/seq_gu_whole_ranges_status.tsv) · [Sorted series status](../../logs/seq_gu_sorted_ranges_status.tsv) · [Mouse strand scan](../../logs/seq_strands_status.tsv) · [First pair](../../logs/seq_strand_first_pair.log) · [All samples](../../logs/seq_gu_all_strands_status.tsv) · [Late blocks](../../logs/gu_remaining_late_part1.log) · [All blocks](../../logs/gu_remaining_final_part1.log) · [Display and independent slope verification](../../logs/gu_fig_final.log). I inspected the final PDF.

## Separating amount and composition

Use the common grid, both external He data channels and the [window annotations](../acquisition/annotation.py) prepared on all qualifying regions. The calculations use two scripts, with the testing and reporting modes of the second separately callable.

~~~bash
source research/code/activate.sh
d="$RESEARCH/investigations/sequence"
"$PY" "$d/decompose_report.py" verify
for exposure in lab He
do
    "$PY" -u "$d/decompose.py" "$exposure"
    "$PY" -u "$d/decompose_report.py" "$exposure"
done
"$PY" "$d/plot_composition.py"
~~~

[Lab](../../logs/seq_decompose_lab_status.tsv) and [He](../../logs/seq_decompose_he_status.tsv) computation · [Verification](../../logs/sequence_dec_verified.log) · [Lab summary](../../logs/seq_dec_lab_results.log) · [He summary](../../logs/seq_dec_he_results.log) · [Inspected figure](../../logs/seq_dec_figure.log). The full compressed statistics and indexes for both systems, named `decomposition_*.npz` and `decomposition_*_index.tsv.gz`, are included in results. The two `ineligible` files are empty because every planned group that occurred met the support criterion. Age-specific bands with no possible observations are absent by construction. A 20 point loss cannot end above 80% total. The spatial controls and He measurements share the same mm10 CpG frame.
