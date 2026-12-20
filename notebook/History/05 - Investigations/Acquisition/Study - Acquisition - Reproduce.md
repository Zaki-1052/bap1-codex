<!-- investigations/acquisition/reproduce.md -->
# Reproduce the control-defined DNA and chromatin study

[Question and observations](README.md) · [Methods](methods.md) · [Order of predictions](predictions.md) · [Inputs](../../manifests/inputs.tsv) · [Retained products](../../manifests/retained_files.tsv)

Start at the workspace root, with the two private environments in [the environment record](../../environments/) and roots supplied via [activate.sh](../../code/activate.sh). The lab sources and externally acquired data do not travel with the small summary files. On another machine, extract to equivalent roots or adjust the variables. Use a separate copy of research and a fresh work area when repeating. Some expensive intermediates have completion records checking source and code identity and should be regenerated if those change.

1. Prepare the [common grid, masks, 50 bp tracks, WGBS pilot and annotations](../../code/core/README.md) and [exact adult export](../counts/methods.md). The full grid calculation also uses the [RING1B common-support table](../ring_dna/methods.md), [mask files](../masking/README.md) and segment-level [control DNA calls](../valleys/methods.md).
2. For the chromatin studies prepare the [61 primary and supporting libraries](results/counts_base.tsv) using the [laboratory alignment study](../fragments/README.md), the [RING1B, early and adult H3K27me3 source stages](../polycomb/workflow_notes.md), and [summit counts](../valleys/chromatin.md). Follow the [single-cell reference](../lineage/methods.md) through creation of `gc_cpm.parquet`. The independent reference mapping uses the mm9 chains and sample inventories in [the RING1B study](../ring_dna/methods.md).
3. For the general numerical procedure, each command below can be prefixed with `bash research/code/logrun.sh NEW_LABEL` after sourcing the environment. Use a unique log label. The actual records in [logs](../../logs/) include the original full command and direct script hashes. The mapping, compilation and tabulation stages run on the instance. No scheduler is required.

## Core comparisons

~~~bash
source research/code/activate.sh
d="$RESEARCH/investigations/acquisition"
mkdir -p "$WORK/retained/acquisition/tiles" "$WORK/retained/acquisition/reads" "$d/results" "$d/figures"
"$PY" "$d/tiles.py"
"$PY" "$d/trajectory.py"
"$PY" "$d/shortfall.py"
"$PY" "$d/exchange.py"
"$PY" "$d/balance_age.py"
"$PY" "$d/calibrate.py"
"$PY" "$d/ageweights.py"
"$PY" "$d/plot_age.py"
~~~

[Window QC](../../logs/acquisition_tiles.log) · [Age and genotype contrasts](../../logs/acq_trajectory.log) · [Relative change](../../logs/acq_shortfall.log) · [Label swaps](../../logs/acq_exchange.log) · [Uncorrected match](../../logs/acq_age_matching.log) · [Third-pool calibration](../../logs/acq_endpoint_calibration.log) · [Every weight](../../logs/acq_age_weights.log) · [Figure](../../logs/acq_age_plot_colors.log). The joblib multiprocessing warning refers to use of serial mode on this system. Both model families finished. The first plot attempt rejected the abbreviated string `ctrl` as a prefix of `control`. The corrected version explicitly maps both genotype names, checks every sample and compares the averages with the matched models.

## Independent source check

The separate validator uses the htslib in the private R prefix, its Tabix index reader, and the original DNA count files. The system g++ 7.5 did not supply the required C++17 header. The [private g++ 15.1 invocation](../../logs/acq_build_private.log) performed the successful build.

~~~bash
q="$RESEARCH/reviews/acquisition"
out="$WORK/retained/acquisition/recount"
mkdir -p "$out"
"$MARINER/bin/x86_64-conda-linux-gnu-g++" -std=c++17 -O3 -Wall -Wextra -I"$MARINER/include" \
    "$q/recount.cpp" -o "$out/reader" -L"$MARINER/lib" -Wl,-rpath,"$MARINER/lib" -lhts
"$PY" "$q/direct.py"
"$PY" "$q/compare.py"
~~~

[Raw processing](../../logs/acq_direct_reader_status.tsv) · [Direct comparisons](../../logs/acq_direct_effects.log) · [Interpretation](../../reviews/acquisition/assessment.md).

## Genome and assay context

~~~bash
"$PY" "$d/annotations_source.py"
"$PY" "$d/cage.py"
"$PY" "$d/annotation.py"
"$PY" "$d/summits.py"
"$PY" "$d/midpoints.py" base
"$PY" "$d/normalization.py" base
"$PY" "$d/readouts.py" base
"$PY" "$d/reach.py"
"$PY" "$d/rates.py"
"$PY" "$d/panel.py"
~~~

[Download](../../logs/acq_annotations_cert.log) · [CAGE](../../logs/acq_cage_spans.log) · [Coordinate checks](../../logs/acq_context.log) · [Distant summits](../../logs/acq_summit_comparison.log) · [61 raw profiles](../../logs/acq_recount_part1.log) · [Normalization](../../logs/acq_scales.log) · [Region counts](../../logs/acq_readouts.log) · [Age by chromatin](../../logs/acq_mark_reach.log) · [Relative frequencies](../../logs/acq_directions.log) · [Downloaded panel checks](../../logs/acq_panel.log).

The system certificate bundle rejected one UCSC chain. I used the certifi bundle from the private environment and retained TLS verification. The first midpoint attempt used the pandas `gt` method in place of the identically named column, and the first summit merge caught two meanings of DNA, a measured contrast and a RepeatMasker class. Both stopped before generating the corresponding conclusions. Source-level corrections and the revised counts are in the linked logs and current implementation.

## Independent chemistry

~~~bash
"$PY" "$d/external_source.py"
"$PY" "$d/external_grid.py"
"$PY" "$d/independent.py"
"$PY" "$d/validate_external.py"
"$PY" "$d/age_reference.py"
"$PY" "$d/plot_marks.py"
~~~

[Public source sizes and checksums](results/TAB_files.tsv) · [Retrieval](../../logs/external_tab_files.log) · [Public dyads](../../logs/acq_tab_grid_part1.log) · [Support and summaries](../../logs/acq_against_wgbs.log) · [Age and pilot effects](../../logs/acq_external_effects.log) · [Age selection reversed](../../logs/acq_reference_age.log) · [Inspected figure](../../logs/acq_mark_plot_labels.log).

## Additional covariates

H3K27me1 uses the [eight adult libraries](../valleys/results/fragments_me1.tsv), the last with the [checked alternative archive location](../../logs/fragment_interruptions.md). Additional lab and public tracks require the [regional coverage and compartment comparison](../contacts/cg_response.md) and the [normal histone and single-end read stages](../nuclear/history_methods.md). The full fragment and interval sets remain in work. The H3K4me3 normal reference uses the independently verified [Parmar BioProject source inventory](../polycomb/code/parmar_sources.sh). The records for the early H3K4me3 submissions use .bed for a run alias and .bw in the sample annotation. Both mates, ages, file names, accession identities and sequence totals were checked. No file was chosen by extension alone.

~~~bash
"$PY" "$RESEARCH/investigations/valleys/fragments.py" me1
"$PY" "$RESEARCH/investigations/valleys/chromatin.py" me1
"$PY" "$d/midpoints.py" me1
"$PY" "$d/normalization.py" me1
"$PY" "$d/readouts.py" me1
for part in regional frank lab zhao
do
    "$PY" "$d/covariates.py" "$part"
done
"$PY" "$d/normal_h3k4.py" H3K4me3 --threads 3 --metadata
"$PY" "$d/normal_h3k4.py" H3K4me3 --threads 3
~~~

[H3K27me1](../../logs/acq_me1_profile_part1.log) · [Regional](../../logs/acq_cov_regional_status.tsv) · [Frank](../../logs/acq_cov_frank_status.tsv) · [Lab](../../logs/acq_cov_lab_status.tsv) · [Zhao](../../logs/acq_cov_zhao_status.tsv) · [Verified labels](../../logs/acq_normal_names.log) · [Normal H3K4me3 progress](../../logs/acq_normal_reads_status.tsv). A status index ending in a launch is an active or interrupted stage. Inspect the actual run record and completion products before using it.
