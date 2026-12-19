#!/usr/bin/env bash
# investigations/nanopore/reproduce.sh
# Run stages sequentially to minimize resource use and keep historic logs intact.
set -eo pipefail
source "$(dirname "$0")/activate.sh"
set -u
PREFIX="${NANO_LOG_PREFIX:-repeat}"
stage="${1:-all}"
function run_nano_stage {
    local name="$1"
    shift
    LOGNAME_NANO="${PREFIX}_$name" bash run.sh "$@"
}
function nano_sources {
    run_nano_stage fetch fetch.py
    run_nano_stage archive archive.py
    for doc in MOESM2 MOESM3 MOESM4 MOESM5; do
        pdftotext -layout "$DL/$doc.pdf" "$DL/$doc.txt"
    done
    run_nano_stage methods_sources methods_sources.py
    run_nano_stage calibration calibration.py
    run_nano_stage fetch_ace fetch_ace.py
}
function nano_counts {
    LOGNAME_NANO="${PREFIX}_build" bash build.sh
    run_nano_stage coordinates coordinates.py
    run_nano_stage check_map check_map.R
    run_nano_stage bed bed.py all
    run_nano_stage check_counts check_counts.py all
    run_nano_stage regions regions.py
    run_nano_stage ace_counts ace_counts.py all
    run_nano_stage tails tails.py
    run_nano_stage score_export score_export.py
}
function nano_core {
    run_nano_stage simulation model_test.py
    run_nano_stage observed model_test.py --observed
    run_nano_stage core_moments moments.py core
    run_nano_stage pilot pilot_external.py
    run_nano_stage core_summary summarize.py core
    run_nano_stage overview overview.py
    run_nano_stage pairs pairs.py all
    run_nano_stage cooccurrence cooccurrence.py all
    run_nano_stage quality quality.py all
    run_nano_stage calibration_bounds calibration_bounds.py
}
function nano_secondary {
    run_nano_stage laboratory_moments moments.py laboratory
    run_nano_stage laboratory_summary summarize.py laboratory
    for v in support specificity; do
        run_nano_stage "${v}_moments" bounded.py "$v"
        run_nano_stage "${v}_summary" summarize.py "$v"
    done
}
function nano_orientation {
    run_nano_stage match_orientation match_orientation.py all
    run_nano_stage check_match check_match.py
    run_nano_stage context_checks context_checks.py
    run_nano_stage nested nested.py
    run_nano_stage extended_words extended_words.py
    run_nano_stage odds odds.py all
    run_nano_stage rank_check rank_check.py all
    run_nano_stage validate_rank validate_rank.py
}
function nano_tissues {
    run_nano_stage ace ace.py all
    run_nano_stage cortex cortex.py all
    run_nano_stage endpoints endpoints.py all
}
function nano_response {
    run_nano_stage validate_phenotype phenotype.py validate
    run_nano_stage phenotype_moments phenotype.py collect
    run_nano_stage phenotype_summary response_summary.py phenotype
    run_nano_stage exact_moments phenotype.py exact
    run_nano_stage exact_summary response_summary.py exact_words
    run_nano_stage response_followup response_followup.py all
    run_nano_stage response_pairs response_pairs.py all
    run_nano_stage inspect_response inspect_response.py
    run_nano_stage validate_response validate_response.py
}
function nano_report {
    run_nano_stage reporting reporting.py
    run_nano_stage sensitivity_table sensitivity_table.py
    run_nano_stage figures figures.py
    run_nano_stage tissue_plot compare_tissues.py
    run_nano_stage verify verify.py all
}
case "$stage" in
    all) nano_sources; nano_counts; nano_core; nano_secondary; nano_orientation; nano_tissues; nano_response; nano_report ;;
    sources|counts|core|secondary|orientation|tissues|response|report) "nano_$stage" ;;
    *) echo "Use all, sources, counts, core, secondary, orientation, tissues, response or report." >&2; exit 2 ;;
esac
