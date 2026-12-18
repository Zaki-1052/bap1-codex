#!/usr/bin/env bash
# investigations/noncg/code/run.sh
# Run in a working copy when an existing snapshot should remain unchanged.
set -euo pipefail
source "$(dirname "$0")/setup.sh"
C="$DEST/code"
stage="${1:?Provide the name of an analysis stage or all. See METHODS.md}"
run_deep () {
    noncg_run deep "$PY" "$C/deep.py"
    noncg_run edge_sensitivity "$MARINER/bin/Rscript" --vanilla "$C/edge_sensitivity.R"
    if [[ ! -e "$RAW/rlib/edgeR/DESCRIPTION" || ! -e "$RAW/rlib/limma/DESCRIPTION" ]]; then
        noncg_run install_edge_original bash "$C/install_edge_original.sh"
    fi
    noncg_run original_edge env NONCG_EDGER=historical R_LIBS_USER="$RAW/rlib:$R_LIBS_USER" \
        "$MARINER/bin/Rscript" --vanilla "$C/edge_sensitivity.R"
}
run_sites () {
    noncg_run pilot_extract "$PY" -u "$C/pilot_extract.py" --workers 3
}
run_regions () {
    noncg_run pilot_regions "$PY" -u "$C/pilot_regions.py" --workers 3
    noncg_run pilot_quantify "$PY" -u "$C/pilot_quantify.py"
    noncg_run deep_validation "$PY" -u "$C/deep_validation.py"
}
run_signals () {
    noncg_run panel_signals "$PY" -u "$C/panel_signals.py" --workers 2
}
run_controls () {
    noncg_run control_match bash "$C/control_match.sh"
    noncg_run control_match_bam_clean bash "$C/control_match_bam.sh"
    noncg_run control_final "$PY" "$C/control_qc.py" --evo-hashes "$RESEARCH/investigations/assay_qc/clip_hashes.tsv"
    noncg_run puc_ch_scenarios "$PY" "$C/puc_ch_scenarios.py"
}
run_validation () {
    noncg_run panel_features "$PY" -u "$C/panel_features.py"
    noncg_run pair_sites "$PY" -u "$C/pair_sites.py" --workers 2
    noncg_run paired_validation "$PY" -u "$C/paired_validation.py"
    noncg_run reagent_libraries "$PY" -u "$C/reagent_libraries.py"
}
run_prediction () {
    local mark method
    for mark in tile GST401 GSTbroad K119ub gene; do
        noncg_run "heldout_$mark" "$PY" -u "$C/heldout.py" "$mark"
    done
    for method in emseq wgbs; do
        noncg_run "trees_$method" "$PY" -u "$C/nonlinear.py" "$method" tile
    done
    noncg_run legacy "$PY" -u "$C/legacy.py"
}
run_position () {
    noncg_run position "$PY" -u "$C/position.py" --workers 2
    noncg_run position_summary "$PY" -u "$C/position_summary.py"
}
run_motif () {
    noncg_run intratile "$PY" -u "$C/intratile.py" --workers 2
    noncg_run intratile_summary "$PY" -u "$C/intratile_summary.py"
    noncg_run dna_matched "$PY" -u "$C/dna_matched.py" --workers 2
    noncg_run dna_matched_summary "$PY" -u "$C/dna_matched_summary.py"
}
run_spatial () {
    noncg_run atac_integration "$PY" -u "$C/atac_integration.py" --workers 1
    noncg_run spatial_ratio "$PY" -u "$C/spatial_ratio.py"
}
run_combined () {
    noncg_run combined "$PY" -u "$C/combined.py" --workers 2
    noncg_run combined_check "$PY" -u "$C/combined_check.py"
}
run_fragments () {
    noncg_run extract_fragments "$PY" -u "$C/extract_fragments.py" --workers 3
    noncg_run fragment_counts "$PY" -u "$C/fragment_counts.py" --workers 2
}
run_calibration () {
    local mode
    for mode in prep matched all other; do
        noncg_run "calibration_$mode" "$PY" -u "$C/calibration.py" "$mode"
    done
}
run_marker () {
    if [[ ! -f "$RAW/src/X03453.1.fa" ]]; then
        noncg_run get_marker bash "$C/get_marker.sh"
    fi
    noncg_run marker_check "$PY" -u "$C/marker_check.py"
}
run_checks () {
    noncg_run final_checks "$PY" -u "$C/final_checks.py"
}
run_figures () {
    noncg_run figures "$PY" -u "$C/figures.py"
}
stages=(deep sites regions signals validation prediction position motif spatial combined fragments calibration controls marker checks figures)
if [[ "$stage" == all ]]; then
    for phase in "${stages[@]}"; do "run_$phase"; done
else
    for phase in "${stages[@]}"; do
        if [[ "$stage" == "$phase" ]]; then "run_$phase"; exit 0; fi
    done
    echo "Unknown stage $stage" >&2
    exit 2
fi
