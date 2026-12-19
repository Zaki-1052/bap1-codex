#!/usr/bin/env bash
# investigations/polycomb/code/rebuild.sh
# Run from an independent working copy. The original successful and failed
# execution records live beside the results and must stay intact.
set -euo pipefail
source "$(dirname "$0")/env.sh"
cd "$ASTRA_ROOT"
CODE="$PC/code"
mode=${1:-help}
tag=${2:-rebuild}
plan=${3:-run}
[[ $plan == run || $plan == plan ]] || { echo "Expected run or plan as argument 3" >&2; exit 2; }
[[ $tag =~ ^[[:alnum:]_-]+$ ]] || exit 2
step=0
last=""
# All stages use the same direct command interface as the archived logs. A
# reader can inspect a single section's commands by appending "unique_name plan".
pc_record() {
    local item=$1
    shift
    step=$((step+1))
    last="${tag}_${mode}_${step}_${item}"
    printf '%s ' "$last"
    printf '%q ' "$@"
    printf '\n'
    if [[ $plan == plan ]]; then return; fi
    local report=$PC/logs/$last.log
    if ! bash "$CODE/log.sh" "$last" "$@"; then
        if [[ -s $report ]]; then tail -n18 "$report" >&2; fi
        exit 1
    fi
    grep -q '^exit 0 at ' "$report"
}
pc_run() {
    local item=$1
    shift
    [[ -f "$CODE/$item" ]] || { echo "Missing $item" >&2; exit 1; }
    local prefix=()
    if [[ $mode == conway_* && $item == *.py ]]; then
        prefix=(env "CONWAY_REFERENCE=$CONWAY_REFERENCE")
    elif [[ $item == mask_compare.py && ${1:-} == --indices ]]; then
        prefix=(env "MM10_FULL_INDEX=$MM10_FULL_INDEX")
    fi
    case "$item" in
        *.py) pc_record "${item%.py}" "${prefix[@]}" "$PY" -u "$CODE/$item" "$@" ;;
        *.R)  pc_record "${item%.R}" "$MARINER/bin/Rscript" --vanilla "$CODE/$item" "$@" ;;
        *.sh) pc_record "${item%.sh}" bash "$CODE/$item" "$@" ;;
        *) echo "Unexpected stage $item" >&2; exit 2 ;;
    esac
}
pc_repeat() {
    # A stage covering a single verified checkpoint reports 'more' or 'finished'.
    # Never infer completion from the shell status of one checkpoint.
    local result
    while true; do
        pc_run "$@"
        if [[ $plan == plan ]]; then echo "  Repeat until finished"; break; fi
        result=$(tail -n2 "$PC/logs/$last.log" | head -n1)
        if [[ $result == finished ]]; then break; fi
        if [[ $result != more ]]; then echo "Unexpected checkpoint result: $result" >&2; exit 1; fi
    done
}
pc_compile() {
    local src=$1
    local dest=$2
    if [[ $plan == run ]]; then mkdir -p "$(dirname "$dest")"; fi
    pc_record "${src%.cpp}" g++ -std=c++17 -Wall -Wextra -O3 -I"$MARINER/include" "$CODE/$src" \
        -L"$MARINER/lib" -Wl,-rpath,"$MARINER/lib" -lhts -o "$dest"
}
seq_stages=(tools prior normal training raw_p12 contacts reference timing dna genes raw_adult
            activation mask_design mask_reads groups flat parmar me1 me1_design marker_context
            within within_rna methyl_joint methyl_tri position_checks history takei spatial
            shipman shipman_reads conway_pilot conway_reads conway_test)
case "$mode" in
help)
    echo "usage: bash $CODE/rebuild.sh SECTION LOG_PREFIX [plan|run]"
    echo "Sections in dependency order:"
    printf '  %s\n' "${seq_stages[@]}"
    echo 'See reproduction.md for required shared data and instructions.'
    ;;
tools)
    if [[ $plan == run ]]; then mkdir -p "$PCWORK/conway"; fi
    pc_compile bam_pairs.cpp "$PCWORK/bam_pairs"
    pc_compile mask_pairs.cpp "$PCWORK/mask_pairs/mask_pairs"
    pc_run conway_software.py
    pc_run bowtie_setup.py
    pc_compile conway_pairs.cpp "$PCWORK/conway/tools/compact"
    ;;
prior)
    pc_run audit.py
    pc_run anchors.py
    pc_run neighborhood.py
    pc_run peak_support.py
    pc_run provenance.py
    pc_run screen.py
    pc_run legacy.py
    ;;
normal)
    pc_run get_ramesh.sh
    pc_run matlik_geo.sh
    pc_run matlik.py
    pc_run matlik_tiles.py
    pc_run external_sites.py published
    pc_run external_sites.py harmonize
    ;;
training)
    pc_run models.py training ridge
    pc_run models.py training tree
    pc_run branches.py training
    pc_run forecast.py training
    pc_run k36split.py training
    pc_run gene_units.py prepare
    pc_run gene_units.py training
    pc_run extract_k36.R
    pc_run k36counts.py
    pc_run count_validation.py training
    pc_run genes_link.py training
    pc_run interior.py
    pc_run scales.py training
    pc_run external_response.py training
    pc_run partners.py training --step build
    pc_run partners.py training --step test
    pc_run joint.py training
    pc_run validate.sh holdout "${tag}_holdout"
    pc_run validate.sh all "${tag}_combined"
    pc_run events.py
    pc_run calibration.py
    pc_run plot_joint.py
    ;;
raw_p12)
    pc_run bam_sources.py
    pc_run fragment_quant.py early
    pc_run fragment_quant.py ring
    pc_run raw_stats.py early
    pc_run raw_stats.py ring
    pc_run precision_input.py early
    pc_run precision_models.R early
    pc_run precision_summary.py early
    ;;
contacts)
    pc_run get_riegman.py
    pc_run get_ramirez.sh
    pc_run ramirez.R
    pc_run riegman.py
    pc_run cage.py
    pc_run zic_contacts.py
    pc_run zic_rna.py count
    pc_run zic_rna.py summarize
    for s in profiles atlas loops abc; do pc_run zic_locus.py "$s"; done
    pc_run zic_sides.py
    pc_run zic_sites.py
    pc_run pif_support.py
    pc_run pif_frames.py
    for s in maps test tail compare; do pc_run "pif_$s.py" training; done
    pc_run pif_validate.sh "${tag}_pif"
    pc_run pif_spread.py
    pc_run ring.py
    pc_run ring_rates.py
    pc_run plot_zic.py
    pc_run plot_joint.py
    ;;
reference)
    pc_run k36_metadata.py
    pc_run k36_six.py
    pc_run specificity_panel.py
    pc_run specificity.py
    pc_run k36_geo.sh GSE279347
    pc_run k36_geo.sh GSE329815
    pc_run laas.py
    pc_run keep_laas_ac.py
    pc_run get_trap.sh
    pc_run laas_windows.py
    for s in P21 both all; do pc_run laas_compare.py "$s"; done
    pc_run laas_predict.py
    pc_run k36_sensitivity.py
    pc_run quiet_rna.py
    pc_run k36_uniform.py
    pc_run specificity_support.py
    pc_run plot_specificity.py
    pc_run extra_peaks.py
    pc_run early_history.py
    pc_run input_agreement.py
    pc_run input_sources.py
    pc_run regional_grid.py
    pc_run regional_measures.py
    pc_run regional_validation.py
    pc_run regional_match.py
    ;;
timing)
    pc_run age_scores.py
    pc_run age_interaction.py plot
    pc_run age_scales.py controls
    pc_run age_scales.py plot
    pc_run side_response.py
    pc_run side_counts.py early
    pc_run side_refit.py
    pc_run side_inference.py plot
    pc_run window_rna.py count
    pc_run side_dna.py data
    pc_run side_dna.py test
    pc_run side_noncg.py pilot
    pc_run side_noncg.py combined
    pc_run side_dna_resample.py
    pc_run side_noncg_test.py pilot
    pc_run side_noncg_test.py combined
    pc_run window_rna.py validation
    pc_run window_rna_test.py
    pc_run side_adjusted.py
    pc_run side_dna_resample.py --extra
    pc_run side_noncg_test.py pilot --extra
    pc_run side_noncg_test.py combined --extra
    pc_run window_rna_test.py --extra
    pc_run side_sites.py nominate
    pc_run side_sites.py plot
    pc_run conditional_shift.py plot
    pc_run conditional_shift.py additional
    pc_run plot_timing.py plot
    pc_run plot_rings.py
    pc_run label_controls.py plot
    ;;
dna)
    pc_run dna_recount.py
    pc_run dna_sensitivity.py
    ;;
genes)
    pc_run gene_timing.py
    pc_run interior_six.py
    pc_run gene_locations.py
    pc_run gene_contrast.py
    pc_run plot_gene_effects.py
    pc_run gene_fragments.py windows
    pc_run gene_fragments.py early
    pc_run gene_sets.py
    pc_run gene_sets_check.py
    pc_run gene_sets_masks.py
    pc_run coding_units.py
    pc_run coding_counts.py long
    pc_run paper_examples.py generate
    pc_run paper_examples.py early
    pc_run coding_counts.py early
    pc_run coding_models.R early
    pc_run coding_contrasts.py early
    pc_run me1_preflight.py
    ;;
raw_adult)
    pc_run get_metadata.sh
    # The initial run used direct pysam filtering for the first complete sample.
    # All other samples used the equivalent compiled reader on verified chunks.
    pc_run public_me3.py --filter SRR37101551
    pc_repeat one_chunk.py
    pc_run adult_stages.sh "${tag}_adult"
    pc_run label_controls.py map30
    ;;
activation)
    pc_run marker_stages.sh ac "${tag}_ac"
    pc_run marker_stages.sh k4 "${tag}_k4"
    pc_run gene_marker_compare.py
    ;;
mask_design)
    # The paired comparison uses the same procedure for selecting stratified
    # SRA spots as the ESC study. Build its small accession list and dm6 index.
    pc_run k36_geo.sh GSE162739
    pc_run conway_geo.py
    pc_run conway_sources.sh
    pc_run conway_manifest.py
    pc_run conway_reference.py
    pc_run reference_mask.py
    pc_run mask_samples.py
    export MM10_FULL_INDEX=${MM10_FULL_INDEX:-"$WORK/reference_data/mm10_full/mm10"}
    pc_run mask_compare.py --indices
    pc_repeat mask_compare.py --prepare-first
    pc_run mask_verify.py
    pc_run mask_intervals.py
    pc_run mask_pilot.py
    pc_run mask_effects.py masks
    pc_run visibility.py
    pc_run visibility_events.py
    pc_run visibility_quiet.py
    ;;
mask_reads)
    # Coverage in the closed study is 13 profiles, including an unpaired
    # control used only for QC. Stop before requesting any later source.
    while true; do
        if [[ $plan == run && -s $PCWORK/mask_pairs/SRR37101506_complete.json ]]; then break; fi
        pc_run mask_compare.py --threads 2 --portion 600000
        if [[ $plan == plan ]]; then echo '  Repeat through SRR37101506'; break; fi
    done
    for s in pilot adult; do
        pc_run mask_quantify.py "$s"
        pc_run mask_effects.py "$s"
    done
    ;;
groups)
    for s in primary external acetyl access amount; do
        pc_run cross_groups.py "$s"
        pc_run cross_outcomes.py "$s"
    done
    pc_run cross_verify.py
    ;;
flat)
    pc_run flat_groups.py all
    pc_run flat_outcomes.py all
    pc_run flat_counts.py early
    pc_run flat_counts.py adult
    pc_run flat_outcomes.py all --counts
    for s in {0..7}; do pc_run flat_groups.py "$s"; done
    pc_run flat_outcomes.py split --counts
    pc_run plot_flat.py
    ;;
parmar)
    pc_run parmar_sources.sh
    pc_run parmar_metadata.py metadata
    pc_run parmar_metadata.py probe
    pc_run parmar_test.py
    pc_run parmar_pilot.py
    pc_run parmar_skip.py
    pc_run parmar_supp.sh
    pc_run parmar_figure.py
    pc_repeat parmar_align.py --threads 3
    pc_run source_audit.py normal
    pc_run marker_stages.sh normal "${tag}_normal"
    ;;
me1)
    pc_run marker_stages.sh me1 "${tag}_me1"
    pc_run coding_joint.py joint
    pc_run me1_fingerprint.py
    pc_run me1_forecast.py me1
    pc_run me1_condition.py me1
    pc_run parmar_check.py
    pc_run normal_thresholds.py
    pc_run normal_figure.R
    pc_run me1_size.py
    ;;
me1_design)
    pc_run dba_local.sh "$CODE/dba_sources.R"
    pc_run dba_local.sh "$CODE/dba_selected.R"
    pc_run figure_shapes.py
    pc_run figure_points.py
    for s in coding ref_raw; do pc_run me1_variability.R "$s"; done
    pc_run me1_pca.py
    for s in coding ref_raw; do pc_run me1_check.py "$s"; done
    pc_run figure_match.py
    pc_run me1_proxy_contrasts.py
    pc_run me1_projection.R
    for s in labels_depth labels_TMM; do pc_run me1_variability.R "$s"; done
    for s in coding ref_raw; do pc_run dba_local.sh "$CODE/me1_independent.R" "$s"; done
    pc_run plot_me1_design.py
    pc_run figure_loci.py
    pc_run figure_signals.py
    pc_run figure_me3.py
    pc_run figure_me3_identity.py
    ;;
marker_context)
    pc_run marker_regions.py
    pc_run marker_consensus.py
    pc_run marker_filters.py
    pc_run marker_recovery.py
    pc_run marker_readouts.py calls
    pc_run marker_readouts.py initial
    pc_run marker_parts.py regions
    for s in ac adult me1 k4; do pc_run marker_parts.py "$s"; done
    pc_run marker_part_tests.py initial
    pc_run marker_distribution.py initial
    pc_run condition_counts.py ac
    ;;
within)
    pc_run me1_blocks.py positions
    for s in me1 adult early ac; do pc_run me1_blocks.py "$s"; done
    pc_run me1_within.py initial
    pc_run me1_predictors.py basis
    pc_run me1_predictors.py initial
    pc_run me1_prediction.py initial
    pc_run paper_profile.py initial
    pc_run me1_verify.R initial
    pc_run within_orientation.py initial
    pc_run within_influence.py
    pc_run within_contribution.py initial
    pc_run within_mask.py adult
    pc_run side_contribution.py
    pc_run side_redistribution.py
    pc_run within_labels.py
    pc_run within_adjusted.py initial
    pc_run plot_methyl.py
    ;;
within_rna)
    # Require the primary long_genes/intron_pairs build and its full verification.
    pc_run within_rna_counts.py build
    pc_repeat within_rna_counts.py step
    pc_run within_rna_test.py
    pc_run within_rna_sensitivity.py
    ;;
methyl_joint)
    for s in median zero; do
        pc_run methyl_groups.py "$s"
        pc_run methyl_readouts.py "$s"
    done
    for s in main control_A control_B genes; do
        pc_run methyl_disjoint.py "$s"
        pc_run methyl_disjoint_test.py "$s"
    done
    pc_run methyl_keys.py
    pc_run methyl_age.py
    pc_run plot_methyl_groups.py
    pc_run methyl_export.py
    pc_run methyl_flanks.py
    pc_run methyl_flank_counts.py initial
    pc_run methyl_validate.R
    pc_run methyl_occurrence.py
    pc_run methyl_mask.py adult
    ;;
methyl_tri)
    for family in library public component; do
        for units in main genes; do
            pc_run methyl_tri.py "$units" "$family" fit
            pc_run methyl_tri.py "$units" "$family" assess
        done
    done
    pc_run methyl_tri_checks.py
    ;;
position_checks)
    pc_run plot_redistribution.py
    pc_run position_marks.py initial
    pc_run substrate.py me1
    pc_run tri_positions.py
    pc_run tri_within.py initial
    pc_run tri_prediction.py initial
    pc_run pair_shares.py initial
    pc_run pair_verify.R initial
    pc_run position_scales.py
    pc_run residue_states.py initial
    pc_run residue_check.R initial
    pc_run residue_genes.py initial
    pc_run residue_gene_check.R initial
    pc_run residue_rotations.py
    pc_run residue_increment.py
    pc_run residue_sources.py
    pc_run residue_refit.R
    pc_run plot_residue.py
    pc_run k36_overlap.py
    pc_run k36_profile_counts.py
    pc_run k36_visibility.py
    pc_run position_components.py
    pc_run k36_metrics.py center
    pc_run k36_metrics.py flanks
    pc_run position_spacing.py
    pc_run mask_subset.py --profiles 13
    pc_run endpoint_mask.py
    pc_run endpoint_review.R
    ;;
history)
    pc_run me1_blocks.py normal
    pc_run normal_course.py
    pc_run normal_matched.py
    pc_run normal_verify.R
    pc_run normal_site_qc.py
    pc_run normal_rows.py
    pc_run plot_normal_source.py
    pc_run plot_normal.py
    ;;
ub)
    pc_run marker_stages.sh ub "${tag}_ub"
    pc_run marker_readouts.py all
    pc_run marker_parts.py ub
    pc_run marker_part_tests.py all
    pc_run marker_distribution.py all
    pc_run me1_blocks.py ub
    pc_run methyl_flank_counts.py ub
    pc_run condition_counts.py dual
    pc_run condition_counts.py triple
    pc_run methyl_disjoint.py direct
    pc_run methyl_disjoint_test.py direct
    pc_run residue_states.py ub
    pc_run residue_check.R ub
    pc_run residue_genes.py ub
    pc_run propensity.py ub
    pc_run propensity_verify.R ub
    ;;
complete)
    pc_run me1_within.py all
    pc_run me1_predictors.py all
    pc_run me1_prediction.py all
    pc_run me1_verify.R all
    pc_run within_orientation.py all
    pc_run within_contribution.py all
    pc_run within_adjusted.py all
    pc_run paper_profile.py all
    pc_run position_marks.py all
    pc_run tri_within.py all
    pc_run tri_prediction.py all
    pc_run pair_shares.py all
    pc_run pair_verify.R all
    ;;
takei)
    pc_run takei_index.py
    pc_run takei_sources.py
    pc_run k36_geo.sh GSE248631
    pc_run takei_preview.py
    pc_run takei_reference.py
    pc_run takei_tiles.py
    pc_run takei_association.py
    pc_run takei_references.py
    for s in median fraction; do
        pc_run takei_sites.py "$s"
        pc_run takei_genes.py "$s"
        pc_run takei_predict.py "$s"
    done
    ;;
spatial)
    pc_run takei_archive.py readme
    for s in 1 2; do
        pc_run takei_archive.py "rep$s"
        pc_run takei_probe.py "rep$s"
        pc_run takei_spots.py "$s"
    done
    pc_run takei_rebuild.py both
    pc_run takei_h5ad.py
    pc_run takei_clusters.py
    pc_run takei_cluster_qc.py
    pc_run takei_granule_profiles.py 1
    pc_run takei_granule_profiles.py 2
    pc_run takei_granule_tests.py
    pc_run takei_thresholds.py
    pc_run takei_selected_spots.py
    pc_run takei_conditional.py assigned
    pc_run takei_conditional.py all
    pc_run takei_paircheck.py
    pc_run takei_equal_depth.py sample
    pc_run takei_equal_depth.py fit
    ;;
shipman)
    pc_run k36_geo.sh GSE184894 GSE243566 GSE118785
    pc_run k36_geo.sh GSE160266 GSE274367
    pc_run shipman_sources.sh
    pc_run shipman.py pilot
    pc_run shipman.py all
    pc_run shipman_test.py
    pc_run shipman_input.py metadata
    pc_run shipman_sra.sh
    ;;
shipman_reads)
    # Compare a first ENA paired selection to the same SRA Normalized spots.
    pc_run shipman_input.py step
    pc_run shipman_input.py step
    pc_run shipman_archive.py verify
    pc_repeat shipman_archive.py step
    pc_run shipman_recount.py
    pc_run shipman_controls.py
    # Only the first three matched-reference selections were completed.
    while true; do
        if [[ $plan == run && -s $PCWORK/assay_controls/full/SRR26115383_pairs.json ]]; then break; fi
        pc_run shipman_full.py
        if [[ $plan == plan ]]; then echo '  Repeat through SRR26115383'; break; fi
    done
    pc_run shipman_subset.py
    ;;
conway_pilot)
    export CONWAY_REFERENCE=hard
    pc_run conway_figures.sh
    pc_run conway_peaks.py
    pc_run conway_bins.py
    pc_run conway_reads.py probe
    pc_run conway_reads.py sample
    pc_run conway_bowtie.sh
    pc_run conway_verify.py
    pc_run conway_test.py
    # The original parser tests requested multiple Bowtie layouts while
    # binding their validation process to one actual available CPU.
    pin=$("$PY" -c 'import os; print(min(os.sched_getaffinity(0)))')
    pc_record conway_parallel_check env CONWAY_REFERENCE=hard taskset -c "$pin" "$PY" -u "$CODE/conway_parallel_check.py"
    for s in 0 1; do pc_run conway_reads.py trim --index "$s"; done
    pc_run conway_read_probe.sh
    pc_run conway_read_comparison.py
    while true; do
        if [[ $plan == run && -s $PCWORK/conway/read_meta/SRR14552224_complete.json ]]; then break; fi
        pc_run conway_align.py --threads 2 --portion 350000
        if [[ $plan == plan ]]; then echo '  Repeat until the first two samples have completion records'; break; fi
    done
    pc_run conway_counts.py pilot
    export CONWAY_REFERENCE=full
    pc_run conway_paths.py
    pc_run conway_full_validation.py
    pc_record conway_parallel_full env CONWAY_REFERENCE=full taskset -c "$pin" "$PY" -u "$CODE/conway_parallel_full.py" 2 4 5 6 7
    pc_record conway_extra_threads env CONWAY_REFERENCE=full taskset -c "$pin" "$PY" -u "$CODE/conway_parallel_full.py" 3 8
    pc_run conway_capacity.py
    ;;
conway_reads)
    export CONWAY_REFERENCE=full
    # Shorter alternatives stop before acquisition for a different genetic
    # background. The endpoint accessions follow conway_libraries.tsv.
    export CONWAY_COVERAGE=${CONWAY_COVERAGE:-14}
    case "$CONWAY_COVERAGE" in
        13) last_run=SRR13204632 ;;
        14) last_run=SRR14552193 ;;
        29) last_run=SRR13204616 ;;
        43) last_run=SRR14552182 ;;
        49) last_run=SRR13204652 ;;
        61) last_run=all ;;
        *) echo "CONWAY_COVERAGE must be 13, 14, 29, 43, 49 or 61" >&2; exit 2 ;;
    esac
    if [[ $last_run == all ]]; then
        pc_repeat conway_align.py --threads 4 --portion 350000
    else
        if [[ $plan == run ]]; then
            [[ $(awk -F'\t' -v n="$CONWAY_COVERAGE" 'NR==n+1 {print $15}' "$PC/results/conway_libraries.tsv") == "$last_run" ]]
        fi
        while true; do
            if [[ $plan == run && -s $PCWORK/conway/full/read_meta/${last_run}_complete.json ]]; then break; fi
            pc_run conway_align.py --threads 4 --portion 350000
            if [[ $plan == plan ]]; then echo "  Repeat through $last_run"; break; fi
        done
    fi
    pc_run conway_counts.py pilot
    pc_run conway_reference_pair.py
    pc_run conway_peak_visibility.py
    ;;
conway_test)
    export CONWAY_REFERENCE=full
    export CONWAY_COVERAGE=${CONWAY_COVERAGE:-14}
    case "$CONWAY_COVERAGE" in
        13|14) phases=(); terminal=ev ;;
        29) phases=(first); terminal=first ;;
        43) phases=(first rescue); terminal=rescue ;;
        49) phases=(first rescue); terminal=aj ;;
        61) phases=(first rescue all); terminal=all ;;
        *) echo "CONWAY_COVERAGE must be 13, 14, 29, 43, 49 or 61" >&2; exit 2 ;;
    esac
    for s in "${phases[@]}"; do
        pc_run conway_counts.py "$s"
        pc_run conway_matrix.py "$s"
        pc_run conway_contrasts.py "$s" 50 all
        pc_run conway_rates.py "$s"
        pc_run conway_specificity.py "$s"
        pc_run conway_trim.py "$s"
        pc_run conway_arm_response.py "$s"
        if [[ $s == first || $s == "$terminal" ]]; then
            pc_run conway_windows.py "$s"
            pc_record conway_check env CONWAY_REFERENCE=full "$MARINER/bin/Rscript" --vanilla "$CODE/conway_check.R" "$s"
        fi
    done
    if [[ $terminal == ev ]]; then
        pc_run conway_prepare.py
        pc_run conway_ev.py counts --profiles "$CONWAY_COVERAGE"
        pc_run source_audit.py ev
        for s in calibration model arms windows; do pc_run conway_ev.py "$s"; done
        pc_record conway_check env CONWAY_REFERENCE=full "$MARINER/bin/Rscript" --vanilla "$CODE/conway_check.R" ev
        if [[ $CONWAY_COVERAGE == 14 ]]; then
            pc_record conway_ev_compare env CONWAY_REFERENCE=full "$MARINER/bin/Rscript" --vanilla "$CODE/conway_ev_compare.R"
        fi
        pc_run conway_ev.py trim
        pc_run conway_ev.py model --mode distinct
        for width in 25 100; do pc_run conway_ev.py model --width "$width"; done
        pc_run conway_ev_mask.py
    elif [[ $terminal == aj ]]; then
        for s in counts matrix contrast rates specificity trim arm_response windows; do pc_run conway_aj.py "$s"; done
        pc_record conway_check env CONWAY_REFERENCE=full "$MARINER/bin/Rscript" --vanilla "$CODE/conway_check.R" aj
        for s in 5 25 100; do pc_run conway_aj.py contrast --width "$s"; done
        for s in distinct half_A half_B; do pc_run conway_aj.py contrast --mode "$s"; done
    else
        for s in 5 25 100; do pc_run conway_contrasts.py "$terminal" "$s" all; done
        for s in distinct half_A half_B; do pc_run conway_contrasts.py "$terminal" 50 "$s"; done
    fi
    ;;
*)
    echo 'Unknown section. Run this script without arguments to list available sections.' >&2
    exit 2
    ;;
esac
