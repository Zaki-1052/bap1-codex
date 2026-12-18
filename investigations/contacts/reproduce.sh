#!/usr/bin/env bash
# investigations/contacts/reproduce.sh
# Replay the completed analyses. See README.md for inputs and optional sections.
set -euo pipefail
cd "$(dirname "$0")"
source ../../code/activate.sh
tag="${1:?provide a new run name}"
subset="${2:-all}"
case "$subset" in
    all|audit|promoters|development|genome|rna|joint|partners|figures) ;;
    *) printf 'Unknown section %s\n' "$subset" >&2; exit 2 ;;
esac
contacts_stage() {
    local stage="$1" name="$2"
    shift 2
    if [[ -n "$name" ]]; then name="_${name}"; fi
    if [[ "${USE_DIFFHIC:-0}" == 1 ]]; then printf 'USE_DIFFHIC=1 '; fi
    printf 'bash run.sh %q %q' "$stage" "$tag$name"
    if (( $# )); then printf ' %q' "$@"; fi
    printf '\n'
    if [[ "${SHOW_ONLY:-0}" == 1 ]]; then return; fi
    bash run.sh "$stage" "$tag$name" "$@"
}
contacts_section() {
    [[ "$subset" == "$1" || "$subset" == all ]]
}
if contacts_section audit; then
    contacts_stage loops.R alternate
    USE_DIFFHIC=1 contacts_stage loops.R source
    contacts_stage panel_direction ''
    contacts_stage bin_edges ''
    contacts_stage direction_figure ''
    contacts_stage prepare ''
    contacts_stage abc_recovery ''
    contacts_stage abc_validation ''
    contacts_stage restore_pairs '' "$REPOS/mariner_hi-c/abc/results/delta_abc_all_pairs.tsv" \
        "$WORK/scratch/contacts/abc_recreated_${tag}.tsv.gz"
    contacts_stage annotations ''
    contacts_stage collect_prior ''
    contacts_stage legacy_marks ''
fi
if contacts_section promoters; then
    contacts_stage raw_maps ''
    contacts_stage ice ''
    contacts_stage check_ice ''
    for age in adult P13; do
        for scheme in raw vc ice; do
            contacts_stage contact_data "${age}_${scheme}" "$age" "$scheme"
        done
        for width in 3 1; do
            contacts_stage features "${age}_ice${width}" "$age" ice "$width" reg
        done
    done
    contacts_stage features broad adult vc 3 reg extragenic intragenic strict intergenic upstream downstream interior_distance
    contacts_stage features central adult vc 1 reg
    contacts_stage features raw adult raw 3 reg
    contacts_stage features rawcentral adult raw 1 reg
    contacts_stage features young P13 vc 3 reg
    for phase in pilot reserved full; do
        contacts_stage prediction "${phase}_ridge" "$phase" ridge
        contacts_stage sensitivity "${phase}_general" "$phase" general
        if [[ "$phase" != pilot ]]; then
            contacts_stage prediction "${phase}_tree" "$phase" tree
            contacts_stage sensitivity "${phase}_ice" "$phase" ice
        fi
    done
    contacts_stage orientation ''
    contacts_stage orientation_context ''
fi
if contacts_section development; then
    contacts_stage development ''
    contacts_stage trajectory ''
    contacts_stage held_subset ''
    contacts_stage trans_contacts historical reproduce
    contacts_stage trans_contacts biological replicates
    contacts_stage trans_test ''
    contacts_stage trans_early ''
    contacts_stage pc_predict ridge ridge
    contacts_stage pc_predict trees tree
    contacts_stage age_rna ''
    contacts_stage switch_genes ''
    contacts_stage multi25 ''
    contacts_stage switch_atlas ''
fi
if contacts_section genome; then
    for task in axis_table axes ties axes_validation age_models trans_models relabel orthogonal pilot_tests balance atac_mask; do
        contacts_stage "$task" ''
    done
fi
if contacts_section rna; then
    contacts_stage count_rna ''
    contacts_stage normalize_rna.R ''
    contacts_stage rna_map ''
    contacts_stage rna_adjust '' linear
    for task in rna_ablation within_gene balance_rna rna_precision trans_rna tree_cv; do
        contacts_stage "$task" ''
    done
fi
if contacts_section joint; then
    for task in joint_marks gene_context deep_em k36_context k36_balance k36_three intervals; do
        contacts_stage "$task" ''
    done
fi
if contacts_section partners; then
    for age in P13 adult; do
        for method in ice raw; do
            contacts_stage band25 "${age}_${method}" "$age" "$method"
        done
        for genotype in ctrl mut; do
            contacts_stage mirror "${age}_${genotype}" "$age" ice "$genotype"
        done
    done
    contacts_stage mirror raw P13 raw ctrl
    # The two scripts index the same five specifications in different orders.
    # Both receive every index. Results identify the actual age, method and arm.
    for i in 0 1 2 3 4; do
        contacts_stage mirror_models "$i" "$i"
        contacts_stage partner_choice "$i" "$i"
    done
    contacts_stage partner_covariance ''
    contacts_stage partner_chromatin ''
    contacts_stage mirror_histones ''
fi
if contacts_section figures; then
    for task in plot_axes plot_rna plot_context plot_development plot_contacts; do
        contacts_stage "$task" ''
    done
fi
