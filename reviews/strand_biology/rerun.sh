#!/usr/bin/env bash
# reviews/strand_biology/rerun.sh
# The argument specifies a fresh output directory. Existing results are preserved.
set -euo pipefail
base=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
source "$base/../../code/activate.sh"
export TMPDIR="$WORK/scratch/strand_biology"
export XDG_CACHE_HOME="$TMPDIR/cache" PIP_CACHE_DIR="$TMPDIR/cache/pip"
export MPLCONFIGDIR="$TMPDIR/cache/matplotlib" POLARS_MAX_THREADS=1
mkdir -p "$TMPDIR"
data="$WORK/retained/strand_biology"
stage=${1:?use fetch, assay, geometry, compare, or all}
dest=${2:?supply an output directory}
mkdir -p "$dest"
dest=$(cd "$dest" && pwd)
cd "$base"
ref="$WORK/reference_data/mm10_full/mm10.fa"
scores="$RESEARCH/investigations/nanopore/results/biochemical_scores.tsv.gz"

function retrieve_published_controls() {
    "$PY" -u get_tet.py "$data/tet" "$dest/tet_files.tsv"
    "$PY" -u get_endpoints.py "$data/geo" "$dest/endpoints.tsv"
    "$PY" -u get_hairpin.py "$data/controls" "$dest/hairpin_files.tsv"
    for record in tet_files.tsv endpoints.tsv hairpin_files.tsv; do
        cmp "$base/$record" "$dest/$record"
    done
}
function analyze_reaction_controls() {
    "$PY" -u tet_panel.py "$data/tet/slopes.txt" "$dest/tet_panel.tsv"
    "$PY" -u tet_counts.py "$data/geo" endpoints.tsv "$ref" "$dest/counts"
    "$PY" -u tet_rates.py "$dest/counts/counts.tsv" "$dest/tet_panel.tsv" "$data/tet/slopes.txt" "$dest/rates"
    "$PY" -u tet_boundary.py "$data/geo" endpoints.tsv "$ref" "$dest/counts/counts.tsv" "$data/tet/slopes.txt" "$dest/boundary.tsv"
    "$PY" -u tet_compare.py "$dest/rates" "$dest/counts/counts.tsv" "$scores" "$dest/compare"
    "$PY" -u tet_residual.py "$dest/counts/counts.tsv" "$dest/counts/qc.tsv" "$dest/residual.tsv"
    "$PY" -u tet_source_check.py "$data/tet" "$dest/rates"
    "$PY" -u plot_tet.py "$dest/rates" "$dest"
    "$PY" -u maintenance.py "$data/dnmt1.zip" "$scores" "$dest/dnmt1.tsv"
    "$PY" -u hairpin.py "$data/controls" hairpin_files.tsv "$scores" "$dest/dnmt1.tsv" "$dest/hairpin"
    "$PY" -u hairpin_sensitivity.py "$data/controls" hairpin_files.tsv "$scores" "$dest/hairpin/fits.tsv" "$dest/hairpin/quality.tsv" "$dest/balanced"
    "$PY" -u pure_specificity.py "$dest/balanced" "$scores" "$dest/dnmt1.tsv" "$dest/pure_specificity.tsv"
}
function check_group_affine_map() {
    "$PY" -u feasibility.py "$RESEARCH/investigations/evoc_strands/results" "$dest"
    "$PY" -u affine.py "$RESEARCH/investigations/em_strands/results" "$dest/affine.tsv"
}
function compare_saved_products() {
    cd "$dest"
    sha256sum --check "$base/results.sha256"
}
case "$stage" in
    fetch) retrieve_published_controls ;;
    assay) analyze_reaction_controls ;;
    geometry) check_group_affine_map ;;
    compare) compare_saved_products ;;
    all) retrieve_published_controls; analyze_reaction_controls; check_group_affine_map; compare_saved_products ;;
    *) echo "Unknown stage $stage" >&2; exit 2 ;;
esac
