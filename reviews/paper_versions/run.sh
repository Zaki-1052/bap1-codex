#!/usr/bin/env bash
# reviews/paper_versions/run.sh
set -euo pipefail
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
source "$here/../../code/activate.sh"
root=${LAB_RS:-/data2/rs_256}
scratch=$WORK/scratch/paper_versions
mkdir -p "$scratch"
export POLARS_MAX_THREADS=1 XDG_CACHE_HOME="$scratch" TMPDIR="$scratch" MPLCONFIGDIR="$scratch"
cd "$here"
{
    date -u
    sha256sum "$root/hic/cool/paper/Figures.docx" "$root/hic/cool/paper/METHODS_hic_analysis.docx"
    "$PY" trace.py --root "$root" --scratch "$scratch"
    pdftoppm -v
    for i in 1 2; do
        pdfinfo "$scratch/image$i.pdf" | grep -E 'Title|Creator|CreationDate|ModDate'
        pdftoppm -scale-to 800 -singlefile -png "$scratch/image$i.pdf" "assembled_figure$i"
    done
    "$PY" sources.py --root "$root"
    "$PY" alternatives.py --root "$root" --scratch "$scratch"
    old=$root/workdir/overlap/runs/260720_Fig1_HM_in_structure
    pdftotext "$old/Fig1_HM_in_loops/Fig1_HM_in_loops_log2OE_heatmap.pdf" - | sed -n '1,2p'
    sha256sum "$old"/{run_loops_fast.R,run_loops_fast.log,Fig1_HM_in_loops/*combined*.csv}
    "$PY" july.py --root "$root"
    sha256sum assembled_figure*.png
    echo 'All checks complete.'
} > run.log 2>&1
