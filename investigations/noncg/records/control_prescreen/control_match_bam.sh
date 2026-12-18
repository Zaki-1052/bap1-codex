#!/usr/bin/env bash
# investigations/noncg/code/control_match_bam.sh
set -euo pipefail
source "$(dirname "$0")/setup.sh"
base="${ATAC_BAM_DIR:-/data/rs_256/atac_workdir/aligned.aug10}"
target="$REPOS/mariner_hi-c/biomodal/emseq/EM-seq/assets/methylation_controls.fa"
results="$DEST/results/control"
mkdir -p "$results" "$TMPDIR/hits"
sha256sum "$target" "$DEST/code/control_match.cpp" "$DEST/code/control_match_bam.cpp"
g++ --version | head -1
g++ -O3 -Wall -Wextra -std=c++14 -o "$TMPDIR/control_match_bam" "$DEST/code/control_match_bam.cpp" -I"$MARINER/include" -L"$MARINER/lib" -Wl,-rpath,"$MARINER/lib" -lz -lhts
for rep in 3 4 5 6 2 1; do
    for cond in mut ctrl; do
        name="ATAC${cond}${rep}"
        bam=("$base"/251126_ATAC_adult*/"${name}_aligned_reads.bam")
        [[ ${#bam[@]} == 1 ]]
        stat -c '%s %Y %n' "$bam"
        "$TMPDIR/control_match_bam" "$target" "$results/$name" "$bam" "$TMPDIR/hits/$name.tsv"
    done
done
