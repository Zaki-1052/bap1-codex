#!/usr/bin/env bash
# investigations/noncg/code/control_match.sh
set -euo pipefail
source "$(dirname "$0")/setup.sh"
input="${CUT_FASTQ_DIR:-/data2/rs_256/fastq}"
target="$REPOS/mariner_hi-c/biomodal/emseq/EM-seq/assets/methylation_controls.fa"
results="$DEST/results/control"
mkdir -p "$results" "$TMPDIR/hits"
sha256sum "$target" "$DEST/code/control_match.cpp"
g++ --version | head -1
g++ -O3 -Wall -Wextra -std=c++14 -o "$TMPDIR/control_match" "$DEST/code/control_match.cpp" -lz
"$TMPDIR/control_match" "$target" "$results/mm10" "$REFFA"
for r1 in "$input"/H3K27acEarly{Ctrl,Mut}{1..4}_SRR*_R1_001.fastq.gz; do
    r2="${r1/_R1_/_R2_}"
    name=$(basename "$r1" _R1_001.fastq.gz)
    for file in "$r1" "$r2"; do stat -c '%s %Y %n' "$file"; done
    "$TMPDIR/control_match" "$target" "$results/$name" "$r1" "$r2" "$TMPDIR/hits/$name.tsv"
done
