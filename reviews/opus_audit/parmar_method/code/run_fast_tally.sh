#!/bin/bash
# research/reviews/opus_audit/parmar_method/code/run_fast_tally.sh
# Runs fast_tally.py (validated against computeMatrix 3.5.6) on 4 consecutive
# chunks of a BED in parallel, then concatenates the chunk outputs in order.
# Usage: bash run_fast_tally.sh <regions.bed> <label> <scratch_dir> <out.tsv.gz>
set -euo pipefail
bed="$1"; label="$2"; S="$3"; out="$4"
PY=/data2/codex/work/environments/astra/bin/python
CODE=/data2/codex/research/reviews/opus_audit/parmar_method/code
mkdir -p "$S/$label"
echo "start $(date -u +%FT%TZ) bed=$bed lines=$(wc -l < "$bed") md5=$(md5sum "$bed" | cut -c1-32)"
n=$(wc -l < "$bed"); per=$(( (n + 3) / 4 ))
split -l "$per" -d -a 1 "$bed" "$S/$label/part_"
ls "$S/$label"/part_? | xargs -P 4 -I P bash -c "$PY -I $CODE/fast_tally.py P P.tsv.gz > P.log 2>&1"
for p in "$S/$label"/part_?; do tail -1 "$p.log"; done
$PY -I -c "
import pandas as pd, glob, sys
fs=sorted(glob.glob('$S/$label/part_?.tsv.gz'))
assert len(fs)==4, fs
pd.concat([pd.read_csv(f,sep='\t') for f in fs]).to_csv('$out',sep='\t',index=False)
print('wrote', '$out')
"
echo "end $(date -u +%FT%TZ)"
