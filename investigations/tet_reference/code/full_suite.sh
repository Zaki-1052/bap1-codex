#!/usr/bin/env bash
# investigations/tet_reference/code/full_suite.sh
# Execute from the workspace root after activation. Supply accession suffixes in order.
set -euo pipefail
study="$RESEARCH/investigations/tet_reference"
base="$study/code"
root="$WORK/scratch/tet_reference"
stage(){
    local label=$1
    shift
    local name="${label}${LOG_TAG:-}"
    echo "$(date -u +%FT%TZ)  $name"
    bash "$RESEARCH/code/logrun.sh" "../investigations/tet_reference/logs/$name" "$@"
    tail -n 3 "$study/logs/$name.log"
}
for n in "$@"; do
    run="SRR13665$n"
    df -h "$WORK"
    if [[ $n == "${RESUME_PACK:-}" ]];then
        for label in "ncbi_$n" "validate_$n" "stream_$n"; do
            grep -q "^exit 0 " "$study/logs/$label.log"
        done
    elif [[ $n == 300 && ${PILOT_ALREADY_RUNNING:-0} == 1 ]];then
        for label in ncbi_300 validate_300 stream_300 decoder_match;do
            until grep -q '^exit ' "$study/logs/$label.log";do sleep 30;done
            grep -q '^exit 0 ' "$study/logs/$label.log"
        done
    else
        if [[ -e "$root/$run.sra" ]];then
            echo "Rechecking existing bytes of $run"
        else
            test -z "$(find "$root" -maxdepth 1 -name 'SRR*.sra' -print -quit)"
        fi
        stage "ncbi_$n" "$PY" -u "$base/public_sra.py" "$run"
        stage "validate_$n" bash "$base/decode.sh" "$run" validate
        stage "stream_$n" bash "$base/decode.sh" "$run"
    fi
    if [[ ${PREFIX_QC:-0} == 1 ]];then
        stage "spike_$n" "$PY" -u "$base/spike.py" "$run" 7000000
        stage "qual_$n" bash "$base/quality.sh" "$run"
    fi
    stage "pack_${n}${PACK_SUFFIX:-}" "$PY" -u "$base/full_counts.py" "$run"
    stage "check_$n" "$PY" -u "$base/check_run.py" "$run"
    # These are reproducible temporary public archives and streams, only in our scratch tree.
    # The compact paired endpoint grids and summaries stay available.
    for chrom in {1..19}; do
        test -s "$WORK/retained/tet_reference/full/$run/chr$chrom.npz"
    done
    rm -- "$root/$run.sra"
    rm -- "$root/$run.calls"/chr{1..19}.ev
    rmdir -- "$root/$run.calls"
    find "$root/${run}_chunks" -mindepth 1 -maxdepth 1 -type f -name '[0-9]*' -size 0 -delete
    rmdir -- "$root/${run}_chunks"
    df -h "$WORK"
    du -sh "$WORK/retained/tet_reference/full"
done
