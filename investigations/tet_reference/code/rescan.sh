#!/usr/bin/env bash
# investigations/tet_reference/code/rescan.sh
# Sequential TKO-only rescan. Keep all other raw calls and controls untouched.
set -euo pipefail
root="$WORK/scratch/tet_reference"
base="$RESEARCH/investigations/tet_reference/code"
record_tet_stage(){
    local label="$1"
    shift
    echo "$(date -u +%FT%TZ)  $label"
    bash "$RESEARCH/code/logrun.sh" "../investigations/tet_reference/logs/${label}${RESCAN_TAG:-}" "$@"
}
if [[ ${1:-} == stream ]];then
    run="$2"
    read -r spots cycles < <(awk -v run="$run" -F '\t' '$1==run{print $6,int($NF)}' "$RESEARCH/investigations/tet_reference/results/ncbi_runs.tsv")
    export TMPDIR=$root NCBI_SETTINGS=$root/ncbi_settings HOME=$root
    cd "$root"
    ulimit -c 0
    mkdir -p "$run.quality"
    set -x
    time /home/ubuntu/miniconda3/bin/conda run --no-capture-output --prefix /home/ubuntu/miniconda3/envs/te_analysis vdb-dump "$root/$run.sra" -T SEQUENCE -f tab -I -C 'READ,(INSDC:quality:text:phred_33)QUALITY' --output-buffer-size 8388608 --disable-multithreading | "$root/full_qual" "$run" "$cycles" "$spots" "$WORK/reference_data/mm10.fa" "$WORK/retained/tet_reference/unique40.bin" "$run.quality" "$root/controls.txt"
    exit
fi
record_tet_stage rescan_build g++ -O3 -std=c++17 -Wall -DTET_QC_RESCAN "$base/full_map.cpp" -lz -o "$root/full_qual"
record_tet_stage rescan_keys "$PY" -u "$base/rescan.py" keys
for n in "$@";do
    [[ $n == 299 || $n == 300 ]]
    run="SRR13665$n"
    df -h "$WORK"
    test -z "$(find "$root" -maxdepth 1 -name 'SRR*.sra' ! -name "$run.sra" -print -quit)"
    record_tet_stage rescan_download_$n "$PY" -u "$base/public_sra.py" "$run"
    # Exact NCBI MD5 match links to internal archive validation in the initial pass.
    grep -q '^exit 0 ' "$RESEARCH/investigations/tet_reference/logs/validate_$n.log"
    record_tet_stage rescan_stream_$n bash "$base/rescan.sh" stream "$run"
    record_tet_stage rescan_pack_$n "$PY" -u "$base/rescan.py" "$run"
    for chrom in {1..19};do
        test -s "$WORK/retained/tet_reference/unfiltered/$run/chr$chrom.npz"
    done
    rm -- "$root/$run.sra" "$root/$run.quality/controls.bin" "$root/$run.quality"/chr{1..19}.ev
    rmdir -- "$root/$run.quality"
    find "$root/${run}_chunks" -mindepth 1 -maxdepth 1 -type f -name '[0-9]*' -size 0 -delete
    rmdir -- "$root/${run}_chunks"
    df -h "$WORK"
done
