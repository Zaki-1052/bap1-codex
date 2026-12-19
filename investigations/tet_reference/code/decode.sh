#!/usr/bin/env bash
# investigations/tet_reference/code/decode.sh
set -euo pipefail
root="$WORK/scratch/tet_reference"
run=$1
read -r spots cycles < <(awk -v run="$run" -F '\t' '$1==run{print $6,int($NF)}' "$RESEARCH/investigations/tet_reference/results/ncbi_runs.tsv")
archive=$root/$run.sra
env_prefix=(/home/ubuntu/miniconda3/bin/conda run --no-capture-output --prefix /home/ubuntu/miniconda3/envs/te_analysis)
cd "$root"
export TMPDIR=$root NCBI_SETTINGS=$root/ncbi_settings HOME=$root
ulimit -c 0
set -x
df -h .
test -s "$archive"
mkdir -p "$run.calls"
if [[ ${2:-fast} == validate ]];then
    "${env_prefix[@]}" vdb-validate "$archive"
    exit
fi
cmd=(vdb-dump "$archive" -T SEQUENCE -f tab -I -C 'READ,(INSDC:quality:text:phred_33)QUALITY' --output-buffer-size 8388608 --disable-multithreading)
date -u
time "${env_prefix[@]}" "${cmd[@]}" | "$root/full_vdb" "$run" "$cycles" "$spots" "$WORK/reference_data/mm10.fa" "$WORK/retained/tet_reference/unique40.bin" "$run.calls"
du -sh "$run.calls"
df -h .
