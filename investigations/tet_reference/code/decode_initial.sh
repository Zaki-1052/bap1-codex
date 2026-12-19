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
if [[ ${2:-fast} == fast ]];then
    cmd=(fasterq-dump "$archive" --split-spot --stdout --seq-defline '@$ac.$si/$ri' --qual-defline '+' --skip-technical --threads 2 --temp "$root" --disk-limit 4294967296 --disk-limit-tmp 4294967296)
else
    cmd=(fastq-dump --split-spot --skip-technical --stdout --readids "$archive")
fi
date -u
time "${env_prefix[@]}" "${cmd[@]}" | "$root/full_map" "$run" "$cycles" "$spots" "$WORK/reference_data/mm10.fa" "$WORK/retained/tet_reference/unique40.bin" "$run.calls"
du -sh "$run.calls"
df -h .
