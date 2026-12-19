#!/usr/bin/env bash
# investigations/tet_reference/code/quality.sh
set -euxo pipefail
tmp="$WORK/scratch/tet_reference"
dest="$WORK/retained/tet_reference"
tool="$tmp/quality"
ulimit -c 0
run=$1
out="$dest/$run.qual"
if [[ $run == SRR13665298 || $run == SRR13665292 ]]; then
  cd "$tmp"
  export TMPDIR=$tmp NCBI_SETTINGS=$tmp/ncbi_settings HOME=$tmp
  /home/ubuntu/miniconda3/bin/conda run --no-capture-output --prefix /home/ubuntu/miniconda3/envs/te_analysis vdb-dump "$tmp/$run.sra" -R 1-7000000 -T SEQUENCE -f tab -I -C 'READ,(INSDC:quality:text:phred_33)QUALITY' --output-buffer-size 8388608 --disable-multithreading | "$tool" "$dest/unique40.bin" "$WORK/reference_data/mm10.fa" vdb "$out.tmp"
else
  "$tool" "$dest/unique40.bin" "$WORK/reference_data/mm10.fa" "$WORK/downloads/tet_reference/$run.prefix" "$out.tmp"
fi
mv "$out.tmp" "$out"
