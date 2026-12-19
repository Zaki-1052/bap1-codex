#!/bin/bash
# fetch_sra.sh: for runs without a submitter FASTQ on the SRA source bucket, download the SRA Normalized
# object, verify its md5 against the NCBI record, and extract the first N spots with fastq-dump.
# Usage: fetch_sra.sh <library_name> <run> <url> <md5> <N> <scratch_dir>
set -euo pipefail
lib=$1; run=$2; url=$3; md5=$4; N=$5; S=$6
C=/data2/codex/work/environments/mariner_env/bin/curl
FD=/home/ubuntu/miniconda3/envs/te_analysis/bin/fastq-dump
mkdir -p $S/sra/$run $S/home $S/fastq
$C -sS --retry 5 --retry-connrefused -o $S/sra/$run/$run.sra "$url"
got=$(md5sum $S/sra/$run/$run.sra | cut -d' ' -f1)
[ "$got" = "$md5" ] || { echo "MD5 MISMATCH $lib $got $md5"; exit 1; }
HOME=$S/home $FD --split-files -X $N --defline-seq '@$ac.$si $sn/$ri' --defline-qual '+' -O $S/sra/$run $S/sra/$run/$run.sra
mv $S/sra/$run/${run}_1.fastq $S/fastq/${lib}_R1.fastq
mv $S/sra/$run/${run}_2.fastq $S/fastq/${lib}_R2.fastq
rm -f $S/sra/$run/$run.sra; rmdir $S/sra/$run
echo -e "$lib\tsra_normalized\t$run\tmd5_ok\t$(( $(wc -l < $S/fastq/${lib}_R1.fastq) / 4 ))\t$(( $(wc -l < $S/fastq/${lib}_R2.fastq) / 4 ))"
