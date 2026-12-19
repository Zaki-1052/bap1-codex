#!/usr/bin/env bash
# investigations/sequence/remote_probe.sh
# Check whether NCBI's public accession object supports measured, bounded row retrieval.
set -euo pipefail
work="$WORK/scratch/sequence/vdb_probe"
mkdir -p "$work"
cd "$work"
export HOME=$work TMPDIR=$work NCBI_SETTINGS=$work/config
env_prefix=(/home/ubuntu/miniconda3/bin/conda run --no-capture-output --prefix /home/ubuntu/miniconda3/envs/te_analysis)
address=$(awk -F'\t' '$8=="SRR16892995" {print $11}' "$RESEARCH/investigations/sequence/results/gu_sequencing.tsv")
test "$address" = "https://sra-pub-run-odp.s3.amazonaws.com/sra/SRR16892995/SRR16892995"
set -x
time timeout 270s "${env_prefix[@]}" vdb-dump "$address" -T SEQUENCE -f tab -I -R 1-250000 -C 'READ,(INSDC:quality:text:phred_33)QUALITY' --output-buffer-size 8388608 --disable-multithreading |
    awk -F'\t' '{if (NF != 3 || $1 != NR || length($2)!=302 || length($3)!=302) bad++} END {print NR, bad+0; if (NR != 250000 || bad) exit 1}'
du -sh "$work"
