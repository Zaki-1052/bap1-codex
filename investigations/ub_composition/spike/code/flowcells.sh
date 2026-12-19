#!/bin/bash
# flowcells.sh: flowcell:lane of the first read for each expansion library. Submitter FASTQs keep the
# Illumina name in the pair check; SRA-route libraries need the original spot name from SRA.
# Usage: flowcells.sh <expansion_libraries.tsv> <out.tsv>
S=/data2/codex/work/scratch/opus/spike
FD=/home/ubuntu/miniconda3/envs/te_analysis/bin/fastq-dump
mkdir -p $S/home
printf "library\tflowcell_lane\tsource\n" > $2
tail -n +2 $1 | while IFS=$'\t' read lib run rest; do
  n=$(cut -f6 $S/logs/$lib.pairs.tsv)
  if [[ $n == SRR* ]]; then
    n=$(HOME=$S/home timeout 60 $FD -X 1 -Z --defline-seq '@$ac.$si $sn' $run 2>/dev/null | head -1 | cut -d' ' -f2); src=sra_spot_name
  else src=pair_check_first_read; fi
  printf "%s\t%s\t%s\n" $lib $(echo $n | cut -d: -f1-4) $src >> $2
done
