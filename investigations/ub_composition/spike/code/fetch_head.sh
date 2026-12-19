#!/bin/bash
# fetch_head.sh: stream a public SRA-source FASTQ pair and keep exactly the first N records of each mate.
# Usage: fetch_head.sh <library_name> <url_R1> <url_R2> <N> <outdir>
# Records are complete 4-line FASTQ records (head -n 4N on decompressed text); no byte truncation.
set -u
lib=$1; u1=$2; u2=$3; N=$4; out=$5
C=/data2/codex/work/environments/mariner_env/bin/curl
mkdir -p "$out"
for m in 1 2; do
  u=$u1; [ $m = 2 ] && u=$u2
  # curl gets SIGPIPE when head closes; that is expected and checked below by line count.
  $C -sS --retry 5 --retry-connrefused --retry-delay 3 "$u" 2>"$out/${lib}_R${m}.curl.err" | zcat 2>/dev/null | head -n $((4*N)) > "$out/${lib}_R${m}.fastq" &
done
wait
l1=$(wc -l < "$out/${lib}_R1.fastq"); l2=$(wc -l < "$out/${lib}_R2.fastq")
echo -e "$lib\tR1_lines=$l1\tR2_lines=$l2\trecords_R1=$((l1/4))\trecords_R2=$((l2/4))"
