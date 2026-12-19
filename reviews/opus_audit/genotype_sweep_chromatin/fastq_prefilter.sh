#!/usr/bin/env bash
# research/reviews/opus_audit/genotype_sweep_chromatin/fastq_prefilter.sh
# Stage 1 for the 260812 FASTQ libraries (no BAM on EC2): align every read pair (both lanes)
# with Bowtie 2 --local to a mini-index (lab hard-masked mm10 chr14:31,233,400-31,277,400 around
# Bap1, chrY:700,000-1,400,000 for sex, P1 cre X03453.1) and keep pairs with any aligned mate.
# Stage 2 (fastq_realign.py) realigns those pairs to the full lab mm10 index so that MAPQ
# reflects the whole genome. Usage: fastq_prefilter.sh <library_name> <R1_lane1;R1_lane2>
set -euo pipefail
LIB=$1
R1S=$2
BT=/data2/codex/work/environments/mariner_env/bin
IG=$BT/igzip
S=/data2/codex/work/scratch/opus_audit/genotype_sweep_chromatin
OUTD=$S/fastq/$LIB
mkdir -p "$OUTD"
IFS=';' read -r -a R1 <<< "$R1S"
R2=()
for f in "${R1[@]}"; do R2+=("${f/_R1_001/_R2_001}"); done
for f in "${R1[@]}" "${R2[@]}"; do [ -s "$f" ] || { echo "missing $f" >&2; exit 2; }; done
echo "$(date -u) start $LIB R1=${R1[*]} R2=${R2[*]}"
"$BT/bowtie2" -p 3 --local --no-unal -x "$S/mini/mini" \
  -1 <("$IG" -dc "${R1[@]}") -2 <("$IG" -dc "${R2[@]}") \
  -S "$OUTD/mini.sam" 2> "$OUTD/mini.bowtie2.log"
echo "$(date -u) done $LIB $(grep -vc '^@' "$OUTD/mini.sam") records"
cat "$OUTD/mini.bowtie2.log"
