#!/bin/bash
# research/reviews/opus_audit/code_delegates_2/code/route_parity.sh
# Route parity test: the same first N read pairs of a P12 H3K27me3 library processed by (a) the laboratory BAM route
# (Trimmomatic + Bowtie 2.4.2, as in /data2/rs_256/workdir/aligned.aug10/sorted/P12/, then collate + Astra's pairs)
# and (b) the realignment route used for adult H2AK119ub and adult H3K27me3 (fastp 1.0.1 + Bowtie 2.5.4
# --dovetail --phred33 --seed 1, same hard-masked lab index, then Astra's pairs).
# Usage: route_parity.sh <public_name> <srr> <url_R1> <url_R2> <lab_bam> <N>
# Writes only to the audit scratch folder. Uses 4 threads.
set -euo pipefail
name=$1; srr=$2; u1=$3; u2=$4; labbam=$5; N=$6
B=/data2/codex/work/environments/mariner_env/bin
PAIRS=/data2/codex/work/retained/fragments/pairs
INDEX=/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10
W=/data2/codex/work/scratch/opus_audit/code_delegates_2/parity/$name
mkdir -p $W
echo "start $(date -u +%FT%TZ) $name $srr N=$N"
# (a) public submitter FASTQ, first N records per mate; rename each read to <srr>.<record number> so names match the lab BAM
for m in 1 2; do
  u=$u1; [ $m = 2 ] && u=$u2
  ( $B/curl -sS --retry 5 --retry-connrefused "$u" | zcat 2>/dev/null | head -n $((4*N)) \
    | awk -v s=$srr 'NR%4==1{printf "@%s.%d\n", s, (NR+3)/4; next} NR%4==3{print "+"; next} {print}' > $W/in$m.fq ) || true
done
l1=$(wc -l < $W/in1.fq); l2=$(wc -l < $W/in2.fq)
[ "$l1" = "$((4*N))" ] && [ "$l2" = "$((4*N))" ] || { echo "truncated FASTQ $l1 $l2"; exit 1; }
$B/fastp -i $W/in1.fq -I $W/in2.fq -o $W/trim1.fq -O $W/trim2.fq --thread 4 --length_required 20 \
  --detect_adapter_for_pe --trim_poly_g --json $W/fastp.json --html $W/fastp.html 2> $W/fastp.log
$B/bowtie2 -p 4 --dovetail --phred33 --seed 1 -x $INDEX -1 $W/trim1.fq -2 $W/trim2.fq 2> $W/bowtie2.log \
  | $B/samtools view -b -o $W/realigned.bam -
$PAIRS $W/realigned.bam $W/realigned.bin > $W/realigned.metrics
# (b) laboratory BAM restricted to the same spots (read name suffix <= N), name-collated, same pairs binary
$B/samtools view -h -@ 2 $labbam | awk -v n=$N 'BEGIN{FS="\t"} /^@/{print; next} {split($1,a,"."); if (a[2]+0 <= n) print}' \
  | $B/samtools view -b -o $W/lab_subset.bam -
$B/samtools collate -O -u $W/lab_subset.bam $W/collate_tmp | $PAIRS - $W/lab.bin > $W/lab.metrics
echo "metrics realigned: $(cat $W/realigned.metrics)"
echo "metrics lab:       $(cat $W/lab.metrics)"
echo "end $(date -u +%FT%TZ)"
