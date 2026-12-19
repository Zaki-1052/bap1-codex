#!/bin/bash
# align_library.sh: trim one CUT&RUN library head (first N pairs), align to the non-mouse index,
# re-align non-mouse candidates to full mm10, estimate the mouse denominator on every 4th pair,
# and run a local-mode pass against vector elements. All outputs go to the scratch directory.
# Usage: align_library.sh <library_name>
set -euo pipefail
lib=$1
S=/data2/codex/work/scratch/opus/spike
B=/data2/codex/work/environments/mariner_env/bin
P=/data2/codex/work/environments/astra/bin/python
CODE=/data2/codex/research/investigations/ub_composition/spike/code
MM10=/data2/codex/work/reference_data/mm10_full/mm10
T=16
mkdir -p $S/trim $S/bam $S/logs
L=$S/logs/$lib
echo "start $(date -u +%FT%TZ)" > $L.timing

# 1. Pairing check (exact record counts, identical read names)
$P -I $CODE/check_pairs.py $lib $S/fastq/${lib}_R1.fastq $S/fastq/${lib}_R2.fastq > $L.pairs.tsv

# 2. Trimming with the lab's cutruntools Trimmomatic settings (TruSeq3 PE adapters)
PATH=$B:$PATH $B/trimmomatic PE -threads $T -phred33 \
  $S/fastq/${lib}_R1.fastq $S/fastq/${lib}_R2.fastq \
  $S/trim/${lib}_1.fq $S/trim/${lib}_1.unp.fq $S/trim/${lib}_2.fq $S/trim/${lib}_2.unp.fq \
  ILLUMINACLIP:$S/refs/lab_Truseq3.PE.fa:2:15:4:4:true LEADING:20 TRAILING:20 SLIDINGWINDOW:4:15 MINLEN:25 \
  > $L.trimmomatic.log 2>&1
rm -f $S/trim/${lib}_1.unp.fq $S/trim/${lib}_2.unp.fq

# 3. Non-mouse alignment: end-to-end, concordant pairs only (lab uses --dovetail; -X 700 for long fragments)
$B/bowtie2 -p $T --dovetail --no-mixed --no-discordant --no-unal -I 10 -X 700 --phred33 \
  -x $S/refs/nonmouse -1 $S/trim/${lib}_1.fq -2 $S/trim/${lib}_2.fq 2> $L.nonmouse.bowtie2 \
  | $B/samtools view -b -o $S/bam/${lib}.nonmouse.bam -
# candidate pairs back to FASTQ (name-collated, original orientation restored by samtools fastq)
$B/samtools collate -O -u $S/bam/${lib}.nonmouse.bam $S/bam/${lib}.collate_tmp \
  | $B/samtools fastq -F 0x900 -1 $S/trim/${lib}.cand_1.fq -2 $S/trim/${lib}.cand_2.fq -0 /dev/null -s /dev/null -n - 2> $L.candfastq.log

# 4. Re-align candidates to full mm10, permissive (very-sensitive, mixed and discordant allowed, unaligned kept)
$B/bowtie2 -p $T --very-sensitive --dovetail -I 10 -X 700 --phred33 \
  -x $MM10 -1 $S/trim/${lib}.cand_1.fq -2 $S/trim/${lib}.cand_2.fq 2> $L.candmouse.bowtie2 \
  | $B/samtools view -b -o $S/bam/${lib}.cand_mm10.bam -

# 5. Mouse denominator on every 4th trimmed pair, same settings as step 3
awk 'int((NR-1)/4)%4==0' $S/trim/${lib}_1.fq > $S/trim/${lib}.sub_1.fq
awk 'int((NR-1)/4)%4==0' $S/trim/${lib}_2.fq > $S/trim/${lib}.sub_2.fq
$B/bowtie2 -p $T --dovetail --no-mixed --no-discordant -I 10 -X 700 --phred33 \
  -x $MM10 -1 $S/trim/${lib}.sub_1.fq -2 $S/trim/${lib}.sub_2.fq 2> $L.mouse_sub.bowtie2 \
  | $B/samtools view -b -f 2 -F 0x900 -o $S/bam/${lib}.mouse_sub.bam -
echo -e "$lib\t$(( $(wc -l < $S/trim/${lib}_1.fq) / 4 ))\t$(( $(wc -l < $S/trim/${lib}.sub_1.fq) / 4 ))\t$(( $(wc -l < $S/trim/${lib}.cand_1.fq) / 4 ))" > $L.counts.tsv

# 6. Local-mode pass of each mate (unpaired) against vector elements and the E. coli lac region
$B/bowtie2 -p $T --local --no-unal --phred33 -x $S/refs/vectors \
  -U $S/trim/${lib}_1.fq,$S/trim/${lib}_2.fq 2> $L.vectors.bowtie2 \
  | $B/samtools view -b -o $S/bam/${lib}.vectors.bam -
echo "end $(date -u +%FT%TZ)" >> $L.timing
