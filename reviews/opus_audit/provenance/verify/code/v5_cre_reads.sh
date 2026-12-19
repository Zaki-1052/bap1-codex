#!/bin/bash
# /data2/codex/research/reviews/opus_audit/provenance/verify/code/v5_cre_reads.sh
# Verifier check for PROV-5, orthogonal to the Atoh1-footprint evidence: does the public H3K27me3LateCtrl2 library
# (240725 index-9 "ctrl-1") contain P1 cre transgene DNA? Streams the first N read records of each mate from the public
# SRA-source FASTQs (no lab data sent anywhere), aligns each mate separately in --local mode to P1 cre (X03453.1, the
# same accession the spike analysis used), and counts mates with a local alignment of >=50 aligned bases and AS>=80,
# and read pairs with at least one such mate. Comparators: H3K27me3LateCtrl1 and LateCtrl4 (Cre-negative by footprint)
# and H3K27me3LateMut2 (same 2024-07-25 collection, Cre-positive mutant).
# Usage: v5_cre_reads.sh <N_records>
set -euo pipefail
N=$1
E=/data2/codex/work/environments/mariner_env/bin
S=/data2/codex/work/scratch/opus_audit/provenance_verify/cre
OUT=/data2/codex/research/reviews/opus_audit/provenance/verify/results/v5_cre_counts.tsv
mkdir -p $S/idx $S/fq
echo "UTC $(date -u +%FT%TZ) N=$N"
grep -v '^$' /data2/codex/work/scratch/opus/spike/refs/X03453.1.fa > $S/idx/cre.fa
md5sum $S/idx/cre.fa
[ -e $S/idx/cre.1.bt2 ] || $E/bowtie2-build -q $S/idx/cre.fa $S/idx/cre
META=/data2/codex/research/investigations/fragments/results/public_metadata.tsv
echo -e "library\tdate\trecords_R1\trecords_R2\tcre_mates_R1\tcre_mates_R2\tcre_pairs_either_mate" > $OUT
for lib in H3K27me3LateCtrl2 H3K27me3LateCtrl1 H3K27me3LateCtrl4 H3K27me3LateMut2; do
  row=$(awk -F'\t' -v L=$lib '$11==L' $META)
  date=$(echo "$row" | cut -f15); u1=$(echo "$row" | cut -f30); u2=$(echo "$row" | cut -f34)
  for m in 1 2; do
    u=$u1; [ $m = 2 ] && u=$u2
    f=$S/fq/${lib}_R${m}.fastq
    if [ ! -s $f ] || [ $(wc -l < $f) -ne $((4*N)) ]; then
      # curl receives SIGPIPE when head closes; completeness is checked by the line count below
      ($E/curl -sS --retry 5 --retry-delay 3 "$u" 2>$S/fq/${lib}_R${m}.curl.err | zcat 2>/dev/null | head -n $((4*N)) > $f) || true
    fi
    [ $(wc -l < $f) -eq $((4*N)) ] || { echo "FAIL: $f has $(wc -l < $f) lines, expected $((4*N))"; exit 1; }
    # all reported local alignments are kept in a SAM for inspection; the filter is applied afterwards.
    # (attempt 1 compared AS as a string in awk; "+0" forces a numeric comparison)
    $E/bowtie2 --local -p 4 --no-unal --no-hd -x $S/idx/cre -U $f 2> $S/${lib}_R${m}.bt2.log > $S/${lib}_R${m}.cre.sam
    awk '{ as=-1; for(i=12;i<=NF;i++) if($i ~ /^AS:i:/) as=substr($i,6)+0;
           cig=$6; n=0; while (match(cig,/[0-9]+M/)) { n+=substr(cig,RSTART,RLENGTH-1)+0; cig=substr(cig,RSTART+RLENGTH) }
           if (as>=80 && n>=50) print $1 }' $S/${lib}_R${m}.cre.sam | sed 's#/[12]$##' | sort -u > $S/${lib}_R${m}.cre_ids
  done
  c1=$(wc -l < $S/${lib}_R1.cre_ids); c2=$(wc -l < $S/${lib}_R2.cre_ids)
  cp=$(cat $S/${lib}_R1.cre_ids $S/${lib}_R2.cre_ids | sort -u | wc -l)
  echo -e "$lib\t$date\t$N\t$N\t$c1\t$c2\t$cp" | tee -a $OUT
done
echo "UTC $(date -u +%FT%TZ) done"
