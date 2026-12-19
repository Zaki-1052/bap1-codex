#!/usr/bin/env bash
# research/reviews/opus_audit/genotype_sweep_dna_hic_rna/code/cre_rna_adult.sh
# Count reads containing a loxP-free P1 cre 25-mer (results/rna_kmers/cre_kmers.txt) in the 14
# local adult nuclear RNA FASTQs. Mutants are the positive control: if they show no cre reads,
# Math1-Cre is not transcribed in adult cerebellum and the marker is uninformative.
set -uo pipefail
export LC_ALL=C
pat=$1; out=$2
mkdir -p "$out"
: > "$out/cre_counts.tsv"   # added after the logged run so a rerun does not append to old counts
for lib in RNAseqLateCtrl6 RNAseqLateCtrl7 RNAseqLateMut6 RNAseqLateMut7 RNAseqLateCtrl1 RNAseqLateCtrl2 RNAseqLateCtrl3 RNAseqLateCtrl4 RNAseqLateCtrl5 RNAseqLateMut1 RNAseqLateMut2 RNAseqLateMut3 RNAseqLateMut4 RNAseqLateMut5; do
  for m in 1 2; do
    ( zcat /data2/rs_256/rnaseq/mouse/fastqs/${lib}_${m}.fastq.gz | grep -F -f "$pat" > "$out/${lib}_${m}.cre.txt"
      echo -e "$lib\t$m\t${PIPESTATUS[*]}\t$(wc -l < "$out/${lib}_${m}.cre.txt")" >> "$out/cre_counts.tsv" ) &
  done
  wait
  echo "$(date -u +%FT%TZ) $lib done"
done
