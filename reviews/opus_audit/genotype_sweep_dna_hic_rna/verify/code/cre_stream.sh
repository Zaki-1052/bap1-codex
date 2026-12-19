#!/usr/bin/env bash
# research/reviews/opus_audit/genotype_sweep_dna_hic_rna/verify/code/cre_stream.sh
# Verifier's independent cre search in adult nuclear RNA FASTQs, keeping the full FASTQ record
# (header, sequence, quality joined by tabs) so mates can be paired and duplicates collapsed.
# Usage: cre_stream.sh <probe file> <out dir> <library> [<library> ...]
# Two streams (both mates of one library) run at a time: about 3 CPU cores.
set -uo pipefail
export LC_ALL=C
pat=$1; out=$2; shift 2
mkdir -p "$out"
for lib in "$@"; do
  for m in 1 2; do
    (
      f=/data2/rs_256/rnaseq/mouse/fastqs/${lib}_${m}.fastq.gz
      zcat "$f" | paste - - - - | grep -F -f "$pat" > "$out/${lib}_${m}.cre.tsv"
      st=("${PIPESTATUS[@]}")
      echo -e "$(date -u +%FT%TZ)\t$lib\t$m\tzcat=${st[0]} paste=${st[1]} grep=${st[2]}\t$(wc -l < "$out/${lib}_${m}.cre.tsv")" >> "$out/stream_status.tsv"
    ) &
  done
  wait
  echo "$(date -u +%FT%TZ) $lib done"
done
