#!/bin/bash
# research/reviews/opus_audit/snp_blocks/verify/code/run_pileup_genome_full.sh
# Genome-wide k>=6 shared-site pileup for selected full-depth ATAC libraries (mixture test for ATACmut1).
# Usage: run_pileup_genome_full.sh LIB1 LIB2 ...   (runs them in parallel, one mpileup each)
set -uo pipefail
S=/data2/codex/work/environments/mariner_env/bin/samtools
P=/data2/codex/work/environments/astra/bin/python
V=/data2/codex/research/reviews/opus_audit/snp_blocks/verify
W=/data2/codex/work/scratch/opus_audit/snp_blocks_verify
mkdir -p $W/pile_genome_full
for lib in "$@"; do
  bam=$(awk -F'\t' -v l=$lib '$1==l{print $7}' /data2/codex/research/reviews/opus_audit/snp_blocks/results/libraries.tsv)
  ( echo "$(date -u +%FT%TZ) start $lib $bam"
    $S mpileup -B -q 30 -Q 20 --ff UNMAP,SECONDARY,QCFAIL,DUP,SUPPLEMENTARY -d 1000000 --no-output-ins --no-output-ins --no-output-del --no-output-del --no-output-ends -l $W/k6_autosomal.bed $bam 2> $V/logs/pile/$lib.genome_full.err | \
      $P -I $V/code/pileup_count.py $W/pile_genome_full/$lib.tsv.gz.partial 2>> $V/logs/pile/$lib.genome_full.err && \
      mv $W/pile_genome_full/$lib.tsv.gz.partial $W/pile_genome_full/$lib.tsv.gz && echo "$(date -u +%FT%TZ) done $lib" || echo "$(date -u +%FT%TZ) FAILED $lib" ) &
done
wait
