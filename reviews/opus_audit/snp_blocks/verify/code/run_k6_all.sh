#!/bin/bash
# research/reviews/opus_audit/snp_blocks/verify/code/run_k6_all.sh
# Genome-wide autosomal k>=6 site pileups (k6_autosomal.bed) for every library not yet done (subsampled libraries
# use the verifier's sorted copies). Same mpileup filters as run_pileups.sh. NPAR jobs at a time.
set -uo pipefail
NPAR=${1:-2}
S=/data2/codex/work/environments/mariner_env/bin/samtools
P=/data2/codex/work/environments/astra/bin/python
V=/data2/codex/research/reviews/opus_audit/snp_blocks/verify
W=/data2/codex/work/scratch/opus_audit/snp_blocks_verify
export S P V W
tail -n +2 /data2/codex/research/reviews/opus_audit/snp_blocks/results/libraries.tsv | awk -F'\t' '{print $1"\t"$4"\t"$7}' | \
 while IFS=$'\t' read lib depth bam; do [ "$depth" = "subsampled" ] && bam=$W/subsorted/$lib.bam; echo -e "$lib\t$bam"; done | \
 xargs -P $NPAR -L 1 bash -c '
  lib=$0; bam=$1; o=$W/pile_genome_full/$lib.tsv.gz
  [ -s $o ] && exit 0
  $S mpileup -B -q 30 -Q 20 --ff UNMAP,SECONDARY,QCFAIL,DUP,SUPPLEMENTARY -d 1000000 --no-output-ins --no-output-ins --no-output-del --no-output-del --no-output-ends -l $W/k6_autosomal.bed $bam 2> $V/logs/pile/$lib.genome_full.err | \
    $P -I $V/code/pileup_count.py $o.partial 2>> $V/logs/pile/$lib.genome_full.err && mv $o.partial $o && echo "$(date -u +%FT%TZ) done $lib" || echo "$(date -u +%FT%TZ) FAILED $lib"'
echo "$(date -u +%FT%TZ) all done"
