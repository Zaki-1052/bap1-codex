#!/bin/bash
# research/reviews/opus_audit/snp_blocks/verify/code/run_private.sh
# Pileups at autosomal sites private to one classical strain (private1.bed) for the 24 subsampled libraries, serially.
set -uo pipefail
S=/data2/codex/work/environments/mariner_env/bin/samtools
P=/data2/codex/work/environments/astra/bin/python
V=/data2/codex/research/reviews/opus_audit/snp_blocks/verify
W=/data2/codex/work/scratch/opus_audit/snp_blocks_verify
mkdir -p $W/pile_private
for b in $W/subsorted/*.bam; do
  lib=$(basename $b .bam); o=$W/pile_private/$lib.tsv.gz
  [ -s $o ] && continue
  $S mpileup -B -q 30 -Q 20 --ff UNMAP,SECONDARY,QCFAIL,DUP,SUPPLEMENTARY -d 1000000 --no-output-ins --no-output-ins --no-output-del --no-output-del --no-output-ends -l $W/private1.bed $b 2> $V/logs/pile/$lib.private.err | \
    $P -I $V/code/pileup_count.py $o.partial 2>> $V/logs/pile/$lib.private.err && mv $o.partial $o && echo "$(date -u +%FT%TZ) done $lib" || echo "$(date -u +%FT%TZ) FAILED $lib"
done
echo "$(date -u +%FT%TZ) all done"
