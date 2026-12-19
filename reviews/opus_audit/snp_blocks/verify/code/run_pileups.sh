#!/bin/bash
# research/reviews/opus_audit/snp_blocks/verify/code/run_pileups.sh
# Verifier allele counting with samtools mpileup (independent engine from the auditor's count_alleles.py).
# Mode "regional": chr8:28-75 Mb and chr14:28-35 Mb at regional_positions.bed (all union sites not N in the lab
# reference; a first run with shared11-only positions is kept in scratch old_first_positions_run/) for all 62 libraries.
# Mode "genome": genome-wide shared11.bed for the 24 subsampled libraries (sorted copies).
# Filters: MAPQ>=30, BQ>=20, BAQ off, anomalous (non-proper) pairs dropped (mpileup default), overlap
# removal on (default), UNMAP/SECONDARY/QCFAIL/DUP/SUPPLEMENTARY excluded. Duplicates are NOT collapsed
# unless flagged (difference from the auditor).
set -uo pipefail
MODE=$1; NPAR=${2:-2}
S=/data2/codex/work/environments/mariner_env/bin/samtools
P=/data2/codex/work/environments/astra/bin/python
V=/data2/codex/research/reviews/opus_audit/snp_blocks/verify
W=/data2/codex/work/scratch/opus_audit/snp_blocks_verify
mkdir -p $W/pile_$MODE
export S P V W MODE
echo "$(date -u +%FT%TZ) start $MODE"
tail -n +2 /data2/codex/research/reviews/opus_audit/snp_blocks/results/libraries.tsv | awk -F'\t' '{print $1"\t"$4"\t"$7}' | \
 while IFS=$'\t' read lib depth bam; do
   if [ "$depth" = "subsampled" ]; then bam=$W/subsorted/$lib.bam; fi
   if [ "$MODE" = "genome" ] && [ "$depth" != "subsampled" ]; then continue; fi
   echo -e "$lib\t$bam"
 done | xargs -P $NPAR -L 1 bash -c '
   lib=$0; bam=$1; o=$W/pile_$MODE/$lib.tsv.gz
   [ -s $o ] && exit 0
   F="-B -q 30 -Q 20 --ff UNMAP,SECONDARY,QCFAIL,DUP,SUPPLEMENTARY -d 1000000 --no-output-ins --no-output-ins --no-output-del --no-output-del --no-output-ends"
   if [ "$MODE" = "regional" ]; then
     ( $S mpileup $F -l $W/regional_positions.bed -r chr8:28000001-75000000 $bam; $S mpileup $F -l $W/regional_positions.bed -r chr14:28000001-35000000 $bam ) 2> $V/logs/pile/$lib.$MODE.err | $P -I $V/code/pileup_count.py $o.partial.gz 2>> $V/logs/pile/$lib.$MODE.err
   else
     $S mpileup $F -l $W/shared11.bed $bam 2> $V/logs/pile/$lib.$MODE.err | $P -I $V/code/pileup_count.py $o.partial.gz 2>> $V/logs/pile/$lib.$MODE.err
   fi
   st=$?
   if [ $st -eq 0 ]; then mv $o.partial.gz $o; echo "$(date -u +%FT%TZ) $lib done"; else echo "$(date -u +%FT%TZ) $lib FAILED $st"; fi'
echo "$(date -u +%FT%TZ) all done $MODE"
