#!/bin/bash
# run_expansion_sra_retry.sh: the first run_expansion.sh invocation read the wrong columns for the SRA
# Normalized URL/md5 (fields 13/14 instead of 11/12), so the three SRA-route libraries failed to fetch.
# This retry fetches them with the corrected fields, waits for the main driver (PID given) to finish,
# then aligns them sequentially and deletes their FASTQs. Usage: run_expansion_sra_retry.sh <table> <main_pid>
set -u
TAB=$1; MAIN=$2
S=/data2/codex/work/scratch/opus/spike
CODE=/data2/codex/research/investigations/ub_composition/spike/code
FL=$S/logs/expansion_sra_fetch.log; : > $FL
LIBS=""
while IFS=$'\t' read lib run url md5; do
  if $CODE/fetch_sra.sh "$lib" "$run" "$url" "$md5" 4000000 $S >> $FL 2>&1; then LIBS="$LIBS $lib"; else echo "FETCH_FAILED $lib" >> $FL; fi
done < <(tail -n +2 $TAB | awk -F'\t' '$6=="sra_normalized"{print $1"\t"$2"\t"$11"\t"$12}')
while kill -0 $MAIN 2>/dev/null; do sleep 10; done
for lib in $LIBS; do
  if $CODE/align_library.sh $lib; then echo "DONE $lib $(date -u +%FT%TZ)"; else echo "ALIGN_FAILED $lib"; fi
  rm -f $S/fastq/${lib}_R1.fastq $S/fastq/${lib}_R2.fastq $S/trim/${lib}_1.fq $S/trim/${lib}_2.fq \
        $S/trim/${lib}.sub_1.fq $S/trim/${lib}.sub_2.fq $S/trim/${lib}.cand_1.fq $S/trim/${lib}.cand_2.fq
done
echo ALLDONE
