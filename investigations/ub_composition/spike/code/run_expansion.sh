#!/bin/bash
# run_expansion.sh: fetch the first 4M pairs for each new library (S3 submitter FASTQ or SRA Normalized),
# then run align_library.sh sequentially, deleting raw and trimmed FASTQs after each library.
# Pilot libraries (route pilot_reuse) are skipped. Usage: run_expansion.sh <library_table>
set -u
TAB=$1
S=/data2/codex/work/scratch/opus/spike
CODE=/data2/codex/research/investigations/ub_composition/spike/code
N=4000000
mkdir -p $S/fastq $S/logs
FL=$S/logs/expansion_fetch.log; : > $FL

fetch_s3() {  # lib u1 u2
  if $CODE/fetch_head.sh "$1" "$2" "$3" $N $S/fastq >> $FL 2>&1 \
     && [ "$(wc -l < $S/fastq/$1_R1.fastq)" = "$((4*N))" ] && [ "$(wc -l < $S/fastq/$1_R2.fastq)" = "$((4*N))" ]; then
    echo -e "$1\ts3_submitter" > $S/fastq/$1.ready
  else echo "FETCH_FAILED $1" >> $FL; fi
}
# S3 fetches: at most 4 libraries at a time (2 curl streams each)
(
  tail -n +2 $TAB | awk -F'\t' '$6=="s3_submitter"{print $1"\t"$7"\t"$8}' | while IFS=$'\t' read lib u1 u2; do
    while [ "$(jobs -rp | wc -l)" -ge 4 ]; do sleep 2; done
    fetch_s3 "$lib" "$u1" "$u2" &
  done; wait
) &
# SRA Normalized fetches: sequential
(
  tail -n +2 $TAB | awk -F'\t' '$6=="sra_normalized"{print $1"\t"$2"\t"$11"\t"$12}' | while IFS=$'\t' read lib run url md5; do
    if $CODE/fetch_sra.sh "$lib" "$run" "$url" "$md5" $N $S >> $FL 2>&1; then
      echo -e "$lib\tsra_normalized" > $S/fastq/$lib.ready
    else echo "FETCH_FAILED $lib" >> $FL; fi
  done
) &

# Alignment: sequential, S3 libraries first in table order, then SRA ones
ORDER=$(tail -n +2 $TAB | awk -F'\t' '$6=="s3_submitter"{print $1}'; tail -n +2 $TAB | awk -F'\t' '$6=="sra_normalized"{print $1}')
for lib in $ORDER; do
  while [ ! -e $S/fastq/$lib.ready ]; do
    grep -q "FETCH_FAILED $lib" $FL && break
    sleep 5
  done
  if [ ! -e $S/fastq/$lib.ready ]; then echo "SKIP $lib (fetch failed)"; continue; fi
  if $CODE/align_library.sh $lib; then echo "DONE $lib $(date -u +%FT%TZ)"; else echo "ALIGN_FAILED $lib"; fi
  rm -f $S/fastq/${lib}_R1.fastq $S/fastq/${lib}_R2.fastq $S/trim/${lib}_1.fq $S/trim/${lib}_2.fq \
        $S/trim/${lib}.sub_1.fq $S/trim/${lib}.sub_2.fq $S/trim/${lib}.cand_1.fq $S/trim/${lib}.cand_2.fq
done
wait
echo ALLDONE
