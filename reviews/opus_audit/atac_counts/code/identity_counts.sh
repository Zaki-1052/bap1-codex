#!/bin/bash
# research/reviews/opus_audit/atac_counts/code/identity_counts.sh
# Input identity: compare MACS2 'total fragments in treatment' (250310 dup.marked BAMs, from peaks.xls headers)
# with properly paired read-1 records in the 251126 realignments of the same public FASTQs.
set -euo pipefail
ST=/data2/codex/work/environments/mariner_env/bin/samtools
OUT=$(dirname "$0")/../results/identity_counts.tsv
echo -e "library\tproper_read1_all\tproper_read1_q15" > "$OUT"
for l in ctrl1 mut1 ctrl2 mut2 ctrl3 mut3; do
  d=/data/rs_256/atac_workdir/aligned.aug10/251126_ATAC_adult; [[ $l == mut* ]] && d=${d}_mutant
  b=$d/sorted_ATAC${l}_aligned_reads.bam
  a=$($ST view -@ 2 -c -f 66 -F 256 "$b"); q=$($ST view -@ 2 -c -f 66 -F 256 -q 15 "$b")
  echo -e "ATAC$l\t$a\t$q" >> "$OUT"; echo "$(date -u +%FT%TZ) ATAC$l"
done
