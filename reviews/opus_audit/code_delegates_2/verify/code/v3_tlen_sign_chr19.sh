#!/bin/bash
# research/reviews/opus_audit/code_delegates_2/verify/code/v3_tlen_sign_chr19.sh
# CD2-5 minimal check: count proper-pair read-1 records (-f 66) on chr19 by TLEN sign in one lab BAM,
# and compare with the rows on chr19 in Opus's converted parquet (bam_fragments.py keeps TLEN>0 only).
set -euo pipefail
BAM=$1; PARQ=$2
S=/data2/codex/work/environments/mariner_env/bin/samtools
echo "# $(date -u +%FT%TZ) BAM=$BAM"
$S view -@ 2 -f 66 "$BAM" chr19 | awk -F'\t' '{if($9>0)p++; else if($9<0)n++; else z++} END{printf "read1_f66_chr19\tTLEN>0\t%d\tTLEN<0\t%d\tTLEN=0\t%d\n",p,n,z}'
/data2/codex/work/environments/astra/bin/python -I -c "
import pyarrow.parquet as pq, sys
t=pq.read_table(sys.argv[1],columns=['ch','span']).to_pandas()
print('parquet_chr19_rows', int((t.ch==19).sum()), 'all_rows', len(t))
" "$PARQ"
echo "# $(date -u +%FT%TZ) done"
