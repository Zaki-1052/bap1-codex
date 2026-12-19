#!/bin/bash
# research/reviews/opus_audit/code_main/verify/code/bam_tlen_halves.sh
# Independent check of CM-F1: among proper-pair read-1 records (-f 66), split by TLEN sign and by
# whether POS==PNEXT; tabulate counts and fragment-length classes for each half. Usage: bash bam_tlen_halves.sh BAM CHROM
set -euo pipefail
S=/data2/codex/work/environments/mariner_env/bin/samtools
BAM=$1; CHR=$2
echo "start $(date -u +%FT%TZ) $BAM $CHR"
$S view -f 66 "$BAM" "$CHR" | awk -F'\t' '
{ t=$9; s=(t>0)?"pos":((t<0)?"neg":"zero"); eq=($4==$8)?"eqpos":"diffpos"; a=(t<0)?-t:t;
  c=(a<120)?"lt120":((a<=250)?"120to250":"gt250"); q=($5>=30)?"q30":"qlt30";
  n[s]++; ne[s" "eq]++; nc[s" "c]++; nq[s" "q]++; sa[s]+=a }
END { for(k in n) print "n", k, n[k], "meanspan", sa[k]/n[k];
      for(k in ne) print "eq", k, ne[k]; for(k in nc) print "len", k, nc[k]; for(k in nq) print "mapq", k, nq[k] }' | sort
echo "end $(date -u +%FT%TZ)"
