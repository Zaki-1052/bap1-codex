#!/bin/bash
# research/reviews/opus_audit/snp_blocks/verify/code/cre_recount.sh
# Verifier recount of Cre-containing reads in the adult ATAC BAMs (different k-mer set and read set from the
# auditor's flox_cre_check.py): every 24-mer (both strands) of X03453.1 positions 101-1553 (P1 cre region, loxP at
# 34-67 excluded); ALL unmapped records (flag 4, placed or unplaced) scanned; also mapped records scanned as a
# negative control. idxstats gives autosomal and chrY mapped reads for normalisation.
# Usage: cre_recount.sh <out.tsv>   (runs 3 libraries at a time)
set -uo pipefail
S=/data2/codex/work/environments/mariner_env/bin/samtools
W=/data2/codex/work/scratch/opus_audit/snp_blocks_verify/cre
mkdir -p $W
grep -v '>' /data2/codex/work/scratch/opus/spike/refs/X03453.1.fa | tr -d '\n' | tr a-z A-Z > $W/cre.seq
python_rc='import sys; s=open(sys.argv[1]).read().strip(); c={"A":"T","C":"G","G":"C","T":"A"}
for i in range(100, len(s)-23):
    k=s[i:i+24]; print(k); print("".join(c[x] for x in reversed(k)))'
/data2/codex/work/environments/astra/bin/python -I -c "$python_rc" $W/cre.seq | sort -u > $W/cre_24mers.txt
echo "# $(date -u +%FT%TZ) kmers $(wc -l < $W/cre_24mers.txt)" >&2
export S W
echo -e "lib\tunmapped_records\tcre_unmapped\tcre_mapped_control\tautosomal_mapped\tchrY_mapped" > $1
tail -n +2 /data2/codex/research/reviews/opus_audit/snp_blocks/results/libraries.tsv | awk -F'\t' '$2=="ATAC"{print $1"\t"$7}' | \
 xargs -P 3 -L 1 bash -c '
  lib=$0; bam=$1
  un=$($S view -c -f 4 $bam)
  cu=$($S view -f 4 $bam | cut -f10 | grep -c -F -f $W/cre_24mers.txt)
  cm=$($S view -F 4 $bam chr8:49000000-50500000 | cut -f10 | grep -c -F -f $W/cre_24mers.txt)
  au=$($S idxstats $bam | awk "\$1 ~ /^chr[0-9]+\$/ {s+=\$3} END{print s}")
  cy=$($S idxstats $bam | awk "\$1==\"chrY\"{print \$3}")
  echo -e "$lib\t$un\t$cu\t$cm\t$au\t$cy"; echo "$(date -u +%FT%TZ) $lib done" >&2' >> $1
