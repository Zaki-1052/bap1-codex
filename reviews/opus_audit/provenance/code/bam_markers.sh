#!/usr/bin/env bash
# /data2/codex/research/reviews/opus_audit/provenance/code/bam_markers.sh
# For each lab BAM given: properly paired MAPQ>=30 read counts (samtools view -c -f 2 -q 30) overlapping
# (a) the Math1-Cre Atoh1 footprint chr6:64,733,500-64,735,000 and its local 2 Mb background,
# (b) the Bap1 floxed interval chr14:31,254,032-31,256,791 and its flanks (Astra marker coordinates).
# Read-only: uses existing .bai indexes, writes nothing next to inputs.
set -euo pipefail
S=/data2/codex/work/environments/mariner_env/bin/samtools
echo -e "bam\tfp\tbg\tfp_ratio\tbap1_del\tbap1_flank\tbap1_ratio"
for b in "$@"; do
  fp=$($S view -c -f 2 -q 30 "$b" chr6:64733501-64735000)
  bg=$($S view -c -f 2 -q 30 "$b" chr6:63733501-64715000 chr6:64745001-65735000)
  d=$($S view -c -f 2 -q 30 "$b" chr14:31254033-31256791)
  fl=$($S view -c -f 2 -q 30 "$b" chr14:31251450-31253575 chr14:31257289-31259944)
  fr=$(awk -v a=$fp -v b=$bg 'BEGIN{ if(b>0) printf "%.2f", (a/1500)/(b/(981500+990000)); else print "NA"}')
  br=$(awk -v a=$d -v b=$fl 'BEGIN{ if(b>0) printf "%.3f", (a/2759)/(b/4782); else print "NA"}')
  echo -e "$(basename $b)\t$fp\t$bg\t$fr\t$d\t$fl\t$br"
done
