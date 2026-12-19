#!/bin/bash
# research/reviews/opus_audit/align_filters/code/peak_recall.sh LIB CALLER SETTING [MACS2_Q]
# (MACS2_Q default 0.01; 'broad' runs --broad --broad-cutoff 0.1 as in the lab's macs2.broad branch:
#  the lab MeCP2-GST peak files have 9 columns, i.e. broadPeak, with minimum -log10 q 1.01)
# Re-call peaks for one lab library under one read-filter setting, the way the lab pipeline does:
#   SEACR : integer fragment pileup (lab: MACS2 -f BAMPE -B --keep-dup all treat_pileup -> change.bdg.py;
#           here bedtools genomecov -bg on the same fragments) -> SEACR_1.1.sh 0.01 non stringent
#   MACS2 : macs2 callpeak -f BEDPE -g mm -q 0.01 --keep-dup all (all fragments)
# SETTING: F0 (all proper pairs, duplicates kept = lab), Q10 (pair MAPQ>=10), D (coordinate duplicates
# collapsed), Q10D. Fragments come from this unit's extract_pairs.py parquets (proper pairs).
# Outputs in work/scratch/opus_audit/align_filters/recall/<LIB>_<CALLER>_<SETTING>*
set -euo pipefail
LIB=$1; CALLER=$2; SET=$3; MQ=${4:-0.01}
S=/data2/codex/work/scratch/opus_audit/align_filters
OUT=$S/recall; mkdir -p $OUT; cd $OUT
PY=/data2/codex/work/environments/astra/bin/python
BT=/data2/codex/work/environments/mariner_env/bin/bedtools
export PATH=/data2/codex/work/environments/mariner_env/bin:$PATH
FAI=/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa.fai
P=$OUT/${LIB}_${SET}
echo "[$(date -u '+%F %T') UTC] start $LIB $CALLER $SET"
$PY -I - "$S/frags/$LIB.parquet" "$SET" "$P.frag.bed" <<'EOF'
import sys, numpy as np, pandas as pd, pyarrow.parquet as pq
src, setting, out = sys.argv[1:4]
t = pq.read_table(src, columns=["ch", "left", "span", "mq1", "mq2"]).to_pandas()
names = {i: f"chr{i}" for i in range(1, 20)}; names.update({20: "chrX", 21: "chrY"})
t = t[t.ch.isin(list(names))]
q = 10 if setting in ("Q10", "Q10D") else 0
t = t[np.minimum(t.mq1, t.mq2) >= q]
if setting in ("D", "Q10D"):
    t = t.drop_duplicates(["ch", "left", "span"])
t = t.sort_values(["ch", "left"])
pd.DataFrame({"c": t.ch.map(names), "s": t.left.astype(np.int64), "e": t.left.astype(np.int64) + t.span.astype(np.int64)}).to_csv(out, sep="\t", header=False, index=False)
print(setting, len(t), file=sys.stderr)
EOF
if [ "$CALLER" = "SEACR" ]; then
  LC_ALL=C sort -k1,1 -k2,2n -S 2G --parallel=1 $P.frag.bed | $BT genomecov -bg -i - -g <(cut -f1,2 $FAI | LC_ALL=C sort -k1,1) > $P.bg
  bash /home/ubuntu/cutruntools/SEACR_1.1.sh $P.bg 0.01 non stringent $P.seacr /home/ubuntu/miniconda3/envs/diffbind/bin
  echo "peaks $(wc -l < $P.seacr.stringent.bed)"
elif [ "$CALLER" = "MACS2" ]; then
  awk -v OFS='\t' '{print $1,$2,$3}' $P.frag.bed > $P.bedpe
  if [ "$MQ" = "broad" ]; then
    TAG=macs2broad
    /home/ubuntu/miniconda3/envs/cleave/bin/macs2 callpeak -t $P.bedpe -f BEDPE -g mm --broad --broad-cutoff 0.1 --keep-dup all -n ${LIB}_${SET}.$TAG --outdir $OUT 2> $P.$TAG.log
    echo "peaks $(wc -l < $OUT/${LIB}_${SET}.${TAG}_peaks.broadPeak)"
  else
    TAG=macs2; [ "$MQ" != "0.01" ] && TAG=macs2q$MQ
    /home/ubuntu/miniconda3/envs/cleave/bin/macs2 callpeak -t $P.bedpe -f BEDPE -g mm -q $MQ --keep-dup all -n ${LIB}_${SET}.$TAG --outdir $OUT 2> $P.$TAG.log
    echo "peaks $(wc -l < $OUT/${LIB}_${SET}.${TAG}_peaks.narrowPeak)"
  fi
fi
echo "[$(date -u '+%F %T') UTC] end $LIB $CALLER $SET"
