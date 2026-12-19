#!/usr/bin/env bash
# research/reviews/opus_audit/chromhmm/verify/code/tss_check.sh
# CH-3 check: how promoter-associated is ChromHMM state 3 ("bivalent promoters" in the 4J legend)?
# Independent of the auditor's numpy painting: bedtools on GENCODE vM25 gene- and transcript-level TSSs,
# +-1 kb and +-2.5 kb, per segment and per merged domain (segments within 1 kb merged), plus UCSC CpG islands.
# State 14 ("active promoter") is the positive control. Also: control H3K27me3 consensus peaks touching state 2.
set -u
BT=/data2/codex/work/environments/mariner_env/bin/bedtools
SD=/data/rs_256/genomewide_plots
GTF=/data2/codex/repos/mariner_hi-c/abc/reference/gencode.vM25.annotation.gtf.gz
CGI=/data2/codex/work/downloads/acquisition/cpgIslandExt.txt.gz
EPI=/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi
S=/data2/codex/work/scratch/opus_audit/chromhmm_verify
mkdir -p $S
CH='^chr([0-9]+|X)\t'
echo "# $(date -u +%FT%TZ) tss_check.sh"
for st in 3:251230-Challana-EmissionState3-bivalent.bed 14:251230-Challana-EmissionState12-activepromoter.bed 2:251230-Challana-EmissionState2-facultativeheterochromatin.bed; do
  k=${st%%:*}; f=${st#*:}
  grep -P "$CH" $SD/$f | cut -f1-3 | sort -k1,1 -k2,2n > $S/S$k.bed
  $BT merge -i $S/S$k.bed -d 1000 > $S/S${k}_dom.bed
done
# TSS sets (0-based single base)
zcat $GTF | awk -F'\t' 'BEGIN{OFS="\t"} $3=="gene" && $9~/gene_type "protein_coding"/ {t=($7=="+")?$4-1:$5-1; print $1,t,t+1}' | grep -P "$CH" | sort -k1,1 -k2,2n -u > $S/tss_gene_pc.bed
zcat $GTF | awk -F'\t' 'BEGIN{OFS="\t"} $3=="transcript" && $9~/gene_type "protein_coding"/ {t=($7=="+")?$4-1:$5-1; print $1,t,t+1}' | grep -P "$CH" | sort -k1,1 -k2,2n -u > $S/tss_tx_pc.bed
zcat $GTF | awk -F'\t' 'BEGIN{OFS="\t"} $3=="transcript" {t=($7=="+")?$4-1:$5-1; print $1,t,t+1}' | grep -P "$CH" | sort -k1,1 -k2,2n -u > $S/tss_tx_all.bed
zcat $CGI | awk 'BEGIN{OFS="\t"}{print $2,$3,$4}' | grep -P "$CH" | sort -k1,1 -k2,2n > $S/cgi.bed
for t in tss_gene_pc tss_tx_pc tss_tx_all; do echo "$t n=$(wc -l < $S/$t.bed)"; done
echo "cgi n=$(wc -l < $S/cgi.bed)"
printf "state\tunit\tn\tset\tflank_bp\tn_hit\tfrac\n"
for k in 3 14 2; do
  for unit in seg dom; do
    f=$S/S$k.bed; [ $unit = dom ] && f=$S/S${k}_dom.bed
    n=$(wc -l < $f)
    for t in tss_gene_pc tss_tx_pc tss_tx_all; do
      for w in 1000 2500; do
        h=$($BT window -a $f -b $S/$t.bed -w $w -u | wc -l)
        awk -v a=S$k -v u=$unit -v n=$n -v t=$t -v w=$w -v h=$h 'BEGIN{printf "%s\t%s\t%d\t%s\t%d\t%d\t%.4f\n",a,u,n,t,w,h,h/n}'
      done
    done
    h=$($BT intersect -a $f -b $S/cgi.bed -u | wc -l)
    awk -v a=S$k -v u=$unit -v n=$n -v h=$h 'BEGIN{printf "%s\t%s\t%d\tcpg_island_overlap\t0\t%d\t%.4f\n",a,u,n,h,h/n}'
  done
done
echo "## bp-weighted: share of state-3 bp within +-1 kb of a protein-coding transcript TSS"
$BT slop -i $S/tss_tx_pc.bed -g <(cut -f1,2 /home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa.fai) -b 1000 | $BT merge > $S/tss_tx_pc_1kb.bed
for k in 3 14; do
  tot=$(awk '{s+=$3-$2}END{print s}' $S/S$k.bed)
  in=$($BT intersect -a $S/S$k.bed -b $S/tss_tx_pc_1kb.bed | awk '{s+=$3-$2}END{print s}')
  awk -v k=$k -v t=$tot -v i=$in 'BEGIN{printf "S%s bp=%d within=%d frac=%.4f\n",k,t,i,i/t}'
done
echo "## control H3K27me3 consensus peaks touching state 2"
for set in all chr1_19X; do
  if [ $set = all ]; then cut -f1-3 $EPI/K27me3_ctrl.bed > $S/me3.bed; else grep -P "$CH" $EPI/K27me3_ctrl.bed | cut -f1-3 > $S/me3.bed; fi
  n=$(wc -l < $S/me3.bed); h=$($BT intersect -a $S/me3.bed -b $S/S2.bed -u | wc -l)
  awk -v s=$set -v n=$n -v h=$h 'BEGIN{printf "%s peaks=%d touching_S2=%d frac=%.4f\n",s,n,h,h/n}'
done
echo "## control H3K4me3 consensus peaks: share of state-3 bp covered"
grep -P "$CH" $EPI/K4me3_ctrl.bed | cut -f1-3 | sort -k1,1 -k2,2n | $BT merge > $S/k4.bed
for k in 3 14; do
  tot=$(awk '{s+=$3-$2}END{print s}' $S/S$k.bed)
  in=$($BT intersect -a $S/S$k.bed -b $S/k4.bed | awk '{s+=$3-$2}END{print s}')
  seg=$($BT intersect -a $S/S$k.bed -b $S/k4.bed -u | wc -l)
  awk -v k=$k -v t=$tot -v i=$in -v s=$seg -v n=$(wc -l < $S/S$k.bed) 'BEGIN{printf "S%s bp_frac=%.4f segments_touching=%d/%d (%.4f)\n",k,i/t,s,n,s/n}'
done
echo "# $(date -u +%FT%TZ) exit 0"
