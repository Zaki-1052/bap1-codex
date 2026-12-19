#!/bin/bash
# research/reviews/opus_audit/coverage_matrix/verify/mariner_fullpeak_counts.sh
# Counts the adult full-peak DiffBind tables in repos/mariner_hi-c/peaks/diffbind (headed, Fold and FDR
# located by name): rows, mean width, FDR<0.05 calls, up/down and fractions; chrM-excluded ATAC decreases. Read only.
echo "[$(date -u '+%F %T') UTC] start"
cd /data2/codex/repos/mariner_hi-c/peaks/diffbind/
for f in *_summit_appended_ap.txt *_summit_appended_ap_crefiltered.txt; do
  awk -F'\t' -v F=$f 'NR==1{for(i=1;i<=NF;i++){if($i=="Fold")fc=i; if($i=="FDR")fd=i; if($i=="width")w=i}; next}
    {n++; ws+=$w; if($fd+0<0.05){s++; if($fc>0)u++; else d++}}
    END{printf "FULLPEAK_TABLE\t%s\trows=%d\tmean_width=%.1f\tsig=%d\tup=%d\tdown=%d\tup/rows=%.4f\tdown/rows=%.4f\tdown/sig=%.4f\n",F,n,ws/n,s,u,d,u/n,d/n,d/s}' $f
done
echo "ATAC_down_excluding_chrM=$(awk -F'\t' 'NR>1 && $14+0<0.05 && $12<=0 && $1!="chrM"' ATAC_allATAC_diffbind_results_summit_appended_ap.txt | wc -l)"
echo "[$(date -u '+%F %T') UTC] done"
