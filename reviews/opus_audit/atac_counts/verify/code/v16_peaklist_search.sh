#!/usr/bin/env bash
# /data2/codex/research/reviews/opus_audit/atac_counts/verify/code/v16_peaklist_search.sh
# Bounded search for a ~75.9k-row peak list (the DiffBind `peaks=` input that would explain the
# full-peak consensus). First run was unlogged at ~21:14 UTC; this rerun logs the same search.
for spec in "/data2/rs_256/workdir /data2/rs_256/hic/cool/mariner_hi-c/peaks /data/rs_256/genomewide_plots|4|1M|20M" \
            "/data2/rs_256/workdir/DPA /data2/rs_256/workdir/Func_annotation_v2 /data2/rs_256/hic/cool/paper /data2/rs_256/hic/cool/cooltools/mark_saddle/diffbind_rep|6|500k|30M"; do
  IFS='|' read -r dirs depth lo hi <<< "$spec"
  echo "== dirs: $dirs; maxdepth $depth; size $lo-$hi; text-like files with 75,860-75,870 lines"
  timeout 200 find $dirs -maxdepth $depth -type f ! -name "._*" -size +$lo -size -$hi 2>/dev/null | grep -vE "\.(png|svg|pdf|xlsx|gz|bw|bam|bai|rds|RData|bdg)$" | while read f; do n=$(wc -l < "$f"); if [ $n -ge 75860 ] && [ $n -le 75870 ]; then echo "$n $f"; fi; done
done
echo "== files mentioning summit_appended:"; grep -rln "summit_appended" /data2/rs_256/workdir/DPA /data2/rs_256/hic/cool/mariner_hi-c/peaks 2>/dev/null | grep -v "/\._" | head
