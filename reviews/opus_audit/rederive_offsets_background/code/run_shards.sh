#!/bin/bash
# research/reviews/opus_audit/rederive_offsets_background/code/run_shards.sh
# Runs track_totals.py and count_shares.py as 4 parallel shards each (separate processes,
# 4 CPU threads total), writing per-shard tables and logs. Usage: bash code/run_shards.sh {tracks|counts}
set -euo pipefail
cd /data2/codex/research/reviews/opus_audit/rederive_offsets_background
S=/data2/codex/work/scratch/opus_audit/rederive_offsets_background
P=/data2/codex/work/environments/astra/bin/python
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 ARROW_NUM_THREADS=1
mkdir -p results/shards
what=$1
pids=()
for i in 0 1 2 3; do
  if [ "$what" = tracks ]; then
    CMD="$P -I code/track_totals.py --bins $S/bins_ubctrl.npz --out results/shards/track_totals_$i.tsv --chr19 $S/track_chr19_1kb_$i.npz --shard $i/4"
    LOG=logs/track_totals_shard$i.log
  else
    CMD="$P -I code/count_shares.py --bins $S/bins_ubctrl.npz --out results/shards/counts_$i.tsv --chr19 $S/frag_chr19_1kb_$i.npz --shard $i/4"
    LOG=logs/count_shares_shard$i.log
  fi
  echo "# $CMD" > $LOG
  ( $CMD >> $LOG 2>&1; echo "exit $?" >> $LOG ) &
  pids+=($!)
done
for p in "${pids[@]}"; do wait $p; done
grep -H "^exit" logs/*shard*.log 2>/dev/null || true
