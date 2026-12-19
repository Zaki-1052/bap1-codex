#!/usr/bin/env bash
# research/reviews/opus_audit/genotype_sweep_chromatin/watch_realign.sh
# Runs fastq_realign.py for each 260812 library as soon as fastq_prefilter.sh reports it done.
cd /data2/codex/research/reviews/opus_audit/genotype_sweep_chromatin
PY=/data2/codex/work/environments/astra/bin/python
while true; do
  for lib in $(grep -oP ' done \K\S+' fastq_prefilter.log); do
    if ! grep -q "^$lib\b" fastq_counts.tsv 2>/dev/null; then
      echo "$(date -u) command: python fastq_realign.py $lib" >> fastq_realign.log
      $PY fastq_realign.py "$lib" >> fastq_realign.log 2>&1; echo "exit $?" >> fastq_realign.log
    fi
  done
  n=$(awk 'NR>1' fastq_counts.tsv 2>/dev/null | wc -l)
  if [ "$n" -ge 12 ]; then echo "$(date -u) watcher: all 12 realigned" >> fastq_realign.log; break; fi
  if grep -q 'all done' fastq_prefilter.log && [ "$(grep -c ' done ' fastq_prefilter.log)" -eq "$n" ]; then break; fi
  sleep 60
done
