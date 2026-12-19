#!/bin/bash
# research/reviews/opus_redteam (scratch launcher) run mismatch_bins.py over all completed mouse_sub BAMs, 6 at a time
P=/data2/codex/work/environments/astra/bin/python
C=/data2/codex/research/reviews/opus_redteam/code/mismatch_bins.py
cd /data2/codex/work/scratch/opus/redteam
cat bamlist.txt | xargs -P 6 -I{} sh -c 'b=$(basename {} .mouse_sub.bam); [ -s mism/$b.tsv ] || '"$P"' -I '"$C"' {} mism/$b.tsv.part 2>>mism/log.txt && mv mism/$b.tsv.part mism/$b.tsv'
echo ALLDONE >> mism/log.txt
