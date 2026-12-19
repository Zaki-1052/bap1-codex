#!/bin/bash
# scratch launcher: count_all.py over adult libraries, 2 at a time (ub first)
P=/data2/codex/work/environments/astra/bin/python
C=/data2/codex/research/reviews/opus_redteam/code/count_all.py
cd /data2/codex/work/scratch/opus/redteam
(grep H2AK119ubLate srr_names.txt; grep -v H2AK119ubLate srr_names.txt | grep -E "H3K27acLate|H3K27me1Late|H3K4me3|H3K27me3Late") | awk '{print $1}' | xargs -P 2 -I{} sh -c '[ -s counts/tot_{}.tsv ] || '"$P"' -I '"$C"' {} counts 2>>counts/log.txt'
echo ALLDONE >> counts/log.txt
