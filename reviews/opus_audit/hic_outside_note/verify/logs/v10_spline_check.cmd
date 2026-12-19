Sat Dec 19 21:23:47 UTC 2026 zcat ctrl_100 significances | awk '$1==$3 && $8==1 && $9==1' > /data2/codex/work/scratch/opus_audit/hic_outside_note_verify/asrun_intra_bias1.tsv
Sat Dec 19 21:27:50 UTC 2026 /data2/codex/work/environments/astra/bin/python code/v10_spline_check.py /data2/codex/work/scratch/opus_audit/hic_outside_note_verify/asrun_intra_bias1.tsv results
