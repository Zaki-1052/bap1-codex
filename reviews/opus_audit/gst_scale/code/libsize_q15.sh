#!/bin/bash
# research/reviews/opus_audit/gst_scale/code/libsize_q15.sh
# DiffBind 'full library' size = Rsamtools::countBam(mapqFilter=15)$records / 2 for paired-end BAMs
# (DiffBind 3.16 pv.getCountsLowMem). Reproduced here with samtools view -c -q 15 (records with MAPQ>=15,
# unmapped records have MAPQ 0 and are excluded), divided by 2 downstream. Usage: libsize_q15.sh <bam> ...
S=/data2/codex/work/environments/mariner_env/bin/samtools
for b in "$@"; do echo -e "$b\t$($S view -c -q 15 "$b")"; done
