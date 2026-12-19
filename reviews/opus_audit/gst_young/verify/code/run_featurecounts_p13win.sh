#!/usr/bin/env bash
# research/reviews/opus_audit/gst_young/verify/code/run_featurecounts_p13win.sh
# Second featureCounts pass: the lab's P13 DiffBind windows (autosomal, 401 bp summit windows, 1-based closed)
# on the 14 adult 7 v 7 BAMs and the 10 P13 BAMs, same flags as run_featurecounts.sh. Tests the auditor's
# "adult 7 v 7 makes 984 calls on the P13 windows" (GY2).
set -euo pipefail
FC=/home/ubuntu/miniconda3/envs/cleave/bin/featureCounts
PY=/data2/codex/work/environments/astra/bin/python
SCR=/data2/codex/work/scratch/opus_audit/gst_young_verify
BAMDIR=/data2/rs_256/workdir/aligned.aug10/sorted
$PY - <<'EOF'
import pandas as pd
d = pd.read_csv("/data2/rs_256/workdir/DPA/MeCP2/MeCP2_P13/MeCP2_P13_diffbind_diffbind_results.txt", sep="\t")
d = d[d.seqnames.isin([f"chr{i}" for i in range(1, 20)])]
d["GeneID"] = d.seqnames + ":" + d.start.astype(str) + "-" + d.end.astype(str)
assert d.GeneID.is_unique
s = d[["GeneID", "seqnames", "start", "end"]].rename(columns={"seqnames": "Chr", "start": "Start", "end": "End"})
s["Strand"] = "+"
s.to_csv("/data2/codex/work/scratch/opus_audit/gst_young_verify/p13_windows.saf", sep="\t", index=False)
print("P13 autosomal windows", len(s))
EOF
mapfile -t BAMS < <(ls ${BAMDIR}/250724_*GST-MeCP2*_aligned_reads.bam ${BAMDIR}/250917_*GST-MeCP2*_aligned_reads.bam ${BAMDIR}/260226_*GST-MeCP2*_aligned_reads.bam)
echo "n_bams ${#BAMS[@]}"
[ "${#BAMS[@]}" -eq 24 ] || { echo "expected 24 BAMs"; exit 2; }
$FC -F SAF -a ${SCR}/p13_windows.saf -o ${SCR}/fc_p13win.txt \
    -p --countReadPairs -B -C -Q 15 -O --minOverlap 1 -T 3 --tmpDir ${SCR} "${BAMS[@]}"
