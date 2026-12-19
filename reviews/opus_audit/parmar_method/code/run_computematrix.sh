#!/bin/bash
# research/reviews/opus_audit/parmar_method/code/run_computematrix.sh
# Reimplements the lab's "length-scaled abundance" quantitation that feeds the
# edgeR/limma volcanoes (Parmar et al. 2025 Methods, "Length-scaled signal
# abundance of CUT&RUN data"; lab script /data2/rs_256/genomewide_plots/apQuantGenotype.sh,
# whose computeMatrix call and the lab tally script count_features_ctrlmut.py /
# tally_signal_ctrlmut.py with its hard-coded 2000-bin chunks fix these settings):
#   computeMatrix scale-regions --upstream 0 --downstream 0 --regionBodyLength 20000
#   (default --binSize 10 -> 2000 bins) --missingDataAsZero --skipZeros
# on the 12 percentile-normalized ("rnorm") adult H2AK119ub tracks that the lab
# plots (/data/rs_256/genomewide_plots/H2AK119ub{Ctrl,Mut}{1-6}.bw, byte-identical
# to /media/rs_256/normalization/*_rnorm.bw per lab_trace/results/track_md5.txt).
#
# Differences from the lab call, both forced by the sandbox and without effect
# on values: multiprocessing.Pool cannot start here (read-only /dev/shm), so the
# BED is split into 4 consecutive chunks, each run with -p 1, 4 chunks in parallel.
#
# Usage: bash run_computematrix.sh <regions.bed> <label> <outdir>
set -euo pipefail
bed="$1"; label="$2"; out="$3"
mkdir -p "$out/$label"
export MPLCONFIGDIR=/data2/codex/work/scratch/opus_audit/parmar_method/mpl
export TMPDIR=/data2/codex/work/scratch/opus_audit/parmar_method/tmp
mkdir -p "$MPLCONFIGDIR" "$TMPDIR"
CM=/home/ubuntu/miniconda3/envs/deeptools_env/bin/computeMatrix
T=/data/rs_256/genomewide_plots
tracks=""
for g in Ctrl Mut; do for i in 1 2 3 4 5 6; do tracks="$tracks $T/H2AK119ub${g}${i}.bw"; done; done
echo "start $(date -u +%FT%TZ)"
echo "computeMatrix version: $($CM --version 2>/dev/null)"
echo "regions: $bed ($(wc -l < "$bed") lines, md5 $(md5sum "$bed" | cut -c1-32))"
# split into 4 consecutive chunks (comment/track lines are not present in these BEDs)
n=$(wc -l < "$bed"); per=$(( (n + 3) / 4 ))
split -l "$per" -d -a 1 "$bed" "$out/$label/chunk_"
ls "$out/$label"/chunk_? | while read c; do
  echo "$CM scale-regions -p 1 -R $c -S $tracks --upstream 0 --downstream 0 --regionBodyLength 20000 -o ${c}.mat.gz --outFileSortedRegions ${c}.sorted.bed --missingDataAsZero --skipZeros"
done > "$out/$label/commands.txt"
cat "$out/$label/commands.txt"
xargs -P 4 -I CMD bash -c CMD < "$out/$label/commands.txt"
echo "exit $? end $(date -u +%FT%TZ)"
