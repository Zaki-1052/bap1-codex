#!/usr/bin/env bash
# research/investigations/ub_composition/other_assays/code/run_all.sh
# Full pipeline for the class-share analysis of RING1B, P12 H2AK119ub and H3K27me3 libraries.
# Stages 1-3 are expensive (alignment, BAM conversion, counting); stages 4-9 are fast and rerunnable.
# Run from research/investigations/ub_composition/other_assays/. Writes only here and in the scratch folder.
set -euo pipefail
cd "$(dirname "$0")/.."
PY=/data2/codex/work/environments/astra/bin/python
export MPLCONFIGDIR=/data2/codex/work/cache/mpl
STAGE=${1:-summaries}

if [[ $STAGE == all ]]; then
  # 1. Adult H3K27me3: realign the 8 public runs (download + fastp + Bowtie 2 + pairs), about 2 h at 6 threads.
  $PY -u code/align_me3.py --threads 6 > logs/align_me3_rerun.log 2>&1
  # 2. P12 H2AK119ub lab BAMs -> pairs.cpp fragment parquets (collate + pairs).
  D=/data2/rs_256/workdir/aligned.aug10/sorted/P12
  $PY -u code/bam_pairs.py --threads 2 --pairs \
    H2AK119ubEarlyCtrl1=$D/index_7_early_ctrl_1_H2AK119ub_S39_L001_aligned_reads.bam \
    H2AK119ubEarlyMut1=$D/index_8_early_mut_1_H2AK119ub_S43_L001_aligned_reads.bam \
    H2AK119ubEarlyCtrl2=$D/index_9_early_ctrl_2_H2AK119ub_S40_L001_aligned_reads.bam \
    H2AK119ubEarlyMut2=$D/index_10_early_mut_2_H2AK119ub_S44_L001_aligned_reads.bam \
    H2AK119ubEarlyCtrl3=$D/index_25_early_ctrl_3_H2AK119ub_S41_L001_aligned_reads.bam \
    H2AK119ubEarlyMut3=$D/index_26_early_mut_3_H2AK119ub_S45_L001_aligned_reads.bam \
    H2AK119ubEarlyCtrl4=$D/index_27_early_ctrl_4_H2AK119ub_S42_L001_aligned_reads.bam \
    H2AK119ubEarlyMut4=$D/index_28_early_mut_4_H2AK119ub_S46_L001_aligned_reads.bam \
    Ring1Bctrl4_recheck=/data2/rs_256/workdir/aligned.aug10/sorted/sorted_260430_index_9_Bap1Math1_adult_ctrl_RING1B_S39_L002_aligned_reads.bam \
    > logs/bam_pairs_rerun.log 2>&1
  # 3. Class counts. 'pairs' = primary route; 'samtools' = read-1 route on the lab BAMs (identical counts).
  for m in RING1B_adult_pairs H3K27me3_P12_pairs H2AK119ub_P12_pairs H3K27me3_adult_pairs RING1B_adult_samtools H2AK119ub_P12_samtools; do
    $PY -u code/counts.py --threads 1 --manifest manifests/$m.tsv --out results/counts_$m.tsv 2> logs/counts_$m.log
  done
fi

# 4-11. Summaries, diagnostics, Hox, class x overlay cells, headline table, figure, identity check.
COUNTS=(results/counts_RING1B_adult_pairs.tsv results/counts_H3K27me3_P12_pairs.tsv results/counts_H2AK119ub_P12_pairs.tsv
        results/counts_H3K27me3_adult_pairs.tsv results/counts_RING1B_adult_samtools.tsv results/counts_H2AK119ub_P12_samtools.tsv)
$PY code/summarize_other.py "${COUNTS[@]}" > logs/summary.log 2>&1
$PY code/snr_diagnostic.py > logs/snr_diagnostic.log 2>&1
$PY code/hox.py > logs/hox.log 2>&1
$PY code/class_overlay.py > logs/class_overlay.log 2>&1
$PY code/class_overlay_snr.py > logs/class_overlay_snr.log 2>&1
$PY code/key_numbers.py > logs/key_numbers.log 2>&1
$PY code/figure.py > logs/figure.log 2>&1
$PY code/verify_me3_identity.py > logs/me3_identity.log 2>&1
echo done
