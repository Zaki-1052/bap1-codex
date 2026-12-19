#!/usr/bin/env bash
# research/reviews/opus_audit/genotype_sweep_chromatin/run_fastq_prefilter.sh
# Runs fastq_prefilter.sh sequentially over fastq_jobs_ordered.tsv (Bap1 libraries first).
cd /data2/codex/research/reviews/opus_audit/genotype_sweep_chromatin
while IFS=$'\t' read -r lib r1s; do
  bash fastq_prefilter.sh "$lib" "$r1s" || echo "$(date -u) FAILED $lib exit $?"
done < fastq_jobs_ordered.tsv
echo "$(date -u) all done"
