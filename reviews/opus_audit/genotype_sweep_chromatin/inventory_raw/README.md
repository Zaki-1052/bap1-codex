<!-- research/reviews/opus_audit/genotype_sweep_chromatin/inventory_raw/README.md -->
Raw inventory listings made at 16:19–16:21 UTC, December 19, 2026, before libraries.tsv was built.

- `all_bams.tsv`: `find /data/rs_256 /data2/rs_256 /media/rs_256 /data2/codex/repos /home/ubuntu -name '*.bam' -size +1M -printf '%s\t%p\n'` (timeout 900 s; start/end times in `find_bams.log`).
- `bam_index_status.tsv`: whether each BAM (excluding /home/ubuntu, ABC example, biomodal controls, RNA-seq) has a `.bai` index.
- `k36_files.tsv`: `find /data/rs_256 /data2/rs_256 /media/rs_256 -iname '*K36*'` (no H3K36 BAM exists on EC2; bigwigs only).
- The trimmed-FASTQ folders named in the lab Bowtie 2 `@PG` lines (`/data2/rs_256/workdir/trimmed3`, `trimmed`) are empty on EC2 (checked 19:2x UTC).
