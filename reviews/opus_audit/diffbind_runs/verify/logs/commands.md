<!-- research/reviews/opus_audit/diffbind_runs/verify/logs/commands.md -->
# Commands run by the verifier (UTC, 2026-12-19)

All from `/data2/codex/research/reviews/opus_audit/diffbind_runs/verify`. Python = `/data2/codex/work/environments/astra/bin/python`; samtools/bedtools from `/data2/codex/work/environments/mariner_env/bin`; R via `conda run --prefix /home/ubuntu/miniconda3/envs/diffbind` (read-only use). Scratch: `/data2/codex/work/scratch/opus_audit/diffbind_runs_verify/`.

| UTC | Command | Log | Outcome |
|---|---|---|---|
| 20:50:08 | `python code/v_counts.py results/v_counts.tsv` | logs/v_counts.log | exit 0 |
| 20:50:29 | `python code/v_direction.py results/v_direction.tsv` (first version) | overwritten | **failed**: assertion `Fold == Conc_mut - Conc_ctrl` false for `adult_ub_full`. DiffBind 3 `Fold` is the DESeq2 (shrunken) log2FC, not the Conc difference. Replaced by a sign-agreement check. |
| 20:50:38 | same, second version | overwritten | **failed**: bioframe rejected column names (`chr` not default). Added `cols1/cols2`. |
| 20:50:43 | same, third version | logs/v_direction.log | exit 0 |
| 20:51:03 | `python code/v_hetero.py results/v_hetero.tsv` | logs/v_hetero.log | exit 0 |
| 20:51:27 | `python code/v_hetero_chromhmm.py results/v_hetero_chromhmm.tsv` | logs/v_hetero_chromhmm.log | exit 0 |
| 20:52:11 | `python code/v_may_partition.py results/v_may_partition.tsv` (Fold target) | logs/v_may_partition.log (first block) | exit 0 |
| 20:52:33 | `python code/v_pca.py results/v_pca.tsv` | logs/v_pca.log | exit 0 |
| 20:52:48 | `conda run ... Rscript code/v_diffbind_src.R` | logs/v_diffbind_src.log | exit 0 |
| 20:54:42 | `bash code/v_consensus_me3.sh <scratch>/cons_me3` (first version) | logs/v_consensus_me3.log (first block) | **failed**: read sheet column 4 (Replicate) instead of 6 (Peaks) |
| 20:54:47 | same, fixed column | logs/v_consensus_me3.log | exit 0 |
| 20:54:57 | awk width counts on the three adult full-peak tables | logs/v_width150.log | exit 0 |
| 20:55:05 | `samtools idxstats`, `samtools flagstat` on P12 ctrl1 H2AK119ub BAM | logs/v_bam_ctrl1.log | exit 0 |
| 20:55:21 | `python code/v_replay_compare.py` | logs/v_replay_compare.log | exit 0 |
| 20:55:31 | awk recount of `*_crefiltered.txt` | logs/v_crefiltered.log | exit 0 |
| 20:59:46 | `samtools view -c -q 15` (all, `-f 64`, no chrM) on the same BAM | logs/v_bam_ctrl1.log (second block) | exit 0 |
| 21:00:09 | `python code/v_may_partition.py results/v_may_partition.tsv` (adds ConcA−ConcB target) | logs/v_may_partition.log (second block) | exit 0 |
| 21:00:23 | characterise rebuilt-only consensus regions vs mm10 blacklists | logs/v_consensus_extras.log | exit 0 |
| 21:03:47 | sex calls from sibling sweep + chrX call counts in H3K27me3 401 bp tables | logs/v_sex_chrx.log | exit 0 |
