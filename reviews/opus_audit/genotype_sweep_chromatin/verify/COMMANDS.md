<!-- research/reviews/opus_audit/genotype_sweep_chromatin/verify/COMMANDS.md -->
# Commands run by the verifier (December 19, 2026, UTC)

Run from this folder unless noted. `PY=/data2/codex/work/environments/astra/bin/python`,
`ST=/data2/codex/work/environments/mariner_env/bin/samtools`. Library paths come from
`../libraries.tsv` (column 9) via awk, as written in each log header.

| UTC | Command | Output |
|---|---|---|
| 20:20 | `$PY v_count.py v_ring1b.tsv <8 RING1B BAMs>` | v_ring1b.tsv, v_count_ring1b.log |
| 20:20 | `$PY v_count.py v_atac.tsv <12 ATAC BAMs>` | v_atac.tsv, v_count_atac.log |
| 20:21 | `$PY v_diag_keys.py <RING1B i1, i2>` | v_diag_keys.log (duplicate-key diagnosis) |
| 20:25 | `$ST view -H`, flowcell:lane of 200k chr1 reads, `$ST idxstats` per ATAC BAM | v_atac_headers.log |
| 20:25 | `$ST view -c -q 30 -f 64 -F 3844` at Atoh1 (chr6:64,725,001–64,735,000), 1 Mb each side, chrY:700,001–1,400,000, chr19 | v_atac_markers.tsv |
| 20:26 | `$PY v_atac_null.py <scratch>/atac_null.tsv 3000 <12 ATAC BAMs>` | scratch atac_null.tsv, v_atac_null.log |
| 20:27 | flowcell:lane of 100k chr19 reads per early H2A.Z-family BAM | v_h2az_early_lanes.tsv |
| 20:27 | `$PY v_h2az_identity.py gencode.vM25.annotation.gtf.gz v_h2az_identity.tsv <27 BAMs>` | v_h2az_identity.tsv/.log |
| 20:28 | `$PY v_ring1b_keys.py v_ring1b_keys.tsv <8 RING1B BAMs>` | v_ring1b_keys.tsv/.log |
| 20:29 | `conda run --prefix mariner_env Rscript v_or.R` | v_or.tsv/.log |
| 20:30 | `$PY v_atac_null_analyze.py <scratch>/atac_null.tsv v_atac_null_summary.tsv`; `$PY v_atac_null_strict.py` | v_atac_null_summary.tsv, v_atac_null_analyze.log, v_atac_null_strict.log |
| 20:30 | `$PY v_parquet_h2aub.py v_parquet.tsv <adult H2AK119ub + H3K27ac parquets>` | v_parquet.tsv/.log |
| 20:31 | `$PY v_count.py v_260812.tsv <3 scratch full.bam>` | v_260812.tsv/.log |
| 20:32 | `$PY v_bw_tss.py gencode.vM25 <12 lab early H2A.Zac/Zub genotype bigwigs>` | v_bw_tss.log |
| 20:34 | `$PY v_count.py v_p12_me3.tsv <8 P12 H3K27me3 BAMs>` | v_p12_me3.tsv/.log |
| 20:36 | `conda run --prefix mariner_env Rscript v_ctrl3.R` | v_ctrl3.tsv/.log |
| 20:36 | `$ST view -c -F 4` core and `-q 30 -F 3844` flank B for H2AZ adult ctrl1–5 | v_h2az_adult_ctrl.log |
| 20:36 | `$PY v_k36me3_bw.py` | v_k36me3_bw.log |
| 20:37 | `$ST view -c -q 30 -f 64 -F 3844` at TSS ±1 kb of 20 marker genes (v_marker_tss.tsv) per ATAC BAM | v_atac_markers_composition.tsv |
| 20:41 | full consumer grep (no head), excluding reviews/opus_audit | v_consumers.log |
| 20:42 | `$PY v_atac_null.py <scratch>/ring1b_null.tsv 3000 <8 RING1B BAMs>` | scratch ring1b_null.tsv, v_ring1b_null.log |
| 20:42 | `$PY v_atac_null_thinned.py` | v_atac_null_thinned.log |
| 20:43 | `$PY v_ring1b_null_analyze.py` | v_ring1b_null_analyze.log |
| 20:43 | `conda run --prefix mariner_env Rscript v_ring1b_extra.R` | v_ring1b_extra.log |
| 20:23–20:40 | read-only checks: `ls /data/fastq`, `stat`, `find /data /media/rs_256 -maxdepth 3 -newermt ...`, `find /data2/rs_256 /home/ubuntu -maxdepth 4 -name "260812_index_1*fastq*"`, grep of the auditor's FASTQ scripts for rm/mv | recorded in README |

Scratch: `/data2/codex/work/scratch/opus_audit/genotype_sweep_chromatin_verify/atac_null.tsv` (36,000 rows) and `ring1b_null.tsv` (24,000 rows); both regenerable, seed 20261219.
