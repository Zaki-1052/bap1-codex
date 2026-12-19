# Commands and queries (provenance unit)

All work was read-only on lab locations. Outputs went to this folder and to
`/data2/codex/work/scratch/opus_audit/provenance/` (scratch lists). Times are UTC on 2026-12-19.
Python: `/data2/codex/work/environments/astra/bin/python -I`. samtools:
`/data2/codex/work/environments/mariner_env/bin/samtools`.

## Disk searches (find/grep, read-only)

| UTC | Command (abridged) | Output |
|---|---|---|
| 16:13 | `find /media/rs_256 /data2/rs_256 /data /home/ubuntu /data2/codex/repos -iname "*igg*"` | 411 hits; relevant 41 in [results/search_hits/igg_named_files.txt](results/search_hits/igg_named_files.txt) |
| 16:14 | `ls -la --time-style=full-iso /data/rs_256/workdir/logs` filtered for CDH1, 221121, 221129, Jan–Feb 2023 | quoted in README |
| 16:15 | `md5sum` of the IgG bigWigs in both pearson_corr folders | [logs/igg_md5.log](logs/igg_md5.log) (later also Cole's copies) |
| 16:16 | `find ... -maxdepth 8 -iname "*young_CDH1*" (and index_47/index_7 variants)` | 33 hits, all Bowtie2 logs: [results/search_hits/young_cdh1_named_files.txt](results/search_hits/young_cdh1_named_files.txt) |
| 16:18 | `find ... -maxdepth 10 (*.ipynb, *.Rmd, *.R, *.r, *.py, *.qmd) -size -20M` then `grep -l -i -E "limma|voom|lmFit|eBayes"` | 3,375 code files; 32 hits: [results/search_hits/code_files_mentioning_limma_voom_lmFit_eBayes.txt](results/search_hits/code_files_mentioning_limma_voom_lmFit_eBayes.txt) |
| 19:22 | `find ... -maxdepth 9 (*.bw, *.bigwig)` | 1,374 bigWigs; none named Cdh1/221121/221129 |
| 19:23 | `find ... -iname "*240725*"` | peak BEDs and AppleDouble stubs only; no BAMs |
| 19:31 | `grep -l -E "DGEList|calcNormFactors|glmQLFit|exactTest"` over the same 3,375 code files (methylation repos excluded) | 42 hits, all Hi-C/loops/stripes: [results/search_hits/code_files_using_edgeR_functions_excluding_methylation_repos.txt](results/search_hits/code_files_using_edgeR_functions_excluding_methylation_repos.txt) |
| 19:32 | first line of 4,139 csv/tsv/txt files (≤300 MB) checked for `adj.P.Val` or `AveExpr` | 0 hits: [results/search_hits/table_headers_with_adjPVal_or_AveExpr.txt](results/search_hits/table_headers_with_adjPVal_or_AveExpr.txt) |
| 19:33 | `curl https://pmc-oa-opendata.s3.amazonaws.com/PMC12500107.1/PMC12500107.1.xml` (public open-access paper, fetched by PMC ID only) into scratch; regex for limma/edgeR | quoted in README |
| 19:35 | `find ... -iname "*IgGneg*"` | `/data2/codex/repos/new/igv/IgGnegCtrl{1,2}.bw` |

## Scripts run (each has a log with UTC timestamp)

| Script | Log |
|---|---|
| [code/bigwig_summary.py](code/bigwig_summary.py) on both IgG tracks and the truncated `IgG_aligned_ctrl.bw` | [logs/bigwig_summary_igg.log](logs/bigwig_summary_igg.log) (the third file fails to open: truncated, 425,984 bytes) |
| [code/igg_regions.py](code/igg_regions.py) | [logs/igg_regions.log](logs/igg_regions.log) |
| [code/atoh1_profile.py](code/atoh1_profile.py) | [logs/atoh1_profile.log](logs/atoh1_profile.log) |
| [code/atoh1_genomewide_rank.py](code/atoh1_genomewide_rank.py) (first attempt killed by me for speed, PID 27351; rewritten; validated by [code/check_binsums.py](code/check_binsums.py)) | [logs/atoh1_genomewide_rank_attempt1_killed_slow.log](logs/atoh1_genomewide_rank_attempt1_killed_slow.log), [logs/check_binsums.log](logs/check_binsums.log), [logs/atoh1_genomewide_rank.log](logs/atoh1_genomewide_rank.log) |
| [code/sex_check.py](code/sex_check.py) (calibration failed; not used) | [logs/sex_check.log](logs/sex_check.log) |
| [code/transgene_screen.py](code/transgene_screen.py) over 64 plotted tracks | [logs/transgene_screen.log](logs/transgene_screen.log) |
| [code/fragment_footprint.py](code/fragment_footprint.py) over 45 realigned public libraries | [logs/fragment_footprint.log](logs/fragment_footprint.log), [results/fragment_footprint.tsv](results/fragment_footprint.tsv) |
| [code/bap1_deletion.py](code/bap1_deletion.py) | [logs/bap1_deletion.log](logs/bap1_deletion.log), [results/bap1_deletion_fragments.tsv](results/bap1_deletion_fragments.tsv) |
| [code/bam_markers.sh](code/bam_markers.sh) over adult H2A.Z-family BAMs (ctrl: first run stopped at an unindexed `_sorted_2` copy after finishing all indexed controls; mut: indexed files only) | [logs/bam_markers_h2az.log](logs/bam_markers_h2az.log), [logs/bam_markers_h2az_mut.log](logs/bam_markers_h2az_mut.log) |
| samtools counts for H2A.Z ctrl_5 | [logs/h2az_ctrl5_bap1_check.log](logs/h2az_ctrl5_bap1_check.log) |
| [code/ctrl3_deletion_test.py](code/ctrl3_deletion_test.py) | [logs/ctrl3_deletion_test.log](logs/ctrl3_deletion_test.log) |
| [code/igg_bap1.py](code/igg_bap1.py) | [logs/igg_bap1.log](logs/igg_bap1.log) |
| `md5sum` normal-development H2AK119ub copies | [logs/oldctrl_md5.log](logs/oldctrl_md5.log) |
| [code/me3_track_identity.py](code/me3_track_identity.py) (19:41) | [logs/me3_track_identity.log](logs/me3_track_identity.log), [results/me3_track_identity.tsv](results/me3_track_identity.tsv) |
| 19:38 `grep`/`find` of `*.sh`, `.tab`, `.pzfx`, `.prism` under both `genomewide_plots` trees; read `apQuant.sh`, `apQuantGenotype.sh`; headers of two quantitation xlsx | quoted in README section 2 |
| 19:39 earliest Bap1 dates: `public_metadata.tsv` collection_date; Bowtie2 log names containing BAP1 | quoted in README section 1 |
| 19:40 Slack: `IgG` before 2022-10-01; `Top2a` before 2023-03-01; #genomics-cut-run 2022-05-20 and 2022-05-31 | quoted in README section 1 |

## Slack (read only; Ferguson Lab workspace; no sends, reactions or drafts)

Searches (keywords · filters): `IgG` · 2022-10-01..2023-06-01; `IgG` · 2023-01-25..2023-03-15; `"IgG_aligned"`;
`Cdh1` · 2022-06-01..2023-03-01; `Cdh1 cre`; `Cdh1 Math1`; `Cdh1 nestin`; `Cdh1` in #mice-behavior-genotyping;
`Cdh1` · 2022-11-10..2022-11-30; `limma` · after 2024-10-01; `volcano` · 2025-04-01..2026-12-01;
`H2AK119ub edgeR`; `Fisch`; `differential` in #genomics-cut-run 2025-05..2026-06; `voom`; `limmavoom`;
`Roman edgeR`; `Sasik`; `H2AK119ub` files after 2025-04-01; `volcano H2AK119ub` after 2025-12-01;
`220831`; `Bap1` · 2024-07-15..2024-08-05; `cre` in #mice-behavior-genotyping 2024-05-15..2024-08-01.

Channel/thread reads: #genomics-cut-run (2023-01-12..13, 2023-01-31..02-03, 2024-11-05); #wet-lab
(2022-11-29..12-01, 2024-07-19..07-26); #mice-behavior-genotyping (2022-11-21..23, 2024-07-24..25);
#manuscripts (2024-11-05); the private DM thread `1797677606.794169`; the group DM `C09UUA4MBPD` from
2026-12-19 00:00 PST.

One search result contained an FTP login posted in 2023. It is not reproduced anywhere in this folder.

Files not read through Slack (binary spreadsheets would be returned base64 and exceed what this session can
hold): the 2022-11-29/30 #wet-lab CUT&RUN workbooks (F04CZBFGV3M, F04DXFBV2P2, 1.5–2.0 MB), the 2024-07-23/24
CUT&RUN workbooks (F07DUEZFF4L, F07EEQ1E7J4, F07DSHF48TY, 3.4–4.6 MB) and the two 2024-11-05 Fisch notebooks
(F07V148HQSX, F07VDT0K23T, about 0.5 MB each, not attempted).
