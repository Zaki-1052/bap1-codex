<!-- investigations/tet_reference/recovery.md -->
# Live handoff for the full TET comparison

**2026-12-18 18:51 UTC.** Delegate /root/tet_reference. Tool thread ID unavailable here. Primary Astra may need to resume after authentication disruption. Per primary, do not use web search or Slack pending confirmation of recovery. I have no authority to message Zara or other collaborators directly. Ongoing NCBI downloads use public unauthenticated URLs only. This study writes only in this folder and work/{downloads,retained,scratch}/tet_reference, apart from caches directed by research/code/activate.sh. No edits to central records. See [checkpoint](checkpoint.md), [report](README.md), [methods](methods.md), [reproduction](reproduce.md) and [proposed index entries](proposals.md).

## Status and monitoring

Exec session **99138** runs the wrapper [code/full_suite.sh](code/full_suite.sh) with PILOT_ALREADY_RUNNING=1. Start command from root after source research/code/activate.sh and export POLARS_MAX_THREADS=2 was

```bash
PILOT_ALREADY_RUNNING=1 bash research/code/logrun.sh ../investigations/tet_reference/logs/full_suite bash research/investigations/tet_reference/code/full_suite.sh 300 299 291 297 298 292
```

[Wrapper log](logs/full_suite.log). The first run SRR13665300 verified size and MD5, passed vdb-validate and finished both mates, 131,938,644 spots, 13,223,368 exact R1 calls, 10,033,677 of those with opposite endpoint, [stream log](logs/stream_300.log). The pilot stream session 9332 has ended successfully. As of 18:51, its first packing stage has just started. Follow the latest modified files in logs/ (ncbi_NNN, validate_NNN, stream_NNN, pack_NNN, check_NNN). The last three digits NNN determine accession SRR13665NNN. Order 300 TKO BS, 299 TKO OxBS, 291 WT1 OxBS, 297 WT1 BS, 298 WT2 BS, 292 WT2 OxBS. The later streams use the faster [validated decoder](logs/decoder_match.log). No dependency on a Slack request. Raw control comparisons will take hours. Verify progress using log timestamps over several minutes. Streams report each five million spots, roughly one minute during the pilot. Do not duplicate a running job if exec IDs are lost. Logs and transitory files should still progress.

Metadata and archive hashes are in [results/ncbi_runs.tsv](results/ncbi_runs.tsv) and work/downloads/tet_reference/run.xml. Scratch contains SRRNNNNNNNN.sra, its *_chunks/ markers and *.calls/chr*.ev temporary events, rebuilt from the public data. Each run leaves packed chromosome grids under work/retained/tet_reference/full/<accession>/chr*.npz and per-run counts, QC and SHA256 files here under results/. The driver deletes only its reproducible staged input archive, markers and events after successful checks. As of 18:51, 100 GiB free on work. Primary authorized 24 GiB peak additional above existing 4 GiB, one archive at a time, ≤3 cores and ≤20 GiB RAM. A normalized archive requires up to 20,815,202,129 bytes. Keep 50 GiB free on work.

## Recovery

Inspect the most recent log and exit status before proceeding. If interrupted, wait until no old process remains, and choose a fresh LOG_TAG for restart. A partially downloaded archive with its marker directory can be resumed. Do not treat a sparse file with the right apparent size as complete. The downloader verifies all bytes by MD5. If a partial stream or pack is lost, rerun the affected run and the remaining suffixes, omitting completed, checked runs in logs. Use the following example for interruption during 299.

```bash
source research/code/activate.sh
export POLARS_MAX_THREADS=2
d=$RESEARCH/investigations/tet_reference/code
df -h "$WORK"
LOG_TAG=_resume bash research/code/logrun.sh ../investigations/tet_reference/logs/full_resume bash "$d/full_suite.sh" 299 291 297 298 292
```

If the binary is lost, rebuild with the [reproduction command](reproduce.md). If 300 completed decoding but packing or validation needs correction, inspect its preserved events and rerun only full_counts.py SRR13665300 and check_run.py SRR13665300 (use the original stream log without a LOG_TAG). Before launching the remaining runs, clean only the verified temporary products for 300 using the wrapper's specified scratch cleanup logic. A fresh rerun from 300 using vdb-dump is also valid. Avoid stale marker directories if an archive file is missing.

After all six runs complete, verify all check logs and test the all-six comparisons. The gene tail work is complete ([groups](results/transfer_genes.tsv.gz) and [matches](results/raw_gene_pairs.tsv)), as are [initial unit tests](logs/test_direct.log). The final stages are not part of the current wrapper. From the workspace root, with the same activation and d as above

```bash
for stage in test_direct direct direct_summary
do
  bash research/code/logrun.sh "../investigations/tet_reference/logs/${stage}_final" "$PY" -u "$d/$stage.py" || break
done
```

Inspect the outputs for common dyad and common stratum support, discordance between biological controls, sensitivity to mate, read order, CpG coverage, positive projection and thresholds, and comparison with Bap1. The supporting [chronology](checkpoint.md) lists the planned tests. Verify direct estimates independently. Update report, raw notes, figure if useful, reproduction, checkpoint and proposed central entries before final handoff to primary. The historical threshold correction stands independently of the full public read study.

**18:53 UTC update.** SRR13665300 passed [packing](logs/pack_300.log) and [verification](logs/check_300.log), with 19 compressed count grids retained and its temporary archive successfully cleaned. The controller moved on to SRR13665299 as planned. If lost while in 299 use precisely the 299 restart example above.

**18:56 UTC.** Primary reports restored authentication. Original driver 99138 remained live. No duplicate jobs started. Only the 299 archive is staged.

**19:26 UTC.** 300 and 299 both checked and cleaned. The suite is staging 291 (WT1 OxBS). If restart becomes necessary at this point use 291 297 298 292 with a fresh LOG_TAG, avoiding duplicate execution. See [the execution status](logs/full_suite.log) for later changes. Additional final checks are `verify_direct.py` and `library_bias.py` with arguments TK, WT1, WT2, once each pair is available.

**19:56 UTC.** TKO 300/299 and WT1 OxBS 291 all checked, no staged files retained for those three. Controller 99138 downloading WT1 BS 297, then WT2 BS 298 and WT2 OxBS 292. Restart suffixes now 297 298 292 if needed. TK_bias.tsv is complete.

**19:56 UTC.** Also run `reconcile.py` once after all six channels verify. This computes a strict common subset across normal PC profiles, all lab evoC pools and the new direct estimates. It tests whether and how much a per-site positivity constraint changes the inferred TKO difference.

**20:29 UTC.** Session 99138 ended after 297 decoded successfully but the packing step caught a high-depth site before a uint16 overflow could occur. Original code saved in code/full_counts_initial.py and code/full_suite_initial.sh. New session **85206** runs
`RESUME_PACK=297 PACK_SUFFIX=_wide bash research/code/logrun.sh ../investigations/tet_reference/logs/full_suite_wide bash research/investigations/tet_reference/code/full_suite.sh 297 298 292`
with activation as before. See [wrapper](logs/full_suite_wide.log) and pack_297_wide.log, check_297.log. This verifies previous successful logs and reuses 297 scratch events. The later 298 and 292 pack logs also use _wide. All other log names are as before. If a later complete stream has not yet been packed, use that accession's suffix as RESUME_PACK, a fresh PACK_SUFFIX and run that suffix followed by remaining unprocessed suffixes. If losing the stream, use the LOG_TAG restart recipe above. Do not start the same stage twice.

**20:41 UTC.** Four complete runs checked (300,299,291,297), staged and decoding SRR13665298. Sole driver session 85206, [current log](logs/full_suite_wide.log). Additional independent spike-in checks use the 7M prefixes on four libraries and first 7M normalized spots on each WT2 run. Session 16842 processes 298,300,299,291,297 serially. Session 93635 waits until validate_292.log has exit 0 then extracts 292. They use one extra CPU together with the main decoder and mapper. These need the WT2 archives *before* cleanup. See [spike script](code/spike.py). If a restart interrupts WT2 conversion metrics rerun spike.py for the relevant accession while its normalized archive is staged. Complete with same_regions.py, technical.py for WT1, WT2 and both, as well as direct.py, direct_summary.py, verify_direct.py, full_qc.py, reconcile.py, library_bias.py WT2 and the spike calibration. Current status in [checkpoint](checkpoint.md).

**20:45 UTC.** Additional checks on request address conversion, threshold and estimator choice. Session 16842 completed the first five chemistry controls, 93635 awaits successful WT2 OxBS validation to run spike_292. Session 93988 runs quality.sh sequentially for all six R1 prefixes, using core 27, with a wait for spike_292 before that run. The four pilot samples use ENA prefixes; 298 and 292 read the normalized archive. Only the WT2 archive must be present for its corresponding quality check. Logs qual_<suffix>, extracted .qual events under work/retained/tet_reference. Use code/quality_summary.py, code/chemistry.py --control WT1, WT2 and both after the matching technical.py runs.

**20:54 UTC.** Extra sensitivity queued after full_suite_wide in session **82849**. It waits for check_292 and successful controller exit, then runs `bash research/code/logrun.sh ../investigations/tet_reference/logs/rescan_controller bash research/investigations/tet_reference/code/rescan.sh 300 299`. This is intentional work because of the marked genotype-specific Q20 distortion in the TKO prefixes. Same one-archive limit and scratch area. The new code stores low-quality events and sequencing controls, reproduces the Q20 count grids in both mates, and retains TKO grids without the Q20 threshold and omitting the first quarter before deduplication under work/retained/tet_reference/unfiltered/. Inspect rescan_stream_* and rescan_pack_* logs, then run rescan_summary.py in this directory. The original six-library Q20 analyses can run serially on one core concurrently with the two-core rescan as long as the 20 GiB RAM limit is respected. Primary asked to bundle ordinary progress in these records rather than individual messages.

Already finished WT1-specific same_regions.py (region_wt1_r2 log), technical.py (technical_wt1), chemistry.py (chem_wt1), quality_summary.py --wt1 and library_bias.py WT1. Full support still pending WT2. Run the same stages for WT2 and both controls together, quality_summary.py without --wt1, direct.py, direct_summary.py, reconcile.py, verify_direct.py, full_qc.py. As of now 298 still decoding. CEGX reference URLs recorded by sources.py. New evidence and planned comparisons in checkpoint.md.

**21:08 UTC.** WT2 BS SRR13665298 passed both-mate checks and was cleaned. 292, the final primary run, is staging. Session 49006 waits on successful check_292.log and then invokes [code/postprocess.sh](code/postprocess.sh). See [postprocessing log](logs/postprocess.log) after it starts. This serial script covers every planned initial six-channel summary. It is allowed to run with the TKO rescan. If it stops, inspect completed stages before resuming so as to avoid duplicate calculation. The TKO sensitivity summary (rescan_summary.py) waits on rescan_controller separately. Do not start more archive downloads when a controller is still active.

**21:16 UTC.** WT2 OxBS 292 successfully staged and in final primary stream. All six control-prefix extractions and all six no-threshold R1 quality diagnostics have finished successfully, including WT2's archive-dependent portions. Check_292 followed by postprocess and rescan still pending. Current live drivers 85206 (primary), 49006 (postprocess waiter), 82849 (rescan waiter). Verify log progress before triggering any replacement. All ~20 GiB temporary stages remain within the allocation.

**21:35 UTC.** All six primary archives passed MD5, vdb-validate, complete spot counts, mapping, packing and empirical verification. [Main driver exit 0](logs/full_suite_wide.log). Do not repeat the six primary runs. The serial [postprocess](logs/postprocess.log) (49006) and [TKO control rescan](logs/rescan_controller.log) (82849) are the live drivers. The latter is the only process downloading public archives. As of now free space 98 GiB. When it exits run `"$PY" "$d/rescan_summary.py"` through a study-local log. Verify results prior to updating conclusions.

**22:03 UTC.** Primary controller and postprocessing finished. The secondary TKO controller 82849 has completed the BS rescan including Q20 identity verification and is streaming OxBS. Session 34843 awaits rescan_pack_299.log success before running rescan_summary.py. The history_balance.py and alternate_genes.py diagnostics are complete. Additional check history_lab.py running under log balance_lab; follow with history_lab.py --alternate once the rescan finishes. See [checkpoint](checkpoint.md).

**22:22 UTC.** Every primary analysis and direct validation is done. The only live work is the final TKO OxBS alternate-quality rescan in 82849 with 175M/218M spots reached and two summary waiters 34843 (rescan_summary.py) and 94280 (history_lab.py --alternate). The controller will release the single remaining SRR13665299.sra after verified packing, expected near 22:31–22:33 UTC. No additional downloads planned. At primary's request do not make further substantial downloads until storage has been reconciled. A separate 100 MB disposable SRA timing probe was removed.

**22:30 UTC.** The TKO rescan completed verification of both full control prefixes and original Q20 grids for both mates. [Exit and cleanup](logs/rescan_controller.log) at 22:29:25 UTC. No more archive downloads or large staging jobs. Remaining summary sessions 34843 and 94280 should finish within a few minutes. Check [rescan_summary.log](logs/rescan_summary.log) and [balance_quality.log](logs/balance_quality.log).

**Final status, 22:34 UTC.** Both alternate summaries finished successfully. No live drivers, no staged SRA or event archives, no restart needed. The [completed checkpoint](checkpoint.md), [report](README.md), [postprocessing log](logs/postprocess.log), [rescan log](logs/rescan_controller.log) and [validation](logs/final_validation.log) supersede all earlier operational status in this file.
