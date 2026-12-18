<!-- research/memory/handoffs/fragment_jobs.md -->
# Public fragment checks and active sessions

Last inspected 2026-12-18 15:37 UTC. **Check the current state before doing anything again.** The command sessions and files are shared across primary contexts. If a terminal still has an active functions.exec cell polling it, do not issue concurrent write_stdin. Use the log and `functions.wait` with the running cell ID and a short timeout. A live cell is not a stalled job just because there is no new stdout. Scripts direct stdout and stderr to the corresponding log.

## Primary calls

| Active operation | functions.exec cell | command session | Read first |
|---|---|---|---|
| Adult H3K27ac, five alignment threads | g5:345 | 7591 | [log](../../logs/fragments_ac_resume.log) |
| Adult H3K27me1, five threads | g5:499 | 81170 initially | [status index](../../logs/me1_originals_status.tsv) and last named log |
| Adult H3K4me3, four threads | g5:472 | 50160 initially | [status index](../../logs/k4_progress_status.tsv) and last named log |
| Left and right extraction | finished, exit 0 | 97713, collected | [log](../../logs/asymmetry_intervals.log) |

Repeated exit 143 affected multiple agents in the same second. [Incident history](../../logs/fragment_interruptions.md). Zara was notified, avoid repeatedly sending this known issue. No service recovery time reported. I created no scheduled jobs. The active H3K27ac tool call polls until exit. H3K27me1 and H3K4me3 calls include up to 12 consecutive attempts, *only* on exit 143, each with a separate log and indexed status in research/logs. They stop on any other exit. Check actual progress by `tail`, newly written `work/scratch/fragments/SRR*/NNNN.bin` and completion records `research/investigations/fragments/results/SRR*_complete.json`. A process list in an independent command shell only sees that shell. Rely on output times, commands and status. Some fastp steps take 6–12 minutes with only fragment files or trim*.fq.gz growing. A ~3 million pair chunk can take several minutes. Do not conclude these stopped from sparse messages. A missing shell after a context transition is not proof of a stopped process.

At 15:37 UTC two adult H3K27ac libraries, Ctrl1 and Mut1, H3K27me1 Ctrl1 and two adult K4me3 libraries were complete. H3K27me1 Mut1, H3K27ac Ctrl2 and H3K4me3 Ctrl2 were in progress. The local P12 ac and adult ATAC checks finished. All other active primary work is in the [current status](../../STATUS.md). If JS wrapper g5:345 exits 143, use the same controlled retry approach for ac, e.g. `await eval(load("resumeFrag"))("ac_progress","H3K27ac",5)` if the saved helper is still defined and that label unused. The first invocation yields back an ID. The same helper works for starting the full public H2AK119ub run when enough cores become free. Use a new tag. The original two 143 failures did not affect completed chunks. For a direct manual run from /data2/codex:

```bash
source research/code/activate.sh
bash research/code/logrun.sh unique_label "$PY" -u research/investigations/fragments/align.py --threads 5 --marks H3K27ac
```

Replace the label, assay and threads appropriately. [align.py](../../investigations/fragments/align.py) automatically verifies recorded MD5s, each chunk hash or complete results, resumes partial transfers, and only repeats unfinished stages. If the launcher dies while cleaning up, inspect final parquets and hashes and do not assume intermediates replace a completed library. No raw files outside self-created disposable scratch are removed. The CPU time is substantial but manageable within the current task window. Reusing a present checkpoint under a different aligner configuration is invalid. Log actual versions, outputs, read lengths and library labels.

**Normalized SRA archive route**. For 1 ac, 1 me1, 1 K4 and 3 adult H2AK119ub libraries, original-file URLs were missing in public XML. The script uses the exact public SRA object, expected size and MD5, vdb-validate and the RNA delegate's verified spot-name conversion function in the shared read-only te_analysis environment via conda run --prefix. These have not yet been reached in my driver. The RNA workflow used separate command stages for that route and has succeeded on one of its two. Watch for failures that need code or environment changes. Direct downloads, all caches and reads must remain under work. The same command works for H2AK119ub when CPU permits. If reprocessing the P12 H2AK119ub libraries, clearly establish whether the local shared BAMs refer to the same inputs as the released one. The early H3K27ac raw files use the actual SRR IDs and had matching control and mutant signal tracks.

## After output is verified

- Adult H3K27ac needs `recount.py --assay H3K27acLate` and `contrasts.py --assay H3K27acLate`, then `contrasts.py --assay interaction`. These write ac_interactions.tsv, etc. Same working directory, $PY and logrun as above. Check the correlation with each numbered track, the assignment, read lengths, sex and collection days. Different controls were collected P61 vs P60 status but same day of collection. Early and ATAC results are in [methods](../../investigations/fragments/README.md). Update it and the synthesis. Independent alignment is a technical replication only.
- H3K27me1 and H3K4me3 have much more replication in public reads than initial plotting tracks. Need additional program for new interval measurements using the same endpoints. Send availability to /root/polycomb when H3K27me1 is complete. It can use the read-only output to test the manuscript's hypothesis. Do not duplicate H3K27me3 raw work by /root/polycomb. Read its ongoing checkpoint.
- The public H2AK119ub run is planned when the CPU load allows. Until then the 12 verified numbered late H2AK119ub tracks in the lab are available for virtually every major analysis. Prioritize independent remeasurement of the strongest observations, sample mapping, alternatives, and fitting conclusions to the evidence. At least 40–50 GiB free on /data2, check before large work. The protected launch docs and shared code remain read only.
- The asymmetry task successfully made 19 per-chromosome matrices, all validated. See investigations/asymmetry/results/manifest.tsv and support.tsv. Keep extra coordinate mappings and partial-coverage caveats accurate.
- In a previous command, apply_patch waited for outstanding tool calls up to 75s. Ordinary Bash edits via tools.exec_command work. Use source research/code/activate.sh and explicit path-based writes in research. Never write to `/tmp`.

### Watch for this already repaired download check

H3K27me1 session g5:471 stopped with exit 1 after the first library. The script had allowed only `sra-pub-src-1` for the public original mates. Eight read-1 and nine read-2 URLs in the public 105-library metadata use `sra-pub-src-2`, a second public US S3 source. I added it to align.py, preserved checksum checks and resumed as g5:499. The H3K4me3 process g5:472 had already loaded the previous script and may reach this same assertion on SRR37101528 immediately after SRR37101532. Once it exits, verify the reason and start the corrected script under a fresh label. Use `await eval(load("resumeFrag"))("k4_originals","H3K4me3",4)` if defined. No H3K27ac mate uses the second host. If a 143 interruption forces a reload before then, the active K4 code will already be corrected. Use only one driver per mark at a time. All three long jobs are at similar CPU priority. The old report of direct URL counts refers to metadata, not availability of processed products.
