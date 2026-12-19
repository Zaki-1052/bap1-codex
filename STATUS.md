<!-- research/STATUS.md -->
# Investigation status

Updated 2026-12-19 01:16 UTC. Primary Codex thread `01a2892e-247f-7590-a929-97837dfa3737`. Monday night Pacific is a review point. [Start here](README.md) · [Scientific findings](FINDINGS.md) · [Continuation](CONTINUATION.md) · [Latest handoff](memory/handoffs/after_sequence.md) · [Hypotheses](memory/hypotheses.md)

**Science.** The [developmental DNA responses](investigations/acquisition/README.md) at similar adult control endpoints overlap with [other features of normal development](investigations/acquisition/broader_match.md). The [sequence comparison](investigations/sequence/README.md) detects small DNMT3A substrate-associated effects at sites losing acetylation after allowing for baseline chemistry. A [long-gene test](investigations/inside_genes/README.md) shows little separation in mean total DNA between H3K36me2-nominated blocks. New [NSD1 study](investigations/inside_genes/predictions.md) has the two merged CG tracks ready, no overlay run. Independent [Claude review of the sequence argument](reviews/sequence/response.md) just returned successfully at 01:15:28, both claude-opus-5-5 (326 output tokens) and claude-opus-4-8 (9,563) in usage, [log](logs/consult_sequence.log). Actual authorship cannot be determined from the mixed record. Primary must read and assess it next. No active Claude job.

**Major qualifications.** [Coverage figure](investigations/evoc_support/figures/patches.pdf), [full audit](investigations/evoc_support/README.md), [consequences](investigations/evoc_support/impact.md) complete for evoC. Severe missingness in Auts2, Rims1 and Nrxn2 related to FIX patch placements. Separately, [technical issues in Gu's published sorted-neuron EM-seq](investigations/sequence/em_check.md) in first 2M per library, mouse genomic contrast in one pair. Larger checks continue.

**Eight primary calculations.** These JS monitoring cells loop only on status 143 with bounded retries. Read the status TSV and recent logs as jobs restart. Use functions.wait on cell IDs. No open plain shell jobs at this update.

| Job | Cell | Current shell | Last checked progress |
|---|---|---|---|
| H2AK119ub lab, two original FASTQ libraries | g11:1473 | 3475 | [69/0004 then 63](logs/ub_originals_status.tsv). Seven prior done. Three archives still to schedule. |
| P12/P94 normal H3K4me3, both references | g11:979 | 96598 | [2/4 finished](logs/acq_normal_reads_status.tsv), SRR30339689 lab/0001 |
| H3K27ac unmasked, other eight | g11:695 | 44482 | [SRR37101554/0002](logs/mask_ac_others_status.tsv), four of ten done including [first pair](logs/mask_ac_first_status.tsv) |
| H2AK119ub unmasked, first five | g11:964 | 29173 | [Second sample SRR37101574/0003](logs/mask_ub_first_status.tsv) |
| H2AK119ub unmasked shared input | g11:1542 | 96940 | [SRR37101569/0001](logs/mask_ub_shared_69_status.tsv). Same immutable trim as lab. |
| Gu control read scan, whole cortex | g11:1337 | 39983 | [All prefixes done, 10M quarter blocks](logs/seq_gu_whole_ranges_status.tsv) |
| Same, sorted nuclei | g11:1339 | 16548 | [Quarter blocks](logs/seq_gu_sorted_ranges_status.tsv) |
| Gu genomic reads by strand | g11:1381 | 18406 | [First three of 16 completed](logs/seq_strands_status.tsv), additional processing in progress. |

About 73 GiB free, keep 40–50 and stagger transient decompression. Avoid editing files with active hash checks. Repeated 143 interruptions recover from chunk checkpoints, previously notified. Guard of 72 GiB stopped an interrupted original run, corrected for bounded originals, see [recovery](CONTINUATION.md). No active integration problem. Last Slack update [coverage and development](https://ferguson-lab-hq.slack.com/archives/D09HUJEU48H/p1797641511395589), nine thread roots. No new reply as of prior check 00:49 UTC. No new user action needed. Optional question about 260812 open. No further non-CG transfers.

[Delegates](memory/delegates.md) /root/polycomb, /root/external_rna, /root/nanopore active. /root/local_rna, /root/tet_reference and /root/state_mixture complete and await further primary verification. Completed primary studies and inputs archived in local revision 2031d7f, with several newer files and active job logs still outside that revision.
