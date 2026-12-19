<!-- research/STATUS.md -->
# Investigation status

Updated 2026-12-19 02:39 UTC. Primary Codex thread `01a2892e-247f-7590-a929-97837dfa3737`. [Start here](README.md) · [New primary handoff](memory/handoffs/after_orientation.md) · [Scientific overview](FINDINGS.md) · [Continuation](CONTINUATION.md).

**New findings.** The [strand comparison](investigations/direction/README.md) reveals a strong relationship between normal developmental direction and differences between DNA strands, visible in nanopore, ordinary bisulfite and individual granule nuclei. The [four-mouse WGBS pilot](investigations/direction/figures/pilot.pdf) suggests weaker orientation along the DNMT3A score in mutants. The [independent audit](reviews/strand_audit/README.md) reports confirmation with important limits on enzyme attribution and sparse-sample sensitivity. In two [normally gaining chromatin groups](investigations/direction/mixture.md), the DNA effects separate by 17 points in the mutant, more than a change of weights on the measured mature profiles explains. Follow up with joint control and exposure matching. [Written consultation](reviews/direction/assessment.md) completed with output from Opus 4.8. No open Claude call. [Priorities](memory/handoffs/after_orientation.md).

**Twelve active primary calculations.** Each has a bounded JS retry loop only for 143, which remains frequent. Check the most recent row and log before resuming. Gu control counts are 43/64 blocks, genomic strand reanalysis 10/16 samples. No open unmonitored shells.

| Job | Cell | Shell | Record |
|---|---|---|---|
| Lab H2AK119ub, 69 done and 63 mapping | g11:1473 | 45943 | [status](logs/ub_originals_status.tsv) |
| Lab H2AK119ub 67 | g11:1613 | 18538 | [status](logs/ub_sra_67_status.tsv) |
| Lab H2AK119ub 75 | g11:1832 | 34016 | [status](logs/ub_sra_75_status.tsv) |
| Full index H3K27ac other eight | g11:695 | 14372 | [status](logs/mask_ac_others_status.tsv) |
| Full H2AK119ub 74 only | g11:1773 | 19432 | [status](logs/mask_ub_stage_74_status.tsv) |
| Full H2AK119ub 69 only | g11:1542 | 2636 | [status](logs/mask_ub_shared_69_status.tsv) |
| Full H2AK119ub 67 only | g11:1781 | 47219 | [status](logs/mask_ub_stage_67_status.tsv) |
| Normal P12/P94 H3K4me3 both indexes | g11:1776 | 83252 | [status](logs/acq_normal_small_status.tsv) |
| Gu raw control series, cortex | g11:1337 | 53760 | [status](logs/seq_gu_whole_ranges_status.tsv) |
| Gu raw controls, sorted | g11:1339 | 35315 | [status](logs/seq_gu_sorted_ranges_status.tsv) |
| Gu 8M genomic pairs per accession | g11:1381 | 96494 | [status](logs/seq_strands_status.tsv) |
| Li P39 genomic strands, fourth sample | g11:1728 | 28173 | [status](logs/ori_li39_status.tsv) |

Current free space ~63 GiB. Keep 40–50 GiB. No new outage. Lab 66 needs scheduling. Full 63, 64, 70, 73, 72, 65, 75, 66 still to launch. K4/ATAC additional full-reference work not yet started. See [scheduling](CONTINUATION.md).

[Zara](memory/communications.md) optional CG script requested in authorized DM at 02:14:43. No CH transfer, no need to wait. Check all ten roots. [Delegates](memory/delegates.md) /root/polycomb and /root/external_rna running, all others complete. New source and analyses are on disk. The most recent revision may omit active jobs and reviews.
