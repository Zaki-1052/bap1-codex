<!-- research/STATUS.md -->
# Investigation status

Updated 2026-12-19 03:26 UTC. Primary Codex thread `01a2892e-247f-7590-a929-97837dfa3737`. [Start here](README.md) · [New primary handoff](memory/handoffs/after_orientation.md) · [Scientific overview](FINDINGS.md) · [Continuation](CONTINUATION.md).

**The predicted strand change recurs.** Zara has supplied [the deep EM CpG data](investigations/em_strands/input/cg_strands.zip). The [prespecified test](investigations/em_strands/plan.md) gives a reduction of the strand preference by 1.48 points per score SD at normal gains versus 0.20 at stable sites. The [four sex and batch pool comparisons](logs/em_prediction.log) all agree. The deep assay and the earlier pilot have overlapping animals. Enzyme attribution remains unresolved. An [R implementation from source measurements](logs/em_reconstruct_typed.log) reproduces all 96 fits checked. The [new independent review](reviews/em_strands/assessment.md) used Opus 5.5. On normal-gain sites the difference in strand modification shared by the two sexes shrinks even after fitting exact flanking sequence.

**Earlier findings.** The [strand comparison](investigations/direction/README.md) reveals a strong relationship between normal developmental direction and differences between DNA strands, visible in nanopore, ordinary bisulfite and individual granule nuclei. The [four-mouse WGBS pilot](investigations/direction/figures/pilot.pdf) suggests weaker orientation along the DNMT3A score in mutants. The [independent audit](reviews/strand_audit/README.md) reports confirmation with important limits on enzyme attribution and sparse-sample sensitivity. In two [normally gaining chromatin groups](investigations/direction/mixture.md), the DNA effects separate by 17 points in the mutant, more than a change of weights on the measured mature profiles explains. Follow up with joint control and exposure matching. [Written consultation](reviews/direction/assessment.md) completed with output from Opus 4.8. No open Claude call. [Priorities](memory/handoffs/after_orientation.md).

**Fifteen long-running primary calculations.** Each has a bounded JS retry loop only for 143, which remains frequent. Check the most recent row and log before resuming. Gu control ranges and genomic strand reanalysis are approaching completion. No open unmonitored shells.

| Job | Cell | Shell | Record |
|---|---|---|---|
| Lab H2AK119ub, 69 done and 63 mapping | g11:1473 | 45943 | [status](logs/ub_originals_status.tsv) |
| Full H2AK119ub 75 | g11:2058 | 77646 | [status](logs/mask_ub_stage_75_status.tsv) |
| Full H2AK119ub 63 | g11:2066 | 91219 | [status](logs/mask_ub_stage_63_status.tsv) |
| Lab H2AK119ub 75 | g11:1832 | 34016 | [status](logs/ub_sra_75_status.tsv) |
| Full index H3K27ac other eight | g11:695 | 14372 | [status](logs/mask_ac_others_status.tsv) |
| Full H2AK119ub 74 only | g11:1773 | 19432 | [status](logs/mask_ub_stage_74_status.tsv) |
| Full H2AK119ub 69 only | g11:1542 | 2636 | [status](logs/mask_ub_shared_69_status.tsv) |
| Full H2AK119ub 67 only | g11:1781 | 47219 | [status](logs/mask_ub_stage_67_status.tsv) |
| Normal P12/P94 H3K4me3 both indexes | g11:1776 | 83252 | [status](logs/acq_normal_small_status.tsv) |
| Gu raw control series, cortex | g11:1337 | 53760 | [status](logs/seq_gu_whole_ranges_status.tsv) |
| Gu raw controls, sorted | g11:1339 | 35315 | [status](logs/seq_gu_sorted_ranges_status.tsv) |
| Gu 8M genomic pairs per accession | g11:1381 | 96494 | [status](logs/seq_strands_status.tsv) |
| Lab H2AK119ub 66 | g11:1963 | 77011 | [status](logs/ub_sra_66_status.tsv) |
| Li P0 genomic strands | g11:1948 | 15421 | [status](logs/ori_li0_status.tsv) |
| Granule DNA initial 8M spots per run | g11:1994 | 56899 | [status](logs/granule_probe_status.tsv) |

Current free space ~58 GiB. Keep 40–50 GiB. No new outage. Lab 66 underway and 67 done. Full 64, 70, 73, 72, 65, 66 still to launch. K4/ATAC additional full-reference work not yet started. See [scheduling](CONTINUATION.md).

[Zara](memory/communications.md) successfully delivered the compact CG panel in this session. I asked for an optional [evoC strand extraction](investigations/evoc_strands/README.md), both ages for the same CpGs. No CH request. Check the ten Slack roots and repos/new/evoc_strands.zip. [Delegates](memory/delegates.md) /root/polycomb, /root/strand_biology and /root/em_alternatives running. External RNA and mixture critique completed. New source and analyses are on disk. The most recent revision may omit active jobs and reviews.

[Li P39](logs/ori_li39_status.tsv) done and initial [cortical strand](logs/li39_sites_part1.log) and [conditional](logs/li39_alloc_part1.log) analyses complete. [Next tests](investigations/direction/predictions.md#how-similar-is-the-pilot-to-measured-perturbation-and-normal-age) include the distribution of preferences in P0 cortical nuclei, germane to the strength of the Bap1 pilot interpretation. New reviewer 01a28c2d-e6b7-7cc0-a4d2-ad23a8fedd8d reproduced the mature bound and [extended it to immature controls](reviews/mixture_critique/README.md).
