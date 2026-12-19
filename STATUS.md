<!-- research/STATUS.md -->
# Investigation status

Updated December 19 2026 at 04:20 UTC. Primary Codex thread `01a2892e-247f-7590-a929-97837dfa3737`. [First look](README.md) · [Newest handoff](memory/handoffs/after_em.md) · [Continuation](CONTINUATION.md) · [Earlier synthesis](FINDINGS.md).

**The final goal is a full audit of the lab's and my own code, analysis logic, corrections and interpretation.** See [Zara's 04:16 instructions](memory/communications.md#instructions-on-scope-and-final-audit) and [the closing register](memory/closing.md). Settle active science and immediate important backlog, then audit for approximately two hours. The previous Monday roadmap has changed.

**evoC confirms the strand prediction and resolves its chemistry.** Zara supplied the [new panel](investigations/evoc_strands/input/evoc_strands.zip) at 04:01 UTC. All 16,913,600 merged count entries [match](logs/evoc_release.log). At normal gains the [adult T association](logs/evoc_prediction_part1.log) shifts by −1.506 percentage points per single-strand sequence-score SD, comprising −0.997 in 5mCG, −0.502 in 5hmCG and −0.007 untyped. The P12 effect is −0.113. In the controls 5hmCG accounts for most of the growth in T asymmetry. In mutants this 5hmCG component still grows, while the M component barely grows at all. [384 independent R fits](logs/evoc_matched.log) and common-support counts agree. Follow [the predictions and open questions](investigations/evoc_strands/predictions.md). I am extending these summaries to actual strand rates and testing alternative models. [Latest thread](memory/communications.md). The latest Slack result went through at 04:09 UTC. No pending data requests.

**The strand prediction held in EM.** In the [new adult EM series](investigations/em_strands/README.md), Bap1 mutants have weaker differences between strands of the same CpG at sites of normal gain. [Figure](investigations/em_strands/figures/strand_change.pdf). All four sex and batch comparisons agree. The absolute effect is much larger at normal gains than in stable windows, partly because the control preference is larger. It is [not specific to one enzyme](investigations/em_strands/models.md). [Zara supplied the additional CG panel](memory/communications.md). No CH request.

The [two chromatin groups](investigations/regulatory_dna/README.md) start with remarkably similar control DNA at both ages after matching. Adult genotype effects differ by 13.22 points in total modified CG and 12.27 in 5mCG. 5hmCG falls in both groups. [Mixture critique](reviews/mixture_critique/README.md) extends the baseline comparison to P7 and P21 precursor and granule profiles. [Independent EM criticism](reviews/em_strands/assessment.md) is complete with positive output only from Opus 5.5. No call open. [Delegates](memory/delegates.md) /root/polycomb, /root/strand_biology and /root/gu_critique are active. External RNA, EM alternatives, mixture critique and [matched-window review](reviews/match_audit/README.md) completed. Direct review of these newer studies and integration, including the [technical bounds](reviews/em_alternatives/README.md), remain priorities.

## Primary calculations

These jobs have bounded retries on exit 143. This previously reported interruption recurred. Inspect the last row of the linked status files for the actual most recent shell and exit code. H3K27ac 54 completed with all 24 mate files identical after a separate restart. The next group is running. No further large extensions. After a new 143 at 04:05, the lab 63 and full 69 runs use already trimmed mates with verified fingerprints. No new transfers. The earlier list of 143s is in each original log. Free space fluctuates around 56–65 GiB. Keep 40–50 GiB. No new outage.

| Job | JS cell | Shell at update | Status |
|---|---|---|---|
| Lab H2AK119ub, 69 done and 63 mapping | g11:2261 | 84671 | [log](logs/ub_original_staged_status.tsv) |
| Lab H2AK119ub 75 | g11:1832 | 64678 | [log](logs/ub_sra_75_status.tsv) |
| Lab H2AK119ub 66 | g11:1963 | 55403 | [log](logs/ub_sra_66_status.tsv) |
| Full index H3K27ac 58,53,59 | g11:2303 | 38456 | [log](logs/ac_stage_after54_status.tsv) |
| Full H2AK119ub 74 | g11:1773 | 70045 | [log](logs/mask_ub_stage_74_status.tsv) |
| Full H2AK119ub 69 | g11:2260 | 57130 | [log](logs/mask_ub_stage_69_status.tsv) |
| Full H2AK119ub 67 | g11:1781 | 60691 | [log](logs/mask_ub_stage_67_status.tsv) |
| Full H2AK119ub 75 | g11:2058 | 73525 | [log](logs/mask_ub_stage_75_status.tsv) |
| Full H2AK119ub 63 | g11:2066 | 17204 | [log](logs/mask_ub_stage_63_status.tsv) |
| Normal P12/P94 H3K4me3 both indexes | g11:1776 | 83252 | [log](logs/acq_normal_small_status.tsv) |
| Gu raw control series, cortex | g11:1337 | 53760 | [log](logs/seq_gu_whole_ranges_status.tsv) |
| Gu genomic strand analysis, all alignments finished | complete | exit 0 | [log](logs/seq_gu_all_strands_status.tsv) |
| Li P0 strand arrays | g11:1948 | 35142 | [log](logs/ori_li0_status.tsv) |
| Matched activity comparisons | complete | exit 0 | [log](logs/regulatory_others_status.tsv) |
| Extra Laas worker, disjoint late ranges | g11:2319 | 78922 | [log](logs/granule_finish_status.tsv) |
| Laas raw reads, all 1.21 billion spots | g11:2179 | 91025 | [log](logs/granule_all_status.tsv) |

All live jobs in this table are monitored. Gabel CG [first parser](logs/gabel_map_part1.log) stopped after checking four shallow GSE67292 samples, on repeated positions in grouped normal GSE60062, which required aggregating the original observations. The [updated loader](logs/gabel_repeated_part1.log) now reconciles all six studies' samples. No unmonitored open shells. The last Laas job has completed the [pilot](logs/granule_probe_status.tsv) and [read validation](logs/granule_verify_all.log), not the whole study. Current scheduled work and outstanding analysis are in [the closing register](memory/closing.md).
