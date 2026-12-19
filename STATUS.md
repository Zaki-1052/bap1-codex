<!-- research/STATUS.md -->
# Investigation status

Updated December 19 2026 at 05:18 UTC. Primary Codex thread `01a2892e-247f-7590-a929-97837dfa3737`. [First look](README.md) · [Current handoff](memory/handoffs/closing_science.md) · [Continuation](CONTINUATION.md) · [Scientific overview](FINDINGS.md).

**Final goal after settling current work**. [Zara's 04:16 instruction](memory/communications.md#instructions-on-scope-and-final-audit) and [closing register](memory/closing.md) supersede previous open-ended plans. Aim for the audit of laboratory and Astra work, including design, analysis logic, implementation, corrections and interpretation, around 06:15 UTC. Return to Zara after that, with an expected total interval of roughly four hours from 04:16. No transfer or purchase pending. No known integration outage. Check for new steering.

## Current findings

* The [evoC study](investigations/evoc_strands/README.md) and [figure](investigations/evoc_strands/figures/chemistry.pdf) differentiate changes by age and chemical type at both genomic strands of the same CpGs. The [earlier EM test](investigations/em_strands/README.md) and the adult evoC test agree on a reduced strand difference at normal gains, −1.48 and −1.51 points per SD of a sequence score. They use DNA from the same adults. P12 effect −0.11. R confirms the calculation. [Alternatives](investigations/evoc_strands/timing.md), [sequence specificity](investigations/evoc_strands/specificity.md) and [latest Claude criticism](reviews/evoc_chemistry/assessment.md) temper any claim of enzyme identity or a unique trajectory.
* [Normal DNA matched at two ages](investigations/regulatory_dna/README.md), [new figure](investigations/regulatory_dna/figures/matched.pdf), [independent chromatin collections](investigations/regulatory_dna/replication.md), [within local H2AK119ub increases](investigations/regulatory_dna/geography.md). Adult T effects diverge by 13.22 points in the main comparison. Sites where H3K4me3 and RING1B both rise acquire less, sites losing H3K27ac acquire more. The 5hmCG mean falls in both groups. Effects persist after requiring positive relative H2AK119ub changes. Further adjustment for the chromatin response greatly reduces support.
* [Gabel](investigations/cerebellar_dnmt/README.md), [Li](investigations/direction/cortex.md), [Gu and its coverage problem](investigations/sequence/gu_results.md), [earlier granule stages](investigations/granule_dna/README.md), [four-mark DNA](investigations/four_dna/README.md) and [NSD](investigations/nsd_check/README.md). First three Laas blocks per lane analyzed (192M pairs), full series processing. All other listed external studies complete. Review of final delegated output remains. Only /root/polycomb still active at this checkpoint. [Assignments](memory/delegates.md). No open Claude consultation.

## Running computations

Jobs have bounded retries on 143, previously notified to Zara. Check the actual last row in each status file. Extra workers stage disjoint late chunks to finish the same material. Some full-reference sensitivity analyses are explicitly limited to matched collections under tonight's scope. Only finished, checked comparisons can support a result. [Earlier decision](investigations/masking/plan.md). Roughly 65–70 GiB free. Keep 40–50 GiB.

| Job | JS cell | Last known shell | Status |
|---|---|---|---|
| Lab H2AK119ub 75 | g11:1832 | 90881 | [log](logs/ub_sra_75_status.tsv) |
| Lab H2AK119ub 66 | g11:1963 | 73596 | [log](logs/ub_sra_66_status.tsv) |
| Lab H2AK119ub 66 late chunks | g11:2499 | 60693 | [log](logs/ub66_last_status.tsv) |
| Full H2AK119ub 69 | g11:2260 | 75018 | [log](logs/mask_ub_stage_69_status.tsv) |
| Full H2AK119ub 67 | g11:1781 | 96604 | [log](logs/mask_ub_stage_67_status.tsv) |
| Full H2AK119ub 75 | g11:2058 | 73525 | [log](logs/mask_ub_stage_75_status.tsv) |
| Full H2AK119ub 75 late chunks | g11:2446 | 23101 | [log](logs/ub75_last_status.tsv) |
| Full H2AK119ub 63 | g11:2066 | 80240 | [log](logs/mask_ub_stage_63_status.tsv) |
| Normal P12/P94 H3K4me3 both indexes | g11:1776 | 83252 | [log](logs/acq_normal_small_status.tsv) |
| Laas raw reads first ranges | g11:2179 | 91025 | [log](logs/granule_all_status.tsv) |
| Laas raw reads later ranges | g11:2319 | 91586 | [log](logs/granule_finish_status.tsv) |

All others collected and logs retained. Lab 63 and 69 done. Full reference 74 and 68 done. [Two paired H3K27ac collections](logs/paired_ac_compare_part1.log) verified. The first full-reference AC58 repetition hit 143 then the staging guard. This is outside the complete balanced two-pair comparison. Last scientific checkpoint 36a5373. See next commands and retained incomplete inputs in [handoff](memory/handoffs/closing_science.md).
