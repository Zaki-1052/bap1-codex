<!-- research/STATUS.md -->
# Investigation status

Updated December 19 2026 at 06:12 UTC. Primary thread `01a2892e-247f-7590-a929-97837dfa3737`. [Findings](FINDINGS.md) · [Entry point](README.md) · [Latest handoff](memory/handoffs/final_audit.md) · [Continuation](CONTINUATION.md) · [Audit](reviews/final/README.md).

**Active final goal**. Per [Zara's 04:16 instructions](memory/communications.md#instructions-on-scope-and-final-audit), close the science and immediate backlog tonight, then conduct an end-to-end logic, code and interpretation audit of both lab analyses and Astra's work. We have reached the audit. Aim for return around 08:15 UTC following reprocessing and verification. These are estimates. No new research branches. No purchase or transfer needed. No known integration outage. [Latest Slack alert](memory/communications.md) delivered privately 05:58 UTC. Reverified all 11 roots at 06:00 UTC, no open reply.

## Main results and checks

* [Matched control DNA](investigations/regulatory_dna/README.md) gives opposite adult effects −8.76 vs +4.46 points in total modified CG. [Omitting whole batches](reviews/integrated/assessment.md) confirms directions. The range of reference cell types is inadequate under some coverage and weighting choices but not all. Additional conditioning on concurrent chromatin responses shrinks the effect difference and both signs can be negative.
* [Strand score](investigations/evoc_strands/README.md) declines in association with the adult genotype in two assays of the same 24 adult mice. The [primary quality review](reviews/audit_primary/README.md) confirms weaker strand responses in both groups on matched sites and identifies weak individual CpG agreement despite close mean agreement at this depth. The [long gene test](investigations/long_genes/relative.md) distinguishes an intron versus junction response from a change in their correlation with DNA, with independent [R confirmation](logs/long_R_comparison.log).
* [All completed Polycomb studies](investigations/polycomb/closeout.md), [three-mark subgroup](investigations/polycomb/residue.md) and [independent normal references](investigations/masking/paired.md). [Reprocessing selected regions](logs/panel_source_replay.log) and [contact and loop replay](logs/contacts_corrected_source.log) succeeded after the lab reorganized some folders. The shared 4G export is now corrected. I did not change laboratory files.
* The [active Hi-C review](reviews/audit_contacts/) found invalid backgrounds in current lab panels 1C and 2E, changes of mask and unit, and possible selection on earlier differential results. A sensitivity using alternate coordinates is running. The [methylation review](reviews/audit_methylation/README.md) has a tested correction for the GST analysis, additional ratio, slope and sign issues. The primary and methylation reviewers returned at 06:11–06:12 UTC. My own independent checks and integration remain. [Delegations and thread IDs](memory/delegates.md). All other scientific delegates and the [integrated Claude consultation](reviews/integrated/assessment.md) returned. Last large Git milestone 4a64255.

## Verification still running

The status files give attempt, session, exit and the exact log for each command. Re-check the live state before starting anything. Workloads are restartable on an occasional 143, previously reported. Free space roughly 74 GiB. Keep 40–50 GiB.

| Job | JS cell | Last shell | State record |
|---|---|---|---|
| Lab H2AK119ub 66 | g11:1963 | 40227 | [Status](logs/ub_sra_66_status.tsv) |
| Lab H2AK119ub 66 late chunks | g11:2499 | 73220 | [Status](logs/ub66_last_status.tsv) |
| Full H2AK119ub 67 | g11:1781 | 9069 | [Status](logs/mask_ub_stage_67_status.tsv) |
| Full H2AK119ub 75 | g11:2058 | 73525 | [Status](logs/mask_ub_stage_75_status.tsv) |
| Full H2AK119ub 75 chunks 15 and 14 | g11:2734 | 41346 | [Status](logs/ub75_bridge_status.tsv) |
| Full H2AK119ub 63 | g11:2066 | 2074 | [Status](logs/mask_ub_stage_63_status.tsv) |
| Laas complete P7 and P21 reading | g11:2179 | 91025 | [Status](logs/granule_all_status.tsv) |
| Input identity audit | g11:2664 | 33163 | [Status](logs/review_input_files_status.tsv) |

Laas backward reader returned 0 with 68 new blocks, total 140/155 as of 06:11. [Early study](investigations/granule_dna/README.md). Full reaggregation and analysis pending. Normal H3K4me3 and AC checks done. The new H2AK119ub measurements require the [remaining steps](memory/handoffs/final_audit.md#live-jobs-and-explicit-completion-steps) when the respective jobs exit. Full 69 saved all data then failed to unlink an absent temporary fastp.html. [Checksum and input revalidation](logs/mask_ub_verify_69.log) succeeded on the same completed output. Expect this cleanup problem after full 63, 67 and 75. Preserve current mapper code while other jobs depend on its frozen hash. No active transfers to or from Zara.
