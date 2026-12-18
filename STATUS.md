<!-- research/STATUS.md -->
# Investigation status

Updated 2026-12-18 23:35 UTC. Active primary Codex thread `01a2892e-247f-7590-a929-97837dfa3737`. Monday night Pacific is a review point. [What to read](README.md) · [Findings](FINDINGS.md) · [Recovery](CONTINUATION.md) · [Open work and latest technical notes](memory/handoffs/after_windows.md)

**Scientific results.** [The control DNA comparison](investigations/acquisition/README.md) shows substantially different outcomes after matching adult control endpoints. [Other normal measurements narrow this contrast](investigations/acquisition/broader_match.md). [Figures](investigations/acquisition/figures/age_response.pdf) and [chromatin groups](investigations/acquisition/figures/marks.pdf). The [illustrative kinetic study](investigations/kinetics/README.md) weakens a simple inference about timing. [Independent read check](reviews/acquisition/assessment.md) complete. The new [sequence study](investigations/sequence/predictions.md) has retrieved source tables. The underlying genotype predictions have not been evaluated yet.

**Five primary jobs only.** Each JS monitoring cell uses bounded retries after status 143. Check the latest status row and last log. Direct shell IDs for these are in use by their JS cells.

| Job | Cell | Shell at update | Index and current position |
|---|---|---|---|
| H2AK119ub, lab mm10 | g11:12 | 5370 | [Index](logs/ub_resume_status.tsv), six complete, SRR37101564 |
| P12 and P94 normal H3K4me3, both references | g11:979 | 79179 | [Index](logs/acq_normal_reads_status.tsv), first library SRR30339690 full/0003 |
| H3K27ac, unmasked, first pair | g11:531 | 86055 | [Index](logs/mask_ac_first_status.tsv), second sample SRR37101556/0004 |
| H3K27ac, unmasked, other eight | g11:695 | 80342 | [Index](logs/mask_ac_others_status.tsv), SRR37101555/0003 |
| H2AK119ub, unmasked, first five | g11:964 | 33489 | [Index](logs/mask_ub_first_status.tsv), SRR37101568/0005 |

All other primary cells have been checked and closed, including Li, H3K27me1, the 12 He files, direct C++ validation, all auxiliary covariates and the restricted review. Available disk 81 GiB, keep 40–50 free. Avoid oversubscription. Jobs sometimes exit 143, previously notified, bounded retries recover from verified chunk checkpoints. No active integration issue. Slack checked 23:31 UTC, no new reply. No required user input. Optional question about 260812 still open. No further non-CG transfers. [Communications](memory/communications.md).

**Three delegates.** [Register](memory/delegates.md). /root/polycomb handles K36/K27 and external controls, /root/external_rna the Zhao perturbations, and /root/state_mixture cell-state mixtures in ATAC. Local RNA and TET studies finished and await further primary verification. The [latest Claude review](reviews/acquisition/assessment.md) is done. The actual model emitting output was Opus 4.8, previously permitted by Zara.
