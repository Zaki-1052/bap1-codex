<!-- research/STATUS.md -->
# Investigation status

Updated 2026-12-18 22:06 UTC. Active primary Codex thread `01a2892e-247f-7590-a929-97837dfa3737`. Monday night Pacific is a review point. [Main findings](FINDINGS.md) · [Chronology](memory/hypotheses.md) · [Specific next questions and working files](memory/handoffs/after_acquisition.md) · [Recovery](CONTINUATION.md)

**New observations.** A small group of [RING1B gain sites](investigations/valleys/README.md) normally acquires substantial modified CG after P12. The mutant increase is less than half the control increase. Initial independent experiments in cortex identify DNMT3A1-sensitive sites but do not account for the selectivity of Bap1 effects. At these same positions [H3K4me3 and accessibility](investigations/valleys/chromatin.md) increase near the center. [The joint RING1B and H2AK119ub study](investigations/ring_dna/README.md) and the [independent Tabix check](reviews/ring_dna/effects.tsv) are complete. The [normal activity comparison](investigations/fragments/README.md) now includes all 18 realigned or originally aligned H3K27ac libraries. A [reference mask](investigations/masking/README.md) affects 42.53% of autosomal sequence, but restricting DNA to visible sites retains the main conclusions. Direct remapping continues.

**Only five active primary jobs.** Each row corresponds to a single monitoring cell. Find its latest shell in the status index and use functions.wait on the JS cell. The shell IDs can change after a 143 interruption. Other recent primary jobs and consultations are complete, logs checked. The last long-running cells g11:11, g11:599, g11:663, g11:687, g11:736 and the old me1 cell g11:10 are closed.

| Job | Cell | Shell at update | Progress |
|---|---|---|---|
| Original-reference adult H2AK119ub | g11:12 | 55710 | [Index](logs/ub_resume_status.tsv), SRR37101565, chunk 15 completed |
| Last original-reference H3K27me1 | g11:683 | 27508 | [Index](logs/me1_sra_status.tsv), SRR37101534. [Exact mirror check](logs/fragment_interruptions.md) passed. Seven other libraries verified |
| Unmasked H3K27ac, two samples | g11:531 | 28781 | [Index](logs/mask_ac_first_status.tsv), first matched input and alignment finished, SRR37101556 trimmed |
| Unmasked H3K27ac, remaining eight | g11:695 | 88228 | [Index](logs/mask_ac_others_status.tsv), SRR37101561 |
| Li et al. cortical allC | g11:441 | 83114 | [Index](logs/li_cg_first_status.tsv). Four P39 complete and checked, four P0 complete, processing GSM5050895 |

**Three active delegates.** [Register](memory/delegates.md). /root/polycomb handles the K36/K27 studies, primary H3K27me3 reads, public ESC and Takei spatial data verification. /root/external_rna handles the Zhao perturbation RNA controls and raw profiles. /root/tet_reference handles the Purkinje TET chemistry comparison. The [latest restricted review](reviews/ring_dna/assessment.md) completed with output attributed to Opus 4.8. No active Claude jobs.

**Operations.** Roughly 73 GiB free in the workspace as of 22:05. Maintain 40–50 free. The prior status 143 issue is documented and previously reported. Slack and web access are working. Verified DM and eight roots at 21:39 with no new messages. [Communications](memory/communications.md). No required user input. The optional question on 260812 identities remains pending. No further non-CG transfers. The next scientific priority is [H3K4me3, RING1B and the focal loss of postnatal acquisition](investigations/valleys/predictions.md), including sites defined by normal DNA alone. Additional priorities include the normal spatial data, long genes and integration across molecular responses.
