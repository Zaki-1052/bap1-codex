<!-- research/STATUS.md -->
# Investigation status

Updated 2026-12-18 20:27 UTC, active primary thread `01a2892e-247f-7590-a929-97837dfa3737`. Monday night Pacific is a review point. [Current findings](FINDINGS.md) · [Test history](memory/hypotheses.md) · [Next steps](memory/handoffs/after_counts.md) · [Recovery](CONTINUATION.md)

**Completed and checked.** Zara supplied the [adult quant export](investigations/counts/versions.md) under repos/quant_CG_adult. All eight libraries agree exactly with the late-output QC counts. Small batch 1 differences exist from the earlier gene analysis. [Adult counts](investigations/counts/README.md) support the H2AK119ub enrichment. [Site-level tests](investigations/dyads/README.md) separate the effect of shared read counts from true genomic agreement. At sites with lower ATAC, matching control modification distributions greatly reduces the +7.49-point difference in 5hmCG change between centers and flanks. [The full modified counts](investigations/composition/exact.md) give the same mature mixture conclusion. [New normal chromatin timing](investigations/nuclear/history.md) includes four realigned ChIP libraries, contrasting maturation windows and held-out controls. [Eomes](reviews/cell_identity/README.md) and [the merged transcript correction](reviews/merged_genes/README.md) have been independently checked.

**Only four active primary jobs** as of 20:27. All four alignment cells monitor command sessions with bounded retries of status 143. Use functions.wait on their JS cells. The status files give the last shell IDs and log labels. Cross-check after any transition. Do not manually poll command IDs in use.

| Study | Cell | Last shell | Status |
|---|---|---|---|
| Adult H3K27ac | g11:9 | 22163 | [Index](logs/ac_resume_status.tsv), SRR37101559 chunk 10 of 12, final library |
| Adult H3K27me1 | g11:10 | 70228 | [Index](logs/me1_resume_status.tsv), SRR37101535 chunk 8 |
| Adult H3K4me3 | g11:11 | 21581 | [Index](logs/k4_resume_status.tsv), final archive, preprocessing passed |
| Adult H2AK119ub | g11:12 | 87678 | [Index](logs/ub_resume_status.tsv), SRR37101572 |

Frank g11:13 and all other previous primary cells and shells finished. The four histone jobs have had repeated status 143 interruptions including simultaneous losses, reported previously to Zara. The drivers resume only after hash checks. [Logs](logs/fragment_interruptions.md). The [three active delegates](memory/delegates.md) are /root/polycomb, /root/tet_reference and /root/external_rna. No active Claude consultation. The [latest independent review](reviews/dyads/assessment.md) prompted measurements of baseline effects. About 94 GiB free on /data2 at 20:26, maintain 40–50 free. Use df -h work inside this sandbox.

**Integrations working.** Slack and web search were restored at 18:52. Checked the account, channel and seven reply threads at 20:14. [Communication log](memory/communications.md). No blocking data requests and no further non-CG files requested. Optional experiment identity question pending. Continue with [the RING1B and DNMT3A comparisons](investigations/ring_dna/predictions.md), raw chromatin validation, long genes and independent controls.
