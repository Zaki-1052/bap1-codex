<!-- research/STATUS.md -->
# Investigation status

Updated 2026-12-18 21:00 UTC, active primary thread `01a2892e-247f-7590-a929-97837dfa3737`. Monday night Pacific is a review point. [Current findings](FINDINGS.md) · [Test history](memory/hypotheses.md) · [Next steps](memory/handoffs/after_counts.md) · [Recovery](CONTINUATION.md)

**Completed and checked.** Zara supplied the [adult quant export](investigations/counts/versions.md) under repos/quant_CG_adult. All eight libraries agree exactly with the late-output QC counts. Small batch 1 differences exist from the earlier gene analysis. [Adult counts](investigations/counts/README.md) support the H2AK119ub enrichment. [Site-level tests](investigations/dyads/README.md) separate the effect of shared read counts from true genomic agreement. At sites with lower ATAC, matching control modification distributions greatly reduces the +7.49-point difference in 5hmCG change between centers and flanks. [The full modified counts](investigations/composition/exact.md) give the same mature mixture conclusion. [New normal chromatin timing](investigations/nuclear/history.md) includes four realigned ChIP libraries, contrasting maturation windows and held-out controls. [Eomes](reviews/cell_identity/README.md) and [the merged transcript correction](reviews/merged_genes/README.md) have been independently checked.

**New evidence.** The [raw H3K27ac interaction](investigations/fragments/README.md) is −0.873 log₂ units under the original mm10 alignment reference. [Joint H2AK119ub and RING1B gain summits](investigations/ring_dna/results/cross_lab.tsv.gz) lose total modified CG on average, with [an H3K27ac exception](memory/hypotheses.md). A contrast vector error was [corrected and independently checked](investigations/ring_dna/results/verified_ols.tsv) before interpretation. [Both reference sequences](investigations/masking/results/sequence.tsv) have the same 66 contigs, but the lab reference has an extra 1,047,471,934 autosomal Ns. The biological impact is undetermined. [Reanalysis plan](investigations/masking/plan.md).

**Active work at 21:00 UTC.** The three ongoing alignment cells and the two other cells monitor command sessions with bounded retries of status 143. Use functions.wait on their JS cells. The status files give the last shell IDs and log labels. Cross-check after any transition. Do not manually poll command IDs in use.

| Study | Cell | Last shell | Status |
|---|---|---|---|
| H3K27ac unmasked | g11:531 | 16420 | [First pair of adult libraries](logs/mask_ac_first_status.tsv), all 66 contigs verified |
| Dnmt3a methylation | g11:441 | 49890 | [Li et al., 12 public ALLC libraries](logs/li_cg_first_status.tsv), 1 complete |
| Adult H3K27me1 | g11:10 | 70228 | [Index](logs/me1_resume_status.tsv), SRR37101539 |
| Adult H3K4me3 | g11:11 | 21581 | [Index](logs/k4_resume_status.tsv), final archive, preprocessing passed |
| Adult H2AK119ub | g11:12 | 87678 | [Index](logs/ub_resume_status.tsv), SRR37101565 |

Frank g11:13, H3K27ac g11:9 and g11:377 and the unmasked index g11:491 all finished. Cell g11:509 confirmed the private update and g11:496 completed 19 chromosomes. [Analysis of mask sensitivity](logs/mask_compare.log) shows that the RING1B and ATAC DNA contrasts persist when using exposed sites only. The four histone jobs have had repeated status 143 interruptions including simultaneous losses, reported previously to Zara. The drivers resume only after hash checks. [Logs](logs/fragment_interruptions.md). The [three active delegates](memory/delegates.md) are /root/polycomb, /root/tet_reference and /root/external_rna. No active Claude consultation. The [latest independent review](reviews/dyads/assessment.md) prompted measurements of baseline effects. About 81 GiB free on /data2 at 20:55, maintain 40–50 free. Use df -h work inside this sandbox.

**Integrations working.** Slack and web search were restored at 18:52. Checked the account, channel and seven reply threads at 20:54. The new update at 20:56:30 is root eight. [Communication log](memory/communications.md). No blocking data requests and no further non-CG files requested. Optional experiment identity question pending. Continue with [the RING1B and DNMT3A comparisons](investigations/ring_dna/predictions.md), raw chromatin validation, long genes and independent controls.
