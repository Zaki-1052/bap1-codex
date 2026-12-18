<!-- research/memory/MEMORY.md -->
# Research memory

- [Central hypotheses, tests and outcomes](hypotheses.md)
- [Verified and unresolved inputs](../manifests/inputs.tsv)
- [Operational status](../STATUS.md) and [continuation](../CONTINUATION.md)
- [Launch instructions and context](../setup/README.md)

The main comparison concerns the cerebellar granule lineage after Bap1 deletion. Keep forebrain physiology separate. Keep source-specific ages. Assay agreement at shared loci alone cannot establish causal order or animal-level covariance. Re-evaluate manuscript claims against the relevant executions and original data.
- [Delegates and investigation paths](delegates.md) and [communications](communications.md)
- [Individual evoC measurements and upstream control metrics](../manifests/evoc_samples.tsv), [chromatin tracks](../manifests/chromatin_tracks.tsv)
- [Corrected Hi-C panel and normalization audit](../investigations/contacts/audit.md). Use the age-specific DiffBind concentrations to orient Fold. Preserve PC1 orientation separately.
- [RNA candidate estimates](../investigations/rna/tables/workbook_candidates.tsv). Check source-specific age labels, workbook cohorts and filtered releases.
- [Initial scientific findings](../FINDINGS.md) and [contacts checkpoint](../investigations/contacts/checkpoint.md). See the latest sections of [continuation](../CONTINUATION.md) before resuming jobs. [RNA checkpoint](../investigations/rna/checkpoint.md) and [non-CG checkpoint](../investigations/noncg/checkpoint.md).
- Primary results and executable code live in investigations/{assay_qc,spatial}, code/core and results/core. See [retained files](../manifests/retained_files.tsv). The protected .git mount is the reason for the planned restart. No completed science was lost.
- Git restored on resume, see [communications](communications.md). The [new EM-seq controls](../investigations/assay_qc/em_mask_summary.tsv) passed the count checks. Adult CG counts expected under repos/new/quant/.
