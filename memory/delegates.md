<!-- research/memory/delegates.md -->
# Focused delegated work

Primary thread `01a2892e-247f-7590-a929-97837dfa3737` started all three tasks. The agent listing returns canonical names, and the app server listed only the primary thread at first check. Individual delegate thread IDs were unavailable. All requests limited outputs to the named investigation and its matching working and scratch directories.

- [/root/rna](../investigations/rna/). Sol began with Tet transcripts and RNA identity. It then examined raw gene counts, discovered differences between young workbooks, and started public library reanalysis. Check its report before treating independently processed RNA as a new cohort.
- [/root/contacts](../investigations/contacts/). Astra is testing whether contacts improve prediction of transcription beyond local activity, genomic distance and neighborhood. Also checked the newer external Hi-C workflow. [Direction and normalization audit](../investigations/contacts/audit.md).
- [/root/noncg](../investigations/noncg/). Astra is separating technical and local non-CG effects. Includes the behavior of spike-in controls, gene CA, CY, early pilots and the possibility of vector reads in pUC19. [Gene results](../investigations/noncg/results/deep_gene.tsv.gz).

Only primary Astra integrates findings and maintains live state. These are concurrent scientific assignments, not separate primary sessions.

All three focused delegates resumed after restart. See their own checkpoints and reports. Contact analyst initially found little extra held-out RNA prediction from contact change but a much stronger separation of amount and composition of CG by H2AK119ub and PC1. The non-CG analyst reports paired EM/WGBS context tests and a GST sequence contrast, with pilot animals shared across chemistries. The RNA analyst is independently quantifying public age-matched libraries and has tested broad lineage markers. These results await final primary verification and integration.

14:15–14:20 UTC. Non-CG completed, [reviewed counts and models](../reviews/gst/README.md). Its [final checkpoint](../investigations/noncg/checkpoint.md) supersedes earlier open session IDs. RNA may use 8 cores to proceed in parallel across stages. Contact analyses continue.
- [/root/polycomb](../investigations/polycomb/) is an Astra delegate investigating why comparable H2AK119ub gains have different H3K27me3 outcomes. Includes lab data and GSE212441. Read-only sources, no shared changes. Five cores, 25 GiB RAM, 10 GiB retained. Separate thread ID not exposed. Primary to handle prospective 260812 context and PRC1 sources.

14:56 UTC. The contact delegate finished and all 617 public record hashes passed an independent check here. [Final handoff](../investigations/contacts/handoff.md) and [reproduction](../investigations/contacts/reproduce.sh). Its four scientific reports need inclusion in the main synthesis.
- [/root/architecture](../investigations/architecture/) is a new Astra delegate on the healthy developmental 3D reference of Tan et al., cell types and late maturation trajectories. Data supplied in work/downloads/nuclear. This includes a separate analysis of normal granule architectures versus the lab's genotype shifts. Only its own folder plus work/{scratch,retained}/architecture, no shared changes. Two cores, 12 GiB RAM, 5 GiB retained. No separate thread ID visible. I retain the Zhao et al. enhancer-dense study.

At 15:33 UTC, architecture has an early matched-pair result on the [normal age reference](../investigations/architecture/results/development_ratios.tsv). Among 213 pairs a PC1 developmental contrast is well preserved (mutant/control ratio 1.069) while 5hmCG and 5mCG contrasts shrink (0.715 and 0.637). This needs primary review and the delegate's planned alternative tests. The agent also identified an apparent row mismatch in Tan et al. Table S6, [log](../investigations/architecture/logs/audit_s6.log). This does not affect the first color-file analysis. Wait for verification before citing any assigned boundaries.

The Polycomb delegate is examining the pair of high Ring1B increases near Zic1/Zic4 and checking independent reference states. Do not duplicate that locus-specific investigation. The planned broader Minto target-gene comparison remains with primary.
