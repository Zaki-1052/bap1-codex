<!-- research/reviews/opus_audit/align_filters/verify/README.md -->
# Verification of unit `align_filters` (lab alignment filters)

Adversarial verifier of the `align_filters` audit, delegate of primary Opus. Started 21:48 UTC on December 19, 2026.
I wrote only in this folder and in `work/scratch/opus_audit/align_filters_verify/`. I sent no messages and edited no shared file.
DRAFT: results still running; see sections marked PENDING.

## Approach

I did not rerun the auditor's emulation scripts. Each check uses a different route:
- **Real DiffBind harness.** [db_harness.R](code/db_harness.R) runs DiffBind 3.16.0 in the lab env, exactly as `DPA/diffbind.R` does: `dba(sheet)` → `dba.count` → `dba.contrast(DBA_CONDITION, minMembers=2)` → `dba.analyze` → `dba.report(th=1)`. It changes one setting at a time: `summits`, `mapQCth`, or a directory of replacement BAMs. Gate: the unchanged settings must reproduce the archived run exactly before I trust any variant.
- **Lab-side records.** DiffBind source, lab MACS2 logs, BAM headers and `idxstats`.
- **Own re-implementations.** Parity of recovered raw counts, a count-mode probe, an in/out-of-peak duplicate test, the chr8 block recount and pair-aware deduplicated BAMs from `samtools markdup`.
