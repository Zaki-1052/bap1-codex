<!-- research/reviews/opus_audit/README.md -->
# Opus closing audit: settle open items, then audit code and past analyses

Zara's instruction of about 15:55 UTC, December 19, 2026 ([verbatim](../../memory/opus_instructions.md#2-wrap-up-and-audit-instruction-primary-claude-code-conversation-about-1555-utc-december-19-2026)): "settle all the open questions youre currently pursuing and the immediate important backlog", then audit existing code (the lab's and Opus's), examine past analyses for logic and mistakes, and correct anything that interferes with current results or interpretations. This audit is the last goal of the Opus continuation.

All checks here come after the outcomes they check were seen. They look for defects and measure sensitivity. They are not new prospective tests.

## Rules for every unit

- A finding counts only after the defect has been reproduced and its effect on a reported number quantified. Consequential findings are verified by a second agent and then by primary Opus.
- Opus code is fixed in place and rerun; old outputs are kept under `superseded/` where a number changes. Lab and Astra code is not edited: corrections are written here as tested replacement code or proposals.
- Delegates write only to their own folder under this directory (and scratch under `work/scratch/opus_audit/`), send no messages, kill only processes they started, use no `rm`, and put no investigator or institution names in web queries.

## Plan (16:15 UTC)

### Part 1. Settle open items that data on EC2 can close

| Item | Method | Status |
|---|---|---|
| H2AK119ubLateCtrl3 genotype | Genomic coverage over the floxed Bap1 exons 6–12 relative to flanking exons, in every CUT&RUN library; recombination-junction reads | planned |
| Segregating non-B6 blocks (red team) | Allele counts at known strain SNPs on full-depth BAMs | planned |
| Provenance of the 2023 IgG tracks; track version behind the 6 v 6 volcanoes | Disk search of logs, sample sheets and notebooks | planned |
| Per-nucleus totals; RING1B limiting pool vs weaker mutant IP | Not settleable from these data | closed: needs lab measurement |

### Part 2. Audit, ordered by whether a defect would change a claim now in the record

1. **Propagate the percentile-offset finding.** p99 identity and genotype offset for every mark with lab-normalized tracks (MeCP2-GST, H3K4me3, H3K27me1, H3K36me2/3, H2A.Z family, RING1B, CTCF, P12 sets). Inventory every consumer of those tracks in `research/` and `repos/`, classify each use as offset-invariant or offset-sensitive, and recompute the sensitive ones. Check whether section 75's MeCP2-GST "peak gains but lower gene-body averages" pattern is a scale effect.
2. **Blind re-derivation** of Opus numbers that have one implementation: H3K27ac and H3K27me3 offsets; H3K27me3 +1.14 vs +0.48; Hox scaled values; compartment-matched contrasts; the −0.004 background result.
3. **Logic check** of the H3K27me3 +1.14 vs +0.48 contrast: sites gaining H2AK119ub are also the most acetylated, so match on control H3K27ac level, control H3K27me3 density and width.
4. **Fresh fact-check** of [OPUS_REPORT.md](../../OPUS_REPORT.md) against results files.
5. **Line-by-line review of Opus code**, including delegated folders, and of the upstream inputs it reuses (fragment parquets, dedup and MAPQ rules, control peak sets, PC1 table, readable mask).
6. **Lab and Astra code not covered by Astra's closing audit** that feeds a current claim: build a coverage matrix from [reviews/final/README.md](../final/README.md), [memory/delegates.md](../../memory/delegates.md) and the CONTEXT.md script lists, then audit only the uncovered units.

## Register of findings

Filled in as units return. Each entry: unit, defect, evidence, effect on a reported number, verification, action.
