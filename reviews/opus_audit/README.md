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
| H2AK119ubLateCtrl3 genotype | Genomic coverage over the floxed Bap1 exons 6–12 relative to flanking exons, in every CUT&RUN library | **done 16:18** ([settle_ctrl3](settle_ctrl3/README.md)): Ctrl3 retention 0.51 (0.28–0.85), probably heterozygous with Cre. **Unexpected:** RING1B "mutants" 260810_index_2 and _index_4 show no deletion (within-pair odds ratios 1.31 and 0.85; deleted pairs 0.23 and 0.29). Propagation in wave 2 |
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

## Execution

- **Wave 1** (workflow `wf_1114ba55-18d`, launched 16:11 UTC): 14 auditor units, each followed by an adversarial verifier. Output folders: `offset_marks/`, `offset_consumers/`, `gst_scale/`, `rederive_offsets_background/`, `rederive_me3_compartment/`, `me3_matching/`, `factcheck/`, `code_main/`, `code_delegates_1/`, `code_delegates_2/`, `upstream/`, `coverage_matrix/`, `provenance/`, `snp_blocks/`. A first launch as separate background agents (16:07) was stopped within two minutes when the Workflow tool became available; its partial files are in `work/scratch/opus_audit_aborted_first_launch/`.
- **Wave 2** (workflow `wf_c13ee81b-e2b`, launched 16:20 UTC): `ring1b_propagation/`, `genotype_sweep_chromatin/`, `genotype_sweep_dna_hic_rna/`, each with a verifier. Prompted by the RING1B result in [settle_ctrl3](settle_ctrl3/README.md).
- **Wave 3** (workflow `wf_a5ae2057-db2`, launched 19:35 UTC), after the [PI's answers](../../memory/pi_notes.md): `igg_new/` (O5 redone with the IgG negative controls Cole supplied), `parmar_method/` (does the Parmar et al. 2025 method behind Figure 1J/1M inherit the percentile offset?), and the **normalization stretch goal**: `norm_literature/` (sourced review of normalization when global amounts may change, with retrospective and prospective designs) and `norm_compare/` (nine retrospective normalizations on the adult data, benchmarked against the fly-calibrated ESC Bap1-KO data). Each has a verifier.
- **Wave 4** (planned): audits of the uncovered lab and Astra units listed by `coverage_matrix/`.

## Register of findings

| # | Unit | Finding | Effect | Verification | Action |
|---|---|---|---|---|---|
| S1 | settle_ctrl3 | H2AK119ubLateCtrl3 retention 0.51 (0.28–0.85), mutant-level Cre marker | **Closed 19:30.** Cole: Cre-positive, Bap1-intact control. One low value among ~30 controls does not overrule the record; "heterozygous" withdrawn | Primary Opus; PI record | Treat as Cre+ intact control |
| S2 | settle_ctrl3 | RING1B Ring1Bmut1 (260810_index_2) and Ring1Bmut2 (260810_index_4) show no Bap1 deletion; Ring1Bmut3 and the 260430 mutant do | Every RING1B genotype contrast averages two non-deleted "mutants"; explains why two libraries carried the difference. **Conflicts with Cole's note** (use the three 260810 pairs, ignore 260430) | Primary Opus; within-pair odds ratios; wave 2 verifier pending | Reported to Zara 19:3x UTC; restate RING1B results by pair; trace lab and Astra uses (wave 2) |

Filled in as units return. Each entry: unit, defect, evidence, effect on a reported number, verification, action.
