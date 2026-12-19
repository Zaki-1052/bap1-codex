# Opus 5.5 overnight handoff

**Status: IN PROGRESS. Current and last goal: settle open items, then audit code and past analyses (Zara, ~15:55 UTC); normalization stretch goal added after the PI's answers (19:25).** Last update 2026-12-19 20:35 UTC. Primary Opus session `4632e8ff-15b6-45b6-9a22-f3e59eb1bde7`.

## Takeover reconciliation (09:54 UTC)

- Astra's last commit `d125803`; investigation and audit complete; nothing running. Astra's STATUS.md, CONTINUATION.md and memory/MEMORY.md untouched. Opus tests: `memory/hypotheses.md`, sections "Opus 5.5 overnight continuation" (O1–O5) and "Opus closing audit".

## Zara's instructions (verbatim in `memory/opus_instructions.md`; PI answers in `memory/pi_notes.md`)

- ~15:55: usage not a constraint; **no attribution trailer on commits**; settle open questions, then audit code (lab's and Opus's) and past analyses, correct anything that interferes with current results. Final Slack DM when the audit closes.
- ~19:25: Cole's answers (RING1B: use the 260810 pairs only; Ctrl3 is Cre+, Bap1-intact; Fig 1J/1M use the Parmar 2025 method; E. coli not a calibrator; nuclei lyse unevenly; spike-in planned against remaining DNA). Stretch goal adopted: a better data-driven CUT&RUN normalization.

## Audit register: `reviews/opus_audit/README.md` (rows with verification status)

Key outcomes so far (all verified unless marked):
- **Opus corrections:** finding 3 H3K27me3 excess confounded by acetylation (raw 0.66 → about 0.4 after balance; acetylation loss predicts H3K27me3 gain about equally); RING1B Hox/domain losses not supported beyond a signal-fraction difference (scaled Hox −0.34 inside the control–control null ±0.37); robust RING1B result is the gain at H2AK119ub-gained sites (+0.40). Gene-body numbers −0.23/70% (not −0.20/68%). Minor code fixes (half-pair converter, float32, H3K27me3 date labels, held-out controls) being applied by workflow `wf_2b342101-788`.
- **Withdrawn Opus claims:** Ctrl3 "heterozygous" (19:30); RING1B "two mutants not deleted" (19:58; unflagged PCR duplicates; told Zara).
- **Lab:** percentile offsets for nearly every mark (H2A.Zub −0.29, GST −0.21, H3K36me3 −0.19…); Fig 1L H2AK119ub loss in the bivalent state holds only on the percentile scale (depth +0.02); MeCP2-GST gene-body drop mostly scale plus pooling; Methylation Results 4–5 wording/magnitude corrections (selection on significance; "sex difference" is chrX; Down peaks enriched not specific at Polycomb); ChIPseeker panels (S6D, 1D, 3C); ATAC_mut1 a diluted mutant; early H2A.Zac mut3 / H2A.Zub mut2 antibody profiles swapped; RING1B DiffBind balance scale-dependent; S2-type heatmaps use the 260430 pair only.
- **Astra:** headline results reproduce (trans contacts, timing, seven unreviewed studies); interpretation notes only (timing interaction = uniform compression; developmental Hi-C magnitude confounded).

## Running jobs (20:35 UTC)

- `wf_c13ee81b-e2b` (task `w8xdh8fls`): genotype_sweep_dna_hic_rna + verifiers of ring1b_propagation and genotype_sweep_chromatin.
- `wf_a5ae2057-db2` (task `w0m8b0u3t`): parmar_method, norm_compare (+ verifiers of igg_new, parmar, norm_compare).
- `wf_599abe58-000` (task `wbgqkez13`): wave 4 remaining units (diffbind_runs, gst_young, gst_runs, crossmark_diffbind, atac_counts, align_filters, hic_outside_note) + verifiers.
- `wf_2b342101-788` (task `whbwjg0lt`): fix_rerun (apply Opus code fixes, regenerate lab-BAM parquets, rerun O2/O3/other_assays/figures) + verifier.
- Wave 1 (`wf_1114ba55-18d`) finished except snp_blocks. Monitor via `work/scratch/.../scratchpad/watch_journals.py`.

## Operational notes

- `/data/fastq` (lab) emptied at 20:01:35 UTC; not writable by this sandbox; cause outside this session; tell Zara in the final DM.
- Model provenance: 16 turns 14:52–15:23 UTC on `claude-opus-4-8` (waits, Slack read, link check; no analysis). Agents' advisor calls often rate-limited.

## Unresolved objections

- Per-nucleus totals (ub, H3K27me3); background-bin normalization (x ≈ +0.21 to +0.25) and E. coli (+0.23) both point opposite to the lab scale; ESC benchmark pending in norm_compare.
- RING1B genotypes of 260810 index 2/4 undeterminable; Cre vs Bap1 effects inseparable.
- Megabase loss tail in poorly mappable DNA; non-B6 blocks (snp_blocks running).

## Next action

As units finish: record in register; when fix_rerun and wave 3/4 finish, revise OPUS_REPORT.md (finding 3, RING1B, gene-body numbers, panels B/D, P12 H3K27me3 wording, process counts, offsets table, audit section, normalization recommendation), get a fresh fact-check, Fable check, commit (no trailer), mark COMPLETE, send the final Slack DM.
