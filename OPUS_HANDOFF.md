# Opus 5.5 overnight handoff

**Status: IN PROGRESS. Current and last goal: settle open items, then audit code and past analyses (Zara, ~15:55 UTC).** Last update 2026-12-19 19:37 UTC. Primary Opus session `4632e8ff-15b6-45b6-9a22-f3e59eb1bde7`.

## Takeover reconciliation (09:54 UTC)

- Astra's last commit `d125803` at 08:45:26 UTC; investigation and audit marked complete; no Astra computation running.
- Astra's STATUS.md, CONTINUATION.md and memory/MEMORY.md untouched. One pointer line added at the top of research/README.md; one line in literature/README.md. Opus tests: `memory/hypotheses.md`, section "Opus 5.5 overnight continuation" (O1–O5, then audit entries).

## Zara's latest instruction (verbatim in `memory/opus_instructions.md`)

~15:55 UTC in the primary conversation: usage is not a constraint; **no attribution trailer on commits**; Slack questions need no answer (forwarded to Cole); "settle all the open questions youre currently pursuing and the immediate important backlog", then audit existing code (hers and Opus's), examine past analyses for logic and mistakes, and correct anything that interferes with current results or interpretations. Record the audit as the last goal. Final Slack DM goes out when the audit closes (told Zara; she may ask for a noon checkpoint).

## Current work

1. **Settle (data on EC2):** Ctrl3 genotype from genomic coverage over floxed Bap1 exons 6–12; non-B6 blocks from known strain SNPs; provenance of the 2023 IgG tracks and of the 6 v 6 volcano tracks (disk search). Closed as "needs lab": per-nucleus totals; RING1B limiting pool vs weak IP.
2. **Audit (last goal):** plan and register in `reviews/opus_audit/README.md`. Priority: (a) propagate the percentile offset to every rnorm-normalized mark and every consumer of those tracks; (b) blind re-derivation of single-implementation Opus numbers; (c) logic check of the H3K27me3 +1.14 vs +0.48 contrast (matching on acetylation, density, width); (d) fresh fact-check of OPUS_REPORT.md; (e) upstream inputs (bam_fragments.py, dedup/MAPQ, control peak sets, Astra parquets, PC1); (f) lab and Astra code not covered by Astra's closing audit that feeds a current claim.

## What changed since Astra's audit (details in OPUS_REPORT.md)

1. Lab percentile rule (identical p99 within each mark's plotted tracks) and depth scale disagree by genotype-dependent factors: ub −0.276, H3K27ac +0.155, H3K27me3 +0.236 (date-paired). Neither scale is per nucleus.
2. Larger share of ub at active elements (+0.33), graded by control H3K27ac (+0.08→+0.46 held-out); nucleosomal; about half present at P12; no evidence of precedence over ac loss.
3. Scale-free: H3K27me3 share rises more at active sites gaining ub (+1.14) than without (+0.48), 4/4 pairs. Domain share falls (−0.24) but per-nucleus loss not shown. ub domain specificity depends on comparator; background models reduce to the per-nucleus scale. Hox: ub and RING1B shares down, H3K27me3 unchanged, no Hox RNA.
4. Reproducible ub-specific megabase pattern; no independent regional link to RNA.
5. Absolute scale unknown; E. coli carry-over fails as calibration.

## Model provenance

Session log: 736 assistant turns on `claude-opus-5-5`; 16 turns between 14:52 and 15:23 UTC ran on `claude-opus-4-8` (waits, one Slack read, a link check, a figure view; no analysis or edits). Advisor: Fable 5.2 (eight consultations before the audit).

## Unresolved objections

- Per-nucleus totals (ub, H3K27me3) decide domain specificity; best experiment: MS or quantitative blots on the same nuclei. IgG gives background shape only.
- RING1B: limiting pool vs weaker mutant IP (needs lab).
- Megabase loss tail in poorly mappable DNA.
- Red team's unconfirmed segregating non-B6 blocks (being settled).

## Running jobs (16:22 UTC)

- Workflow `wf_1114ba55-18d` (task `wjt558w93`): audit wave 1, 14 units + verifiers → `reviews/opus_audit/<unit>/`.
- Workflow `wf_c13ee81b-e2b` (task `w8xdh8fls`): wave 2, RING1B propagation and genotype sweeps over all modalities.
- Workflow `wf_a5ae2057-db2` (task `w0m8b0u3t`): wave 3, new IgG controls, Parmar method behind Fig 1J/1M, normalization stretch goal (literature + nine retrospective methods benchmarked on ESC spike-in data).
- Agents paused during a usage limit ~17:00–19:20 UTC and resumed.
- Earlier: eleven delegated agents finished before the audit; a first wave-1 launch as plain agents was stopped at 16:09 (partials in `work/scratch/opus_audit_aborted_first_launch/`).

## PI answers (19:25 UTC, `memory/pi_notes.md`)

RING1B: use 260810 pairs only (conflicts with genomic check: 260810 mut idx2, idx4 not deleted; told Zara 19:35). Ctrl3 Cre+ Bap1-intact (accepted; S1 closed). Fig 1J/1M use Parmar 2025 method (checking). E. coli not a calibrator; nuclei lyse unevenly. IgG bigwigs in `repos/new/igv/`. Stretch goal: data-driven normalization.

## Audit results so far

- S1/S2 ([settle_ctrl3](reviews/opus_audit/settle_ctrl3/README.md)): Ctrl3 retention of floxed Bap1 core 0.51 (likely fl/+ with Cre). RING1B "mutants" 260810_index_2 and _4 show no Bap1 deletion; _6 and 260430_10 do. All RING1B genotype contrasts must be restated by pair.

## Slack

Destination verified 10:00 UTC. Sent 10:53 question `1797677606.794169`; 12:51 correction in that thread `1797684676.293359`. No replies at 15:55 (Zara forwarded them to Cole; no answer needed). Final DM, when the audit closes, must include: summary, evidence links, rerun guide, objections, active jobs, next test, claim for review, audit outcomes, disclosure of the literature agent's queries naming PI/institution and the two subagent `pkill` incidents, correction that an IgG control gives background shape not amount, the 2023 IgG provenance result, and the 4.8 turns.

## Last completed step / next action

Completed: instruction recorded, memory saved, plan drafted with Fable (16:05). Next: create audit register, commit, launch settle tasks and audit wave 1.
