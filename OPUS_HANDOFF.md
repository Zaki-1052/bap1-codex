# Opus 5.5 overnight handoff

**Status: IN PROGRESS (analysis stopped 14:32 per Fable; final handoff DM ~19:00–20:00 UTC).** Last update 2026-12-19 14:33 UTC. Primary Opus session `4632e8ff-15b6-45b6-9a22-f3e59eb1bde7`.

## Takeover reconciliation (09:54 UTC)

- Astra's last commit `d125803` at 08:45:26 UTC; investigation and audit marked complete; no Astra computation running.
- Astra's STATUS.md, CONTINUATION.md and memory/MEMORY.md untouched. One pointer line added at the top of research/README.md; one line in literature/README.md. Opus tests: `memory/hypotheses.md`, section "Opus 5.5 overnight continuation" (O1–O4).

## Current question and state

**O1. Where does the H2AK119ub go after Bap1 loss?** with O2 (temporal order), O3 (compartment axis), O4 (background bound) and O5 (IgG background shape). Analysis stopped; no new questions (Fable). Entry points: `OPUS_REPORT.md`, `investigations/ub_composition/README.md`, `.../REPRODUCE.md`, figures `.../figures/ub_composition_main.pdf` and `polycomb_classes.pdf`, advice log `reviews/opus_fable/README.md`.

## What changed since Astra's audit (details in OPUS_REPORT.md)

1. Lab percentile rule (identical p99 within each mark's plotted tracks) and depth scale disagree by genotype-dependent factors: ub −0.276, H3K27ac +0.155, H3K27me3 +0.236 (date-paired). Lab heatmap matrices (Fig 1I/1L type) use these tracks; Methods say volcanoes used the same normalization. Neither scale is per nucleus.
2. Larger share of ub at active elements (+0.33), graded by control H3K27ac (+0.08→+0.46 held-out); nucleosomal; half present at P12; no evidence of precedence over ac loss.
3. Scale-free: H3K27me3 share rises more at active sites gaining ub (+1.14) than without (+0.48), 4/4 pairs, incl. 2 cross-animal pairs. Domain share falls (−0.24) but per-nucleus loss not shown (ESC calibrated counterexample). ub domain specificity depends on comparator (−0.38 to +0.21); background models reduce to the per-nucleus scale (O4, O5; IgG background near territory-shaped). Hox: ub and RING1B shares down, H3K27me3 unchanged, no Hox RNA.
4. Reproducible ub-specific megabase pattern; no independent regional link to RNA.
5. Absolute scale unknown; E. coli carry-over fails as calibration.
6. Novelty: F1 principle known (Lovén, Egan, Reske); F2 graded form not found; F3 redistribution known in ESC (Conway); Hox uncoupling not found.

## Advice availability

Fable 5.2 answered all eight primary consultations. The ESC-control subagent reported its own advisor call rate-limited.

## Unresolved objections

- Per-nucleus totals (ub, H3K27me3) decide domain specificity once comparators are fixed; IgG gives background shape only. Two 2023 IgG tracks of unconfirmed provenance (maybe CDH1 project); ask Zara.
- Per-nucleus totals for ub and H3K27me3; best first experiment: MS or quantitative blots on the same nuclei.
- RING1B: limiting pool vs weaker mutant IP.
- Megabase loss tail in poorly mappable DNA.
- Which track version fed the 6v6 volcanoes; Ctrl3 genotype (both asked 12:51).
- Red team's unconfirmed segregating non-B6 blocks.

## Running jobs

None. Eleven delegated agents finished: verify, sensitivity, esc_control, lab_trace, specific, other_assays, spike, opus_redteam, opus_factcheck, opus_freshread, literature.

## Slack

Destination verified 10:00 UTC (threads `1797595986.735489`, `1797673741.719239`). Sent 10:53 question `1797677606.794169`; 12:51 correction in that thread `1797684676.293359` (delivered, verified). No replies at 13:53. Final DM must include: summary, evidence links, rerun guide, objections, no active jobs, next test, claim for review, disclosure of the literature agent's queries naming PI/institution and the two subagent `pkill` incidents, a correction that an IgG control gives background shape but not amount (12:51 note said it would settle it), and a question on the provenance of the 2023 IgG ctrl/mut tracks.

## Last completed step / next action

Completed: Fable consultations 7–8 fixes, O4 bound, O5 IgG shape, background checks, report/README/register/figure updated (14:32). Next: check Slack at intervals; ~19:00 final Fable check; mark COMPLETE; send handoff DM.
