# Opus 5.5 overnight handoff

**Status: IN PROGRESS (consolidating).** Last update 2026-12-19 12:26 UTC. Primary Opus session `4632e8ff-15b6-45b6-9a22-f3e59eb1bde7`. Target handoff to Zara about 20:00 UTC (noon Pacific) Dec 19.

## Takeover reconciliation (09:54 UTC)

- Astra's last commit `d125803` at 08:45:26 UTC; investigation and audit marked complete; no Astra computation running.
- Astra's STATUS.md, CONTINUATION.md and memory/MEMORY.md untouched. One pointer line added at the top of research/README.md (12:24). Opus tests: `memory/hypotheses.md`, section "Opus 5.5 overnight continuation" (O1–O3).

## Current question and state

**O1. Where does the H2AK119ub go after Bap1 loss?** with O2 (temporal order) and O3 (compartment axis). Fable (12:10): after the four blocking fixes, run no further analyses. All four are done (12:23). Now consolidating.

Entry points: `OPUS_REPORT.md` (main report), `investigations/ub_composition/README.md`, `.../REPRODUCE.md`, main figure `.../figures/ub_composition_main.pdf`.

## What changed since Astra's audit (details in OPUS_REPORT.md)

1. The lab's percentile rule (identical p99 within each mark's plotted tracks) offsets mutant libraries: ub −0.276, H3K27ac +0.155, H3K27me3 +0.236 (date-paired); ATAC not percentile-normalized. Verified three times for ub.
2. Depth scale: ub share rises at active elements (+0.33) scaling with control H3K27ac (held-out); nucleosomal; half present at P12; no precedence over ac loss (O2).
3. Reproducible ub-specific megabase pattern in quiet chromatin (r 0.91–0.96; intergenic-only 0.92–0.96); exploratory map–RNA slope −0.15 (intergenic map).
4. Domain-specific ub loss unresolved: −0.001 (dilution null) to −0.57 (signal-fraction null); Hox lose (no Hox RNA). RING1B enrichment-ordered; Hox/down lose, ub-up gain +0.40.
5. Absolute scale unknown; E. coli carry-over fails as calibration (ub +0.23, H3K27me1 −0.29/−0.30).

## Unresolved objections

- Signal vs background in quiet-chromatin reads decides domain specificity; needs IgG/spike-in.
- RING1B and P12 H3K27me3 target loss vs weaker mutant IP.
- Megabase loss tail sits in poorly mappable megabases; one same-date H3K27ac pair shares it.
- Fig 1J/1M/1N 6v6 notebooks not on EC2; lab-scale numbers are reimplementations.
- Red team's unconfirmed segregating non-B6 blocks (chr8 30–43 Mb in most controls); Ctrl3 carries Cre reads.

## Running jobs

- `investigations/ub_composition/other_assays/` agent still finishing adult H3K27me3 (realigned from public FASTQs). Cutoff 13:30 UTC: if README still has ADULT_ME3 placeholders, record "not completed". Check all 8 H3K27me3 inputs complete.
- All other agents done: esc_control, verify, sensitivity, lab_trace, specific, spike (expansion), reviews/opus_redteam.

## Slack

Destination verified 10:00 UTC (threads `1797595986.735489`, `1797673741.719239`). Sent 10:53 UTC question `1797677606.794169` (E. coli spike-in, nuclei counts, IgG, blot). No reply at 12:23. Final handoff message must: correct the 10:53 statement (domains vs quiet is comparator/null dependent), ask for Ctrl3 genotype and the 6v6 Figure 1 notebook.

## Last completed step / next action

Completed: revised OPUS_REPORT.md, README pointer, REPRODUCE.md, table-driven figure (12:25). Next: integrate other_assays adult H3K27me3 (or mark not completed at 13:30); final Fable review; mark handoff complete; send Slack handoff in the 10:53 thread or as a new DM message.
