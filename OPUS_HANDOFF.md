# Opus 5.5 overnight handoff

**Status: IN PROGRESS (consolidated; holding for replies until final handoff ~19:00–20:00 UTC).** Last update 2026-12-19 13:02 UTC. Primary Opus session `4632e8ff-15b6-45b6-9a22-f3e59eb1bde7`.

## Takeover reconciliation (09:54 UTC)

- Astra's last commit `d125803` at 08:45:26 UTC; investigation and audit marked complete; no Astra computation running.
- Astra's STATUS.md, CONTINUATION.md and memory/MEMORY.md untouched. One pointer line added at the top of research/README.md. Opus tests: `memory/hypotheses.md`, section "Opus 5.5 overnight continuation" (O1–O3).

## Current question and state

**O1. Where does the H2AK119ub go after Bap1 loss?** with O2 (temporal order) and O3 (compartment axis). Fable (12:50): no new questions; hold final handoff until ~19:00; answer Slack replies if they arrive.

Entry points: `OPUS_REPORT.md`, `investigations/ub_composition/README.md`, `.../REPRODUCE.md`, figure `.../figures/ub_composition_main.pdf`, advice log `reviews/opus_fable/README.md`.

## What changed since Astra's audit (details in OPUS_REPORT.md)

1. Lab percentile rule (identical p99 within each mark's plotted tracks) offsets mutants: ub −0.276, H3K27ac +0.155, H3K27me3 +0.236 (date-paired). The lab's ChromHMM-state and DiffBind heatmap matrices (Fig 1I/1L type) were computed from these tracks; volcano inputs unknown.
2. Depth scale: ub share rises at active elements (+0.33), scaling with control H3K27ac (+0.08→+0.46, held-out); nucleosomal; half present at P12; no evidence of precedence over ac loss.
3. Adult H3K27me3 lost from Polycomb domains under both nulls and independent region sets (−0.32/−0.34; mutant-defined −0.17); gains at ub-up and active sites; lab scale hides it (−0.04). ub domain specificity unresolved (−0.001 to −0.57 by null). Hox: ub and RING1B down, H3K27me3 kept, no Hox RNA change.
4. Reproducible ub-specific megabase pattern in quiet chromatin; no independent regional link to RNA (−0.05, SE 0.05, genes without own peak).
5. Absolute scale unknown; E. coli carry-over fails (ub +0.23, me1 −0.29/−0.30).

## Advice availability

Fable 5.2 answered all six primary consultations (log: `reviews/opus_fable/README.md`). The ESC-control subagent reported its own advisor call rate-limited; other delegated agents' advisor use is in their READMEs.

## Unresolved objections

- Signal vs background in quiet-chromatin reads (decides ub domain specificity); needs IgG/spike-in.
- RING1B: limiting pool vs weaker mutant IP.
- Megabase loss tail in poorly mappable megabases.
- Fig 1G/1J/1M volcano inputs unknown (asked Zara 12:51).
- Red team's unconfirmed segregating non-B6 blocks; Ctrl3 carries Cre reads (asked Zara 12:51).

## Running jobs

None. All nine delegated agents finished (verify, sensitivity, esc_control, lab_trace, specific, other_assays, spike, reviews/opus_redteam, reviews/opus_factcheck).

## Slack

Destination verified 10:00 UTC (threads `1797595986.735489`, `1797673741.719239`). Sent 10:53 question `1797677606.794169`. Sent 12:51 correction in that thread `1797684676.293359` (domain specificity unresolved; normalization offsets; asked for Fig 1 tracks/notebook and Ctrl3 genotype). No replies at 12:56. Final handoff as a new DM message ~19:00–20:00 UTC.

## Last completed step / next action

Completed: Fable final-review fixes (H3K27me3 wording, selection check, heatmap provenance), report/README/register updated (12:56). Next: commit; check Slack at intervals; fill Fable log row 5; at ~19:00 final Fable check, mark this file COMPLETE, send handoff DM.
