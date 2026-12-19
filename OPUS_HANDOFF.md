# Opus 5.5 overnight handoff

**Status: IN PROGRESS.** Last update 2026-12-19 09:58 UTC. Primary Opus session `4632e8ff-15b6-45b6-9a22-f3e59eb1bde7`. Target handoff to Zara about 20:00 UTC (noon Pacific) Dec 19.

## Takeover reconciliation (09:54 UTC)

- Astra's last commit `d125803` at 08:45:26 UTC. STATUS/CONTINUATION/MEMORY mark the investigation and audit complete. Last Astra log write 08:45:26. No newer research files. Process list is namespaced, so jobs outside this sandbox are invisible; on-disk evidence shows no running Astra computation.
- Disk: 212 GB free on /data2 (reserve 40–50 GB). 32 vCPU, 123 GB RAM.
- Astra's three recovery files (STATUS.md, CONTINUATION.md, memory/MEMORY.md) are left untouched. New tests go in `memory/hypotheses.md` under an Opus section.

## Current question (chosen 10:00 UTC, Fable advised)

**O1. Where does the H2AK119ub go?** Is the lab's "bidirectional redistribution at constant total" specific, or is heterochromatic loss indistinguishable from dilution by gains (or a pervasive ESC-like rise)? Predictions recorded in `memory/hypotheses.md` (O1) before outcomes. Leg 1: within-library composition of the 12 adult ub fragment files (`work/retained/fragments/SRR3710156[3-9]`, `…7[0,2-5]`) across control-defined classes (H3K27me3 domains, active H3K27ac, quiet bins), paired by collection date. Leg 2 (gated): non-mouse carry-over DNA as calibration; mask genotype-linked vector DNA first; use other antibodies from same preps as recovery controls; Conway ESC BAP1-KO as positive control if available. Fable plan: step-2 numbers and pilot gate by ~14:00 UTC, freeze analyses ~17:00, hand off 20:00. Call Fable with step-2 numbers before interpreting.

Astra's proposed strand question (`memory/handoffs/next_session.md`) deferred.

## Changes since Astra's audit

- 10:08 UTC. O1 leg 1 first numbers (`investigations/ub_composition/`, `logs/summary_v1.log`, `results/date_effects.tsv`). Adult ub, 4 same-date pairs, log2 mut/ctrl share: control H3K27me3-only domains −0.165, quiet −0.164 (difference −0.001; dates +0.036, −0.042, +0.013, −0.010). Active +0.33, flanks ≤5 kb +0.16, other ub peaks +0.20. DiffBind up-peak share 8.4–9.4% → 13.5–15.7%. DiffBind down peaks −0.51 (selected on decrease). Not yet interpreted; Fable consulted next.

- 10:16–11:06 UTC. Cross-tab: DiffBind-down peaks are 31% of domain ub fragments; rest of domains ≈ intergenic quiet. ESC positive control works (share method sees −0.44 domain depletion in Bap1-KO ESC; cerebellum pooled −0.001 [−0.053,+0.052]). Blind reimplementation matches ≤0.003. Sensitivity: robust to filters/full mm10; domain−quiet depends on distance to H3K27ac (−0.23 near, +0.24 far); quiet ub falls monotonically with distance from active elements; silent gene bodies lose most. O2: P12 already shows 46% of adult ub gain and 33% of ac loss at canonical elements, no precedence. Gain scales with control H3K27ac level and is nucleosomal (peaks 1–2 kb from ATAC summits), arguing against an accessibility artifact. O3: matched within PC1 quintile × distance, domain−quiet: ub A −0.15 (4/4), B +0.21 (0/4); RING1B A −0.60, B −0.18; P12 H3K27me3 −0.54; H3K27me1 −0.05. Spike pilot: E. coli abundant and uniform, but per-mark ratios vary 5-fold; expansion running.

## Unresolved objections

None recorded yet.

## Running jobs

Launched ~10:13 UTC as background Claude subagents (Workflow tool denied in this session; Agent used instead). Each writes only to its folder under `investigations/ub_composition/` and returns a report. Check folder README.md before relaunching.
- `specific/` held-out sizing of specific domain losses vs count-matched quiet null; Hox; DiffBind-down held-out.
- `lab_trace/` lab rnorm factors, location of 99th-pct peaks, DiffBind normalization, Fig 1J/1M/1N effect sizes.
- `esc_control/` Conway ESC BAP1-KO uncalibrated vs fly-calibrated class shares (positive control).
- `sensitivity/` dedup, MAPQ, fragment length, flank radius, full-mm10 remap, expression-split quiet, distance profile.
- `other_assays/` RING1B (3+1 pairs), P12 ub (4v4), adult H3K27me3 class shares from BAMs.
- `verify/` independent interval-based reimplementation, blind to my code.
- `spike/` non-mouse carry-over pilot (2024-01-03 ub/ac/me3 pairs), refs in `work/scratch/opus/spike/`. Gate 14:00 UTC.

## Slack

Destination verified 10:00 UTC (Astra test thread `1797595986.735489` reply from U09HUJEN1L1; Opus test thread `1797673741.719239` reply "It worked!"). Sent 10:53 UTC question `1797677606.794169` (E. coli spike-in, enzyme lot, nuclei counts, IgG, blot quantification). Awaiting reply; check thread and DM at breaks.

## Last completed step / next action

Completed: takeover reconciliation. Next: read Astra's findings and the main datasets, choose a question, consult Fable.
