# Opus 5.5 overnight handoff

**Status: IN PROGRESS.** Last update 2026-12-19 11:24 UTC. Primary Opus session `4632e8ff-15b6-45b6-9a22-f3e59eb1bde7`. Target handoff to Zara about 20:00 UTC (noon Pacific) Dec 19.

## Takeover reconciliation (09:54 UTC)

- Astra's last commit `d125803` at 08:45:26 UTC. STATUS/CONTINUATION/MEMORY mark the investigation and audit complete. No Astra computation running (on-disk evidence; process list is namespaced).
- Disk 212 GB free on /data2 at takeover. 32 vCPU, 123 GB RAM.
- Astra's three recovery files are left untouched. Opus tests are in `memory/hypotheses.md` under "Opus 5.5 overnight continuation" (O1–O3).

## Current question

**O1. Where does the H2AK119ub go after Bap1 loss?** Library composition across control-defined classes, paired by collection date. O2 (temporal order of ub gain vs ac loss) and O3 (compartment axis) are extensions. Fable (11:10): no new questions after O3; consolidate from ~13:00; freeze analyses ~17:00.

## What changed since Astra's audit (details in hypotheses.md O1–O3 and `investigations/ub_composition/README.md`)

1. **Lab normalization (strongest, verified twice).** The percentile script lowers every mutant ub library by log2 −0.276 (dates −0.299, −0.435, −0.172, −0.200), because gained peaks dominate the mutant 99th percentile. On that scale H3K27me3-only domains −0.435 and quiet chromatin −0.436 (Fig 1J-style "loss" equally in quiet DNA); active +0.06. Script differs from Methods. `lab_trace/`, `logs/verify_lab_scale.log`.
2. **Depth/share scale:** ub share rises at control active sites (+0.33) and their kilobase neighbourhoods; gain scales with control H3K27ac level (+0.06 → +0.44 by decile), is nucleosomal and peaks 1–2 kb from ATAC summits (accessibility artifact argued against). Reimplemented blind (≤0.003).
3. **Domains vs other chromatin is comparator-dependent:** pooled quiet −0.001; matched PC1×distance A −0.15 (4/4), B +0.21; equal control density −0.33 to −0.38; local ±250 kb surround +0.08 to +0.16; specific held-out loss beyond quiet noise ~1% of domain fragments; Hox clusters lose on every date.
4. **Quiet chromatin has a reproducible, ub-specific megabase pattern** (1 Mb maps r 0.91–0.96 between dates): losses at Olfr/Vmn/Mup/Skint clusters, gains in gene-poor long-neuronal-gene regions; falls with distance from active elements and toward B. GC/readability explain 13%.
5. **ESC positive control:** share method detects Conway Bap1-KO domain depletion (−0.44) that the fly spike-in confirms; shares cannot test a pervasive rise (earlier "ESC prediction failed" withdrawn).
6. **RING1B and P12 H3K27me3** lose share at targets relative to matched quiet (RING1B −0.42; me3 −0.54): ESC-like dilution or weaker mutant IP, unresolved.
7. **O2:** at ~3,650 canonical elements P12 already shows 46% of adult ub gain and 33% of ac loss; no precedence.

## Unresolved objections

- Absolute scale unknown (E. coli expansion pending; expect replicate spread too large). Predictions recorded 11:08.
- RING1B/H3K27me3 target loss vs genotype difference in IP enrichment; read `other_assays/` SNR table.
- Megabase quiet pattern vs a ub-specific enrichment (signal-to-background) difference.
- Fig 1J/1M/1N 6v6 notebooks not on EC2; lab-scale numbers are reimplementations. Ask Zara.
- My Slack note (10:53) said domains and quiet fall equally; correct in the thread at handoff (comparator dependence).

## Running jobs (subagents write only to their folder)

- `spike/` expansion: 12 adult ub + 8 H3K27me1 libraries, E. coli counts (resumed ~10:55).
- `other_assays/` RING1B, P12 ub/me3 and adult H3K27me3 shares (still aligning adult me3 at 11:05).
- Done: `esc_control/`, `verify/`, `sensitivity/`, `lab_trace/`, `specific/`.

## Slack

Destination verified 10:00 UTC (Astra test thread `1797595986.735489`; Opus test thread `1797673741.719239`). Sent 10:53 UTC question `1797677606.794169` (E. coli spike-in, enzyme lot, nuclei counts, IgG, blot quantification). No reply at 11:24.

## Last completed step / next action

Completed: primary verification of the normalization trace (11:20). Next: read `other_assays` and `spike` reports when they arrive; update manifests (`retained_files.tsv`, `inputs.tsv`); build main figure; write the Opus report and an assessment of Astra's headline claims; final Fable review; Slack handoff with correction.
