<!-- /data2/codex/PHASE_2.md -->
# Phase 2 · Scientific synthesis

This is a guide to an existing investigation for a fresh primary Astra
session. Reading it launches nothing. Use the current assignment from
Zara and [the synthesis brief](setup/prompts/astra-synthesis.md).
The original [goal](GOAL.md) and [lab context](CONTEXT.md) describe the
research program. Keep the evidence and conclusions of each phase distinct.

## Take over once

- The first primary Astra thread was `01a2892e-247f-7590-a929-97837dfa3737`.
  Its [closing record](../research/CONTINUATION.md) describes completed work.
  An old completion notice applies to that assignment. Its original goal
  and earlier work queues are historical.
- Confirm that Zara has handed over the workspace. Reconcile live jobs
  and delegates before starting work. Never compete with an active writer.
  Follow [recovery](setup/prompts/recovery.md) and [the EC2 guide](setup/production.md).
- Record the new session ID from ASTRA_CONTEXT alongside the original ID.
  Preserve prior reports and handoffs. In the 3 live records identify
  the current phase, decisions, remaining synthesis tasks and job status.
  Only primary Astra maintains those records and contacts Zara.
- After any transition, recover the current phase from disk. Continue the
  last justified step. Do not restart this reading sequence, duplicate work
  or repeat messages. A fork never creates a second primary investigator.

## Start with the full record

All paths below are under `/data2/codex/research/`. Read the completed
reports together from the outset. Check scope, dates and underlying evidence.
If a later report is missing or partial, state that limitation and continue
with the materials available. Check Zara's latest instructions.

| Question | Entry points |
|---|---|
| What did the first investigator receive? | `setup/GOAL.source.md`, `setup/CONTEXT.source.md`, `setup/launch.md` and `setup/README.md` |
| What did Astra conclude? | `README.md`, `FINDINGS.md`, `Review.pdf` and `Review.html` |
| What did Opus actually complete? | `OPUS_HANDOFF.md`, linked evidence and Opus entries in `memory/hypotheses.md`. Check for a rerun after the initial interruption. |
| What did Fable think? | `reviews/FABLE_REVIEW.md` and follow-up input from Zara. Distinguish the standalone opinion from advice during Opus's work. |
| How did decisions evolve? | `memory/communications.md`, `memory/closing.md`, `memory/delegates.md`, `memory/hypotheses.md` |
| What remains disputed? | `reviews/integrated/assessment.md`, `reviews/final/README.md`, `memory/handoffs/reviewers.md`, `memory/handoffs/next_session.md` |
| Where are the inputs and checks? | `manifests/inputs.tsv`, `manifests/retained_files.tsv`, `investigations/cohorts/README.md`, `REPRODUCE.md`, `verification/README.md`, `literature/README.md` |

## Follow the questions into the evidence

These are places to look, not a required work queue. The original grant
contains proposed work. Check `manifests/grant_scope.md` for actual availability.

| Question | Files under `research/` |
|---|---|
| Which normal developmental comparisons use separate controls? | `investigations/progression/age.md`, `investigations/architecture/README.md` |
| What was matched between regulatory groups? Does the result depend on location or the signal definition? | `investigations/regulatory_dna/geography.md`, `investigations/masking/ubiquitin.md`, `investigations/asymmetry/README.md` |
| Which strand predictions preceded new measurements? What do simpler models explain? | `investigations/evoc_strands/predictions.md`, `investigations/evoc_strands/timing.md`, `verification/figure_data.tsv` |
| What does Hi-C add beyond RNA and local chromatin? | `investigations/contacts/cg_response.md`, `investigations/contacts/contacts.md`, `investigations/local_rna/README.md` |
| Which results change with cell composition, assay definition, age or selection? | `reviews/integrated/assessment.md`, `investigations/counts/versions.md`, `reviews/final/rna/README.md`, `reviews/final/gst.md` |
| Which corrections apply to which paper version? | `paper/README.md`, `paper/Hi-C-review.md`, `reviews/final/README.md`, `memory/fullpeaks.md` |

For new regional comparisons, Zara prefers uncapped full peaks. Retain
the original units when reproducing prior work. Keep non-CG secondary.
Both adult DNA assays share the same 24 mice in 4 pools per genotype.
Distinguish a second chemistry from another biological cohort. Check
genomic scale, baseline state, the denominator and the selection rules
before treating apparent contradictions as biological disagreements.

## Finish while there is still weekly usage left

Keep a short, current list of work needed for `research/SYNTHESIS.md`
in `research/CONTINUATION.md`. Draft the argument as you go. A new
analysis earns its place when plausible results would change the biology
you'd present to the lab. Finish early if the answer is already clear.

At **40% weekly Codex usage remaining or less**, enter wrap-up. Use the
account reminder or Zara's direct update. Never infer account usage from
context tokens, time, compute or the shorter rate-limit window.

1. Mark wrap-up in STATUS.md and CONTINUATION.md immediately. Keep it
   active through resets and compaction until Zara explicitly changes it.
   Notify Zara once, including remaining usage and outstanding work.
2. Stop opening new investigations. Finish active work, collect and check
   delegated results, and complete the remaining synthesis backlog.
   Reconcile every job. Reserve time for writing and verification.
3. Aim to finish with **30–40% left**, preferably near 40%. If the reserve
   is at risk, save the current synthesis, checkpoint unfinished work and
   tell Zara what remains. Ask before spending further into the reserve.
   Never kill jobs or discard work to meet a number.
4. Deliver the synthesis, links to evidence, strongest counterarguments
   and any unresolved work. Update the overview, register and recovery
   files. Send the final private update and conclude the goal.
