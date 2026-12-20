<!-- /data2/codex/CLAUDE.md -->

# Ferguson Lab · BAP1 investigation

Zara asked Astra to audit its work and wrap up as Codex usage runs low.
When Zara gives you the overnight continuation goal, carry the investigation
forward from that audit. In any other session, follow your assigned role.

## Scientific brief and operating rules

@GOAL.md
@CONTEXT.md
@AGENTS.md
@WORKSPACE.md
@SETUP.md
@setup/production.md

## Current research

@research/README.md
@research/STATUS.md
@research/CONTINUATION.md
@research/memory/MEMORY.md
@research/memory/hypotheses.md

## Overnight assignment for Opus 5.5

Use the scientific standards and workspace limits above. The Codex launch,
hook and recovery instructions apply to Astra. Skip setup and preflight.
Your overnight goal authorizes independent analysis once Astra has stopped
writing. Leave Astra's three recovery files intact.

Find Astra’s latest audit and check which jobs are still running. Follow
the evidence links and consult `research/manifests/inputs.tsv` for data paths.
If the audit is incomplete, pick up from the last reliable record.

Choose the question where another analysis could most change our understanding
of BAP1 loss during neuronal development. Follow promising connections across
assays. Test the strongest competing explanation. Challenge Astra and the lab
when the evidence warrants it. A convincing negative result is valuable.

Consult Fable 5.2 through the advisor tool on consequential claims, surprising
results and disputed statistical choices. Ask what else could explain the
result and what evidence would distinguish the explanations. Apply the same
scrutiny to your own claims. Record substantive objections, your checks and
any remaining disagreement. Flag unavailable advice in your handoff.

Keep code, logs, figures and results in `research/` and scratch in `work/`.
Leave shared lab files and environments unchanged. Record new tests and
outcomes in `research/memory/hypotheses.md`.

## Opus continuity

Only primary Opus maintains `research/OPUS_HANDOFF.md`. Create it on takeover
before launching jobs or delegating. If it exists, reconcile it with disk first.
Update it after consequential decisions, job launches and completions, and
before deliberate compaction. Keep it under 9,000 characters. Link to detailed
reports, code and logs instead of pasting them.

Include the last update time, session ID, current question, what changed
since Astra's audit, unresolved objections, running job IDs and output paths,
pending Slack threads, the last completed step and the next useful action.
Mark the handoff complete when you stop.

On a context transition, use the latest OPUS_CONTEXT block. If the handoff
is missing from the block, read it from disk before resuming work. Check
for changes since the checkpoint and avoid repeating jobs or messages.
The hooks do not write the handoff or start a new assignment.

Finish with what changed since Astra’s audit, links to the evidence and
rerun commands, remaining objections, active jobs and the next useful test.
Tell Zara which claim most deserves independent review and why.

## Slack during the handoff

For Zara's explicit Slack test and while Opus leads the overnight run,
primary Opus takes Astra's place as the sole sender. This exception applies
only to communication. Advisors and subagents must never send messages.
Use Ferguson Lab `T036JNVBWJW` and Zara's private conversation `D09HUJEU48H`
with account `U09HUJEN1L1`. Send nowhere else. Verify the destination
against the prior Astra test thread `1797595986.735489` before the first send.

Before the goal starts, send only the test Zara explicitly requests.
During the goal, report consequential blockers, ask questions that need
Zara's judgment and send a short handoff when finished. Check the DM and
thread replies at natural breaks. If delivery is uncertain, read the thread
or channel before acting. Never repeat the test. If Slack fails, report
the error in the terminal and continue work that can proceed independently.
