<!-- setup/hooks/README.md -->
# Primary investigator context

## Opus recovery

[opus.bash](../opus.bash) registers [load_opus_context.py](load_opus_context.py)
for Claude Code. It imports the document reader from the sibling Astra hook.
The project CLAUDE.md supplies the scientific documents. Only primary Opus
writes `research/OPUS_HANDOFF.md`. A new session can start without this file.

- `SessionStart` supplies the current handoff on startup, resume, compact,
  clear and fork. A missing record after a transition or an invalid record
  produces an explicit warning for Zara and Opus. The hook cannot enforce
  a stop. It sends no partial handoff.
- `PreCompact` records the current file digest and asks the summary to
  preserve recent changes, jobs, pending replies and scientific objections.
  It runs for automatic and manual compaction. Errors go to stderr with
  exit code 1 so compaction can proceed. Neither hook edits the handoff.

Keep the handoff under 9,000 characters to leave room for labels within
[Claude Code's output limit](https://code.claude.com/docs/en/hooks#json-output).
Move detailed evidence into linked reports. The hooks skip events with
`agent_id`. Each primary invocation writes a separate audit under
`work/context-events/opus/`. Check the UTC time, session ID, event,
source, output size and handoff SHA-256 when investigating a transition.
An audit records preparation. It cannot prove model receipt.

## Astra recovery

Codex discovers AGENTS.md from /data2/codex. The dedicated profiles
allow 131072 bytes of instruction files. Check the last sentence of
AGENTS.md independently. Hashing it cannot verify the model received it.

The synchronous [SessionStart command](load_research_context.py) reads
GOAL.md, CONTEXT.md and WORKSPACE.md for startup, resume, compact, clear
and fork. Research mode also supplies the [phase guide](../../PHASE_2.md).
Both modes supply STATUS.md, CONTINUATION.md and memory/MEMORY.md.
The test profile reads these from work/preflight/continuity. The research
profile reads them from research. A new startup can begin without any
of these three records. Create all three before a transition, including
the first deliberate test. A partly populated set stops initialization.
A fresh startup with no records cannot distinguish first use from lost
records. The Phase 2 installer requires all 3 before starting the fresh thread.

Only the primary session receives the full hook payload. Delegate focused
context to subagents. Keep evidence and attachments out of the hook.
Statements inside the documents have their original evidentiary status.
The hook never interprets Markdown as commands.

In preflight, Zara can authorize tests using tools, services, network
access, Claude Code and subagents. The hook prohibits scientific analysis,
research launch and changes to shared lab data. Only primary Astra may
message people when Zara explicitly authorizes both the test and destination.

## Limits and errors

Both profiles disable the default hook preview with
`additionalContextLimit = 0`. The hook caps the combined UTF-8 text
at 393216 bytes including its labels. This leaves room for current
records beyond the 4 production references. Keep the memory index
concise and link to detailed history. Oversized, missing, empty, invalid,
or symlinked documents cause a JSON stop request. No partial document
is returned. The root must match the launch directory.

Every invocation attempts to create a JSON file under work/context-events
with the session ID, UTC time, source, mode, sizes and SHA-256 digests.
A prepared event establishes that the command assembled the payload.
Match the session ID and event to the TUI response. Preflight inserts
three random markers around the supplied references. The middle marker
follows CONTEXT.md. Check the passages inside the blocks too.
Copy the relevant logs to research/logs/ for handoff.

Review the exact command in `/hooks` in each Codex home. Production
uses /home/ubuntu/astra-codex/config.toml and `--mode research`. Codex can
skip untrusted hooks. Missing executables, a timeout or a disabled hook
can prevent the command from returning its stop request. Require live
delivery evidence before starting research. Never rely on these hooks
to enforce file permissions.

[Codex hooks](https://learn.chatgpt.com/docs/hooks) describes sources,
trust and model-visible context. The [0.178.0 schema](https://github.com/openai/codex/blob/rust-v0.178.0/codex-rs/core/config.schema.json#L2785-L2790)
defines the context limit. See the [EC2 checks](../verification/README.md).

## Weekly account reminder

The [production configuration](../configuration/astra.candidate.toml)
registers [weekly_usage.py](weekly_usage.py) on PostToolUse. Approve the
command in `/hooks` in the dedicated Codex home. The existing SessionStart
command stays in place. The preflight home has no account hook.

The hook uses the [Codex app server](https://developers.openai.com/codex/app-server/)
over standard input and output. It initializes a short-lived client, reads
`account/rateLimits/read` and closes the connection. It never starts a
model turn. It selects the Codex bucket and the 10,080-minute window
in either position. Remaining percent is 100 minus `usedPercent`.
It rejects ambiguous, invalid or expired readings.

Each session shares a locked journal at
`work/context-events/weekly/<session-id>.jsonl`. The hook reuses readings
for up to 5 minutes or until the reported reset, whichever comes first.
Overlapping calls leave the read to the lock holder. The journal stores
the observation time, remaining percent or error, reset when available,
stage and notified turns. It excludes tool inputs and results.

- The first reading establishes the current weekly balance.
- At 40% remaining or less, finish work in flight and the synthesis backlog.
  At 30% or less, prioritize checkpointing and contact Zara before using more.
- A failed read reports unknown usage and asks primary Astra to alert Zara.
  The next eligible call can check again. An untrusted or failed hook may
  produce no notice at all. Confirm the first reading during orientation.

Codex adds the reminder as [PostToolUse context](https://developers.openai.com/codex/hooks#posttooluse).
This is advisory. No clock wakes the session. Long reasoning intervals,
hosted search, concurrent agents, other account activity and reporting
delays can all move the balance between checks. Only primary Astra messages
Zara. If a delegate receives the reminder, it reports to primary Astra.
The primary saves wrap-up in the recovery records to carry it across turns.

To inspect the weekly reading without installing hooks or starting research,
run this on EC2 in the dedicated account.

```bash
/usr/bin/python3 -I -B /data2/codex/setup/hooks/weekly_usage.py --check
```
