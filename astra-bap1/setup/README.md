<!-- setup/README.md -->

# Launch and supervise Astra on EC2

For a lab discussion on the Mac, use [the local vault](#local-discussion-vault),
[how Zara set up the investigation](../PROCESS.md)
and the [local discussion prompt](prompts/local-discussion.md). The
[current handoff](verification/preflight.md#resume-here) distinguishes the
synced evidence from later work on EC2.

For the next run, use [a fresh Phase 2 thread](#start-astra-phase-2).
[SETUP.md sections 21–23](../SETUP.md#21-prepare-the-production-research-session)
describe the original first launch.
Use [section 25](../SETUP.md#25-recovering-an-interrupted-investigation)
to recover an existing run. See [production.md](production.md) for the
EC2 environment and [preflight.md](verification/preflight.md) for evidence.

## Local discussion vault

Run this on the Mac from the original preparation project. It requires Python 3.8+
and copies the planning folder, including the source archive, beside the
existing research directory. It never reads or writes the research tree.

```bash
python3 /Users/zakiralibhai/early-modality/astra-bap1/setup/prepare_vault.py --vault /Users/zakiralibhai/codex-research
```

Open `~/codex-research/` as the working folder in Codex, Claude Code or
Obsidian. Start with `START.md`. The root AGENTS.md and CLAUDE.md direct
both agents to the same discussion prompt. The EC2 copies are archived
as AGENTS.source.md and CLAUDE.source.md. Local links in the copied
PROCESS.md, PHASE_2.md and setup README reflect the new locations.
The copier skips virtual environments from preflight, Git metadata,
Obsidian settings, caches and incidental Mac files. It adds missing
files on rerun and preserves existing files, including personal notes.
Refresh changed reference files deliberately. Keep the original
early-modality project as the source for EC2 transfers.

Future research downloads go only to `~/codex-research/research/`.
Personal explanations stay in `discussion/`. These are assistant
instructions, not a filesystem sandbox.

## Scope

This folder is a local staging copy. Keep the laptop's existing instructions
in effect. The parent [AGENTS.md](../AGENTS.source.md) describes the future AWS
scientist. Run authorized local tests yourself. Zara runs EC2 and HPC
commands. Only ask her to test something when her involvement is necessary
and a failure would change a consequential decision. Group independent
steps, accept her report of success and ask for specific error details
only when needed.

> A test earns its place in the preflight if its failure would materially change how we launch or supervise the investigation.

Skip the live `/clear` exercise. The hook retains support for that event.

Transfer the original five documents, PHASE_2.md, setup/ and sources/ to /data2/codex/.
Keep this staging copy out of the early-modality input transfer. It contains
an AWS AGENTS.md that could otherwise appear deep inside the input tree.

## Research documents

| Document | Purpose |
|---|---|
| [GOAL.md](../GOAL.md) | Scientific objective and standards of evidence |
| [AGENTS.md](../AGENTS.source.md) | AWS instructions, including precedence, optimism and proactive context management |
| [CONTEXT.md](../CONTEXT.md) | Scientific background and guide to existing work, including ABC and visualization sections |
| [WORKSPACE.md](../WORKSPACE.md) | Filesystem permissions, research record, Git, reproducibility and recovery |
| [SETUP.md](../SETUP.md) | Preparation, verification, launch and supervision |
| [PHASE_2.md](../PHASE_2.md) | Prior work, reviews, synthesis priorities and weekly reserve |

The run begins when Zara submits the research goal.
The first substantial review is Monday night, December 21, Pacific time.
Zara will consider an extension based on the science and remaining usage.
Zara monitors account usage. The Phase 2 tool hook reads the weekly
account window during activity. No independent AWS monitor is required.

## Continue with Opus

Once Astra has stopped writing, start [Opus](opus.bash) in the persistent
EC2 terminal with `bash /data2/codex/setup/opus.bash`. Submit the overnight
`/goal` in that session. [CLAUDE.md](../CLAUDE.source.md) imports the research
brief and live records. Opus writes its own `research/OPUS_HANDOFF.md`.
The [Opus hooks](hooks/README.md#opus-recovery) load that file and record
context transitions under `work/context-events/opus/`. Read the handoff
before returning control to Astra.

The launcher runs Claude Code inside `codex sandbox` with the dedicated
home's `astra-research` profile. [claude.bash](claude.bash) supplies the
subscription token. Claude stores its session under `work/claude`.
The launcher selects `dontAsk` and loads only the [Slack MCP configuration](configuration/opus.mcp.json)
through `--strict-mcp-config` and `--mcp-config`. It preapproves channel,
thread and profile reads, search and message sending. The DM restriction
is an instruction in CLAUDE.md. The tool permission covers all destinations.

In this session, open `/mcp`, select Slack and authenticate to Ferguson Lab.
On SSH, open the OAuth link locally. If the browser cannot reach the callback,
paste the full redirect URL into Claude Code's callback prompt. Use
`/advisor claude-fable-5-2` to select Fable 5.2. Run a Slack test only
when Zara authorizes one. A test does not start the research goal.

## Fable review and Astra synthesis

After Opus finishes its handoff, start [Fable](fable.bash) on EC2.
The launcher requests a 1M auto-compaction window and `max` effort for
both new and continued sessions. A new session opens with the
[review prompt](prompts/fable-review.md).
Fable saves the full review to `research/reviews/FABLE_REVIEW.md` and
summarizes it in chat. Ask follow-up questions in the same terminal.
Ask explicitly to incorporate any changes into the saved review.

```bash
bash /data2/codex/setup/fable.bash
```

The launcher uses [claude.bash](claude.bash) for authentication and
`work/claude-fable/` for session history. It loads the status line,
excludes the root Opus and Astra instructions, and omits Opus's hooks
and Slack. Fable can inspect files and search the web. The Claude Code
edit rule preapproves only the review file inside Astra's sandbox.

To return to the latest Fable conversation without submitting the prompt again,
run the following on EC2.

```bash
bash /data2/codex/setup/fable.bash --continue
```

### Closing review after Phase 2

After Astra finishes and closes its assignments, run the
[final review prompt](prompts/fable-final.md) in a fresh interactive session.

```bash
bash /data2/codex/setup/fable.bash --final
```

This uses `work/claude-fable-final/` and preapproves edits only to
`research/reviews/FABLE_FINAL.md`. It leaves the first review and its
conversation intact. Use `bash /data2/codex/setup/fable.bash --final --continue`
for follow-ups. The original `--continue` opens the first review history.

## Start Astra Phase 2

Use a **new conversation** in the existing production home. Leave the
completed thread available for reference. Check that no other investigator
is writing, and check the saved reviews before treating them as complete.
The [synthesis assignment](prompts/astra-synthesis.md) uses all available
evidence from the outset. Preserve GOAL.md and the first launch snapshot.

Sync from the Mac. This list excludes live research, repos and work.

```bash
cd /Users/zakiralibhai/early-modality/astra-bap1 &&
/opt/homebrew/bin/rsync -rvicR AGENTS.md PHASE_2.md WORKSPACE.md SETUP.md \
  setup/README.md setup/production.md setup/prompts/{astra-synthesis,recovery}.md \
  setup/hooks/{README.md,load_research_context.py,weekly_usage.py} \
  setup/configuration/astra.candidate.toml \
  setup/verification/{production_home,check_context,check_setup,check_permissions}.py \
  ec2:/data2/codex/
```

In a persistent EC2 terminal, prepare the existing home and open a fresh
thread. The installer checks the real recovery payload and reads weekly
usage once before changing configuration. It backs up the existing config
and adds only the weekly hook. A second invocation checks an existing hook.
If the account check fails, keep the error and resolve it before launch.

```bash
cd /data2/codex &&
export CODEX_HOME=/home/ubuntu/astra-codex &&
work/environments/astra/bin/python -E -s -B setup/verification/production_home.py phase-two &&
codex remote-control start &&
codex --cd /data2/codex
```

Open `/hooks`. Trust the new PostToolUse command ending in
`setup/hooks/weekly_usage.py` and check that SessionStart is enabled.
If Codex skipped SessionStart, trust it and open a fresh session before
submitting the goal. Use the **weekly** value in `/status` to check the
reading. A value at or below 40% means the investigator should already
be wrapping up. Wait for the planned usage reset before starting in that case.

Submit once in the fresh session. The first supported local tool call
should supply the weekly reading. [Reminder behavior and logs](hooks/README.md#weekly-account-reminder).

```text
/goal Begin Phase 2 in this fresh thread. Read PHASE_2.md and follow setup/prompts/astra-synthesis.md. Use all available evidence including Opus and Fable from the outset. Produce research/SYNTHESIS.md. At 40% weekly Codex usage remaining, wrap up active work and the synthesis backlog. Aim to leave 30–40% and finish earlier if further work would not change the interpretation.
```

## Setup materials

The [installer](verification/production_home.py) combines the
[production settings](configuration/astra.candidate.toml) and
[shared rules](configuration/astra.permissions.toml) in
`/home/ubuntu/astra-codex/config.toml`. Use that CODEX_HOME for the
server, login, CLI and recovery. Ordinary Codex and the named preflight
profile stay under `/home/ubuntu/.codex`. Confirm remote access to the
same session before submitting the goal.

See [automatic context](hooks/README.md) for the hook contract and
[mariner environment preparation](environments/README.md) for the SDSC
capture and both EC2 installation paths. The earlier
[context discussion](../sources/preparation/context-management-discussion.md)
provides background. Use the staged profiles for the actual settings.

| Prompt | When to use it |
|---|---|
| [Claude and Slack](prompts/claude-slack.md) | [Focused EC2 test](verification/README.md#focused-claude-and-slack-test) after token setup and per-tool approval. Requires one new authorized send. |
| [Integration preflight](prompts/integration.md) | Run under astra-preflight after the [EC2 update](verification/README.md#integration-preflight). Keeps messaging read-only. |
| [Final integration](prompts/final-integration.md) | [Resolver update and fresh session](verification/README.md#final-integration). One private Slack test requires Zara's explicit authorization in the launch prompt. |
| [Instruction test](prompts/instruction-test.md) | First prompt in an isolated preflight, before opening AGENTS.md manually |
| [Subagent test](prompts/subagent-test.md) | After the ABC material arrives |
| [Claude test](prompts/claude-test.md) | Focused file review after the restricted consultation in SETUP.md section 14 |
| [Slack test message](prompts/slack-test-message.md) | Only after confirming the private recipient and test authorization |
| [Continuity test](prompts/continuity-test.md) | Isolated context transition and independent recovery |
| [Launch](prompts/launch.md) | Production session after Zara reviews preflight |
| [Progress review](prompts/progress-review.md) | Read-only independent review during the run |
| [Recovery](prompts/recovery.md) | A fresh session after checking for the original investigator and running jobs |

## Source collection

See [the source inventory](../sources/INDEX.md). The local archive is
astra-sources.zip. Zara synced the extracted collection to repos/astra-sources/.
Keep local preflight-test/ reports outside the launch transfer.
