### Research consultation

A research consultation may include access to designated research
files, code, documentation, numerical results, and other evidence.

Claude may inspect the scientific material and perform focused work
when authorized.

Establish the actual tool, directory, and permission behavior of the
installed Claude Code version.

Verify that historical CLAUDE.md instructions do not unintentionally
redirect the consultation.

Test a limited assignment before relying on this capability during
the investigation.

A suitable example is:

> Act as a read-only adviser to primary Astra. Return your review here.
> Do not send messages, modify files or begin an investigation. Report
> any conflicting instructions and identify your role in the reply.
>
> Examine the supplied description of the Activity-by-Contact analysis
> and its measurement definitions. Identify which observations could
> provide independent support for an enhancer-gene relationship and
> which quantities share information through the model.
>
> Explain any limitations that would affect the interpretation of an
> apparent agreement between ABC scores and their component measurements.
>
> Identify your sources and distinguish direct evidence from your
> interpretation.

Preserve the actual consultation prompt, returned assessment, model
identification, and relevant source references.

Verify that the consultation operates within the same research
authorization boundaries.

### Availability failures

If Claude becomes unavailable, rate-limited, or unable to access
required authorized materials, Astra should notify Zara promptly.

Record the actual error and any known recovery time.

Continue other productive research when possible.

## 15. Web access and research integrations

Astra should have access to current scientific literature, software
documentation, methodological references, and public data resources.

Verify live web search using an appropriate scientific or software
documentation question.

Confirm that Astra can open primary sources and identify the evidence
supporting an answer.

Verify ordinary network access separately for package installation
and approved downloads.

### Available applications and MCP servers

Inspect the integrations available within the AWS session.

The interactive CLI may provide:

    /apps
    /mcp

Use the installed interface to establish actual availability.

The most relevant integrations include:

- Slack.
- Granola.
- Scientific literature and reference tools.
- Software documentation tools.
- Other laboratory research sources authorized by Zara.

Access to an application in Zara's desktop session does not establish
access from the AWS session.

Verify authentication and functional access individually.

Avoid enabling unrelated integrations that consume substantial
context or provide unnecessary access.

## 16. Slack communication

The intended communication destination is Zara's private conversation
in the Ferguson Lab Slack workspace.

The conversation used during preparation had the identifier:

    D09HUJEU48H

The verified Ferguson Lab team is `T036JNVBWJW`. Zara's authenticated
account is `U09HUJEN1L1` (`zalibhai`). Use the identifiers for comparison.
The prior test thread is `1797497802.011119`. Its reply came from that account.

Both Astra profiles set `approval_mode = "approve"` for the single app tool
`slack.slack_send_message` on connector `asdk_app_69a1d78e929881919bba0dbda1f6436d`.
The setting covers all destinations available to the tool. AGENTS.md
limits primary Astra to the private conversation above. The global
approval policy stays at `never`.

Confirm the workspace, authenticated identity, and destination before
sending a message.

The original desktop tests established that both ordinary messages
and thread replies could be retrieved.

An explicit mention did not reliably produce a phone notification
during that test.

EC2 sent [the focused message](https://ferguson-lab-hq.slack.com/archives/D09HUJEU48H/p1797595986735489)
and verified Zara's distinct thread reply. No further test send is authorized.

### Two-way communication test for a new installation

With Zara present, authorize one clearly identified private test
message from the AWS preflight session. This is a separate exercise
after the read-only integration check.

A suggested message is:

> Astra AWS communication test. Please reply in this thread with a
> short message so I can verify two-way communication from the
> research instance.

Have Zara reply from her phone.

Confirm that Astra can retrieve:

- The original message.
- The thread reply.
- The identity of the person who authored the reply.
- An ordinary reply outside the thread.

Verify whether subsequent messages require interactive approval.

Check the behavior from the actual unattended configuration.

Do not assume that successful delivery guarantees a phone notification.

### Research communication

During active research, Astra should send approximately one meaningful
update per day.

Astra may communicate more frequently when scientific findings,
questions, operational problems, or resource requirements deserve
attention.

It may ask Zara for experimental information, scientific judgment,
additional time, or assistance.

Zara may forward scientific questions to Cole.

Astra should check the private conversation and relevant thread replies
during the investigation.

Only Zara directs the research through this communication arrangement.

If Slack becomes unavailable, preserve the issue in STATUS.md and
communicate through the primary conversation when possible.

Zara has declined a separate independent monitoring service.

Zara checks account usage on her phone. In Phase 2, the [weekly reminder](setup/hooks/README.md#weekly-account-reminder)
asks Astra to wrap up at 40% remaining and finish with 30–40% left.
It never interrupts a job. Astra manages its context window and reports actual service failures
when it can. A stopped session may have no opportunity to send an alert.
If the session goes quiet, inspect the terminal and the latest event
under work/context-events/ as well as the research records.

## 17. Context-management preflight

Long-term scientific continuity is a principal requirement of this
investigation.

Test context-management functionality before committing the full
research project to extended autonomous operation.

Use a separate preflight session and isolated research materials.

Keep the production research instructions and initial scientific
records intact.

### Test 1. Effective configuration

Establish:

- Active model.
- Effective context capacity.
- Active configuration profile.
- Loaded research instructions.
- Available context-management tools.
- Availability of native history and notes.
- Actual automatic compaction behavior.

Check that configuration fields are recognized.

A configuration field can exist without its associated capability
being available to the current model and authenticated session.

### Test 2. Native context tools

Ask the preflight agent to identify whether it can invoke:

    get_context_remaining
    new_context

If get_context_remaining is available, invoke it and record the
returned information.

Establish whether the result describes remaining capacity before the
configured transition threshold or another measure of context usage.

Inspect the available history and notes tools.

If functional, verify that Astra can create, retrieve, search, and
update a test note.

Verify retrieval of an earlier conversation item through the available
history tools.

Record actual errors and service limitations.

### Test 3. Deliberate context transition

Use a small research exercise that contains several different kinds
of scientific information.

The exercise should include:

- An established experimental observation.
- A proposed mechanism.
- An unresolved objection.
- An explicit instruction from Zara.
- A completed task.
- A pending task.
- A reference to an existing source document.

Choose a representative example from the supplied research materials.

Ask Astra to preserve its understanding inside the preflight research
record.

Ask it to initiate a fresh context through new_context when available.

After the transition, establish whether it can:

- Recover the original objective.
- Identify the previous observation.
- Preserve the uncertainty of the proposed mechanism.
- Recall the unresolved objection.
- Recover Zara's instruction.
- Distinguish completed and pending work.
- Locate the original source.
- Continue the appropriate next task.

Examine native history retrieval and filesystem recovery separately.

### Test 4. Automatic context transition

Prepare a separate test configuration with a reduced, supported
compaction threshold where feasible.

Use the same model, authentication method, and relevant context
features as the intended research session.

Verify:

- Whether the early reminder occurs.
- What information reaches the model.
- Whether it can update its continuation record.
- Whether the final continuity instruction occurs.
- Whether the configured additional budget is available.
- Whether a fresh window opens automatically.
- Whether the agent continues the original assignment.
- Whether the scientific distinctions survive.

Inspect actual behavior before choosing final production thresholds.

Avoid consuming the complete production context window merely to
exercise this test.

### Test 5. Independent continuity review

Ask a fresh subagent to reconstruct the preflight investigation using
its durable records.

Initially withhold the primary agent's own explanation of the active
state.

Compare the reviewer's reconstruction with the original exercise.

Identify material omissions and misleading statements.

Use the results to improve the continuation instructions.

### Test 6. Cold restart

End the isolated preflight session after establishing a complete
continuation record.

Start a fresh session and give it access to the durable research
materials.

Ask it to recover the investigation without relying on the previous
conversation.

Verify that it can locate the relevant evidence and continue the
correct task.

This test is particularly important if native history and notes
depend on an external service.

### Test 7. Computational continuity

Use a small, isolated computational assignment with an identifiable
execution log.

Verify that a continuing session can establish whether the assignment
is still running, completed, or failed.

Confirm that it avoids duplicating an existing computation.

Verify that the relevant outputs remain accessible after a context
transition.

### Test outcomes

Record each tested capability, observed behavior, practical limitation,
and selected configuration.

If native history and notes are unavailable, investigate the cause.

If a native context-management configuration produces unreliable
recovery, compare it with ordinary automatic compaction combined with
the durable filesystem record.

Select the arrangement that best preserves accurate, unattended
scientific continuity.

Do not accept a context transition that silently loses the active
research objective.

## 18. Automatic research context

The [SessionStart hook](setup/hooks/README.md) supplies GOAL.md,
CONTEXT.md and WORKSPACE.md on each primary startup, resume, fork,
clear and compact event. AGENTS.md uses normal instruction discovery.
Production also receives PHASE_2.md on every such event.
The primary investigator also receives the current three recovery
records once they exist. Initialize all three before a transition.
Keep these files concise enough for the hook's 393216-byte cap.

The preflight profile uses work/preflight/continuity and test markers.
The production home uses research. Confirm live event delivery with
[the remote session check](#21-prepare-the-production-research-session). Review any
missing, skipped, oversized or failed payload before proceeding.
The investigator can develop proposed changes under research.
Zara reviews and installs changes to the protected hook and profiles.

## 19. Astra's authority over research infrastructure

Zara authorizes Astra to improve its dedicated research infrastructure
throughout the investigation.

Astra may develop, test and apply changes within repos/, work/ and
research/. Only Zara installs changes to protected files, including
the root documents, setup hooks and Codex profiles. Astra may prepare
proposals in research/ for her review.

Examples of changes within the writable directories include

- Project-specific research configurations.
- Research memory organization.
- Context-management reminders and guidance.
- Continuation procedures.
- Research-specific skills.
- Subagent configurations and assignments.
- Operational logging.
- Research diagnostics.
- Dedicated software environments.
- Reproducibility and verification tooling.

Astra may investigate the installed implementation, documentation,
configuration schema, release history, and relevant software tests
when determining available behavior.

Preserve a recoverable baseline of the initial research configuration.

Document consequential infrastructure changes and their observed
effects.

Test substantial changes in isolation when an error could disrupt
the active investigation.

Distinguish settings that take effect immediately from changes that
require another session or application restart.

Use only dedicated research configuration locations and authorized
interfaces.

The authority to improve research infrastructure does not authorize
Astra to:

- Expand its own filesystem or network permissions.
- Disable security or authorization safeguards.
- Grant itself access to additional private information.
- Modify unrelated user or laboratory configuration.
- Change authentication credentials.
- Acquire paid services or infrastructure.
- Install system-wide software without authorization.
- Replace the human-defined scientific objective.
- Alter the authority of its governing instructions.
- Publish or externally distribute research.

Preserve the original research instructions and subsequent directions
from Zara.

When an improvement requires additional permission, a change to
protected configuration, or a restart that could interrupt the active
investigation, preserve the research state and coordinate with Zara.

The purpose of this authority is to improve the quality, reliability,
and continuity of the scientific investigation.

## 20. Record the preflight

Maintain a concise record of the preparation and verification work.

A possible organization is:

    research/
    └── setup/
        ├── README.md
        ├── preflight.md
        ├── configuration/
        ├── tests/
        ├── logs/
        └── limitations.md

Include:

- Codex and Claude Code versions.
- Effective model selection.
- Active context configuration.
- Verified context behavior.
- Available subagents.
- Research environment information.
- Effective filesystem boundaries.
- Verified external integrations.
- Git functionality.
- Known operational limitations.
- Recovery instructions.

Exclude credentials and unrelated personal information.

Keep test files distinguishable from scientific results.

The preflight should establish which capabilities Astra can rely on
when Zara leaves the session unattended.

## 21. Prepare the production research session

For the completed first investigation, skip the initial installation and
launch prompt below. Start a [new synthesis thread](setup/README.md#start-astra-phase-2)
in the same home. Preserve the completed thread and the existing records.

Zara runs these commands once for the initial launch. For an existing
investigation, [return to the session](#23-disconnecting-and-returning)
or use [recovery](#25-recovering-an-interrupted-investigation).

### Mac

Sync only the five root documents and the two support directories.
This leaves repos/, work/, research/ and the local test reports alone.

```bash
(
  cd /Users/zakiralibhai/early-modality/astra-bap1 &&
  /opt/homebrew/bin/rsync -rvic --exclude='.DS_Store' --exclude='__pycache__/' \
    AGENTS.md GOAL.md CONTEXT.md WORKSPACE.md PHASE_2.md SETUP.md setup sources ec2:/data2/codex/
)
```

### EC2

Use one dedicated terminal inside tmux or GNU Screen. To start Screen:

```bash
screen -S astra
```

In that terminal, install once and log into the same ChatGPT workspace.
The export lasts for this shell. Use a separate shell for ordinary Codex.

```bash
cd /data2/codex &&
export CODEX_HOME=/home/ubuntu/astra-codex &&
work/environments/astra/bin/python -I -m pip install --no-user tomli-w &&
work/environments/astra/bin/python -E -s -B setup/verification/production_home.py install &&
codex login --device-auth &&
codex remote-control start &&
codex --cd /data2/codex
```

The [device sign-in](https://learn.chatgpt.com/docs/auth) creates a
separate login. The [Remote Control command](https://learn.chatgpt.com/docs/developer-commands?surface=cli)
starts the server for this home. Avoid a global shell startup export.

### Inside Codex, before the goal

1. Check `/hooks` for the trusted SessionStart command ending in
   `--mode research`. If you grant trust now, exit before a prompt.
   Reopen in the same shell with `codex --cd /data2/codex`.
2. Expect GPT-6.3 Astra, /data2/codex, AGENTS.md and
   `Profile astra-research (never)` in `/status`. Note the session ID.
3. Open `/rc`. Use **Add device** if pairing is needed for this server.
   If the menu reports that it requires the local background server,
   stop here. Keep the goal unset.
4. Send this one prompt from the EC2 terminal to identify the thread.

```text
Before launch only. Leave the goal unset. Report ASTRA_REMOTE_READY, the current ASTRA_CONTEXT mode, source, session_id and four reference filenames. Confirm AGENTS.md is present. Discover the Slack read, thread and send tools and Granola search. Verify Slack identity and read only the existing thread 1797595986.735489 in D09HUJEU48H in team T036JNVBWJW. Report whether U09HUJEN1L1 replied, without message text. No sends, file changes, research or delegation. Stop.
```

5. Confirm `research startup`, the same session ID and references, and
   connector availability. If a connector is missing, inspect `/apps`
   and `/plugins` in this home. The test requires no new Slack message.
6. On the paired device, open the existing Codex conversation containing
   ASTRA_REMOTE_READY. Send this there.

```text
Reply only with ASTRA_REMOTE_LINKED and the session_id from ASTRA_CONTEXT. No tools or research.
```

Confirm that this message and reply appear in the EC2 conversation
with the /status ID. A matching machine name alone is insufficient.
Only then proceed to section 22 in this same session. If the session
ends before any recovery files exist, use a fresh startup instead of resume.

## 22. Production launch prompt

Submit this line once in the Codex TUI. It invokes the full
[launch prompt](setup/prompts/launch.md) and sets the scientific objective.

```text
/goal Read and follow setup/prompts/launch.md. Investigate how BAP1 loss shapes neuronal development across the available modalities, as defined in GOAL.md. Challenge our interpretations, prioritize accuracy and leave an independently auditable research record. Follow AGENTS.md for private Slack updates to Zara in D09HUJEU48H. Monday night is a review point.
```

Check for Persistent mode on Astra. The [CLI guide](https://learn.chatgpt.com/docs/long-running-work)
describes how `/goal` starts Persistent mode on supported models.
Wait for the startup message with the session ID and confirmation of
the three research records. If the research context is missing, address
the hook before continuing. Keep one primary investigator.

## 23. Disconnecting and returning

Once the production research session is active, detach from GNU Screen
using:

    Ctrl-A, then D

The Screen session should remain available after the SSH connection
ends.

Inspect existing Screen sessions when returning.

```bash
screen -ls
```

Reattach to the named research session.

```bash
screen -r astra
```

If Screen reports multiple matching sessions or an existing
attachment, inspect the actual session state before choosing a recovery
action.

Confirm that the research process and scientific objective remain
active.

A persistent terminal session does not guarantee that a model remains
available or that its research objective is still running.

### Desktop Remote Control

Use the paired device to reopen the existing session from section 21.
Match the production session ID in research/STATUS.md. Do not start
another investigator against this workspace. The remote server is
specific to the dedicated Codex home.

## 24. Inspecting progress

The principal research records are:

    /data2/codex/research/README.md
    /data2/codex/research/STATUS.md
    /data2/codex/research/FINDINGS.md
    /data2/codex/research/CONTINUATION.md
    /data2/codex/research/memory/MEMORY.md
    /data2/codex/research/memory/hypotheses.md
    /data2/codex/research/manifests/inputs.tsv

Zara may inspect these independently while the investigation runs.

She may also ask Claude Code to review the research state.

A suitable inspection request is:

> Read the current research overview, status, continuation record,
> and relevant recent investigation documents under
> /data2/codex/research/.
>
> Establish what Astra is investigating, what it has discovered,
> which computations are active, what remains uncertain, and whether
> anything requires my attention.
>
> Check the available evidence behind consequential status claims.
>
> Do not modify the workspace, interrupt any processes, begin a new
> investigation, or send messages.
>
> Give me a concise explanation of the current scientific and
> computational state.

The regular Slack communication arrangement remains the primary
means of receiving updates while away.

Zara may return to the instance directly when curious about progress
or concerned about an interruption.

No independent monitoring service is required.

## 25. Recovering an interrupted investigation

First establish whether the original Codex session is still active.

Inspect GNU Screen, the research status, and any available execution
records.

If the original session remains healthy, continue using it.

If Codex has stopped, establish the cause when possible.

Potential causes include:

- Usage or rate limits.
- A completed or paused goal.
- Authentication failure.
- Network interruption.
- A context-management failure.
- A software error.
- Missing permissions.
- Insufficient storage or memory.
- An instance interruption.
- A decision requiring Zara's involvement.

Preserve the available evidence and identify any computations that
remain active independently.

### Resume a saved Codex conversation

Return to the existing terminal if it is active. If the original CLI
has exited, open the picker in Astra's home. In a fresh terminal use:

```bash
cd /data2/codex &&
export CODEX_HOME=/home/ubuntu/astra-codex &&
codex remote-control start &&
codex --cd /data2/codex resume
```

A fork creates a separate thread. Keep one writer for live records.

Identify the production research conversation using the previously
recorded session information.

Check the active model, permissions, goal state, and context settings
after resuming.

Avoid assuming that the most recent conversation is the production
investigation. A preflight or diagnostic session may be more recent.

### Start a fresh research session

If the original conversation cannot be recovered and no other writer
is active, start a fresh session in the same production home.

```bash
cd /data2/codex &&
export CODEX_HOME=/home/ubuntu/astra-codex &&
codex remote-control start &&
codex --cd /data2/codex
```

Require all three recovery records. Check the new session through
`/rc` before continuing the objective.

Use the following recovery prompt.

---

You are continuing an existing autonomous scientific investigation
for Zara Alibhai and the Ferguson Lab.

The active workspace is /data2/codex/.

Use the active AGENTS.md and the current ASTRA_CONTEXT blocks for
GOAL.md, CONTEXT.md, WORKSPACE.md, PHASE_2.md and all three recovery records.
If any are missing, stop and tell Zara. Use the supplied copies once.
Check disk for changes since startup if another writer was active.

Consult research/README.md, research/memory/hypotheses.md and relevant
investigation and review records to recover the current investigation.

Establish the actual state of outstanding computations and delegated
work before launching additional processes.

Check relevant communications and recent instructions from Zara.

Identify the strongest current observations, unresolved scientific
questions, competing explanations, outstanding criticism, and pending
verification.

Preserve the evidentiary status of existing conclusions.

An earlier interpretation may be incomplete or incorrect. A pending
analysis may already have completed. A recorded running process may
have stopped.

Reconcile material discrepancies using the original evidence.

Follow Zara's current goal. If Phase 2 is in wrap-up, finish its recorded backlog and handoff.

You may revise the analytical plan when scientifically justified.

Preserve the existing research record and avoid unnecessary repetition
of completed work.

Notify Zara of consequential operational problems or additional
resources you require.

---

## 26. Downloading the research project

The complete ordinary download source is:

    /data2/codex/research/

Transfer that directory to the selected local research location using
the established SSH configuration and rsync.

Preserve the directory structure, research documents, source code,
figures, results, execution logs, reviews, manifests, and Git history.

The initial synchronization and ordinary download should not require
a maintained exclusion list for computational working products.

The separate work/ and repos/ directories remain on the instance.

Inspect research/manifests/ when additional large retained files are
needed.

Use a separate local destination when preserving an earlier research
snapshot.

Avoid destructive synchronization options.

If downloading during active research, consult STATUS.md and identify
which investigations have completed.

A transfer during active modification may contain files from different
points in the investigation.

Coordinate a consistent research snapshot with Astra when necessary.

Verify that the local copy supports navigation between the principal
documents, figures, tables, and code.

Preserve any transfer logs needed to establish a successful download.

## 27. Monday research review

The first substantial review is expected on Monday night,
December 21, 2026, Pacific time.

Begin with the most important scientific findings and observations.

Review:

- What Astra discovered.
- How those findings relate to the laboratory's existing understanding.
- Which observations were already present in earlier projects.
- Which interpretations or relationships Astra developed independently.
- The evidence supporting each principal conclusion.
- Important objections from Claude or other reviewers.
- Questions that remain unresolved.
- Relevant technical or methodological problems.
- The most promising remaining scientific opportunities.
- Current model usage and available resources.
- The reproducibility and accessibility of the research record.

Ask Astra to identify which additional investigations could materially
change its conclusions.

Consider whether to:

- Extend the investigation.
- Provide additional data or computational resources.
- Request independent verification of selected findings.
- Develop promising observations into manuscript analyses.
- Discuss the results with Cole.
- Commission a more extensive scientific report or interactive atlas.
- Conclude the initial investigation.

Preserve the research state regardless of the decision.

Do not remove retained scientific products, terminate the instance,
or change shared storage arrangements until the relevant research
materials have been accounted for.

The objective is to learn as much as possible from the available
science while preserving the ability to examine and build on the work.
