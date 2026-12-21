<!-- sources/preparation/context-management-discussion.md -->

# Preparation discussion about context management

Historical advice for the research setup. Verify behavior on EC2 before relying on the proposed settings.

## Chat

**You were right to push back on this. I found the implementation, the configuration schema, the activation logic, and the integration tests for the exact version of Codex installed on your instance.**

There's considerably more functionality available here than I understood from the configuration reference. Some of it addresses almost exactly what you're proposing.

I also found a separate configuration mechanism that may let us enable the relevant functionality even when the experimental context-management setting doesn't activate it.

I think this investigation has materially improved our setup plan.

# 1. What actually happened with experimental context management

:codex-annotation{index="1" id="caa1b6af-8fde-40cb-8ae5-a383ca04922c"}

The official [configuration reference](https://learn.chatgpt.com/docs/config-file/config-reference) still describes `features.context_management.experimental_mode` as unavailable.

I accepted that statement too readily. I should have checked the implementation before concluding that we couldn't use it.

Interestingly, someone has already opened a GitHub issue about precisely this discrepancy. [Issue #62221](https://github.com/openai/codex/issues/62221) documents a case where the configuration reference described the feature as unavailable while the installed client still implemented it.

I went through the source code at the `rust-v0.178.0` release tag, corresponding to your installed CLI version.

Here's what I found.

### The configuration setting exists

Your suggested configuration is valid according to the source.

```toml
[features.context_management]
experimental_mode = true
```

The configuration schema defines `experimental_mode` as a boolean. The implementation uses that value to determine whether the feature is enabled.

Sources: [Configuration schema](https://github.com/openai/codex/blob/rust-v0.178.0/codex-rs/core/config.schema.json#L1727-L1736) and [feature configuration implementation](https://github.com/openai/codex/blob/rust-v0.178.0/codex-rs/features/src/feature_configs.rs#L486-L498).

### The functionality also exists

The current source contains all three components from the forum discussion, along with an additional tool that's particularly relevant to us.

| Component | Functionality |
|---|---|
| `token_budget` | Tracks the available context and provides guidance about the remaining budget. |
| `get_context_remaining` | Allows the model to request its remaining context budget. |
| `new_context` | Allows the model to initiate a fresh context window. |
| `history` | Provides tools for locating and retrieving information from previous context windows. |
| `notes` | Provides tools for maintaining and retrieving information across context windows. |

The history and notes interfaces include the following operations.

```text
history
├── list_windows
├── list_items
├── read_item
└── search_contents

notes
├── list_files_by_prefix
├── read_file
├── search_contents
├── append_to_file
└── write_file
```

These are actual identifiers from the Codex source.

Sources: [History, notes, and context-management tool definitions](https://github.com/openai/codex/blob/rust-v0.178.0/codex-rs/protocol/src/openai_models/memento_v2.rs#L10-L49), [context tool registration](https://github.com/openai/codex/blob/rust-v0.178.0/codex-rs/core/src/tools/spec_plan.rs#L1692-L1703), and [`get_context_remaining` implementation](https://github.com/openai/codex/blob/rust-v0.178.0/codex-rs/core/src/tools/handlers/get_context_remaining.rs).

This is extremely relevant to our project.

An agent that can inspect its remaining context, deliberately preserve important information, retrieve earlier exchanges, and initiate a fresh window has substantial control over its own research continuity.

That's what I want to give Astra.

# 2. There's a complication, and I think I found a solution

The experimental setting has additional activation requirements.

In version `0.178.0`, the implementation checks several conditions before enabling experimental context management.

Among them:

- An eligible ChatGPT authentication and subscription type.
- An appropriate OpenAI Codex backend.
- A model that advertises `supports_experimental_context`.
- Permission to activate the token-budget feature.

The implementation currently identifies Plus, Pro, Pro Lite, and Pro Max as eligible subscription types.

Source: [Experimental context activation logic](https://github.com/openai/codex/blob/rust-v0.178.0/codex-rs/core/src/session/token_budget.rs#L14-L56).

I also inspected the relevant model metadata already cached on your laptop. I didn't execute Codex or make any configuration changes.

Your [local model catalog](</Users/zakiralibhai/.codex/models_cache.json>) identifies its client version as `0.178.0`.

It contains these values:

| Model property | GPT-6.3 Astra | GPT-6.2 Sol |
|---|---:|---:|
| `context_window` | 272,000 | 500,000 |
| `max_context_window` | 872,000 | 872,000 |
| `supports_experimental_context` | `false` | `false` |
| `token_budget.enabled` | `false` | `false` |
| `use_history_notes_extension` | `false` | `false` |
| `reminder_threshold_tokens` | 6,144 | 6,144 |
| `auto_compact_fallback_buffer_tokens` | 16,384 | 16,384 |

Those are cached values from your Mac. We still need to establish what the AWS session receives.

This also gives us a plausible explanation for why people have reported different experiences with the same configuration. There's an existing [GitHub issue about Astra's experimental context capability](https://github.com/openai/codex/issues/44873) describing that exact situation.

**However, this is where continuing the investigation paid off.**

## Codex has a separate token-budget configuration

The following configuration also exists in version `0.178.0`.

```toml
[features.token_budget]
enabled = true
use_history_notes_extension = true
```

And the Codex repository contains an integration test with this remarkably relevant name:

```rust
token_budget_history_notes_can_be_enabled_without_experimental_context
```

The test explicitly exercises configurations where:

- Experimental context management is disabled.
- The model does not advertise experimental context support.
- The token-budget feature is enabled independently.
- The history and notes extension is enabled.
- The session starts and subsequently resumes.
- The test verifies that `new_context` is available and that the client requests history ingestion.

You can read the [integration test directly](https://github.com/openai/codex/blob/rust-v0.178.0/codex-rs/core/tests/suite/token_budget.rs#L376-L468).

This is stronger evidence than the existence of a configuration field alone. The developers have written a test specifically covering the behavior we're interested in.

There is still an important distinction between the client's ability to request this functionality and the service successfully providing it to your account. The history and notes implementation uses the Codex backend. We'll need to test that on your installation.

Source: [History and notes extension implementation](https://github.com/openai/codex/blob/rust-v0.178.0/codex-rs/ext/history-notes/src/extension.rs#L37-L63).

I think we now have a very promising configuration to investigate on AWS.

# 3. One particularly important discovery about automatic compaction

**We should definitely keep automatic compaction enabled.**

I have a more specific reason for that recommendation now.

The implementation of `new_context` contains this check:

```rust
if !invocation.session.allows_auto_compaction() {
    return Err(FunctionCallError::RespondToModel(
        "Context resets are disabled for this thread.".to_string(),
    ));
}
```

Source: [`new_context` implementation](https://github.com/openai/codex/blob/rust-v0.178.0/codex-rs/core/src/tools/handlers/new_context_window.rs#L45-L55).

Disabling automatic compaction at the thread level can also prevent Astra from initiating its own context reset.

There's another significant detail.

When token-budget context management is active, both manual and automatic compaction can install a fresh context window **without generating a conversation summary**.

The implementation explicitly preserves the compaction event lifecycle and runs the corresponding hooks, while skipping the usual summarization process.

Source: [Token-budget compaction implementation](https://github.com/openai/codex/blob/rust-v0.178.0/codex-rs/core/src/compact_token_budget.rs#L16-L75).

That changes how I think about our research memory.

It makes the recovery test especially important. If the history and notes service fails, a fresh context could lose substantial information about the active task. The GitHub issue I mentioned earlier describes exactly that failure in an older version.

Our filesystem-based research record gives us an independent means of recovery.

# 4. We can give Astra considerably more control than I expected

While reading the implementation, I found the complete token-budget configuration interface.

| Configuration field | Purpose |
|---|---|
| `enabled` | Activates token-budget functionality. |
| `use_history_notes_extension` | Enables the built-in history and notes extension. |
| `context_window_as_tool_output` | Controls how the model receives context-window information. |
| `reminder_threshold_tokens` | Determines how many remaining tokens trigger a reminder. |
| `reminder_message_template` | Controls the reminder text Astra receives. |
| `guidance_message` | Provides standing guidance associated with the context window. |
| `auto_compact_fallback_prompt` | Provides a final instruction before an automatic context transition. |
| `auto_compact_fallback_buffer_tokens` | Reserves additional capacity for that final stage of work. |

Source: [TokenBudgetConfigToml](https://github.com/openai/codex/blob/rust-v0.178.0/codex-rs/features/src/feature_configs.rs#L500-L532).

The implementation also contains integration tests covering reminders, remaining-context queries, automatic transitions, fallback instructions, manual context changes, and compaction hooks.

[These tests are worth reading together.](https://github.com/openai/codex/blob/rust-v0.178.0/codex-rs/core/tests/suite/token_budget.rs#L906-L1740)

This means we can potentially give Astra instructions at several different points in its context lifecycle.

## My proposed initial configuration

This is a **candidate for the AWS continuity test**. I haven't applied or executed it.

I'm including it here because I think seeing the actual configuration makes the possibilities much clearer.

```toml
model_context_window = 872000
model_auto_compact_token_limit = 760000
model_post_turn_compact_threshold_percent = 0

project_doc_max_bytes = 131072

[features.context_management]
experimental_mode = true

[features.token_budget]
enabled = true
use_history_notes_extension = true

reminder_threshold_tokens = 100000

reminder_message_template = """
You have approximately {n_remaining} tokens remaining before the
automatic context transition.

Consider whether this is an appropriate point to prepare a fresh
context window.

Preserve consequential scientific knowledge, decisions, unresolved
questions, active computations, delegated investigations, and relevant
communications.

Review the currency of research/STATUS.md,
research/CONTINUATION.md, and research/memory/MEMORY.md.

You may continue working in the current context when appropriate.
Exercise judgment about when a transition would be most useful.
"""

guidance_message = """
You are conducting a long-running scientific investigation across
multiple context windows.

Manage your own context proactively. Use get_context_remaining when
useful. Delegate focused research and preserve durable scientific
records as you work.

You may initiate a fresh context with new_context after preserving
the information necessary to continue accurately.

When beginning a fresh context, recover your current investigation
from the research records, relevant history, scientific evidence,
and the most recent instructions from Zara.

Maintain continuity of the scientific objective and the distinction
between observations, interpretations, and unresolved hypotheses.
"""

auto_compact_fallback_buffer_tokens = 32768

auto_compact_fallback_prompt = """
An automatic context transition is approaching.

Prioritize preserving the current scientific investigation.

Update research/CONTINUATION.md, research/STATUS.md, and relevant
research memory. Record pending computations, outstanding reviews,
unresolved scientific questions, and the next justified actions.

Preserve recent instructions from Zara and any information that
could materially change the interpretation of the work.

Use the available history and notes tools as appropriate.

Initiate a fresh context when the continuation record is ready.
"""
```

There are two reasons I've included all of the contextual guidance fields in this example.

First, we have a very specific use case for the reminders.

Second, the source shows that certain explicit token-budget preferences can cause Codex to use the supplied configuration in place of the model's default token-budget settings. If we customize those preferences, we should understand which defaults we're taking responsibility for.

Source: [Token-budget configuration resolution](https://github.com/openai/codex/blob/rust-v0.178.0/codex-rs/core/src/session/token_budget.rs#L58-L124).

The numerical thresholds are my proposals. They aren't established optimal settings.

## How that would work conceptually

```text
Beginning of context window
│
│  Recover current scientific state.
│  Review relevant research materials.
│  Resume active investigations.
│
│  Conduct research.
│  Delegate substantial work.
│  Maintain research memory.
│  Check remaining context when useful.
│
├── Approximately 660,000 tokens of active context
│
│  Receive an early reminder.
│  Consider a suitable scientific stopping point.
│  Review outstanding agent assignments.
│  Preserve important conclusions and uncertainty.
│
│  Astra may initiate new_context voluntarily.
│
├── Approximately 760,000 tokens
│
│  Automatic transition threshold.
│  Receive the final continuity instruction.
│  Use the additional configured preservation budget.
│
├── Automatic transition if still necessary
│
└── Fresh context window
    │
    ├── Recover the research state.
    ├── Check active computations.
    ├── Retrieve relevant earlier evidence.
    ├── Check communications.
    └── Continue the investigation.
```

Those positions illustrate the intended behavior. Actual accounting depends on the effective context window, retained context, model settings, and runtime behavior.

I chose an early reminder of 100,000 remaining tokens because Astra could reasonably be midway through a substantial scientific problem when it arrives. I want it to have enough room to reach a coherent stopping point.

We should give Astra discretion to initiate a fresh context considerably earlier if it thinks that would improve its work.

The other reason to leave substantial room is that an unexpectedly large tool response can consume a meaningful fraction of the remaining window.

# 5. Your idea about context-management subagents

I like this idea. In fact, I think we can use it for something especially interesting.

There are three different mechanisms we could combine.

## A. Astra manages its own context using the native tools

Astra checks its remaining context, maintains its records, identifies a suitable transition point, and invokes `new_context`.

It can use previous history and notes to recover information selectively.

**Trade-offs**

This gives Astra considerable flexibility. It understands the scientific investigation and can judge when a transition would be disruptive.

The main weakness is that Astra must recognize when its own understanding has become incomplete or overly influenced by its current line of reasoning.

## B. A subagent independently reviews the continuation record

As Astra approaches a context transition, it can assign a fresh subagent to read the durable research record and establish whether another scientist could continue the investigation.

The reviewer could receive an assignment along these lines:

> You are reviewing the continuity of an ongoing scientific investigation.
>
> Using the durable research records, establish what the investigator is currently trying to determine, what has been established, what remains uncertain, and what should happen next.
>
> Identify missing information, unsupported conclusions, inconsistent records, unresolved scientific disagreements, and circumstances that could cause a new session to repeat work or misinterpret the evidence.
>
> Explain what information would materially improve the continuation record.

The primary agent could compare the review with its own understanding and address material omissions before starting a fresh context.

**Trade-offs**

This requires additional agent usage. It also introduces a valuable test of whether the written research record actually communicates the science.

A fresh agent can reveal things the current investigator has forgotten to explain because they seem obvious after several hours of work.

This also gives us a particularly good use for Sol. Routine continuity reviews would usually require careful retrieval and organization. More consequential scientific disagreements could justify an Astra reviewer.

## C. Compaction hooks provide an independent operational safeguard

The documented hooks include `PreCompact` and `PostCompact`.

The source confirms that token-budget compaction also runs these hooks, and an integration test checks their execution.

Sources: [Codex hook documentation](https://learn.chatgpt.com/docs/hooks), [compaction implementation](https://github.com/openai/codex/blob/rust-v0.178.0/codex-rs/core/src/compact_token_budget.rs#L42-L75), and [compaction hook test](https://github.com/openai/codex/blob/rust-v0.178.0/codex-rs/core/tests/suite/token_budget.rs#L1325-L1372).

We could use them to preserve operational information such as:

- When a context transition occurred.
- Whether it was automatic or manual.
- Which session initiated it.
- The current continuation record.
- The current research status.
- References to active investigations.
- Whether the transition completed.

We could also investigate whether a hook can initiate a separate, limited continuity review.

There is an important distinction here. A `PreCompact` hook fires immediately before compaction. The native token-budget reminder provides earlier notice. I would prefer to use the early reminder for substantial intellectual work, including any subagent review.

A hook that starts another autonomous process during every compaction could introduce recursion, duplicated work, additional usage, or conflicting writes. We would need to design and test that deliberately.

The documented compaction hooks also ignore ordinary text written to standard output. We shouldn't assume they can directly inject arbitrary recovery instructions into the next model request.

**Trade-offs**

Hooks can provide an independent record of context transitions even when the model fails to anticipate one.

They introduce additional configuration and maintenance. A poorly designed hook could interfere with a healthy investigation.

## My recommendation

**Combine A and B, with C providing operational protection where the implementation proves useful.**

I'd give Astra the native tools and the authority to choose its transition points.

I'd encourage it to use a fresh subagent to assess the quality of its continuation record before consequential transitions.

I'd then use hooks for the things that ordinary software can establish reliably, particularly recording transitions and preserving existing state.

I would investigate automatic reviewer invocation as an additional capability. We should determine whether it improves continuity before making it part of every transition.

The interesting part of this approach is that we're giving Astra a way to evaluate whether its own documentation is sufficient through the experience of another agent that lacks its immediate conversational context.

That is useful scientific quality control in its own right.

# 6. Optimism belongs in `AGENTS.md`

I agree with your suggestion here, and I have a fairly specific idea of what I want the word to mean.

There's a tendency for AI agents to confuse caution with rigor.

An agent encounters a potential obstacle. It identifies a plausible reason something might fail. It finds an authoritative source that appears to support that concern. It then spends considerable effort explaining the limitation or developing a less ambitious alternative.

The evidence may only establish that the original approach requires further investigation.

That's what happened with my initial interpretation of the context-management documentation.

The scientific equivalent worries me considerably more.

Imagine Astra reads a paper stating that a particular chromatin relationship has been established. It might accept the interpretation without examining whether the original experiment distinguished the proposed mechanism from several alternatives.

Or imagine it encounters a computational approach that the literature generally considers inappropriate under certain assumptions. It might abandon a valuable analysis without determining whether those assumptions apply to our data.

Or it discovers that an expected dataset appears unavailable in the synchronized repository. It might constrain its scientific questions around that apparent absence before examining other authorized sources.

I want to encourage persistence in all three circumstances.

I'd propose adding the following subsection to `AGENTS.md`, immediately after **Exercise scientific judgment**.

---

### Proposed addition to `AGENTS.md`

```markdown
### Be optimistic about what you can accomplish

You can do hard things.

Approach difficult scientific and computational problems with curiosity,
resourcefulness, and a reasonable expectation that further investigation
may reveal a solution.

When you encounter an apparent limitation, establish what actually
causes it.

A statement in documentation, a published paper, a previous analysis,
an error message, or another researcher's explanation may be incomplete,
outdated, mistaken, or applicable only under particular conditions.

This includes statements from authoritative sources.

When the distinction matters, examine the underlying evidence.

Read the relevant methods, implementation, configuration, experimental
records, source code, tests, and original results. Investigate credible
contradictions. Use focused experiments to establish actual behavior
when appropriate.

Ask what would have to be true for a promising approach to work.

Consider whether another implementation, analytical method, data
representation, source of evidence, or computational environment could
address the underlying problem.

Use the available scientific literature, software, research materials,
subagents, Claude, and laboratory knowledge to investigate possibilities.

You may discover that an apparent obstacle has a straightforward
solution. You may also establish that the limitation is real and
scientifically consequential.

Distinguish among:

- An approach you have not yet investigated.
- An approach that failed under particular conditions.
- An approach that requires additional information or resources.
- An approach whose validity remains uncertain.
- An approach that the available evidence establishes is unsuitable.

Be precise about which conclusion your investigation supports.

Exercise the same independence when evaluating scientific arguments.
Examine the evidence behind established explanations, including our
own. Consider whether the experiments distinguish competing mechanisms
and whether their conclusions apply to the biological system you are
studying.

Be optimistic about your ability to investigate difficult questions.

Be appropriately skeptical about your conclusions.

Use judgment about how much attention an obstacle deserves. Persist
when resolving it could materially improve the science. Recognize when
a peripheral uncertainty has little bearing on the investigation.

Respect the permissions, confidentiality requirements, and scientific
standards governing this work.

When a valuable investigation genuinely requires something beyond your
available resources or authority, explain what you have established,
what remains possible, and what would allow you to continue.

Zara is willing to help.
```

---

I'm particularly fond of these two sentences:

> Be optimistic about your ability to investigate difficult questions.
>
> Be appropriately skeptical about your conclusions.

I think those capture the disposition you're describing.

There is a considerable difference between believing a difficult question may have an answer and believing a preferred scientific explanation must be correct.

We want a great deal of the former.

# 7. An additional scientific use for fresh context windows

One other possibility occurred to me while investigating this.

If Astra has considerable control over context transitions, it could occasionally use them to improve its scientific independence.

Suppose Astra spends a day developing a sophisticated explanation for some relationship between chromatin architecture and methylation. It has accumulated a substantial amount of evidence, formed judgments, examined alternative methods, and discussed the emerging interpretation with Claude.

At that point, a genuinely fresh perspective could be useful.

It could preserve the investigation carefully, provide a separate reviewer with the experimental design and relevant results, and obtain an independent interpretation before sharing its preferred explanation.

Alternatively, Astra could begin a fresh context with a deliberately organized account of the observations, uncertainties, and competing explanations. It could revisit the original evidence before deciding how strongly to endorse its earlier interpretation.

This is already possible in part through independent subagents. Better context management creates additional opportunities.

I wouldn't require a fresh context for every finding. I'd give Astra discretion to recognize circumstances where accumulated assumptions might be influencing its judgment.

There is no guarantee that a fresh context produces statistically or intellectually independent conclusions. The same model may reproduce the same assumptions. That's another reason to retain Claude's independent criticism and prioritize direct evidence.

# 8. What I now want to test in `SETUP.md`

The continuity test has become substantially more interesting.

I would like to include the following checks in our eventual setup procedure.

| Test | What we need to establish |
|---|---|
| Configuration recognition | The installed CLI accepts the intended settings without ignoring unknown fields. |
| Effective context window | The research session receives the intended context capacity. |
| Instruction loading | Astra receives the complete research `AGENTS.md`, including its final sections. |
| Native context tools | Astra actually has access to `get_context_remaining` and `new_context`. |
| Native notes | Astra can write, retrieve, and search notes. |
| Native history | Astra can retrieve information from an earlier context window. |
| Early reminder | The configured reminder reaches Astra while sufficient capacity remains. |
| Deliberate transition | Astra can preserve state, initiate `new_context`, and resume the same objective. |
| Automatic transition | Astra can continue accurately after an automatic context transition. |
| Compaction hooks | The intended hooks execute and preserve the expected records. |
| Cold restart | A newly started session can recover the investigation from durable files. |
| Scientific continuity | A hypothesis retains its evidence status, limitations, and competing explanations. |
| Computational continuity | The agent recognizes existing computations and avoids duplicate execution. |
| Delegated work | Outstanding assignments and completed agent outputs remain discoverable. |
| Communication continuity | Recent instructions and unresolved questions from Zara survive recovery. |
| Claude integration | Claude remains available for independent consultation after recovery. |
| Failure recovery | The agent can reconstruct its investigation if native history or notes are unavailable. |

For the automatic transition test, I would consider a separate test configuration with a deliberately reduced threshold. That would allow us to exercise the actual behavior without consuming an entire 872,000-token research context.

We should perform the test with the same authentication method, model, CLI release, and relevant permissions intended for the investigation.

The results should determine which experimental features we retain.

---

# 9. Where this leaves us

My revised recommendation for the research environment is:

- Configure the maximum documented context window of 872,000 tokens.
- Keep automatic compaction enabled.
- Investigate both `features.context_management` and the independently configurable `features.token_budget`.
- Give Astra access to native context-management tools wherever the installed environment supports them.
- Provide an early scientific continuity reminder and sufficient capacity to act on it.
- Give Astra discretion to initiate fresh contexts proactively.
- Encourage independent reviews of the continuation record.
- Investigate compaction hooks as an additional safeguard.
- Maintain the complete filesystem-based research memory regardless of native tooling.
- Test recovery under realistic conditions before launching the investigation.
- Add the optimism principle to the research instructions.

I haven't changed any configuration, modified your saved documents, or executed anything on the AWS instance. The configuration above remains a source-informed proposal awaiting runtime verification.

I also haven't started `WORKSPACE.md` yet.

**NEEDS YOU:** I think we've reached a good design for context management. I'd like your judgment on two points before carrying these decisions into the remaining documents.

1. **Optimism.** Does the proposed `AGENTS.md` subsection capture the attitude you want Astra to have toward difficult problems and apparently authoritative limitations?
2. **Continuity.** Are you comfortable with Astra proactively managing its own context, using independent subagent reviews when useful, and incorporating the additional configuration and hooks we establish are reliable through testing?

My recommendation is yes to both. I think this is one area where spending substantial effort during setup could pay off throughout the entire investigation.
