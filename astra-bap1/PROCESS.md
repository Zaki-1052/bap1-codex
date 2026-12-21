<!-- astra-bap1/PROCESS.md -->
# How I set up the BAP1 investigation

*Zara Alibhai · Ferguson Lab · Lab meeting notes, December 19, 2026*

## If I have a minute

Cole and I wondered what someone would notice if they could look across
years of our BAP1 work at once. We had hundreds of analyses. A result
buried in an old plot might explain something we'd seen in another assay.

I used a local Astra conversation to design the investigation. Then I ran
a separate GPT-6.3 Astra session on our AWS instance. I gave it the data,
the code that produced our figures, the scientific history of the project
and some of our disagreements. I let it choose the questions.

I spent the most time on 2 problems. How could it keep track of what
it knew across a long investigation? And how could I come back later
and tell whether I believed it?

We tested whether a fresh session could recover an unfinished scientific
argument. During the run, Astra asked me for new data, wrote down what
it expected to see and checked the result when I supplied the files.
I can show you the prediction, the results, the criticism and the code.

For the second Astra run, I changed the question. Given everything we
found, which explanations still make sense? I asked it to tell me what
would change its mind before spending time on another large analysis.

## The sequence I want to remember

| When (Pacific) | What I did |
|---|---|
| Dec 16–17 | Turned the meeting discussion into a scientific brief, organized the source material and tested recovery and permissions on EC2. |
| Dec 18 | Finished the environment and communication checks. Launched Astra, supplied additional measurements as questions arose and redirected the last part of the run toward audit. |
| Just after midnight, Dec 19 | Astra delivered the scientific report and then the Hi-C review. I handed the research folder to Opus for a second investigation. |
| Dec 19 | Restarted Opus after an error. Prepared a standalone Fable review and revised Astra's next assignment around synthesis. |
| Phase 2 submission | I submitted the synthesis goal. The plan called for a fresh Astra conversation with the same research directory and a weekly usage reserve. |

## How the assignment took shape

In the [original meeting](astra-sources/research/astra-goal.md), I'd been
showing Cole how quickly we could ask for another plot. He asked a more
interesting question. Could we give a model our multimodal data and let
it figure out which relationships were worth investigating?

I gave the local agent my usual pair-programming instructions and asked
it to interview me about the decisions we'd need to make differently.
Normally I want to see the command, run it myself and inspect the result.
On EC2 I wanted the investigator to choose methods, write and run code,
install packages, pursue surprises and decide when an idea had failed.
I kept control of the shared machine, data transfers, access and budget.

Here's the [line I put in the goal](GOAL.md) that best captures the tension.

> I want it to "wow" me and come up with some sort of novel insight(s)
> we missed, and have everything still be scientifically sound and
> traceable.

That gave us a few specific decisions to make.

- **What counts as a discovery?** Reinterpreting an old result counts.
  So does finding a flaw that changes a manuscript claim. Strengthening
  the methylation paper was welcome. The main question concerned how
  BAP1 loss affects neuronal development across assays.
- **Where should it look?** Consider every major modality seriously.
  Give Hi-C a real opportunity to explain something. Follow the strongest
  question even if some assays add little. I later told Astra to keep
  non-CG methylation secondary.
- **What should it trust?** Start with the sample labels and paths in
  the configs we actually used. Check discrepancies that could change
  a comparison. A persuasive paragraph in an old Markdown file deserves
  less weight than the data and code behind it. Much of our existing
  material had AI assistance, including code I'd reviewed myself.
- **How should it respond to uncertainty?** Be optimistic about solving
  difficult problems and skeptical about conclusions. Follow up on
  contradictions. Record negative tests and what it had already seen
  when it proposed a hypothesis. Tell me when the data can't decide.
- **When should it stop?** A review date gives us a chance to decide
  whether more work is worthwhile. There was no quota for discoveries.
  I monitored account usage and could redirect the remaining time.

## What I put in context

I started with the BAP1 draft, methylation outline, R01, meeting notes,
Hi-C methods, loop statistics, pipeline configs and the actual repositories.
I included project memories from Mariner, early-modality and EM-seq to
capture decisions and recurring mistakes. I also supplied the prompting
guides and my writing guide. The [source archive](astra-sources/INDEX.md)
records filenames, original locations and hashes.

I wanted the agent to know what we'd argued about. In the December 17
meeting, Jai asked whether several assays could all be detecting one
broad chromatin change. Cole explained why the directions of the changes
across assays mattered to him. I gave [that disagreement its own section](CONTEXT.md#does-each-additional-measurement-tell-us-something-new).
We also kept conflicting accounts of the TET results for Astra to check.
The grant helped explain the hypotheses. Proposed experiments still needed
evidence that the samples and measurements existed.

We split the brief into 5 files so each could do a different job.

| File | Question it answers |
|---|---|
| [GOAL.md](GOAL.md) | What do Cole and I want to learn? |
| [AGENTS.md](AGENTS.source.md) | Which decisions can Astra make? What evidence and criticism do we expect? |
| [CONTEXT.md](CONTEXT.md) | What does the lab know, disagree about or already have on disk? |
| [WORKSPACE.md](WORKSPACE.md) | Where can it work, and what should I be able to inspect afterward? |
| [SETUP.md](SETUP.md) | How do I prepare, supervise and recover the run? |

This was the scientific part of my [actual launch request](../research/CONTINUATION.md).

> Investigate how BAP1 loss shapes neuronal development across the available
> modalities, as defined in GOAL.md. Challenge our interpretations, prioritize
> accuracy and leave an independently auditable research record.

The rest pointed to the [launch prompt](setup/prompts/launch.md), specified
private communication and named a review point. For the versions Astra received, use the
[launch snapshot](../research/setup/README.md). Local setup files
continued to evolve after launch.

## How we kept a long investigation coherent

I ran into repeated compaction while we were still designing the project.
I had the planning agent save decisions and reread original sources after
a reset. That experience changed how we designed the EC2 session.

We configured an 872,000-token context window and a 760,000-token automatic
compaction threshold. We kept the automatic safeguard and gave Astra tools
to check its remaining context and request a fresh window. Those settings
describe conversation space. I tracked subscription usage separately.

The first recovery experiment failed. The model could move to a new
window, but the [native notes and history requests](setup/verification/history-notes-http.txt)
returned HTTP 404. Transcript lookup recovered some of the conversation
and missed other pieces. We disabled that extension and made files on
disk the source of continuity.

Codex loaded AGENTS.md separately. Our [Python SessionStart hook](setup/hooks/load_research_context.py)
supplied GOAL.md, CONTEXT.md and WORKSPACE.md, plus 3 live files once
the investigation was underway.

| Record | What had to survive a reset |
|---|---|
| [STATUS.md](../research/STATUS.md) | What finished, what's running and what needs attention |
| [CONTINUATION.md](../research/CONTINUATION.md) | Current instructions, decisions, unresolved objections and the next justified action |
| [memory/MEMORY.md](../research/memory/MEMORY.md) | Where to find the evidence and detailed history |

Only primary Astra maintained those 3 files. A separate
[hypothesis register](../research/memory/hypotheses.md) connected
questions to prior observations, tests, outcomes and changes of mind.
The hook recorded session IDs, event types, file sizes and hashes.
A log proves which text the hook prepared. We needed a different test
to establish what the model could recover.

**The recovery test I'd explain at lab meeting.** We gave Astra 2 contrasts.
The adult genotype contrast subtracts adult control. The control age
contrast adds adult control. Noise in that shared measurement can make
the contrasts look inversely related. We asked a fresh session to recover
that objection, identify the pending comparison and say what it couldn't
recover, before using tools. We also changed a record between sessions
to check that it could detect the update.

We tested [voluntary transitions, cold recovery, resume, fork and automatic
compaction](setup/verification/preflight.md#preflight-history). The automatic
exercise used a lower threshold. We checked responses against fresh markers
and file hashes. I stopped adding tests when a failure wouldn't change
how we'd launch or supervise the run.

## What we gave it on AWS

I used an existing EC2 m5.8xlarge with 32 vCPUs and 128 GB of RAM.
I brought over work from my Mac and SDSC Expanse. We kept the directory
layout close enough to the cluster that the existing configs were useful.

| Under `/data2/codex/` | Purpose |
|---|---|
| `repos/` | Writable copies of the projects, lab notes, tracks and supporting materials |
| `work/` | Scratch files, large intermediates, caches and private software environments |
| `research/` | One directory I could sync home, including code, evidence, reviews, logs, memory and local Git history |
| Root documents, `setup/`, `sources/` | Operator-controlled instructions and configuration |

Cole asked us to keep this separate from everyone else's work. We enforced
the [filesystem rules](setup/configuration/astra.permissions.toml) in the
sandbox. Shared lab data and the existing Conda environments were read-only.
The agent could copy useful inputs, change its own copies, use Git locally
and install packages in its own environments. We aimed to leave 40–50 GB
free. We checked the actual mounts and used disposable files to test
write restrictions.

I packed `mariner_env` on Expanse and moved it to EC2. All 14 requested
R packages loaded. We retained 11 version differences in the record and
left the remaining Python checks open. Astra also had a private Python
environment and could use the lab's installed software in place.

We gave Astra literature search, network access, lab notes, Granola,
two-way private Slack and Claude Code for criticism. I could check the
session remotely. A dedicated Codex home kept the research settings
separate from ordinary Codex. We tested the tools from inside the
environment the investigator would actually use.

## What needed human supervision

| What happened | What we did |
|---|---|
| Native web search worked while pip and Claude couldn't resolve hostnames. | The sandbox couldn't see the resolver file behind a symlink. We granted read access to the resolver directory and verified live package installation. |
| Claude authentication and Slack sending failed for different reasons. | We gave Claude its own authenticated launcher and configured approval for the Slack send tool. I replied in the thread and the agent read my reply. The private destination was an instruction to the primary agent. |
| The research directory was writable, but Git couldn't update its index. | I granted explicit access to `research/.git` and restarted. Astra verified a write and restored the goal in the same thread. |
| Slack and web search later lost authentication. | I signed in again and resumed the session. Astra recovered 5 interrupted alignment jobs from checkpoints. Restoring the conversation and restoring the computations were separate tasks. |

The [preflight record](setup/verification/preflight.md) covers setup.
The [production communications log](../research/memory/communications.md)
records my interventions, transfers and changes of priority.

## The example I'd show the lab

**Astra made a prediction before I supplied a particular data export.**

1. Earlier analyses, including EM-seq, suggested that the difference
   between the 2 strands of a CpG might shrink in adult mutants.
   Astra [recorded its predictions](../research/memory/hypotheses.md#wgbs-age-and-granule-nuclei)
   before seeing the strand-resolved evoC measurements.
2. I supplied the targeted export. Astra checked that summing the 2
   strands recovered the earlier count fields across 211,420 CpGs.
3. The [analysis](../research/FINDINGS.md#a-prediction-tested-on-newly-supplied-data)
   reported a smaller sequence-associated strand difference in both
   selected groups, even though total modification rose in one and
   fell in the other. Show [the same-site figure](../research/verification/same_sites.pdf).
4. [A simpler model](../research/Review.html#investigations-evoc_strands-timing)
   accounts for much of the overall pattern. The adult assays share all
   24 mice in 4 pools per genotype. The result compares chemistries on
   the same animals. It can't establish a new cohort, a particular enzyme
   mechanism or what happens on an individual DNA molecule.

The prediction came after substantial exploration. I'd call this a
documented prediction on an unseen export. I wouldn't call it a
preregistered replication.

## How I can check the work

Astra split work across [specialist agents](../research/memory/delegates.md).
For example, one checked the RNA sample identities and TET expression.
Another asked whether Hi-C improved predictions beyond local activity
and genomic distance. Primary Astra had to reconcile their answers.

I also asked Astra to seek criticism from Claude. I can inspect which model actually
answered. Some requests for Opus 5.5 returned output from Opus 4.8.
The [review and response](../research/reviews/integrated/assessment.md)
show where Astra disagreed with a reviewer and what it checked.

When usage was running low, I asked Astra to [finish and audit](../research/memory/closing.md)
both our code and its own. The [correction register](../research/reviews/final/README.md)
keeps those issues separate from the discovery narrative. I also requested
a [Hi-C note](../research/paper/Hi-C-review.md) for Cole and Challana.

Two checks are worth remembering.

- The [portable check](../research/verification/README.md) used
  17 inputs, about 119 MB. The [run log](../research/logs/isolated_verification.log)
  shows that it rejected deliberately swapped EM labels in a test copy.
- The [clean export](../research/logs/complete_copy.log) recovered
  13,208 tracked files at revision `ba8728f`, checked selected estimates
  and rebuilt the offline reader byte for byte. The checks start from
  retained inputs. We didn't rerun every pipeline from raw sequencing data.

## Why I changed the question for Phase 2

By the end of Astra's first run, I had more hypotheses than I could
reasonably discuss at one lab meeting. I wanted to know which ones
changed how we understand the biology. Here's an example I can use to
explain what I mean by synthesis.

In [one analysis](../research/FINDINGS.md#similar-regional-h2ak119ub-changes-can-yield-different-chemical-outcomes),
Astra compared 25 kb regions with similar H2AK119ub increases but different
shifts in the Hi-C compartment score. After matching, the groups differed
by just 0.07 percentage points in the change in 5mCG + 5hmCG. They differed
by 1.07 points in 5hmCG alone. A measurement of how much DNA carries
either modification can miss a difference in which form it carries.

Then Astra asked how much the compartment score added to a model of the
5hmCG share. Once the model included changes in nuclear RNA, the extra
predictive information from the compartment score fell substantially.
That brought me back to Jai's question. What does each assay add once
we know what the others tell us? The overlap alone can't tell us whether
transcription or genome organization changed first.

| Phase | Assignment and evidence available at this handoff |
|---|---|
| Astra | Discovery and audit complete in the [synced research record](../research/README.md). |
| Opus 5.5 | I launched it under the same sandbox, with separate memory, Slack and its own [recovery hook](setup/hooks/load_opus_context.py). I restarted after an error. The [handoff](../research/OPUS_HANDOFF.md) records completion and links to the [report](../research/OPUS_REPORT.md). |
| Fable 5.2 | The [first review](setup/prompts/fable-review.md) asked what connects the findings and what resists a common explanation. Astra's Phase 2 handoff references Fable's opinion. |
| Astra, second pass | I submitted the [synthesis goal](setup/prompts/astra-synthesis.md) in a fresh thread. Check [status](../research/STATUS.md) for the scope of the current [synthesis](../research/SYNTHESIS.md). |
| Fable, closing review | I prepared a [second review](setup/prompts/fable-final.md) for after Phase 2. Which interpretations should we keep, qualify or withdraw in light of the new evidence? |

### Why I wanted a fresh conversation

I wanted Astra to reconsider which questions mattered. Its first session
had already developed a long list of promising follow-ups. Resuming that
conversation would have made it easy to treat the list as the assignment.

I kept the same EC2 project, data, code, audit and original thread ID.
We added a sixth document, [PHASE_2.md](PHASE_2.md), to the production
context hook. It's a reading guide organized by scientific question.
It points to earlier analyses, criticism, corrections and competing
interpretations. A fresh investigator can follow the evidence without
replaying every decision that led to it.

I considered asking Astra to form an opinion before reading Fable.
I decided to give it the full record. The question for the lab is which
explanation survives scrutiny. Agreement between models doesn't add
biological replicates.

### What earns another computation?

I asked Astra to state the claim at stake, the competing explanations
and which possible results would change its interpretation. Then ask
whether the available data can distinguish those outcomes.

For example, the first investigator proposed a more detailed model of
the strand differences. I'd be interested if that analysis could tell us
whether the observations require a strand-specific response. If the same
biological explanations survive every plausible outcome, I'd rather see
a clear account of why we can't distinguish them yet.

I asked Astra to draft the synthesis as it worked. A figure connecting
existing observations could be the most useful output of the entire run.
It could also finish early.

### How I budgeted for finishing

During the first investigation, I watched usage and asked Astra to
wrap up while there was still time to audit the work. For Phase 2,
we put that decision into the instructions and added a
[weekly usage reminder](setup/hooks/weekly_usage.py).

The distinction I want to remember is what each number measures.

| Number | What it controls |
|---|---|
| 760,000 context tokens | The configured point for automatic conversation compaction. The investigation can continue in a fresh window. |
| 40% of weekly Codex usage remaining | Start closing the investigation. Stop opening new questions, collect the agents' results and finish the synthesis backlog. |
| 30–40% remaining | The amount I hoped to keep for the week. If finishing would spend more, save the work and ask me. |

The hook checks the 7-day account window after supported tool calls,
reusing a reading for up to 5 minutes. It gives Astra a reminder.
It can't guarantee the final balance or terminate research jobs.
I asked Astra to record the wrap-up decision in its recovery files
so a context reset wouldn't restart exploration.

### What I'd ask at lab meeting

**Which explanation would we change if we took one assay out of the
analysis?** I'd start with the Hi-C and RNA example, then ask what
measurement would distinguish the explanations we still have left.

---

*Local reading note.* The vault at `~/codex-research/` contains
`research/` for the synced record, `astra-bap1/` for preparation materials
and `discussion/` for my explanations. Codex and Claude Code use
[the same discussion brief](setup/prompts/local-discussion.md).
