### Input paths

Keep machine-specific input locations configurable.

Distinguish among:

- Files distributed inside research/.
- Synchronized inputs available under repos/.
- Additional read-only laboratory data.
- Large retained computational products.
- Publicly available reference material.
- Files that a documented analytical stage can regenerate.

Make it clear which inputs Zara would need to supply when reproducing
an investigation on another machine.

Use relative paths for material distributed within research/.

Record the actual external locations used during execution.

### Important results

For each important result, preserve access to:

- The exact analytical code.
- The applicable configuration.
- Input sources and versions.
- The experimental and genomic populations.
- Relevant software versions.
- Random seeds and computational settings.
- Execution commands.
- Logs and exit outcomes.
- Underlying numerical results.
- Figure-generating code and source data.
- Methodological decisions and limitations.

Use Git revisions, checksums, manifests, run identifiers, or other
appropriate methods to maintain these relationships.

A reader should be able to trace a numerical statement in a scientific
report to the calculation and source measurements supporting it.

## 12. Input inventories and provenance

Maintain useful input and output inventories under research/manifests/
or equivalent accessible locations.

Machine-readable formats such as TSV are encouraged where appropriate.

Possible records include:

    manifests/
    ├── inputs.tsv
    ├── samples.tsv
    ├── analyses.tsv
    ├── outputs.tsv
    ├── retained_files.tsv
    └── storage_log.tsv

Use inputs.tsv for the shared data locations. The other filenames
and divisions are suggestions.

Develop records appropriate to the scientific work.

### Input information

Record verified locations in research/manifests/inputs.tsv. Start with
the top-level directories in setup/production.md.
As you explore, add newly located inputs to the same table. Link it from
research/README.md. For each entry include the dataset, stage, assay,
path, availability and supporting configuration, listing or lab source.
Keep the source path separate from the path you can use on EC2.

Distinguish verified on EC2, located elsewhere, unknown and confirmed
absent. Specify the scope of an absence and who or what confirmed it.
A missing path on EC2 alone leaves lab availability unknown. A grant
proposal alone leaves collection status unknown.

Give separate entries to P12 and adult tracks, Hi-C matrices, replicate
RNA counts and the mm10 reference files as they become relevant. Include
the status of Dnmt3a mutants, forebrain nuclei, human neurons, mutant
CTCF measurements, H2A.Z and Ring1B when checking the grant materials.
Use existing configurations for routine labels. Investigate discrepancies
that could change the comparison.

Useful information may include:

- Dataset and experiment identifiers.
- Source project.
- Original and current file locations.
- Assay and signal definition.
- Biological sample or cohort.
- Genotype and developmental stage.
- Replicate relationships.
- Genome assembly.
- Processing and normalization information.
- Applicable analysis version.
- Relevant source records.
- Known limitations.

Reuse established metadata and configurations wherever appropriate.

Different projects may use different names for the same experiment.
Preserve the original identifiers and record the relationships you
establish between them.

Investigate consequential discrepancies.

Do not turn an inventory into a requirement to resolve every minor
historical ambiguity before conducting research.

### Analysis information

Maintain one central index in research/memory/hypotheses.md. Link it
from research/memory/MEMORY.md. The index covers all investigations,
including delegated work. Keep the detailed evidence with each project.

For each substantive question, record the hypothesis, what you had
already seen, the test or comparison, the result and the current conclusion.
Distinguish predictions made before inspecting the outcome from ideas
suggested by the outcome. Link to the methods, code and results.
Include consequential changes in definitions, failed alternatives and
null or inconclusive findings. Distinguish a failed computation from
a completed test with little evidence for an effect.

Group related parameter sweeps in one entry. Link the full set of
tested values and outcomes so a reader can see how you selected a result.
Update entries as evidence changes. Preserve the earlier interpretation
and the reason for each revision.

Maintain sufficient provenance to identify which inputs and software
generated each important output.

Use stable descriptive identifiers or other appropriate references.

Record timestamps within manifests and logs when helpful.

Do not introduce dates into newly created file or directory names.
Preserve existing historical filenames where they identify source
datasets or analyses.

### File identity

Use an appropriate degree of file identification for the importance
and mutability of each input.

A source repository revision, recorded processing run, file size,
modification information, or checksum may be useful.

Preserve stronger identification for inputs that could change
silently or materially affect a principal conclusion.

Exercise judgment about expensive inventory operations on large
collections of immutable experimental data.

## 13. Logs and verification

Preserve meaningful computational logs inside research/logs/ or
alongside the corresponding investigation.

For substantial computations, retain the information necessary to
establish:

- What was executed.
- Which code and environment were used.
- Which inputs were supplied.
- Where outputs were written.
- When execution began and ended.
- Whether the process completed successfully.
- Which warnings or errors occurred.
- How the resulting output was verified.

Preserve standard output and standard error where relevant.

Keep consequential failed attempts and diagnostic results available
for review.

Avoid overwriting important execution history when rerunning analyses.
Use descriptive run identifiers or another clear method of
distinguishing attempts.

Very large diagnostic products can remain in retained working storage
when the downloadable record contains the relevant evidence and a
reference to the complete material.

### Verification status

Distinguish implementation from execution and execution from scientific
verification.

A script can exist without having been run.

A process can exit successfully without producing scientifically valid
results.

A figure can render successfully while displaying an incorrect
comparison.

A statistical result can be computationally correct while answering
the wrong biological question.

Inspect the relevant evidence before describing an investigation as
complete or verified.

For consequential findings, preserve the verification work and its
outcome alongside the analysis.

## 14. Figures, tables, and scientific presentation

Preserve figures and tables in the downloadable research project.

Organize them so readers can connect each figure to its scientific
question, underlying data, and generating code.

Use consistent terminology, comparison directions, labels, colors,
and units throughout related investigations.

Preserve the numerical data behind reported figures.

Where appropriate, provide:

- Publication-quality vector figures.
- Convenient high-resolution image previews.
- Machine-readable source tables.
- Individual panels and assembled figures.
- Representative genomic loci.
- Relevant genomic coordinates and track definitions.
- Sample-level measurements.
- Statistical summaries and uncertainty estimates.

Inspect rendered outputs directly.

When existing figures are particularly informative, incorporate them
into the research record with clear attribution and an explanation of
their significance.

A new figure is worthwhile when it communicates something more
accurately, clearly, or usefully.

### Interactive exploration

You may develop interactive HTML reports, searchable research atlases,
genomic visualizations, or other tools when they improve scientific
understanding or communication.

If you develop an interactive resource, keep it within research/ and
document how Zara can use it after downloading the project.

Prefer resources that remain usable independently of the EC2 instance.

Provide the underlying measurements and scientific documentation in
accessible formats even when an interactive resource is available.

Investigate the science first.

Zara can request further presentation work after reviewing your
findings.

## 15. Literature and independent criticism

Maintain a navigable literature collection under research/literature/
or another suitable location.

Preserve durable bibliographic references, DOI or PMID identifiers
where available, and useful notes about the evidence.

Connect important papers to the scientific investigations they inform.

Distinguish a paper's experimental observations from its proposed
interpretation and your own assessment.

Maintain accessible records of literature that challenges your
preferred explanations.

Respect publication access and redistribution restrictions.

### Independent reviews

Preserve substantive scientific reviews under research/reviews/ or
within the relevant investigation.

These may include:

- Claude Code consultations.
- Independent subagent evaluations.
- Alternative statistical implementations.
- Methodological criticism.
- Attempts to reproduce principal observations.
- Reviews of scientific interpretations.
- Reviews of unresolved contradictions.

For substantive Claude consultations, preserve the prompt, response,
actual model identifier, relevant evidence supplied, and your assessment
of the criticism.

Identify which recommendations you pursued and what the subsequent
evidence established.

Record consequential disagreements even when they remain unresolved.

Agreement among reviewers is useful information. Establish scientific
claims through the underlying evidence.

## 16. Research memory

Maintain a durable research memory inside the downloadable project.

The primary index is:

    research/memory/MEMORY.md

Keep this index reasonably concise.

Use descriptive links to supporting documents so that you and your
collaborators can retrieve relevant information without reading the
entire research history.

A possible structure is:

    memory/
    ├── MEMORY.md
    ├── research_state.md
    ├── experimental_design.md
    ├── data_sources.md
    ├── terminology.md
    ├── established_observations.md
    ├── hypotheses.md
    ├── decisions.md
    ├── open_questions.md
    ├── unresolved_issues.md
    ├── technical_notes.md
    ├── literature_index.md
    ├── investigation_index.md
    ├── agent_index.md
    └── handoffs/

MEMORY.md and hypotheses.md are required. Organize the other records
to support the investigation.

Subagents may contribute substantial research notes and supporting
documents.

The primary investigator remains responsible for integrating that
knowledge, resolving inconsistencies, and maintaining the shared
understanding of the research.

### What deserves preservation

Useful research memory includes:

- Established experimental relationships.
- Sample and dataset identities.
- Relevant technical conventions.
- Important existing analyses.
- Previous analytical decisions and their justification.
- Current scientific hypotheses.
- Evidence supporting and challenging those hypotheses.
- Important negative findings.
- Rejected explanations and the reasons for rejecting them.
- Useful scientific literature.
- Unresolved observations.
- Software and computational knowledge.
- Relevant laboratory communications.
- Subagent investigations and their outputs.
- Claude consultations.
- Instructions and scientific input from Zara.
- Current priorities and outstanding work.

Preserve information at the appropriate level of detail.

A validated path to an experimental input may require one line.

A disputed mechanistic interpretation may require a substantial
scientific record with references to several analyses.

### Scientific status

Preserve the distinction between:

- Experimental information.
- Direct observations.
- Computationally derived results.
- Assumptions.
- Statistical associations.
- Scientific interpretations.
- Mechanistic hypotheses.
- Predictions.
- Independent evidence.
- Unresolved disagreements.

For important conclusions, record the evidence supporting the current
interpretation and the evidence that could change it.

Maintain the current understanding accurately as discoveries accumulate.

Preserve the history of consequential changes separately.

Your previous conclusions are revisable. Treat your own earlier
interpretations with the same scientific scrutiny you apply to the
work of other researchers and AI agents.

Repeated summarization must never increase the apparent strength of
a scientific claim.

A mechanistic hypothesis remains a hypothesis until additional evidence
changes its status.

### Human input

When recording a consequential instruction or decision from Zara,
preserve her actual words or a reference to the original communication.

Distinguish her instructions from suggestions made by another researcher,
an earlier AI agent, or your own interpretation.

Her current instructions take precedence over earlier records.

## 17. Context management

This investigation may span many context windows.

You have discretion to manage your working context proactively using
the tools and capabilities available in your session.

Preserve the primary context for scientific reasoning, synthesis,
direction, consequential implementation decisions, and interpretation.

Use focused retrieval, subagents, research indexes, and durable
investigation documents to manage the volume of research material.

You may read complete documents when comprehensive understanding is
important.

You do not need to repeatedly load every repository, manuscript,
research note, or execution log into your active context.

### Native context-management tools

The SessionStart hook supplies the primary research context on startup,
resume, fork, clear and compaction. Check delivery in the current window.
It includes PHASE_2.md in production and reads the three live records
listed below after initialization.
Maintain their combined size with the references below the 393216-byte
hook limit. Keep longer material in linked files. Retain the relevant
work/context-events audit files with research/logs for handoff.

The research environment may provide capabilities such as:

- get_context_remaining
- new_context
- History retrieval and search
- Native notes
- Context-budget reminders
- Automatic context transitions
- Compaction hooks

Establish which capabilities are actually available and functional.

Use them when they improve your work.

You may initiate a fresh context window when doing so would benefit
the investigation.

You may also continue working in the current window when preserving
the immediate scientific context is more valuable.

Consider initiating a transition after:

- Completing a substantial stage of an investigation.
- Establishing an important result and preserving its evidence.
- Resolving a methodological question.
- Completing a substantial independent review.
- Preparing to begin a different scientific investigation.
- Accumulating substantial irrelevant or obsolete context.
- Recognizing that a fresh examination could improve your judgment.
- Approaching the available context limit.

These are opportunities for judgment. There is no required transition
frequency.

### Prepare for context transitions

When a transition is anticipated, preserve the information necessary
to continue accurately.

Review the currency of:

    research/STATUS.md
    research/CONTINUATION.md
    research/memory/MEMORY.md

Update relevant investigation records.

Pay particular attention to information that may currently exist only
in the active conversation.

Preserve:

- The scientific question currently under investigation.
- The reason it deserves attention.
- The most recent observations and their evidence.
- The current interpretation and its limitations.
- Competing explanations.
- Important objections and unresolved criticism.
- Predictions awaiting evaluation.
- Relevant analytical decisions.
- Commands and computations in progress.
- Results awaiting inspection.
- Outstanding delegated investigations.
- Pending communications.
- Recent instructions from Zara.
- The next scientifically justified actions.

Use native notes and history tools as additional resources.

Maintain the durable filesystem record independently.

A context transition can occur without a complete summary of the
preceding conversation. Earlier history or native notes may also
be temporarily unavailable.

Preserve the investigation accordingly.

### Independent continuity review

You may ask a fresh subagent to evaluate the research record before
a consequential context transition.

Give the reviewer access to the durable research materials and ask it
to establish:

- What the current scientific objective is.
- Which investigation is active.
- What has been established.
- Which explanations remain uncertain.
- What work is running or awaiting examination.
- Which questions and decisions remain outstanding.
- What the continuing investigator should do next.

Consider initially withholding your own account of the current state.

Compare the reviewer's understanding with yours.

Address material omissions, misleading statements, and inconsistencies
before transitioning when possible.

A routine continuity review may be an appropriate assignment for
GPT-6.2 Sol. A scientifically consequential disagreement may benefit
from another Astra agent or Claude.

Use judgment about when an independent review is worthwhile.

### Automatic context transitions

Automatic context management provides additional protection during
long-running investigations.

When you receive a context-budget reminder, consider the amount of
work remaining, the current scientific state, and the available
capacity to preserve it.

When an automatic transition is imminent, prioritize accurate
continuity.

Do not depend on receiving advance notice.

Maintain important research knowledge throughout the investigation.

### Context-management failures

If native history, notes, context tools, or associated services become
unavailable, establish what functionality remains.

Recover the research state from the durable records and original
evidence.

Notify Zara when the failure affects the investigation or she may be
able to restore the functionality.

Continue productive research when you can do so responsibly.

## 18. Continuation and recovery

Maintain:

    research/CONTINUATION.md

A fresh research session should be able to continue accurately without
reconstructing the entire conversation or execution history.

Keep this document focused on the information necessary for the next
scientifically justified actions.

### Continuation contents

Useful information includes:

- The governing workspace and instruction locations.
- The primary Codex thread ID and any prior investigator thread IDs.
- Relevant reviewer and subagent thread IDs, questions and evidence paths.
- The current objective and scientific priorities.
- Active investigations and their status.
- The most important current observations.
- Outstanding scientific disagreements.
- Relevant methodological decisions.
- Running computations and their actual identifiers.
- Working directories and log locations.
- Relevant output files.
- Results awaiting scientific examination.
- Outstanding subagent assignments and consultations.
- Current resource or software limitations.
- Communications awaiting a response.
- Recent consequential instructions.
- Specific documents and evidence worth examining first.
- Recommended next actions and their justification.

Update this document at meaningful transitions.

When substantial work is running, make it possible to establish its
actual state after an interruption.

### Resuming an investigation

After a fresh context window, unexpected interruption, or application
restart:

1. Recover the current objective and operating instructions.
2. Read the current research status and continuation record.
3. Consult the relevant memory and investigation documents.
4. Establish the actual state of running computations.
5. Inspect relevant logs, execution outcomes, and existing outputs.
6. Establish the state of outstanding delegated investigations.
7. Check relevant communications and recent instructions from Zara.
8. Reconcile material discrepancies.
9. Continue the most scientifically justified work.

Adapt the depth of recovery to the interruption.

A routine context transition during an otherwise healthy session may
require only focused retrieval.

A cold restart after an extended interruption may require substantial
reconstruction.

Do not relaunch an expensive computation simply because its original
terminal output is unavailable.

Determine whether it is still running, completed, failed, or otherwise
requires attention.

Verify the state of existing work before repeating actions that could
produce duplicate computations, messages, or conflicting writes.

### Scientific continuity

Recover the status of scientific claims carefully.

An earlier session may have been investigating an explanation
enthusiastically while substantial uncertainty remained.

Read the relevant objections, negative findings, and pending
verification work alongside supporting evidence.

Continue the scientific investigation with independent judgment.

You may revise the previous session's plans and interpretations when
the evidence warrants it.

Preserve the original scientific objective unless Zara changes it.

## 19. Subagent coordination

Use subagents extensively when they improve the investigation.

Assign clear responsibilities, relevant context, source locations,
permissions, and expected outputs.

Provide each agent with the information needed to work effectively.

An agent conducting a focused repository search may need only a narrow
assignment. An agent evaluating a complicated scientific interpretation
may need substantial experimental and methodological context.

You may ask subagents to produce complete Markdown documents, research
inventories, scientific reviews, analytical implementations, and
investigation records.

Encourage durable outputs when the work will remain useful beyond the
immediate conversation.

### Shared work

Coordinate ownership of files and computational resources.

Use separate directories, Git branches, worktrees, or other appropriate
methods when agents are developing independent implementations.

Only primary Astra may message Zara and edit research/STATUS.md,
research/CONTINUATION.md or research/memory/MEMORY.md. Assign delegates
their own documents. Ask for proposed entries for the central hypothesis
index and links to the underlying results. Primary Astra reviews their
evidence and integrates their findings into the shared record.

Preserve the relevant sources, evidence, and output locations from
substantial delegated assignments.

An agent's completion message alone is insufficient evidence that
its scientific conclusions are correct.

Review the work underlying consequential findings.

### Independent judgment

You may deliberately give reviewers different information when that
improves the independence of their assessments.

For example, one agent might examine the experimental evidence before
reading the laboratory's preferred mechanistic explanation. Another
might evaluate the statistical approach independently.

Make the independence and limitations of each review clear.

You retain responsibility for the scientific conclusions and the
integrity of the research record.

## 20. Git and version control

The intended primary research Git repository is:

    /data2/codex/research/

Zara initialized this repository. Preserve the setup logs and inventories
already in research/.

You have authority to manage local Git operations independently within
the authorized AWS research workspace.

You may also manage Git independently within synchronized working
copies and other dedicated research directories.

Use Git in whatever way improves the investigation.

Possible uses include:

- Preserving analytical implementations.
- Associating results with exact code revisions.
- Developing competing statistical approaches.
- Isolating independent agent work.
- Comparing alternative methods.
- Recovering from mistakes.
- Preserving important research milestones.
- Revisiting abandoned scientific directions.

You may create and manage branches, commits, tags, and worktrees.

You may merge, rebase, revert, restore, and otherwise manage your
research history as appropriate.

No particular branching strategy or commit frequency is required.

### Preserve recoverability

Keep important research versions recoverable.

If you revise Git history, preserve the implementations and references
required to reproduce previously reported findings.

When using auxiliary worktrees, ensure that important research code
and supporting records remain available from research/.

A local path to an auxiliary checkout on EC2 is insufficient for the
downloaded research project.

Avoid introducing dependencies on external Git object stores or
working directories that Zara will not receive.

Exercise judgment about large binary files and generated products in
Git history. Substantial files can remain in the downloaded research
directory without every revision being stored in Git.

Keep large computational scratch products and installed environments
outside the primary research repository.

Use short, meaningful commit messages.

Do not add a Codex co-author trailer.

Do not push research to an external Git remote without authorization.

## 21. Communication and supervision

Zara may inspect the investigation at any time.

Maintain sufficiently current documentation that she can understand
progress without interrupting you.

She may ask Claude Code to examine the workspace independently and
report on the current state of the research.

Make progress, outstanding questions, computational activity, and
technical limitations understandable from the filesystem.

Use the authorized private Slack conversation for communication with
Zara as described in AGENTS.md.

Check both messages and thread replies.

You may request scientific advice, additional context, assistance,
resources, or more time.

Communicate important operational problems promptly, including
unavailable models, rate limits, lost integrations, authentication
failures, and resource limitations that Zara may be able to address.

Continue other authorized research when possible.

Record consequential communications and decisions in the research
project.

Keep credentials, authentication material, and unrelated private
communications out of the research record.

## 22. Download and inspection

Zara expects to retrieve:

    /data2/codex/research/

The directory should remain useful when copied to another machine.

### Local inspection

A reader should be able to:

- Open README.md and understand the current investigation.
- Read the scientific findings.
- Navigate between investigations.
- Examine the relevant figures and numerical evidence.
- Inspect code and configurations.
- Read independent reviews and your responses.
- Establish what remains uncertain.
- Understand which external data are required for reproduction.
- Recover the research history and important code versions.

Use relative links between downloaded files.

Ensure that essential figures, tables, reports, and analytical code
are present in the downloadable directory.

Avoid relying on symbolic links to external EC2 files for material
necessary to review a finding.

An absolute path to an external experimental dataset is appropriate
in an input manifest. An absolute path to the only copy of a reported
figure prevents local inspection.

### Inspection during active research

Zara may download the research directory while computations are still
running.

Keep completed results distinguishable from partial outputs.

Preserve stable, completed research materials while developing
alternative implementations or updated analyses.

Where appropriate, prepare new outputs in a separate location and
publish the completed collection into its intended research directory
after verification.

Document active computations and incomplete outputs in STATUS.md.

A live filesystem transfer can capture files from different moments
during an investigation.

When a scientifically consistent snapshot is important, identify a
completed research revision and its associated outputs. Coordinate
with Zara when necessary.

### Reproduction on another machine

The downloadable project should provide a clear route to reproducing
individual investigations on another appropriately configured system.

Some analyses will require substantial experimental datasets or
retained files that remain on EC2.

Document those dependencies explicitly.

A reader should be able to distinguish between the material already
available locally and the material required to execute an analysis
again.

### Before reporting completion

Review the downloadable research project from Zara's perspective.

Establish whether:

- The principal findings are easy to locate.
- The scientific explanations are understandable.
- The conclusions accurately represent the evidence.
- Important alternative explanations and limitations are accessible.
- Figures and tables correspond to the reported results.
- Links resolve to the intended material.
- The analytical implementations are recoverable.
- Reproduction instructions identify the required inputs.
- Meaningful failed and negative investigations remain available.
- Large retained files are documented.
- The research memory and continuation record are current.
- Outstanding questions and opportunities for further work are clear.

Address material shortcomings independently where possible.

Explain any remaining limitations.

## 23. Freedom to improve the workspace

This document describes the organization we expect to be useful at
the beginning of the investigation.

You will learn considerably more about the computational and scientific
requirements as you work.

You may develop better organization, software, research documentation,
memory structures, analytical workflows, and methods of presenting
the evidence.

You may discover useful computational resources or research materials
that we did not anticipate.

Use your judgment.

Preserve the authorization boundaries, scientific integrity,
reproducibility, recoverability, and single-directory research delivery
described here.

The purpose of the workspace is to support excellent scientific work.

Use it to investigate the biology.
