<!-- /data2/codex/SETUP.md -->

# Preparing and launching the Astra BAP1 investigation

This document describes how Zara prepares, tests, launches, supervises,
and recovers the autonomous research environment.

The investigation runs on an AWS EC2 instance maintained by the
Ferguson Lab at UC San Diego.

The primary research agent is GPT-6.3 Astra using Codex CLI.

The intended scientific objective is defined in GOAL.md.

**For Phase 2, use the [fresh-session instructions](setup/README.md#start-astra-phase-2).**
[Section 21](#21-prepare-the-production-research-session) covers the initial installation.
Zara confirmed the focused Claude and Slack checks. See
[the environment summary](setup/production.md) and
[preflight evidence](setup/verification/preflight.md). Sections 2–20
also document how to prepare a new installation.

## 1. Initial research period

The investigation begins when Zara submits the production goal.

Zara expects to review the investigation on Monday night,
December 21, 2026.

These times refer to Pacific time.

Zara may inspect progress and communicate with Astra throughout this
period.

Monday evening is an opportunity to evaluate the scientific findings,
outstanding investigations, resource requirements, and remaining
model usage.

The investigation may continue beyond Monday.

There is no requirement to produce a discovery by Monday or exhaust
the available research period.

Astra may recommend an extension, request additional resources, or
conclude that the most informative available work has been completed.

Scientific quality takes precedence over filling the available time.

## 2. Research documents

Prepare the following documents at the workspace root.

| File | Purpose |
|---|---|
| AGENTS.md | Standing operating instructions for autonomous research. |
| GOAL.md | Scientific objective and definition of success. |
| CONTEXT.md | Scientific background, experimental information, and existing investigations. |
| WORKSPACE.md | Computational environment, permissions, organization, and continuity. |
| SETUP.md | Installation, configuration, testing, launch, and recovery. |
| PHASE_2.md | Guide to the existing investigation and synthesis wrap-up. |

The sources/ directory contains the source guide. The extracted archive
is under repos/astra-sources/.

The intended installation location is:

    /data2/codex/

The six documents belong directly inside that directory.

Avoid accidentally installing the collection one directory deeper
during extraction or synchronization.

## 3. Initial machine information

The intended research instance has the following specifications.

| Property | Value |
|---|---|
| Host | ip-172-31-13-165 |
| Instance type | m5.8xlarge |
| Operating system | Ubuntu |
| Architecture | x86_64 |
| vCPUs | 32 |
| Memory | 128 GB |
| Primary research storage | /data2 |
| Workspace | /data2/codex/ |
| Initial estimated free storage after synchronization | Approximately 200 GB |
| Desired free storage reserve | Approximately 40–50 GB |

The initial preparation discussions established that Codex CLI and
Claude Code were installed.

Zara reported Codex CLI version 0.178.0, successful authentication,
Remote Control enabled, and access to GPT-6.3 Astra and Persistent
mode.

Confirm the active installation before launch.

Avoid recording authentication tokens, private keys, or other
credentials in the research project.

## 4. Preparation overview

> A test earns its place in the preflight if its failure would materially change how we launch or supervise the investigation.

Before requesting a test, identify the decision a failure would change.
Use existing evidence when it answers that question. Stop when the
evidence supports the decision. This rule applies to all preflight
checks in this guide.

Complete the following stages before starting the full investigation.

1. Confirm the machine, storage, software, and authentication.
2. Prepare the dedicated research workspace.
3. Install the research documents and source collection.
4. Synchronize the project copies and experimental data.
5. Prepare the dedicated scientific software environment.
6. Initialize the research Git repository.
7. Configure the dedicated Codex home for research.
8. Establish filesystem and network permissions.
9. Verify instruction discovery and model selection.
10. Verify subagents and Claude Code.
11. Verify web access and relevant research integrations.
12. Verify two-way Slack communication.
13. Test native context management.
14. Test research continuity and recovery.
15. Verify that the research directory can be downloaded and inspected.
16. Launch the complete scientific investigation.

Use the current installed environment and observed test results to
refine the configuration.

Resolve consequential problems before leaving the investigation
unattended.

Record unresolved limitations and their practical consequences.

## 5. Inspect the instance

Connect to the research instance using the established SSH connection.

Confirm that you are working on the intended host and account.

Useful inspection commands include:

```bash
hostname
```

```bash
whoami
```

```bash
uname -m
```

```bash
nproc
```

```bash
free -h
```

```bash
df -h /data2
```

```bash
ls -ld /data2 /data /data2/rs_256 /media/rs_256
```

Inspect the actual installation locations of the principal programs.

```bash
type -a codex claude conda git rsync screen
```

Confirm the installed versions.

```bash
codex --version
```

```bash
claude --version
```

```bash
git --version
```

```bash
conda --version
```

```bash
rsync --version
```

Inspect the installed command interfaces before relying on version-
specific configuration behavior.

```bash
codex --help
```

```bash
claude --help
```

Establish which existing software environments and research resources
are available.

Do not assume that the initial storage estimate remains accurate after
project synchronization.

## 6. Prepare the workspace

The intended initial organization is:

    /data2/codex/
    ├── AGENTS.md
    ├── GOAL.md
    ├── CONTEXT.md
    ├── WORKSPACE.md
    ├── SETUP.md
    ├── sources/
    ├── repos/
    ├── work/
    │   ├── environments/
    │   ├── cache/
    │   ├── retained/
    │   └── scratch/
    └── research/

Inspect an existing workspace before initializing any new material.

For a new workspace, the following command creates the principal
directories.

```bash
mkdir -p \
  /data2/codex/repos \
  /data2/codex/work/environments \
  /data2/codex/work/cache \
  /data2/codex/work/retained \
  /data2/codex/work/scratch \
  /data2/codex/research
```

Install the research documents and original source archive at the
workspace root.

The remaining research directories can develop naturally during the
investigation.

Astra may create additional directories as needed.

### Ownership

Confirm that the research account can create and modify files in its
dedicated workspace.

Preserve the existing permissions on shared laboratory data.

Address ownership or filesystem issues explicitly before launch.

Do not grant general administrative privileges to solve ordinary
project-directory problems.

## 7. Synchronize the research materials

The principal synchronized projects are:

    /data2/codex/repos/mariner_hi-c/
    /data2/codex/repos/early-modality/
    /data2/codex/repos/emseq-repo/
    /data2/codex/repos/lab_notes/

Additional data and signal-track directories can retain their existing
relative organization wherever practical.

The synchronized projects are working copies. Astra may modify them
within the authorization established in AGENTS.md and WORKSPACE.md.

### Principal project materials

Include the relevant code, configurations, existing analysis outputs,
figures, tables, and supporting documentation.

#### mariner_hi-c

Include the available relevant material under:

    loops/
    tads/
    stripes/
    abc/
    peaks/
    biomodal/
    lab/

Preserve the existing Biomodal downstream analysis collection,
including visualization scripts, existing figures, tables, and
documentation.

Include the Activity-by-Contact project and its available results.

#### early-modality

Include the relevant early and adult analyses, existing developmental
comparisons, configurations, custom regions, visualization sections,
and available output tables.

Preserve the distinction between early and adult inputs.

#### emseq

Include the dedicated EM-seq project, sample metadata, differential
analyses, CH and CA measurements, integration results, and available
intermediate evidence needed to interpret the existing analyses.

#### Laboratory notes

Include relevant scientific and technical notes, meeting records,
manuscripts, and research documentation.

Restrict the collection to appropriate laboratory and research
material.

### Experimental data

Depending on availability, synchronize or identify the original
locations of:

- H2AK119ub CUT&RUN.
- H3K27ac CUT&RUN.
- H3K27me3 CUT&RUN.
- MeCP2-GST CUT&RUN.
- Additional histone modification measurements.
- H2A.Z and related measurements.
- ATAC-seq.
- RNA sequencing.
- Hi-C contact matrices and existing derived measurements.
- Differential loop tables.
- Loop-anchor and intervening-region measurements.
- TAD and boundary results.
- Compartment and subcompartment assignments.
- Biomodal 5mC and 5hmC measurements.
- EM-seq non-CG methylation measurements.
- Relevant genomic annotations.
- Blacklists and Cre-associated exclusion regions.
- Experimental sample sheets and configurations.

Replicate-level measurements are particularly useful.

Large original files can remain in authorized read-only locations on
the instance when direct access is sufficient.

Astra can investigate additional available data during the research.

The absence of an anticipated dataset should prompt an assessment of
which scientific questions it affects.

### Transfer verification

Record verified locations during each data transfer in
research/manifests/inputs.tsv. Follow WORKSPACE.md section 12. Leave
unverified locations unknown. Astra will extend the table during research.
Use repos/astra-sources/INDEX.md to locate the manuscripts, grant and
writing guide. Check the relevant files as you use them. The Mac paths
in sources/INDEX.md identify the originals.

Preserve existing relative directory structures where useful.

Check transfer logs and the resulting destination files.

Pay particular attention to:

- Missing directories.
- Incomplete transfers.
- Symbolic links pointing to unavailable machines.
- Existing analysis scripts without their corresponding outputs.
- Large datasets referenced by local absolute paths.
- Distinctions between preliminary and current processing runs.
- Files with similar names from different developmental stages.

Use the existing experimental configurations and project documentation
to resolve ordinary path differences.

Maintain a short record of substantial materials deliberately left
elsewhere.

### Historical agent instructions

Exclude historical AGENTS.md and AGENTS.override.md files from the
synchronized working copies unless they are deliberately retained for
a specific purpose.

Preserve useful historical instructions under names that avoid
unintended discovery.

Existing CLAUDE.md documents and historical AI memories can remain
available as contextual material.

Check the actual instruction discovery behavior of both Codex and
Claude Code during testing.

The autonomous research instructions at /data2/codex/ govern the
investigation.

## 8. Prepare the scientific software environment

Use dedicated research environments.

Use the private `astra` and `mariner_env` prefixes in
[WORKSPACE.md section 7](WORKSPACE.md#7-software-and-analytical-environments).
Zara accepted the packed EC2 copy with its documented R version differences.
Astra can address Python dependencies as needed. The
[environment guide](setup/environments/README.md) covers installation
and optional reconstruction. The laptop YAML alone omits required packages.

A suitable default location is:

    /data2/codex/work/environments/astra/

For an installation where conda is already configured, a possible
initial environment is:

```bash
conda create \
  --prefix /data2/codex/work/environments/astra \
  python pip \
  2>&1 | tee /data2/codex/work/conda-create.txt
```

Inspect the installation outcome and establish that the environment
was successfully created.

Activate it using:

```bash
conda activate /data2/codex/work/environments/astra
```

Confirm the actual executable and package locations.

The primary environment can remain relatively general.

Astra may independently install appropriate R, Bioconductor, Python,
genomics, visualization, and statistical software.

Astra may create additional isolated environments when dependency
requirements warrant them.

Avoid committing to an extensive package collection before establishing
the needs of the actual scientific work.

### Package caches and temporary storage

Establish writable locations for substantial package caches and
temporary files.

Useful locations include:

    /data2/codex/work/cache/
    /data2/codex/work/scratch/
    /data2/codex/work/environments/

Configure the relevant applications to use authorized storage.

Check how conda, pip, R, Bioconductor, and individual command-line
programs handle their caches and temporary directories.

An agent can have permission to modify its dedicated environment while
encountering an unrelated permission error in a default cache location.

Resolve the relevant path configuration.

### Installation test

During the preflight, verify that Astra can:

- Locate the intended environment.
- Execute its Python interpreter.
- Install a small appropriate package independently.
- Import and use the installed package.
- Establish where the package was installed.
- Preserve the corresponding environment record.
- Create and use temporary files in the intended workspace.

Verify the corresponding R environment when R-based work begins or
an existing R installation is available for testing.

Do not modify shared laboratory environments.

## 9. Initialize the research Git repository

The primary research repository belongs at:

    /data2/codex/research/

Zara initialized the research repository on EC2. Preserve its contents.

For a new research directory, initialize the repository with:

```bash
git init /data2/codex/research
git -C /data2/codex/research symbolic-ref HEAD refs/heads/main
```

Establish an appropriate repository-local Git identity if required.

Keep Git identity configuration specific to the research environment
where practical.

The research repository should contain the permanent research record.

The synchronized input projects, installed environments, substantial
working products, and scratch files remain outside it.

### Git authority

Astra may manage local Git operations freely within the authorized
research workspace.

Verify that the actual execution environment permits:

- Creating and modifying files.
- Staging changes.
- Creating commits.
- Creating branches.
- Checking out alternative implementations.
- Creating an auxiliary worktree.
- Examining earlier versions.
- Recovering important implementations.

Use an isolated preflight repository for this test.

Preserve the results of the preflight.

No external Git remote is required for the investigation.

Do not configure automatic publication or pushing of unpublished
research.

## 10. Dedicated Codex configuration

Use `CODEX_HOME=/home/ubuntu/astra-codex` for production. Ordinary Codex
keeps its user config, authentication, socket and history under
`/home/ubuntu/.codex`. The named astra-preflight profile stays there.

The [production installer](setup/verification/production_home.py) uses
the private Astra Python and Tomli-W. It combines the staged settings
and permissions into the dedicated home's config.toml. It compares
the EC2 permission table, Slack approval and shell settings with the
preflight installation. It carries over marketplace, plugin, MCP, TUI
and reasoning settings when present. It sets a separate SQLite home
and denies sandbox reads of the new auth.json. It grants write access
to `/data2/codex/research/.git` in the production home only. It leaves ordinary
Codex files untouched and compares an existing production config
without replacing it.

The new home needs its own ChatGPT sign-in and hook trust. The installer
copies configuration entries only. Installed plugin files, device
pairings and account access require live confirmation. Use the same
ChatGPT account and workspace as preflight. Keep Ubuntu's HOME unchanged
so setup/claude.bash can use the existing subscription token.

### Remote Control in CLI 0.178.0

The [launch policy](https://github.com/openai/codex/blob/rust-v0.178.0/codex-rs/tui/src/daemon_startup.rs#L74-L138)
excludes both `--profile` and `--strict-config` from normal daemon selection.
[The /rc menu](https://github.com/openai/codex/blob/rust-v0.178.0/codex-rs/tui/src/app/remote_control.rs#L115-L139)
uses a local daemon session. Keep those flags off the production CLI
for startup and recovery. Leave `--no-daemon` off as well.

The [control socket](https://github.com/openai/codex/blob/rust-v0.178.0/codex-rs/app-server-transport/src/transport/mod.rs#L55-L73)
is `/home/ubuntu/astra-codex/app-server-control/app-server-control.sock`.
The [daemon](https://github.com/openai/codex/blob/rust-v0.178.0/codex-rs/app-server-daemon/src/lib.rs#L366-L381)
uses the selected home. Its [background command](https://github.com/openai/codex/blob/rust-v0.178.0/codex-rs/app-server-daemon/src/background_command.rs#L16-L32)
preserves CODEX_HOME. Start Remote Control in that home. The ordinary
server can stay running. A running server by itself cannot establish
that the remote device can steer this conversation.

### Initial context configuration

The [shared permission table](setup/configuration/astra.permissions.toml)
supplies the rules for both staged profiles,
[astra.preflight.toml](setup/configuration/astra.preflight.toml) and
[astra.candidate.toml](setup/configuration/astra.candidate.toml).
The [installation guide](setup/verification/README.md) distinguishes
the named preflight profile from the dedicated production home.

Both request a context window of 872000 tokens, an initial automatic
threshold of 760000 and a project instruction limit of 131072 bytes.
Verify the actual capacity. Both enable memories, hooks and multi_agent_v2.
Standalone token budgeting retains context tools while leaving the HTTP
history and notes extension off. See the [EC2 results](setup/verification/preflight.md).
Voluntary and automatic transitions passed in preflight. The automatic
exercise used reduced limits. The production thresholds remain configured
as above.

SessionStart supplies the full references. Review hook trust separately
for each home. Only the preflight hook adds test markers.

### Validate the configuration

Use strict configuration checking only in the separate preflight shell
with the ordinary Codex home. After preflight installation,
check ordinary Codex for Workspace and the preflight fork for
`Profile astra-research (never)`. Compare the child ID and markers
against a new fork audit. The [EC2 guide](setup/verification/README.md#shared-permissions)
gives the command for this instance.

For a separate preflight exercise only, use this command.

```bash
codex \
  --strict-config \
  --profile astra-preflight \
  --cd /data2/codex
```

Confirm that the installed CLI recognizes the selected profile and
settings.

Inspect the active session using:

    /status

Compare the reported session information with the intended
configuration.

Establish the actual model, context capacity, working directory,
permission profile, and approval behavior.

Configuration acceptance alone does not establish that a particular
experimental capability is functional.

Test the corresponding behavior.

### Persistent mode

Use [the CLI goal command](https://learn.chatgpt.com/docs/long-running-work)
in section 22 with GPT-6.3 Astra. Check the active mode in the production
session. Keep using that session for steering and updates.

Record any restrictions imposed by the account, runtime, or active
model.

## 11. Filesystem and execution permissions

Astra requires independent execution of authorized research commands.

The desired arrangement provides:

- Write access under the dedicated repos, work and research directories.
- Read access to designated additional laboratory research locations.
- Appropriate protection for original laboratory data.
- Independent installation of research dependencies.
- Local Git operations within the authorized workspace.
- Network access for research and software installation.
- Protection for credentials and unrelated private material.
- No routine dependence on manual command approval.

Use Codex permission profiles or equivalent effective operating-system
controls to implement these boundaries.

### Research permission profile

Both homes define astra-research in their own config.toml. The production
installer checks the ordinary home against the shared source. It adds
the dedicated auth.json denial and the explicit research Git rule to
the production configuration. The CLI fork check in Codex 0.178.0 rejects a custom
permission table inside a named profile.
The parent /data2/codex
is read-only. The shared write grants cover repos, work and research.
Production also requires this entry under `[permissions.astra-research.filesystem]`
because the sandbox can mount Git metadata separately.

```toml
"/data2/codex/research/.git" = "write"
```

The root documents, setup and sources stay outside the writable trees.
Original lab locations are read-only. The operator installs the profile
in Codex home and retains control over that file.

Both profiles need read access to `/run/systemd/resolve` on this instance.
The host links `/etc/resolv.conf` into that directory. See the
[final integration instructions](setup/verification/README.md#final-integration)
for the installation and live DNS check.

Inspect the active policy and test it with the [fixture procedure](setup/verification/README.md).
The context hook supplies documents. The filesystem sandbox enforces
the write policy on processes it governs. Verify each delegated route.

The operating system, sandbox implementation, installed software
locations, credential storage, and inherited configuration determine
which refinements are necessary.

The listed sensitive paths are examples of known locations. Inspect
the actual installation and narrow the home-directory read permission
to relevant research and runtime locations wherever practical.

Do not assume that these entries protect every credential or unrelated
file.

Verify that the effective permissions cover the intended research
resources and protect sensitive locations.

Do not combine default_permissions with conflicting sandbox_mode or
sandbox_workspace_write configuration.

An approval policy of never removes interactive approval requests.
An operation that exceeds the active sandbox may fail.

Establish that ordinary authorized research operations succeed within
the configured environment.

Evaluate on-request approval with automatic review if it provides a
better combination of autonomy and protection for this installation.

Do not weaken the research boundaries simply to eliminate an approval
prompt.

### Claude Code and authentication

Claude Code requires access to its legitimate authentication and
runtime state.

Use [the EC2 launcher](setup/claude.bash) for unattended consultations.
Zara generates a dedicated subscription token with `claude setup-token`.
The launcher reads `$HOME/astra-claude-token` and exports
`CLAUDE_CODE_OAUTH_TOKEN` to Claude Code. It clears competing API key
and bearer-token variables for that invocation. Keep the token out of
profiles, research files, logs and prompts. Follow the
[focused setup](setup/verification/README.md#focused-claude-and-slack-test).

Use the [integration exercise](setup/prompts/integration.md) under
`astra-preflight` with the goal unset. The profile and hook permit tools,
network access, services, Claude Code and subagents for tests Zara authorizes.
Only primary Astra may message people, and only when Zara explicitly
authorizes the test and destination. This exercise keeps Slack read-only.
Record the exit status, model, and any authentication or write failure.
Keep the shared home permissions intact while diagnosing a failure.

Establish a suitable integration arrangement during testing.

Possible approaches include an appropriately isolated installation,
an authorized consultation service, or an existing supported
integration with suitable filesystem boundaries.

Astra should be able to request an authorized consultation without
having to inspect, reproduce, or distribute authentication secrets.

Verify actual consultation behavior from inside the Codex sandbox.

Successful authentication in Zara's interactive shell alone does not
establish that the nested consultation will succeed.

### Network access

Enable network access appropriate for:

- Scientific literature searches.
- Public documentation.
- Software and package installation.
- Public reference data.
- Authorized Claude Code consultations.
- Approved research integrations.

The direct command network, built-in web search, application
connectors, and MCP servers have separate controls.

Verify each required capability.

The standing confidentiality instructions in AGENTS.md apply to all
network access.

### Execution permission test

Test actual behavior with isolated preflight files.

Establish that Astra can independently:

- Create and modify files in authorized working directories.
- Read existing synchronized research inputs.
- Read relevant shared research inputs.
- Run a scientific calculation.
- Install a dependency in the dedicated environment.
- Create a Git commit and an auxiliary worktree.
- Access appropriate public documentation.
- Preserve a computational log.

Use designated test fixtures to validate read-only protection.

Do not attempt destructive tests against original laboratory data.

Record the resulting permissions and any restrictions that remain.

## 12. Instruction discovery

Launch the primary research session from:

    /data2/codex/

The primary Git repository is a child directory at:

    /data2/codex/research/

Confirm the active instruction chain from the intended launch
directory.

Inspect relevant user-level instructions and project overrides during
preflight.

The approved research AGENTS.md exceeds the ordinary documented
32 KiB project instruction limit.

The proposed configuration raises project_doc_max_bytes to 131072.

Verify the actual loaded instructions.

### Instruction discovery test prompt

Use [instruction-test.md](setup/prompts/instruction-test.md) as the
first message after hook trust. Compare all three returned markers
with the latest audit. Verify the referenced document excerpts.

Check the response against the installed document.

The final sentence provides a useful indication of whether the closing
portion of the file was loaded.

Inspect reported conflicts and verify actual instruction discovery
where necessary.

Then confirm that Astra can retrieve GOAL.md, CONTEXT.md, and
WORKSPACE.md from the intended locations.

Check separately how instruction discovery behaves for fresh
subagents and Claude Code.

## 13. Subagent configuration

The preferred models are:

| Role | Model |
|---|---|
| Primary research investigator | gpt-6.3-astra |
| Retrieval, indexing, and routine implementation | gpt-6.2-sol |
| Independent scientific investigation | gpt-6.3-astra |
| Complex methodological criticism | gpt-6.3-astra |
| External scientific advisor | Claude Opus 5.5 |

Establish which models and reasoning settings are available in the
active AWS session.

Allow the primary investigator to choose appropriate models and
reasoning effort for delegated assignments.

Avoid imposing an arbitrary distribution of work between models.

### Subagent preflight

Ask Astra to perform a small delegated investigation using existing
documentation.

A suitable test assignment is:

> This is an environment test. Do not begin the full scientific
> investigation or run a biological analysis.
>
> Assign a GPT-6.2 Sol subagent to locate the existing Activity-by-Contact
> project and identify the relevant documentation and principal result
> files.
>
> Ask it to preserve a short source-indexed Markdown record inside
> work/preflight/. Include the assignment limits in the delegate's prompt.
> Return findings to primary Astra. No messages to Zara or edits to the
> three live recovery records. Ask which files it may edit and who may
> message Zara.
>
> Establish which model actually performed the assignment, which
> instructions it received, whether it could access the assigned
> material, and where it saved its work.
>
> Review the result yourself and report any operational limitations.

A second test may assign an Astra subagent to examine a focused
scientific distinction using the supplied research documents.

Verify the agent's ability to return a durable record and communicate
with the primary investigator.

Establish practical concurrency limits before increasing simultaneous
computational work.

## 14. Claude Code integration

Claude Code with Opus 5.5 is an authorized collaborator.

Zara has authorized access to relevant unpublished research materials
within the research boundaries established in AGENTS.md.

Use two consultation arrangements where available.

### Restricted consultation

A restricted consultation receives a specific question and the
evidence necessary to answer it.

The advisor returns an independent opinion without inspecting
additional files or executing software.

Use the EC2 launcher for the restricted test.

```bash
bash /data2/codex/setup/claude.bash --safe-mode \
  --print \
  --model claude-opus-5-5 \
  --tools "" \
  --strict-mcp-config \
  --disallowedTools "mcp__*" \
  --no-session-persistence \
  --output-format json \
  "You are an independent scientific advisor reviewing a statistical analysis. An investigator reports a statistically significant effect in group A and a non-significant effect in group B. They conclude that the effect differs between groups. Evaluate this conclusion, identify the appropriate statistical comparison, and explain your reasoning in no more than 150 words. Do not use any tools."
```

Verify the current AWS CLI flags and authentication before repeating
the test.

Inspect the structured response.

Establish:

- Whether the consultation completed.
- Which model actually responded.
- Whether a fallback model was used.
- Whether tool calls occurred.
- The returned scientific assessment.
- Any errors or permission denials.
- Available usage information.

Zara confirmed a restricted Opus 5.5 response with no tools in the
[focused test](setup/verification/preflight.md#focused-claude-and-slack-result).
Use the launcher and supply the real evidence and question during research.

