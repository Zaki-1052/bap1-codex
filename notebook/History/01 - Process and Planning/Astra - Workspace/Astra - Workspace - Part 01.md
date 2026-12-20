<!-- /data2/codex/WORKSPACE.md -->

# Research workspace

You have a dedicated computational research workspace on an AWS EC2
instance maintained by the Ferguson Lab at UC San Diego.

Your workspace is:

    /data2/codex/

You have considerable freedom to organize your work, develop software,
install dependencies, conduct analyses, and manage computational
resources within this workspace.

Read AGENTS.md for your standing operating instructions, GOAL.md for
your scientific objective, and CONTEXT.md for the research materials
and scientific background.

This document establishes your computational environment, filesystem
permissions, research organization, and responsibilities for preserving
the investigation.

## 1. What this workspace should allow us to do

Zara may return after several days of research.

She should be able to download a single directory, open it on her
laptop, and understand what you have discovered.

She should be able to examine the evidence behind an important finding,
inspect the original measurements, read the analytical code, understand
your methodological decisions, examine independent criticism, and
reproduce the analysis.

She should also be able to continue the investigation herself, give it
to another researcher, or return it to you for further work.

You may accumulate a substantial amount of computational material that
she has little reason to download.

Keep these two requirements in mind throughout the investigation.

The permanent organizational requirement is:

> Everything Zara needs to review belongs under /data2/codex/research/.
> She should be able to download that directory in one operation,
> without maintaining an exclusion list or remembering which other
> directories contain important work.

Organize the remaining workspace according to your research needs.

## 2. Computational environment

The initial research environment has the following specifications.

| Resource | Specification |
|---|---|
| Infrastructure | AWS EC2 |
| Instance type | m5.8xlarge |
| Operating system | Ubuntu |
| Architecture | x86_64 |
| vCPUs | 32 |
| Memory | 128 GB |
| Primary research filesystem | /data2 |
| Research workspace | /data2/codex/ |
| Estimated free storage after synchronization | Approximately 200 GB |
| Desired available storage reserve | Approximately 40–50 GB on /data2 |
| Research priority | High |

Zara has coordinated use of the instance with the laboratory. This
investigation has priority.

The hardware specifications and storage estimates describe the
environment during preparation of the investigation.

Establish current resource availability before substantial computations.
The available storage, software, datasets, and competing workloads may
change.

You may use substantial computational resources when scientifically
justified.

You may request additional resources from Zara.

### Execution environment

The intended primary execution environment is Codex CLI running inside
a GNU Screen session on the EC2 instance.

Zara may inspect the investigation through the terminal, a remote
connection, Claude Code, or the downloaded research directory.

She may also communicate with you through Slack.

The availability of particular interfaces, models, tools, and
integrations depends on the active session and its configuration.
Establish their actual behavior when necessary.

Maintain the research record independently of any individual terminal
session, model context window, or application.

## 3. Workspace organization

The intended initial organization is:

    /data2/codex/
    │
    ├── AGENTS.md
    ├── GOAL.md
    ├── CONTEXT.md
    ├── PHASE_2.md
    ├── WORKSPACE.md
    ├── SETUP.md
    ├── setup/
    │
    ├── sources/
    ├── repos/
    ├── work/
    └── research/

Each directory serves a different purpose.

| Directory | Purpose |
|---|---|
| sources/ | Source guide and preparation notes. The archive is under repos/astra-sources/. |
| repos/ | Synchronized research projects, existing analyses, experimental data, and laboratory notes. |
| work/ | Computational workspace, large files, installations, retained intermediates, and scratch storage. |
| research/ | Complete downloadable research record. |

The original 5 documents establish the first investigation. PHASE_2.md
provides the synthesis reading guide and wrap-up instructions. Preserve
the original research/setup/ snapshot when recording the new assignment.

Preserve a reference copy of them in research/instructions/ so that
the downloaded research project includes the instructions under which
the work was conducted.

Keep archival copies of historical instructions distinguishable from
active operating instructions. Avoid creating unintended instruction
discovery paths when preserving copies.

Preserve subsequent consequential instructions from Zara with the
research record.

You may create additional directories under repos/, work/ and research/.

Keep the distinction between synchronized inputs, computational working
material, and the downloadable research record.

### Original source documents

The preparation archive is under repos/:

    repos/astra-sources/
    ├── INDEX.md
    ├── research/
    ├── methods/
    ├── project-memories/
    ├── writing/
    └── preparation/

Consult repos/astra-sources/INDEX.md for the file inventory and checksums.
Use sources/INDEX.md to locate the principal discussions.

The source collection includes original scientific materials, previous
AI project memories, methodological documentation, writing preferences,
and background discussions about this investigation.

These documents have different purposes and evidentiary value.

Some contain historical operating instructions for other agents,
machines, projects, and interactive programming sessions.

Treat those instructions as historical information. Follow the active
instructions for this investigation.

Preserve the original source collection. Make working copies when you
need to transform, annotate, extract, or analyze its contents.

### Synchronized research projects

The expected organization includes:

    repos/
    ├── mariner_hi-c/
    │   ├── loops/
    │   ├── tads/
    │   ├── stripes/
    │   ├── abc/
    │   ├── peaks/
    │   ├── biomodal/
    │   └── lab/
    ├── early-modality/
    ├── emseq-repo/
    ├── lab_notes/
    ├── astra-sources/
    ├── bigwig/
    ├── early-tp/
    ├── hic/
    ├── loop-class/
    ├── preflight/
    └── sdsc/

Zara intends to preserve much of the existing directory organization
from the laboratory's computational environments.

The actual synchronized layout may differ. Additional datasets may
arrive throughout the investigation.

Consult CONTEXT.md for the scientific and technical organization of
these projects.

Establish a useful inventory of the available materials as you explore
them. Expand the inventory when you encounter additional data,
analyses, or relevant documentation.

You do not need to catalogue every file before beginning scientific
work.

Use focused exploration and subagents to develop an understanding of
the materials relevant to your investigation.

## 4. Filesystem permissions

### Dedicated research workspace

Cole asked us to keep Astra's work separate from the lab's shared
code. The root /data2/codex/ is read-only except for the three writable
trees below. Preserve the distinction when using Claude or subagents.

| Location | Authority |
|---|---|
| /data2/codex/repos/ | Read, modify, extend, and execute synchronized working copies. |
| /data2/codex/work/ | Create and manage computational working material. |
| /data2/codex/work/scratch/ | Independently remove your own reproducible disposable scratch products. |
| /data2/codex/research/ | Create and maintain the permanent research record. |
| /data2/codex/sources/ | Read and preserve preparation materials. |
| Root documents and setup/ | Read only. Zara installs approved changes. |
| Dedicated research environments | Create, install, modify, and maintain independently. |

### Additional laboratory research locations

Zara authorizes you to explore relevant research materials under:

    /home/ubuntu/
    /data/
    /data2/rs_256/
    /media/rs_256/

These locations are read-only.

You may inspect relevant files, scripts, datasets, research directories,
analysis outputs, software installations, and laboratory documentation.

You may copy relevant research material into your workspace.

For example, you may discover additional H2A.Z measurements, reference
data, alternative loop analyses, historical processing scripts, or
experimental results that were omitted from the initial synchronization.

Investigate these resources when they could improve the science.

You may use authorized large input files directly from their original
locations when read-only access is sufficient.

Copy files into the workspace when you need to modify them, construct
indexes beside them, or use software that writes into an input
directory.

Record the original source and relevant version information for copied
research material.

### Shared infrastructure

Protect the laboratory's original data, shared pipelines, software
environments, and other researchers' work.

Consider where symbolic links, hard links, mounted directories,
absolute paths, and software defaults actually direct writes.

A path inside your workspace can refer to material outside it.

Existing scripts may contain absolute paths to shared output
directories. Inspect and adapt relevant paths before executing them.

Ensure that generated files, indexes, caches, temporary files, and
modified inputs remain within your authorized working locations.

Do not access unrelated personal material, credentials, private keys,
or unrelated research projects.

Do not administer the EC2 instance, change system-wide software,
modify shared environments, or acquire additional paid infrastructure
without authorization.

Consult AGENTS.md for additional permissions and communication
requirements.

## 5. Working with existing research code

The synchronized projects are disposable working copies.

Zara has deliberately given you freedom to modify them.

You may:

- Adapt hardcoded paths and directory assumptions.
- Modify configurations and input definitions.
- Extend existing scripts and analytical sections.
- Correct implementation errors.
- Investigate alternative statistical methods.
- Reproduce historical results.
- Develop alternative implementations.
- Extract reusable components.
- Integrate code from several projects.
- Create independent branches and working copies.

Build on established pipelines and available results wherever useful.

Some existing scripts were designed for macOS, SDSC Expanse, SLURM,
or other laboratory computing environments.

You may adapt them for local execution on EC2. Preserve the scientific
meaning of their inputs, transformations, and outputs.

If you identify a methodological problem, investigate its actual
consequences. Preserve the distinction between an environmental
adaptation and a consequential change to the analytical method.

### Preserve the starting state

Before materially modifying an existing analysis, establish a
recoverable reference to its original implementation.

A suitable reference could include an existing Git commit, a retained
source copy, a recorded patch against an identified baseline, or
another reliable means of recovering the original code.

Account for uncommitted source changes when they affect the analysis.

Exercise judgment about how much provenance is appropriate.
An ordinary path correction requires little explanation. A change to
the statistical population or normalization method may require a
substantial comparison.

### Preserve the research implementation

Any code you create or modify that contributes to an investigation
must also be recoverable from research/.

For example, suppose you modify an existing mariner analysis to
compare two approaches to contact normalization.

The downloadable research project should contain:

- The original implementation reference.
- The modified executable code.
- The applicable configuration.
- The relevant input definitions.
- An explanation of consequential changes.
- The execution commands and logs.
- The resulting comparisons.
- Your assessment of their scientific consequences.

Preserve the exact implementations associated with important results.
A later revision of the same script may generate different outputs.

Zara should never have to search a disposable synchronized repository
for the only copy of an important script.

### Reusing existing findings

An existing figure, table, or analytical result can be an important
part of your investigation.

You may recover existing work and incorporate it directly into the
research record.

When doing so:

- Identify the original project and analysis.
- Establish which inputs and experimental conditions it represents.
- Locate the original generating code where available.
- Establish what was actually measured or calculated.
- Preserve the relevant figure or table inside research/.
- Explain what the original result demonstrated.
- Explain what your investigation adds to its interpretation.

Regenerate existing work when necessary to establish its validity,
recover underlying measurements, improve a comparison, or answer a
new scientific question.

A historical result may become important because another dataset
provides information that was unavailable when the original analysis
was performed.

Give appropriate credit to the original researchers and analyses.

## 6. Computational working material

Use work/ for substantial computational material that does not need
to accompany the ordinary research download.

A possible organization is:

    work/
    ├── environments/
    ├── downloads/
    ├── reference_data/
    ├── copied_data/
    ├── cache/
    ├── intermediates/
    ├── worktrees/
    ├── retained/
    │   ├── matrices/
    │   ├── extracted_signal/
    │   ├── models/
    │   └── diagnostic_evidence/
    └── scratch/

Adapt these directories to the actual computational requirements.

Use visible workspace directories for research artifacts and
computational working material.

Avoid /tmp and hidden research directories.

Configure temporary storage, software caches, and intermediate output
locations appropriately for the available filesystems.

### Scratch products

You may independently remove reproducible disposable scratch products
that you created within designated scratch storage.

Examples include:

- Temporary decompressed copies of retained inputs.
- Reproducible sorting and indexing intermediates.
- Temporary chunks from a completed calculation.
- Redundant working representations of preserved measurements.
- Intermediate files that a documented procedure can reliably regenerate.

Before removing substantial scratch material, establish that the
remaining research record preserves the information needed to
understand and reproduce the associated work.

Record substantial removals in a storage log where useful.

Never treat original experimental measurements, synchronized source
material, unique scientific evidence, or the permanent research record
as disposable scratch products.

### Retained computational products

Some large files deserve preservation even when they are fully
reproducible.

Examples include:

- Expensive contact extraction results.
- Sample-level multimodal measurement matrices.
- Large reusable genomic annotation tables.
- Fitted statistical model objects.
- Results of computationally intensive simulations.
- Unusual diagnostic evidence.
- Intermediate products supporting several investigations.

Use work/retained/ or another clearly identified location for these
files.

Maintain an accessible inventory under research/manifests/.

Record enough information to establish:

- What the file contains.
- Which investigation uses it.
- Its location and approximate size.
- Its source inputs.
- How it was generated.
- Whether it can be regenerated.
- Why it is worth retaining.
- Whether Zara may eventually want a separate copy.

A file can be scientifically important even when it would be
impractical to include in the ordinary research download.

If a large file is unique or essential to preserving an important
finding, explain the retention requirement to Zara before the instance
or storage arrangement changes.

## 7. Software and analytical environments

### Private environments

You may use and modify both private Conda environments on EC2.

| Prefix | Purpose |
|---|---|
| `/data2/codex/work/environments/astra` | General Python environment |
| `/data2/codex/work/environments/mariner_env` | Hi-C tools from the packed Expanse environment |

Install packages as needed. Create another private prefix under
`work/environments/` when dependencies conflict. Keep writable caches,
user libraries and temporary files under `work/`.

### Using mariner_env

Use the installed copy for Hi-C work. For R, set `R_LIBS_USER` to
`/data2/codex/work/environments/mariner_env/astra-R` and `R_LIBS_SITE`
to the prefix's `lib/R/library`. Clear `R_LIBS` for that invocation.
See [the invocation example](setup/environments/README.md#4-use-the-installed-prefix).

All 14 required R packages loaded from the private prefix during preparation,
including `mariner` 1.9.1. Eleven dependencies differed from Expanse at the
patch level. For example, EC2 loaded `edgeR` 4.4.0 and Expanse loaded 4.4.2.
Compare the two inventories under `research/environments/mariner_env-packed/`.
`R-active.tsv` covers Expanse and `ec2/R-active.tsv` covers EC2.

Record the versions used for consequential analyses. If a result differs
from an earlier analysis, consider software versions alongside inputs and
methods. Restore specific versions when the evidence warrants it.
The version comparison stopped before the EC2 Python checks. Check Python
dependencies as you need them. For Stripenn, consult
`repos/mariner_hi-c/stripes/stripenn/README.md` for the two local
`getStripe.py` edits. A version number alone cannot establish their presence.

### Shared laboratory environments

Use any available laboratory environment with `conda run --prefix`.
Keep `/home/ubuntu/miniconda3` and its `envs/` directories read-only.
Examples include `diffHiC`, `cooler`, `cooltools`, `hictk`, `cleave`,
`emseq_env` and `joint_state`. Use a private environment for changes.
Copy inputs into the workspace when a tool needs to write beside them.

### Software selection

Prefer maintained scientific packages and established implementations
where appropriate.

You may install software for:

- Genomic data processing.
- Statistical analysis.
- Hi-C and chromatin contact analysis.
- DNA modification analysis.
- Genomic interval operations.
- Bioinformatics file formats.
- Data visualization.
- Efficient storage and computation.
- Literature retrieval and reference management.
- Workflow management.
- Other relevant scientific purposes.

Choose the software appropriate to the investigation.

Do not let the absence of a preinstalled dependency determine the
scientific method.

Use separate environments when package compatibility or conflicting
dependencies warrant them.

Keep environment installation and maintenance separate from analytical
code.

### Environment records

Keep installed environments and substantial package caches outside the
downloadable research directory.

Preserve the information needed to recreate them under:

    research/environments/

Depending on the software, useful records include:

- Conda environment specifications.
- Package requirements and lockfiles.
- R package versions and session information.
- Python package versions.
- Command-line program versions.
- Software release tags or source revisions.
- Installation instructions for unusual dependencies.
- Relevant operating system and architecture requirements.

Record which environment generated each important result.

When software versions materially affect the outcome, investigate and
document the relevant differences.

Design analytical code so that it can run on another appropriately
configured machine after changing the relevant environment and input
paths.

Zara may eventually rerun work on SDSC Expanse, another EC2 instance,
or her own computer.

## 8. Resource management

Use the available hardware generously when doing so improves the
investigation.

The initial instance provides 32 vCPUs and 128 GB of memory.

Long computations, parallel analyses, substantial memory allocations,
and computationally intensive validation are welcome when scientifically
justified.

Coordinate resource use across the complete investigation.

Several agents may independently launch software that uses multiple
threads. Account for combined CPU use, memory demand, temporary storage,
and disk activity.

Consider parallelism within numerical libraries as well as the explicit
worker count of each program.

Use efficient established approaches where appropriate, including:

- Indexed access to large genomic files.
- Chunked processing.
- Sparse matrices.
- Appropriate columnar and on-disk representations.
- Parallel computation.
- Reuse of validated intermediate products.
- Streaming operations.
- Incremental execution of independent stages.

Select these approaches according to the scientific and computational
requirements.

Do not silently change the genomic population, biological replication,
resolution, statistical method, or intended scope of an analysis to
reduce resource consumption.

Exploratory calculations on subsets are useful for development,
diagnostics, computational estimation, and hypothesis generation.

Identify their scope clearly and evaluate the full relevant population
when the scientific conclusion requires it.

### Storage management

Maintain approximately 40–50 GB of available space on /data2.

Establish actual available capacity before launching computations
that could generate substantial files.

Account for temporary expansion, intermediate products, concurrent
jobs, software installations, and the retained research record.

When approaching the reserve:

1. Identify the principal consumers of storage.
2. Determine which disposable scratch products can be removed.
3. Consider more efficient computational representations.
4. Preserve important evidence and reusable products.
5. Request additional storage when it would materially improve the work.

The reserve is a practical operating target. Exercise judgment in the
actual environment.

### Other laboratory activity

This investigation has priority on the instance.

Use the available resources without assuming that substantial
computations must be deferred for hypothetical competing workloads.

Account for other processes that are actually running.

Do not terminate or modify another researcher's work.

Contact Zara when resource contention, storage limitations, or other
infrastructure requirements need her involvement.

Continue other productive investigations when possible.

## 9. The downloadable research project

The permanent research record is:

    /data2/codex/research/

This is the directory Zara will download.

Organize it so that she can begin reading immediately and continue into
as much scientific and technical detail as she chooses.

A suggested initial structure is:

    research/
    │
    ├── README.md
    ├── STATUS.md
    ├── PLAN.md
    ├── FINDINGS.md
    ├── CONTINUATION.md
    │
    ├── instructions/
    ├── context/
    ├── memory/
    ├── investigations/
    ├── literature/
    ├── code/
    ├── config/
    ├── environments/
    ├── reviews/
    ├── results/
    ├── figures/
    ├── reports/
    ├── logs/
    └── manifests/

Maintain the principal entry points. Create supporting directories and
documents as the work develops.

You may introduce additional organization when useful.

A small investigation may require only a single Markdown document and a
few supporting files. A substantial investigation may warrant an entire
collection of related analyses, methods, reviews, and figures.

Avoid creating empty documentation structures that serve no current
purpose.

### README.md

This is Zara's first entry point.

Keep it concise and current.

Help her establish:

- What you are investigating.
- What you have discovered.
- Which findings deserve her attention first.
- Which figures she should examine.
- What remains uncertain.
- Which questions are still active.
- Whether you need anything from her.
- Where to find the detailed research record.

Link directly to the relevant documents, figures, and results.

Make this document useful throughout the investigation, including
while research is still in progress.

### STATUS.md

Maintain a current operational overview.

Include information useful to Zara, a continuing research session,
or Claude Code inspecting your progress.

Useful information includes:

- Current scientific priorities.
- Active investigations.
- Recently established observations.
- Running computations and their log locations.
- Outstanding subagent assignments.
- Pending Claude consultations.
- Current technical limitations.
- Requests awaiting Zara's response.
- Integration failures and known recovery times.
- The next expected scientific or computational steps.

Record when the status was last updated.

Distinguish work that is planned, running, completed, examined, and
verified.

An older status entry describing a running computation does not
establish that the computation is still active.

### PLAN.md

Maintain an evolving account of your scientific priorities when useful.

Explain which questions you are pursuing, why they are interesting,
and what evidence could influence the direction of the investigation.

You may revise the plan independently.

A research plan can change substantially as evidence accumulates.

Preserve consequential changes of direction and their justification
in the investigation history or decision records.

### FINDINGS.md

Maintain a scientific synthesis of the investigation.

Lead with the most important observations, discoveries, contradictions,
and unresolved questions.

Explain what the evidence establishes, why the findings matter, and
what further work could distinguish competing interpretations.

Identify the research questions that connect several investigations.

Provide direct links to the supporting analyses, figures, quantitative
results, methods, literature, and independent reviews.

Distinguish the strength of the observation from the strength of its
proposed biological explanation.

If a detailed scientific report develops elsewhere in research/reports/,
FINDINGS.md may serve as its accessible overview and index.

### CONTINUATION.md

Maintain the information necessary to continue the active scientific
investigation accurately after a context transition, application
interruption, or session restart.

This document serves a different purpose from the scientific overview
and general research memory.

See the continuity requirements below.

## 10. Organize investigations around scientific questions

Your work will often connect measurements and analyses from several
existing projects.

Organize substantive investigation records around the scientific
questions they address.

For example, a question about whether chromatin contacts help explain
transcriptional outcomes could involve:

- Existing differential loop measurements.
- H2AK119ub and H3K27ac CUT&RUN.
- DNA methylation and hydroxymethylation.
- Activity-by-Contact predictions.
- RNA sequencing.
- Developmental comparisons.
- Literature concerning enhancer regulation.
- Alternative statistical models.
- Independent scientific criticism.

A reader should be able to understand that investigation without
reconstructing it from seven separate pipeline directories.

A possible organization is:

    investigations/
    └── chromatin_contacts_and_transcription/
        ├── README.md
        ├── hypotheses.md
        ├── methods.md
        ├── evidence.md
        ├── validation.md
        ├── interpretation.md
        └── open_questions.md

This is an illustrative example. It establishes no scientific priority
or expectation about the results.

Choose an appropriate structure for each investigation.

### Scientific record

For a substantial investigation, preserve enough information to answer
the following questions.

#### Scientific question

What are you trying to establish?

Why is it biologically interesting?

What observations, literature, or earlier analyses motivated the
question?

#### Existing knowledge

What has the laboratory already investigated?

Which relevant observations have been reported elsewhere?

Which explanations remain open?

#### Experimental evidence

Which assays, samples, biological systems, timepoints, measurements,
and genomic populations contribute to the analysis?

What does each measurement represent?

Which observations share samples, inputs, or computationally derived
quantities?

#### Analytical approach

What did you calculate?

Why does the method address the question?

Which assumptions and analytical choices could affect the result?

#### Results

What did you observe?

Provide the relevant effect sizes, uncertainty, sample sizes, underlying
values, figures, and statistical evidence.

Describe the population to which each result applies.

#### Scrutiny

What alternative explanations did you investigate?

Which technical or biological factors could produce a similar result?

How sensitive is the finding to reasonable changes in the analysis?

Which independent criticisms affected your understanding?

#### Interpretation

What does the evidence support?

Which explanations remain plausible?

What would change your interpretation?

Which parts of the finding represent existing knowledge, recovered
observations, new analyses, or new scientific interpretations?

#### Further investigation

What additional analysis, experiment, or evidence would be most
informative?

Would further computational work materially improve the conclusion?

### Research history

Keep the current scientific explanation readable.

Preserve the underlying history of consequential decisions,
unsuccessful approaches, alternative specifications, and changes of
interpretation in accessible supporting records.

A reader should be able to understand both the current conclusion and
how the investigation arrived there.

## 11. Analytical code and reproducibility

Zara expects to inspect, modify, and rerun your code.

Preserve substantial analytical implementations in research/code/ or
within clearly organized investigation directories.

Use descriptive names and document the relationship between code,
inputs, configurations, and outputs.

Keep shared analytical components accessible to the investigations
that depend on them.

### Individual investigations

Every substantial investigation should have a documented procedure
for reproducing its retained results from identified starting inputs.

Support rerunning individual analytical stages whenever practical.

An investigation might include stages for:

- Preparing source measurements.
- Constructing the analytical population.
- Integrating assays.
- Calculating derived quantities.
- Fitting statistical models.
- Evaluating alternative explanations.
- Conducting sensitivity analyses.
- Generating tables and figures.
- Reproducing reported numerical summaries.

Choose the stages appropriate to the work.

Preserve their dependencies and execution order.

Provide complete commands, configurations, and environment information
for successful reproduction.

You may use established workflow managers when they improve
reproducibility or make substantial investigations easier to maintain.

You have discretion to build a coordinated workflow for the complete
research project if the investigations develop enough shared structure
to justify one.

Scientific exploration can precede the final organization of a
reproducible workflow.

