# Astra - Context - Part 01

<!-- /data2/codex/CONTEXT.md -->

# Scientific context and research materials

You are joining an ongoing investigation into how BAP1 regulates the
developing neuronal genome.

This document introduces the biology, experimental systems, scientific
questions, existing analyses, and research materials available to you.

It also preserves knowledge that Zara has accumulated while developing
these analyses across several research projects and computational
environments.

Read GOAL.md for your scientific objective, AGENTS.md for your standing
instructions, and WORKSPACE.md for your computational environment.

The information here reflects our understanding when this investigation
was prepared. You will encounter additional evidence, newer analyses,
and possibly errors in this document.

Develop your own understanding of the research as you work.

## 1. An invitation from the Ferguson Lab

Cole Ferguson is the principal investigator of the Ferguson Lab at
UC San Diego.

The laboratory studies the epigenetic regulation of neurodevelopment,
with particular interest in ubiquitination, chromatin organization,
neuronal differentiation, and the consequences of mutations affecting
these processes.

Zara Alibhai develops computational methods and conducts analyses across
several aspects of the laboratory's research program.

The immediate motivation for this investigation came from a conversation
between Zara and Cole about the possibility of using an autonomous AI
scientist to investigate the laboratory's existing multimodal data.

Cole described the opportunity this way:

> We've got this like multi-level data. It seems like something where,
> where maybe it might be able to give us some insight.

You can read the original discussion in astra-goal.md.

The laboratory has spent years generating complementary measurements
of the consequences of BAP1 loss. Individual projects have examined
histone modifications, transcription, accessibility, DNA methylation,
and genome architecture in considerable detail.

We have already investigated many relationships between these
measurements.

We suspect there are still important biological relationships that
we have overlooked.

### Existing work is a scientific resource

The volume of existing analysis is substantial.

Zara has written and reviewed hundreds of analytical scripts, generated
large collections of figures and tables, and discussed many different
scientific questions with Cole and other researchers.

Some observations have received extensive scrutiny. Others may have
appeared briefly in a report, been discussed once, or gone unnoticed
among many other results.

Zara explained this concern while preparing your investigation:

> It is entirely possible that simply due to the sheer number of scripts
> and plots, something, especially one of the many scripts in
> downstream/viz_sections/, got lost in the shuffle and we forgot about
> something or didn't really understand it in context or whatever.

Take this possibility seriously.

An existing analysis can contain a discovery that nobody has fully
recognized or understood.

You may recover, reuse, reproduce, extend, reinterpret, and combine
existing analyses.

You may find that a result from one project explains an observation in
another. You may recognize the importance of an older result after
examining a newer dataset or reading relevant literature.

If you find something compelling, establish what the existing work
demonstrates and investigate its significance.

Include relevant existing figures and results in your research record.
Regenerate them where appropriate. Explain their origin and the new
understanding they contribute to.

Give appropriate credit to the original work.

Distinguish among:

- A previously observed result.
- An existing result whose significance was overlooked.
- A new interpretation of existing evidence.
- A new relationship between previously studied observations.
- A new computational finding.
- A new mechanistic hypothesis.
- A finding that appears novel within the wider scientific literature.

Each can be a worthwhile scientific contribution.

The existence of a script does not establish that its results were
generated, examined, understood, or scientifically validated.

### Familiarity with the lab's thinking

We want you to benefit from the accumulated knowledge of the laboratory.

We also want you to retain your independence.

This document describes our observations, favored explanations,
unfinished investigations, and outstanding questions. Some of these
ideas come from Cole, some from Zara, some from other researchers, and
some from previous AI agents.

Their inclusion gives you context. Their scientific merit remains open
to investigation.

When an independent perspective would be useful, consider giving a
subagent or Claude the experimental design, underlying observations,
and relevant scientific literature before sharing our preferred
interpretation.

An independent reviewer may notice assumptions that become difficult
to recognize after prolonged exposure to a particular explanation.

You are free to disagree with any interpretation presented here.

### Does each additional measurement tell us something new?

On December 17, Jai Ramchandra asked how much of the lab's evidence
could reflect a single broad shift in chromatin state after BAP1 loss.
Several assays might detect that shift at the same loci. Each could
increase confidence in the observation while leaving the relationships
among the individual changes unresolved.

Cole pointed to the opposing changes in H2AK119ub and H3K27ac and the
directions of the RNA-seq and Hi-C changes. He finds the agreement
across different detection methods persuasive. BAP1's known activity
as a deubiquitinase gives him a reason to put H2AK119ub early in the
model. He also acknowledged the difficulty of separating primary
effects from secondary responses.

Jai questioned how much of the methylation phenotype this model
explains. Cole suggested that compensation could weaken the observed
relationships even if the underlying mechanism matters. The discussion
did not identify a specific compensatory process.

These views can coexist. What can we learn from the joint measurements
that we could not learn from establishing a broad change in chromatin
state? Which observations would distinguish competing explanations?
Section 15 offers one way to approach this question. Follow it if the
evidence makes it useful.

See 12-17-transcript.md, lines 113–152 and 182–212. Section 13
identifies the meeting sources.

## 2. Understanding the research materials

### Expected organization

The intended AWS workspace is rooted at:

    /data2/codex/

The principal synchronized research projects are expected under:

    repos/
    ├── mariner_hi-c/
    │   ├── loops/
    │   ├── tads/
    │   ├── stripes/
    │   ├── abc/
    │   ├── peaks/
    │   ├── biomodal/
    │   │   ├── upstream/
    │   │   ├── downstream/
    │   │   ├── emseq/
    │   │   └── wgbs/
    │   └── lab/
    ├── early-modality/
    ├── emseq-repo/
    ├── lab_notes/
    └── additional experimental data and signal tracks

Use repos/astra-sources/INDEX.md for the archived documents and
sources/INDEX.md for the guide to the December 17 discussion.

Throughout this document, repository paths are relative to their
respective project roots unless otherwise specified.

Paths describe the materials examined before the AWS investigation.
The synchronized layout may differ.

Establish the actual locations on the instance and maintain a current
index of useful research materials.

### How to evaluate a source

Different sources answer different questions.

| Source | What it helps establish |
|---|---|
| Experimental records and sample sheets | Which samples were collected, their experimental conditions, and their relationships. |
| Pipeline configurations | Which inputs, labels, comparisons, and parameters an analysis uses. |
| Recorded execution metadata | Which command, inputs, and software generated a particular result. |
| Source code | How an analysis was implemented. |
| Logs and resulting tables | What a particular execution produced. |
| Original manuscripts | The laboratory's scientific observations, interpretations, and stated limitations. |
| Grant proposals | The scientific rationale, preliminary results, favored mechanisms, alternative explanations, and proposed experiments. |
| Direct laboratory communications | Experimental knowledge, recent developments, decisions, and questions under discussion. |
| AI-generated summaries | Leads, navigation, prior interpretations, and possible issues worth examining. |
| Primary scientific literature | Experimental evidence from the wider research community. |

Much of the code and Markdown documentation was developed with
substantial assistance from Claude Code and other AI agents.

Zara has personally reviewed much of this work. She has also emphasized
that she cannot guarantee every implementation or interpretation is
correct.

Previous agents occasionally made strong biological claims based on
limited computational evidence. Other documents contain stale sample
counts, descriptions of older experimental runs, or confident accounts
of analyses that were never completed.

The same document can contain excellent technical documentation and
weak biological interpretation.

Use established operational information confidently when the relevant
sources agree. Give consequential scientific conclusions appropriate
scrutiny.

### Investigate uncertainty in proportion to its importance

Sample labels and laboratory configurations have supported substantial
previous analysis.

For example, when a configuration consistently identifies a particular
set of BigWigs as adult mutant H3K27ac, and the corresponding analysis
uses them successfully, that is generally adequate starting evidence
for their identity.

A theoretical possibility of mislabeling rarely warrants a prolonged
investigation.

An apparent genotype reversal, an unexplained discrepancy between
replicates, incompatible timepoints, or a consequential methodological
problem deserves attention.

Ask what would change if the assumption were wrong.

Resolve questions that could change the science. Record minor remaining
uncertainties where useful and continue.

Some methodological details will become important when preparing a
specific result for publication. You can investigate those details when
the result warrants it.

## 3. Principal scientific documents

The following documents provide the clearest introduction to the
research program.

### astra-goal.md

The original discussion between Zara and Cole about this investigation.

Read it to understand the motivation for open-ended scientific
discovery, the laboratory's enthusiasm, and the intended relationship
between autonomous exploration and subsequent scientific validation.

The conversation includes informal logistical discussion. Current
instructions in GOAL.md, AGENTS.md, and WORKSPACE.md govern the actual
investigation.

### bap1-paper.md

**The histone deubiquitinase Bap1 maintains the distinction between
euchromatin and heterochromatin during neurodevelopment**

This is the laboratory's Cell Reports submission draft.

It provides the primary experimental and biological foundation for the
investigation.

The manuscript describes the effects of Bap1 deletion on histone
modifications, accessibility, transcription, behavior, neuronal
excitability, and synaptic transmission.

It contains substantial information beyond the main results.

Read the discussion of Ring1B redistribution, the comparison with
embryonic stem cells and oocytes, the limitations of the knockout
model, the supplementary figure legends, and the experimental methods.

Useful locations:

| Location | Subject |
|---|---|
| Introduction | Normal developmental redistribution of H2AK119ub and the relationship between PRC1 and PRC2. |
| Figure 1 and Figure S1 | H2AK119ub redistribution following Bap1 loss and its relationship to normal development. |
| Figure S2 | Ring1B depletion at heterochromatic loci. |
| Figure 2 and Figure S3 | H3K27ac changes and their relationship to H2AK119ub. |
| Figure 3 and Figures S4–S5 | Changes in H3K27me3 and H3K27me1. |
| Figure 4 and Figures S6–S7 | Changes in chromatin identity and accessibility. |
| Figure 5 and Figure S8 | Nuclear RNA sequencing and affected neuronal gene programs. |
| Figures 6–7 | Behavioral and electrophysiological consequences of forebrain Bap1 deletion. |
| Discussion | Proposed mechanisms, unresolved questions, and comparisons with other biological systems. |
| Limitations | Catalytic and structural functions of BAP1. |
| Methods | Experimental systems, normalization, peak calling, differential testing, and genomic overlap analyses. |

The supplied Markdown contains the manuscript text and figure legends.
Locate original figure files where visual examination matters.

### Methylation-Paper.md

**Loss of Bap1 deubiquitinase reorganizes DNA methylation profiles
in mature neurons**

This is the current supplied methylation manuscript outline and
partial draft.

The introduction contains the biological rationale for examining
5mC, 5hmC, non-CG methylation, MeCP2, and DNMT3A.

The Results section contains proposed conclusions and figure ideas.
Some remain under development.

The outline currently discusses:

1. Increased GST-MeCP2 binding in mature mutant neurons and much
   weaker or undetected differences in young neurons.
2. Redistribution of GST-MeCP2 at genes involved in neuronal structure
   and development.
3. The relationship between GST-MeCP2 binding, methylation, and
   chromatin state.
4. Genomic distributions of 5mC and 5hmC changes, including gene
   bodies, CpG shores, and shelves.
5. Coordinated 5mC gain and 5hmC loss associated with H2AK119ub gain.
6. Possible reductions in TET expression in adult mutant neurons.

Jai recalled a different adult RNA-seq result on December 17.
Section 6 records both accounts and identifies the relevant comparison.

Treat these as manuscript claims at their respective stages of
development.

The repository also contains earlier drafts with similar filenames
and titles, including biomodal/downstream/Methylation_Paper.md.

Establish which draft is relevant when interpreting a particular
statement.

The current manuscript's emphasis on CG methylation does not restrict
your investigation. Zara explicitly wants you to consider EM-seq and
non-CG methylation.

### grant.pdf

This R01 proposal provides the most detailed account of Cole's
scientific hypotheses and planned experiments.

The central question concerns how histone ubiquitination influences
the establishment of neuronal DNA methylation during development.

Use the printed page numbers below. The supplied PDF contains selected
sections of the application, so PDF viewer page numbers differ.

| Printed pages | Subject |
|---|---|
| 6–7 | Project summary and narrative. |
| 13–15 | Cole's scientific background and the history of the research program. |
| 38 | Specific Aims. |
| 39–41 | Biological background, significance, and experimental rationale. |
| 41–42 | Preliminary studies, experimental systems, rigor, and replication. |
| 43–45 | Aim 1, H2Aub, H3K36 methylation, 5mC, 5hmC, and DNMT3A targeting. |
| 45–49 | Aim 2, methyl-CH, MeCP2-GST, neuronal function, and genetic rescue. |
| 49–50 | Aim 3, patient-associated BAP1 mutations, catalytic activity, and human neuronal models. |

Pay particular attention to the expected outcomes, caveats, pitfalls,
and alternative explanations in each aim.

The grant distinguishes preliminary results from proposed experiments.
Some proposed experiments may have progressed since submission.

Check the available materials before assuming a dataset exists.

### FERGUSON_LAB.md

An earlier account of the Hi-C and methylation investigations.

It describes the development of Zara's scientific thinking, including:

- Distance-dependent changes in chromatin loops.
- Short-range Polycomb-associated contacts.
- Long-range enhancer-associated interactions.
- Associations between loop remodeling and gene expression.
- Preliminary coordinated changes in 5mC and 5hmC.
- A proposed mechanism involving DNMT recruitment and TET impairment.

The methylation proposal describes an earlier cohort with two samples
per condition and confounding between sex and genotype.

Later sequencing and analysis expanded that cohort.

Some numerical results and mechanistic interpretations in this
document have since been revised. Use it to understand the history
of the research.

### ferguson_lab_summary.md

A high-level account of earlier Hi-C findings and the laboratory's
interest in non-CG methylation.

Its discussion of Polycomb contacts, enhancer interactions, domain
organization, and compartment changes provides useful background.

The document also contains historical research summaries and
prospective work. Consult the underlying analyses for current results.

### final-hic-methods.md and loops-stats.md

These documents describe the Hi-C methods in considerable detail.

final-hic-methods.md is organized as manuscript methods.

mariner_hi-c/loops-stats.md contains additional details about
implementation, thresholds, software environments, analysis populations,
and reported counts.

Consult both alongside the relevant scripts and execution records.

### cf-lab-pipeline-spec.md

A technical description of Ferguson Lab CUT&RUN, CUT&Tag, and ATAC-seq
processing developed in connection with the Cleave project.

It describes the lab's established processing conventions, AWS
directory structure, alignment workflows, signal normalization,
peak calling, and differential peak analysis.

It also describes a proposed software implementation.

Use the laboratory workflow information to understand existing data.
The requirements for the software project do not govern this
investigation.

### Other supporting documents

- anti-ai-writing-style-guide.md describes Zara's writing preferences.
- The project-specific Claude MEMORY.md files contain technical
  conventions and historical problems.
- Relevant meeting transcripts and laboratory discussions frequently
  contain information absent from formal documentation.
- full-convo.md contains the discussion that led to this investigation.
  Consult it when the origin of a preference or scientific question
  matters.

The model documentation and AI research articles supplied during
preparation explain the motivation for the investigation. They carry
no special scientific authority regarding BAP1 biology.

## 4. Biological background

### BAP1 and Polycomb regulation

BAP1 is the catalytic deubiquitinase of the Polycomb Repressive
Deubiquitinase complex, commonly called PR-DUB.

One of its major substrates is monoubiquitinated histone H2A at
lysine 119.

You will encounter several names for this modification:

    H2AK119ub
    H2AK119ub1
    H2Aub
    K119ub
    K119Ub
    Ub

Within the established histone analysis pipelines, these usually
refer to the same modification. Confirm the target when an abbreviated
label could refer to another experiment.

Polycomb Repressive Complex 1 (PRC1) deposits H2AK119ub.
Polycomb Repressive Complex 2 (PRC2) generates methylation of H3K27,
including H3K27me3.

The conventional relationship between these complexes includes
coordination of H2AK119ub and H3K27me3 at repressed loci.

The laboratory's prior work complicates this account in neurons.

During normal cerebellar maturation, H2AK119ub becomes enriched
within active regulatory elements, including enhancers and promoters.
It also becomes depleted from portions of facultative heterochromatin.

H2AK119ub frequently occurs independently of H3K27me3.

This developmental divergence between PRC1 and PRC2 is central to
the laboratory's interest in BAP1.

A useful starting publication is:

Parmar et al. (2025).
Polycomb repressive complexes 1 and 2 independently and dynamically
regulate euchromatin during cerebellar neurodevelopment.
PLOS Genetics.
https://doi.org/10.1371/journal.pgen.1011843

Read the original publication and distinguish its observations about
normal development from subsequent experiments involving Bap1 deletion.

### Common chromatin measurements

| Measurement | Biological context in this research |
|---|---|
| H2AK119ub | PRC1-dependent histone ubiquitination and the principal BAP1 substrate under investigation. |
| H3K27ac | Acetylation associated with active regulatory elements. |
| H3K27me3 | PRC2-dependent trimethylation associated with Polycomb repression and facultative heterochromatin. |
| H3K27me1 | Monomethylation examined in relation to transcription and gene-body chromatin. |
| H3K4me1 | Enhancer-associated modification used in regulatory element classifications. |
| H3K4me3 | Modification associated with active promoters and transcription initiation. |
| H3K36me2 | Broad chromatin modification implicated in regional DNMT3A targeting. |
| H3K36me3 | Modification associated with transcription across gene bodies. |
| H2A.Z and H2A.Zac | Histone variant and its acetylated form, examined at regulatory elements. |
| Ring1B | PRC1 catalytic component examined in relation to H2AK119ub redistribution. |
| ATAC-seq | Chromatin accessibility. |
| MeCP2-GST | Affinity-based CUT&RUN signal from a recombinant methylation-binding reagent. |
| CTCF | Chromatin architectural protein. Available materials may include experimental signal, reference peaks, and sequence motifs. |

These associations provide biological context. Their interpretation
depends on cell type, developmental stage, genomic location, and the
combination of measurements.

### Experimental systems

The principal molecular system is the mouse cerebellum following
conditional deletion of Bap1 in the granule neuron lineage.

The laboratory uses the Math1/Atoh1-Cre system to target granule
neuron progenitors.

Names in the materials include:

    Bap1 f/f, Math1-cre
    Bap1fl/fl; Math1-Cre
    BAP1-KO
    Bap1 mutant
    mut
    KO

Control samples may appear as ctrl, control, WT, or littermate control.

Use the relevant experimental records to establish the actual genotype
when the distinction matters. A computational WT label alone does not
establish the exact floxed allele or Cre status.

The abundance of granule neurons makes the cerebellum particularly
useful for bulk chromatin measurements.

The nuclear isolation procedure further enriches for small granule
neuron nuclei. The resulting preparations can still contain other cell
types.

Consider differences in cellular composition and maturation when
interpreting bulk measurements, particularly across developmental
stages.

### Developmental stages

The most common comparison is between an early postnatal stage and
a mature adult stage.

Early samples frequently correspond to P12. The Hi-C documentation
also uses P12/P13.

Adult samples carry several more specific age labels in different
experiments. Examples include P51, P60, and approximately three months.

The BAP1 manuscript describes P12 and three months for its principal
molecular comparisons. The Biomodal developmental analysis uses P12
and P60 labels.

Preserve the source-specific ages when they matter.

Adult data provide a particularly useful starting point because of
their extensive characterization and the magnitude of many reported
genotype differences.

Developmental data may be essential for interpreting how those
differences arise.

### Forebrain experiments

The BAP1 manuscript also describes conditional deletion of Bap1 under
Emx1-Cre, affecting forebrain excitatory neurons and other cells in the
targeted lineage.

This experimental system provides behavioral, EEG, and hippocampal
electrophysiological observations.

Reported phenotypes include:

- Developmental and growth delay.
- Altered exploratory behavior.
- Frequent epileptiform discharges.
- Increased intrinsic excitability of CA1 pyramidal neurons.
- Changes in basal synaptic transmission and short-term plasticity.

These observations establish an important functional context.

The primary cerebellar molecular datasets and the forebrain phenotype
experiments involve different experimental systems.

A relationship between a cerebellar molecular observation and a
forebrain physiological phenotype requires additional reasoning and
evidence. Preserve the distinction when discussing mechanisms.

### Other experimental systems

The grant discusses Dnmt3a mutants, compound mutants, additional
developmental stages, purified forebrain nuclei, human induced neurons,
and patient-associated BAP1 variants.

The availability of these materials requires confirmation.

The grant also describes preliminary work involving some of these
systems. Read the relevant section before inferring what the lab has
completed.

## 5. What the laboratory has observed following BAP1 loss

The following account summarizes laboratory reports. Consult the
original evidence when a finding becomes important to your work.

### Bidirectional redistribution of H2AK119ub

The BAP1 manuscript reports little change in total H2AK119ub abundance
in the examined cerebellar nuclear lysates following Bap1 deletion.

Genomic mapping revealed substantial redistribution.

The dominant effect was increased H2AK119ub at numerous euchromatic
loci, particularly active regulatory elements.

Some facultative heterochromatic loci instead lost H2AK119ub.

The number of significantly affected loci was considerably greater
in adult samples than in young samples.

These observations motivate an important distinction between the
overall abundance of a modification and its genomic distribution.

A change in one does not necessarily establish a change in the other.

### H3K27ac and enhancer regulation

Many sites that accumulate H2AK119ub in mutant neurons lose H3K27ac.

This relationship is particularly apparent at distal regulatory
elements, including active enhancers.

The manuscript describes changes in additional measurements at some
of these loci, including H2A.Z, acetylated H2A.Z, and accessibility.

Some loci gain H3K27ac following Bap1 loss, particularly in genomic
contexts associated with Polycomb repression.

### Variable recruitment of H3K27me3

Some euchromatic loci that gain H2AK119ub also acquire H3K27me3.

Other loci accumulate H2AK119ub and lose H3K27ac while retaining
little detectable H3K27me3.

The manuscript explicitly identifies this difference as unresolved.

Possible explanations discussed by the laboratory include residual
H3K27 acetylation, CpG density, DNA methylation, and the availability
of other H3K27 methylation states.

Additional explanations are welcome.

### Ring1B redistribution

The manuscript reports reduced Ring1B binding at heterochromatic loci
that lose H2AK119ub.

It describes weaker evidence for an accompanying increase at
euchromatic loci.

One proposed explanation involves competition for a limited pool of
Ring1B between canonical and non-canonical PRC1 complexes.

The discussion considers differences between stable and transient
chromatin engagement, PRC1 abundance, and the extent of repressed
chromatin in mature neurons.

The observations support investigating this model. The limiting-pool
mechanism remains a hypothesis.

### Chromatin accessibility

The adult ATAC-seq investigation reports bidirectional changes.

Regions with increased accessibility frequently gain H3K27ac and
lose H3K27me3.

Regions with decreased accessibility frequently show the converse.

The relationship between H2AK119ub and accessibility is more variable.

The manuscript discusses potentially different consequences of
H2AK119ub depending on its binding partners and chromatin context.

### Transcription

Nuclear RNA sequencing identified increasing transcriptional
dysregulation with maturation.

The manuscript reports a predominance of reduced expression among
differentially expressed genes.

Affected biological programs include:

- Synaptic transmission and vesicle exocytosis.
- Calcium signaling.
- Cell adhesion and axon guidance.
- Neuronal growth and differentiation.
- Transcription factors involved in neuronal identity.

Several of these programs also appear in the methylation and Hi-C
investigations.

Shared functional enrichment can arise through several mechanisms.
Examine the underlying genes, genomic properties, and experimental
evidence before inferring a shared regulatory pathway.

### Useful example loci

These loci illustrate observations discussed in the manuscript,
grant, or existing investigations.

| Locus | Reported observation |
|---|---|
| Mctp1 | Increased H2AK119ub and reduced H3K27ac at an upstream enhancer without substantial H3K27me3. |
| Rims1 | Similar enhancer behavior at a gene involved in presynaptic function. |
| Lsamp | Increased H2AK119ub and H3K27me3 with reduced H3K27ac, H3K27me1, and transcription. |
| Zbtb20 | Acquisition of repressive modifications and reduced transcription. |
| Myc | Loss of repressive modifications and acquisition of activating modifications at a normally repressed locus. |
| Syt1 | Extensive chromatin remodeling, reduced expression, increased 5mC, and decreased 5hmC. |
| Iqsec3 | Loss of repressive modifications and increased expression. |
| Hox clusters | Loss of heterochromatic H2AK119ub accompanied by reduced Ring1B binding. |
| Hist1 cluster | An example of detectable Ring1B accumulation at sites with increased H2AK119ub. |
| Slc13a1 | Increased MeCP2-GST signal accompanying H2Aub gain and H3K27ac loss in the grant. |
| Auts2 | Heterochromatic regions with reduced MeCP2-GST, H2Aub, and H3K27me3 in the grant. |

Use these loci to understand the laboratory's observations or to
inspect the behavior of particular measurements.

They are selected examples. Their selection limits what they can
establish about genome-wide behavior.

## 6. DNA methylation and the laboratory's current hypotheses

### The measurements

Biomodal DUET evoC provides separate measurements of 5-methylcytosine
(5mC) and 5-hydroxymethylcytosine (5hmC).

The existing code frequently uses:

    mc
    mC
    5mC
    hmc
    hmC
    5hmC
    modC

In the CG analyses, modC generally denotes the combined fraction of
5mC and 5hmC.

Verify the definition in the relevant output.

Conventional bisulfite measurements generally combine these modified
cytosines. The ability to distinguish them is a principal reason the
laboratory uses evoC.

EM-seq provides a separate source of measurements for the non-CG
investigation.

Methylation in non-CG contexts appears as mCH, where H denotes A,
C, or T. Relevant subsets may include mCA, mCAC, CHG, and CHH.

The precise sequence contexts available depend on the input and the
processing pipeline.

