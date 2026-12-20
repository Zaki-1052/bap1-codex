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

### Adult CG methylation observations

The adult analyses report a prominent coordinated change at many
protein-coding gene bodies.

In mutant neurons, 5mC frequently increases while 5hmC decreases.

The converse pattern also occurs.

The direction and magnitude of the changes vary with chromatin state,
genomic annotation, and other properties of the locus.

The adult run-5 summary reports the following gene-body results:

| Quantity | Reported count |
|---|---:|
| Protein-coding gene bodies tested | 20,969 |
| Significant 5mC differences | 10,775 |
| Significant 5hmC differences | 11,484 |
| Significant differences in both modifications | 8,371 |
| 5mC gain and 5hmC loss within the co-significant set | 6,589 |

The final category corresponds to approximately 78.7% of the
co-significant set.

These numbers describe a particular analysis and selection criterion.
They provide orientation when identifying the relevant outputs.

The earlier proposal and the grant contain different numerical
summaries. Some refer to preliminary cohorts, alternative populations,
or different stages of analysis.

Use the original input and output definitions for quantitative claims.

### Interpreting reciprocal changes

An increase in 5mC accompanied by a decrease in 5hmC is compatible
with several biological and measurement processes.

The laboratory has considered:

- Increased deposition of 5mC.
- Reduced conversion of 5mC to 5hmC.
- Changes in subsequent oxidation or removal of modified cytosines.
- Altered transcription affecting gene-body methylation.
- Redistribution of chromatin-regulatory factors.
- Altered neuronal maturation.
- Changes in the cellular composition of the measured population.

Consider the behavior of total modified cytosine, baseline methylation,
individual modifications, and the fraction of modified cytosine
present as 5hmC.

Some existing analyses use:

    5hmC / (5mC + 5hmC)

The code may call this the demethylation ratio.

It describes the relative composition of the measured modified
cytosines. It does not directly measure enzymatic activity or the
rate of demethylation.

5mC and 5hmC measurements also share biological and mathematical
constraints. Consider those constraints when interpreting correlations
or apparent stoichiometry.

Regional 5mC gain and 5hmC loss can occur at different cytosines within
the same gene or regulatory element.

Establish the genomic resolution of any claim about colocalization.

### DNMT3A and H2AK119ub

The R01 develops a model in which H2AK119ub contributes to the
targeting of DNMT3A1 during postnatal neuronal development.

DNMT3A1 contains an N-terminal region implicated in recognition of
H2AK119ub-bearing nucleosomes.

The established H3K36 methylation model involves the DNMT3A PWWP
domain and particularly H3K36me2.

Cole hypothesizes that these mechanisms may operate in different
genomic compartments or at different scales.

The grant discusses H3K36me2 in broad intergenic regions and regional
methylation patterns, and H2AK119ub at more specific regulatory
contexts, including active enhancers, Polycomb targets, bivalent
promoters, and CpG island shores.

The laboratory has generated adult H3K36me2 and H3K36me3 CUT&RUN
materials. Relevant differential result files and existing analyses
are present in the research repositories.

Investigate their applicability before assuming that H3K36 methylation
can only be addressed through future experiments.

Changes in DNA methylation are indirect evidence about DNMT3A
targeting. The grant explicitly discusses the difficulty of directly
mapping DNMT3A occupancy.

### TET-dependent explanations

TET enzymes oxidize 5mC to 5hmC and participate in subsequent
oxidation steps.

The laboratory has considered whether BAP1 loss affects TET expression,
recruitment, accessibility, or activity.

Earlier proposals discuss a combination of increased DNMT recruitment
and impaired TET-dependent oxidation.

**Adult Tet expression remains unresolved.** Result 6 in
Methylation-Paper.md proposes reduced TET expression in adult mutant
cerebellar granule neurons. On December 17, Jai recalled no detectable
adult RNA-seq difference between controls and mutants for any of
Tet1, Tet2 or Tet3 (12-17-transcript.md, lines 317–326).
Zara could not confirm which account reflects the current evidence.

If this affects your interpretation, check the adult genotype contrast
in mariner_hi-c/tads/adult_timepoint_rna-seq-BAP1_WT_KO_v2_Results.xlsx.
Confirm the contrast direction and examine the estimates and uncertainty
for each gene. A decrease in an estimate and a failure to detect a
difference can describe the same result.

The script early-modality/viz_sections/section_94_tet_slc_expression.R
reads that workbook. Its output 94_tet_slc_expression_summary.tsv
includes adult_log2FC and adult_padj. The separate log2_ratio_adult_vs_p12
compares baseMean across ages. It cannot answer the adult genotype question.

Two scripts in mariner_hi-c/biomodal/downstream/scripts/viz_sections/
address related questions. The script `section_26_tet_ko_comparison.R`
compares methylation measurements with an external TET triple knockout
dataset. The script `section_81_tet_mechanism.R` presents an interpretation
of the methylation patterns. Neither settles adult Tet transcript abundance.

Existing analyses examine transcription of Tet genes, methylation
patterns, relationships with chromatin, and comparisons with external
TET perturbations.

Separate the evidence for:

- Changes in Tet RNA abundance.
- Changes in TET protein abundance.
- Changes in chromatin recruitment.
- Changes in enzymatic activity.
- Changes in the measured abundance of oxidation products.

The available measurements may support some of these conclusions more
strongly than others.

### Reciprocal regulation

The grant also considers whether DNA methylation could influence
H2AK119ub deposition through changes in Polycomb recruitment,
particularly around CpG islands.

A relationship between H2AK119ub and methylation could involve
feedback, a common upstream regulator, or different mechanisms in
different genomic contexts.

You have permission to investigate explanations that differ
substantially from the grant's proposed direction of regulation.

## 7. MeCP2-GST and non-CG methylation

### What the MeCP2 experiment measures

The relevant laboratory experiments use recombinant GST-tagged MeCP2
as an affinity reagent in CUT&RUN.

Names include:

    MeCP2-GST
    GST-MeCP2
    MeCP2
    mecp2
    EpiCypher MeCP2

Some older variable names and directory names use ChIP terminology.

Describe the assay accurately in scientific reports.

Maintain the distinction between:

- Recombinant MeCP2-GST binding measured by CUT&RUN.
- Endogenous MeCP2 occupancy in living neurons.
- DNA methylation measured through cytosine conversion or evoC.
- Differential binding peaks.
- Differentially methylated regions (DMRs).

Use biological claims appropriate to the actual measurement.

### Why MeCP2 is interesting

The laboratory has investigated whether MeCP2-GST can provide an
economical indication of neuronal methylation changes.

The R01 describes preliminary correspondence between MeCP2-GST
binding and non-CG methylation in cerebellar granule neurons.

It also explicitly acknowledges uncertainty about the reagent's
specificity and proposes base-resolution methylation measurements
to evaluate the interpretation.

The methylation manuscript raises a related question about whether
MeCP2-GST binding reflects broader chromatin state changes.

Existing computational analyses compare the explanatory contributions
of CG methylation, H2AK119ub, and other chromatin measurements.

One important distinction concerns the methylation variables included
in those analyses.

A model comparing histone modifications with CG methylation alone
cannot establish independence from non-CG methylation.

The dedicated EM-seq project creates an opportunity to examine this
question with additional evidence.

### Differences among prior interpretations

The grant describes increased MeCP2-GST at euchromatic loci where
H2AK119ub increases, and reduced MeCP2-GST at some heterochromatic
loci where H2AK119ub decreases.

The methylation manuscript outline discusses relocation from
euchromatic to heterochromatic loci within genes involved in neuronal
structure and development.

Other existing analyses describe increases at distal intergenic peaks
alongside reductions in average gene-body signal.

These statements may concern different subsets or different definitions
of enrichment and redistribution.

If you investigate this subject, examine the relevant populations,
peak definitions, signal quantification, normalization, genomic scale,
and direction of comparison.

A difference between peak counts and average signal intensity can be
scientifically informative.

### EM-seq

The dedicated EM-seq project is the preferred source for investigating
non-CG methylation.

Zara's previous project records describe substantial problems with
the fidelity of non-CG measurements from the laboratory's evoC
processing. They report discussions with Biomodal about these
problems and poor agreement with reference methylation data.

Historical evoC CHG and CHH files and exploratory analyses remain
in the repositories.

Treat those measurements as historical technical material unless
you establish a sound reason to use them scientifically.

Do not interpret their availability as evidence that the laboratory
considers them reliable non-CG measurements.

Earlier WGBS and EM-seq pilot work also exists. Some of those
experiments used four samples and shallow sequencing.

The dedicated adult EM-seq analysis uses eight sample identifiers,
with four per genotype and representation of both sexes.

Establish the relationships among sequencing batches from their
actual records when needed.

### Conversion and measurement uncertainty

The non-CG signal in this system can be small relative to residual
conversion error.

The existing EM-seq pipeline uses per-sample lambda phage CH rates
as a technical covariate.

The project's statistical code distinguishes the raw methylation
difference from the fitted genotype effect.

    mch_diff

The difference between unadjusted mutant and control mean methylation
rates.

    edger_logFC

The fitted mutant genotype coefficient from the edgeR analysis.

These quantities can have different signs.

Use the fitted genotype effect when interpreting the direction of
the existing adjusted differential analysis. Retain the raw values
where helpful for understanding the measurements.

If developing a different model, explain its interpretation and
the reasons for any consequential differences.

The project has also investigated widespread methylation changes.
A large genome-wide effect could have biological or technical
explanations.

Statistical inflation alone does not resolve that question.

Consider the actual sample behavior, experimental design, conversion
controls, coverage, genomic context, and applicability of assumptions
about the distribution of true effects.

## 8. Developmental comparisons

The developmental data provide an opportunity to examine how the
consequences of BAP1 loss emerge during neuronal maturation.

Several different comparisons reuse the available samples.

### Principal Biomodal comparisons

| Comparison | Positive difference |
|---|---|
| Early genotype | Mutant greater than control at P12. |
| Adult genotype | Mutant greater than control at the adult timepoint. |
| Control development | Adult control greater than P12 control. |
| Mutant development | Adult mutant greater than P12 mutant. |

The timecourse analysis uses P60 minus P12.

The existing adult and P12 genotype analyses use mutant minus
control.

These directions describe the principal analyses. Verify the sign
of individual columns and imported results before combining them.

### Reported patterns

The saved gene-body summaries describe the following predominant
directional patterns among genes significant in both modifications.

| Comparison | Predominant coordinated pattern |
|---|---|
| P12 mutant vs control | 5mC decrease and 5hmC increase. |
| Adult mutant vs control | 5mC increase and 5hmC decrease. |
| Control maturation | 5mC decrease and 5hmC increase. |
| Mutant maturation | 5mC decrease and 5hmC increase. |

The direction of the genotype effect can therefore depend on
developmental stage.

These are summaries of selected populations. Examine the full effect
distributions, the relevant populations, and the direct developmental
comparisons when evaluating their biological meaning.

### A question raised in discussion with Cole

One question concerns whether the adult genotype effect opposes
changes that occur during normal maturation.

Relevant source:

    lab_notes/timecourse-ferguson-meeting.md

Cole specifically expressed interest in comparing the adult genotype
effect with the developmental change in controls.

This comparison differs from selecting loci where both genotypes
show developmental change, or selecting loci where only the control
passes a significance threshold.

Existing analyses examine several of these populations.

### Shared samples

The main developmental and genotype contrasts reuse measurements.

For example:

    Adult genotype effect = Adult mutant - Adult control

    Control developmental effect = Adult control - P12 control

These two quantities share the adult control measurement with opposite
signs.

Variation in that shared measurement can contribute to an inverse
association between the two contrasts.

Consider this relationship when interpreting apparent opposition
between genotype effects and normal development.

A direct genotype-by-development comparison may be informative when
the scientific question concerns different developmental trajectories.

The available design, cohort structure, and technical batches determine
which effects can be separated reliably.

### Developmental significance categories

The existing timecourse analysis defines several classes based on the
significance and direction of changes within each genotype.

An important example is:

    hmc_rise_class == "Control only"

This category identifies genes with a significant positive 5hmC
change in controls that fail to meet the same criterion in mutants.

Some mutant estimates can still be positive.

The category is useful for exploring the biological question that
motivated it. Establishing that the developmental effects differ
between genotypes requires a direct comparison of those effects.

The same principle applies when comparing an apparent absence of
genotype differences at P12 with substantial differences in adults.

### Timing and mechanism

The laboratory is interested in whether histone changes precede
methylation changes and how these relationships develop over time.

Two developmental stages can reveal valuable relationships and
constrain some explanations.

The time at which a change first reaches statistical significance
also depends on effect size, replication, coverage, and measurement
precision.

Use the temporal resolution and experimental design appropriate
to the strength of the proposed conclusion.

## 9. Three-dimensional genome organization

Hi-C is one of the areas in which Zara and Cole are particularly
interested in further scientific discovery.

The laboratory has already characterized many aspects of chromatin
organization in Bap1 mutant cerebellum.

You have considerable freedom to investigate relationships between
genome organization and the other molecular measurements.

### Existing biological interpretations

Earlier investigations have proposed several related observations.

- Extensive chromatin loop remodeling in adult mutant neurons.
- Considerably fewer differential loops at the early timepoint.
- Weakening of some enhancer-associated interactions.
- Loss of long-range Polycomb-associated contacts.
- Strengthening of some short-range contacts in repressed chromatin.
- Changes in interaction density within chromatin domains.
- Altered compartment strength and organization.
- Relationships between differential interactions, H2AK119ub,
  and transcriptional dysregulation.

Earlier presentations and scientific proposals describe a model in
which BAP1 loss weakens enhancer interactions while favoring local
Polycomb-associated organization.

These interpretations depend on particular loop sets, annotations,
normalization choices, genomic distances, and definitions of
chromatin state.

Investigate their applicability to the questions you develop.

### Hi-C experimental structure

The documented Hi-C experiments use three biological replicates per
genotype at each principal developmental stage.

The analysis materials commonly identify these stages by batch:

    250402    late / adult
    250831    early / P12 or P13

Use these identifiers when locating existing data.

The dates in historical filenames are part of their identifiers.

The principal genome assembly is mm10 (GRCm38).

### Existing differential loop workflow

The documented analysis uses:

- Juicer HiCCUPS loop calls.
- Resolutions of 5 kb, 10 kb, and 25 kb.
- Replicate loop calls merged with mariner.
- A 10 kb merging radius in the documented workflow.
- Contact extraction in 5 x 5 pixel windows.
- VC-normalized observed contacts in the established analysis.
- Summation across the 25 pixels for each loop and replicate.
- edgeR quasi-likelihood differential testing.
- A mutant-versus-control comparison.
- TMM normalization.
- Multiple-testing correction.
- Cross-resolution matching and additional filtering.

See loops-stats.md and final-hic-methods.md for the detailed
implementation and thresholds.

The opening summary of final-hic-methods.md mentions merged maps for
loop calling. Its detailed loop detection section and loops-stats.md
describe individual HiCCUPS calls on six replicate libraries.

Merged maps also have documented uses in other analyses, including
stripe detection and aggregate peak analysis.

Consult the actual inputs when the distinction matters.

### Loop populations

Several historical loop sets coexist.

| Population | Reported size |
|---|---:|
| Adult tested loops across resolutions | 39,344 |
| Adult loops with FDR < 0.05 | 7,981 |
| Increased contacts in the adult FDR set | 4,253 |
| Decreased contacts in the adult FDR set | 3,728 |
| Adult stringent nonredundant loops | 2,910 |
| Early tested loops | 39,124 |
| Early stringent nonredundant loops | 165 |

The documented stringent criteria include absolute logFC greater
than 0.3 and FDR below 0.03.

These counts describe specific historical outputs.

Cre-associated filtering, alternative normalization, different
selection criteria, and cross-resolution handling can change the
analysis population.

The adult annotated master table uses the 7,981-loop population
in its original construction.

For many scientific questions, access to the complete tested
population is important. A table containing only significant loops
cannot provide every relevant comparison population.

### Loop anchors and spans

The laboratory has developed analyses that separately quantify
signals at:

- The first loop anchor.
- The second loop anchor.
- The intervening genomic region.

The anchor-span table defines the interior separately from the
anchors.

This distinction is useful when examining whether changes are
localized to regulatory elements or distributed across a broader
chromatin region.

A physical interaction can connect two loci that differ substantially
in chromatin state and molecular response.

Consider whether the identity and behavior of the interacting partner
provide information beyond the local properties of either anchor.

Some anchors participate in multiple loops. Some interactions also
occur at several resolutions.

Account for these relationships when evaluating the evidence.

### Chromatin classifications

Existing analyses use several overlapping approaches to classify
chromatin.

These include:

- Individual CUT&RUN peak overlaps.
- Priority-based combinations of histone marks.
- ChromHMM states.
- Promoter proximity.
- Experimental CTCF peaks.
- CTCF DNA motifs.
- Structural, cis-regulatory, mixed, and unclassified loop labels.
- Hi-C compartment and subcompartment assignments.

Definitions differ between scripts and projects.

For example, the loop and stripe annotation workflows use related
priority systems with different classification rules.

Some laboratory conventions describe H3K4me1 and H3K27me3 overlap
as a repressed enhancer. Bivalent promoter annotations commonly
involve H3K4me3 and H3K27me3.

Inspect the actual definitions before combining classifications.

A CTCF motif identifies sequence potential. Experimental CTCF signal
provides a different type of evidence.

A CTCF reference track or control-only measurement cannot establish
a genotype-dependent change in CTCF binding.

### Domains and compartments

The available Hi-C analyses examine several distinct quantities.

| Analysis | Quantity |
|---|---|
| HOMER TAD analysis | Interaction density or inclusion ratio in consensus domains. |
| TADCompare | Changes in domain boundary properties, including shifts, splits, merges, and strength changes. |
| HOMER compartment analysis | Principal component measurements of A/B compartment structure. |
| CALDER2 | Subcompartment organization. |
| Stripenn | Chromatin stripe detection and scoring. |
| GENOVA APA | Aggregate contact enrichment around selected interaction coordinates. |

The documented HOMER compartment workflow corrects PC1 orientation
so positive values correspond to the A compartment.

Check the convention of the specific input, particularly when
combining outputs from different programs.

A continuous change in PC1 and a categorical A/B switch describe
different events.

The BAP1 manuscript also uses the word compartment when discussing
euchromatin and facultative heterochromatin defined by histone
modifications.

These classifications capture related aspects of chromatin at
different genomic scales. Preserve the distinction.

Stripe detection uses merged maps in the documented workflow,
followed by replicate-level scoring of a combined set of stripes.

A stripe detected in only one condition may receive a gained or
lost label based on detection. Check whether the associated result
also has replicate-level statistical support.

### Existing discussion about differential loop methods

Zara has described an alternative analysis by Challana Tea involving
diffHic and the treatment of normalized counts in edgeR.

The laboratory continues to use its established loop list.

Zara did not expect Challana's alternative results to be present
in the synchronized repository. They may exist elsewhere on the
instance or in laboratory communications.

There are also existing scripts examining VC and unnormalized
contact measurements.

You may investigate this issue if it becomes relevant to a scientific
conclusion.

Resolving the method comparison is not a primary objective.

## 10. Repository guide

The paths below are useful entry points into the existing research.

They describe the local materials examined during preparation.
Confirm availability in the synchronized workspace.

### mariner_hi-c/

This repository contains much of the laboratory's Hi-C work,
experimental annotations, adult methylation analysis, and historical
multimodal investigations.

Despite its name, its scope extends well beyond differential loops.

#### loops/

Useful starting files:

    loops-stats.md
    loops/README.md
    loops/config/
    loops/docs/
    loops/scripts/run_full_pipeline.sb
    loops/scripts/prep_loops.R
    loops/scripts/extract_counts.R
    loops/scripts/aggregate.R
    loops/scripts/edgeR.R
    loops/scripts/compare_resolutions.R
    loops/scripts/generate_final_results.py
    loops/scripts/build_master_loop_table.R
    loops/scripts/build_anchor_span_signal.R

The run_full_pipeline.sb workflow includes the three principal
resolutions. Other historical drivers may run a subset.

Important output locations include:

    loops/outputs/250402-late_outputs/merged_loops/
    loops/outputs/250831-early_outputs/merged_loops/
    loops/output/master_loop_table/late/

Important filenames include:

    merged_all_results.tsv
    non_redundant_loops.tsv
    master_annotated_loops.tsv
    anchor_span_signal.tsv
    significant_loops.tsv
    build_master.log
    build_signal.log

The master table and anchor-span table share loop identifiers.

The anchor-span table includes separate measurements for multiple
histone marks and ATAC at each anchor and the intervening span.

The repository contains both output/ and outputs/ directories and
several additional copies of loop results.

Establish the relevant processing version before selecting an input.

Other useful scientific scripts include:

    developmental_comparison.R
    h2ak119ub_loop_integration.R
    polycomb_shared_anchor_analysis.R
    loop_distance_analysis.R
    loop_distance_ep_filtered.R
    loop_distance_k27me3_global.R
    loop_compartment_crossref.R
    network_analysis.R
    deg_loop_anchor_violin.R
    cpg_ctcf_analysis.R
    ctcf_motif_analysis.R
    compare_polycomb_vc_vs_none.R

These may contain useful analyses, intermediate results, or
alternative definitions of biological populations.

#### tads/

Useful starting locations:

    tads/README.md
    tads/scripts/
    tads/results/
    tads/tad-pc-analysis/
    tads/TADCompare.Rmd
    tads/TadCompare-CONTEXT.md
    tads/cre_artifact_blacklist.bed

This directory also contains important RNA-seq results, including:

    adult_timepoint_rna-seq-BAP1_WT_KO_v2_Results.xlsx
    young_timepoint_rna-seq-Bap1Math1paired_ctrl_mut_Results.xlsx

Several methylation analyses import these results.

#### stripes/

The repository contains materials for Stripenn and Quagga.

    stripes/stripenn/
    stripes/quagga/

Consult the individual workflow documentation and outputs to
establish which analyses were completed.

#### abc/

The Activity-by-Contact project investigates enhancer-gene
relationships in control and mutant cerebellum.

This is a particularly relevant source of existing work connecting
local regulatory activity, Hi-C contact frequency, H2AK119ub, and
gene expression.

The analysis uses the Broad Institute ABC model and includes
additional laboratory-specific downstream investigations.

Start with:

    abc/README.md
    abc/scripts/
    abc/results/

Existing investigations include:

- Predicted enhancer-gene relationships.
- Differential ABC scores.
- Changes in enhancer activity and contact frequency.
- Paired loop-anchor overlap.
- K119ub-associated enhancer subsets.
- Discordance between predicted enhancer changes and RNA expression.
- Loop classifications within enhancer subsets.
- Relationships between ABC components and expression.

Useful results include:

    delta_abc_all_pairs.tsv
    delta_abc_annotated.tsv
    delta_abc_with_rnaseq.tsv
    gene_level_summary.tsv
    paired_anchor_all_matches.tsv
    discordant_gene_characteristics.tsv
    k119ub_abc_enhancer_merged.tsv

Examine both normalized ABC scores and their underlying components.

The differential analysis also retains an unnormalized score
difference, delta_unnorm.

The columns hic_data_wt, hic_data_ko, and has_hic_either distinguish
pairs with positive raw contact measurements from pairs that may
depend on the model's distance-based contact estimate.

This distinction matters when making claims about physical
interactions.

ABC scores use accessibility, histone modifications, and contact
frequency as inputs.

Agreement between an ABC prediction and one of its input measurements
provides limited independent support. Identify which information
enters each derived quantity.

#### peaks/

This directory contains experimental peaks, consensus regions,
histone modifications, accessibility data, CTCF materials, and
various annotations.

Historical paths include:

    peaks/bws/
    peaks/intersect/
    peaks/diffbind/
    peaks/loop_annotation_extended/
    peaks/CTCF.bed
    peaks/ctcf_motifs_mm10.bed

Zara's project records identify peaks/bws/ as a source of late
timepoint tracks.

Do not assume it supplies corresponding P12 measurements.

Additional BigWigs may be provided alongside the repositories in
directories synchronized from SDSC.

#### lab/

Historical laboratory pipelines are available under:

    lab/pipeline-scripts/

Useful subdirectories include:

    cutruntools/
    data_workdir/
    data2_workdir/
    media_normalization/
    DPA/

These materials can help establish the provenance of existing
CUT&RUN, ATAC, and Hi-C data.

### mariner_hi-c/biomodal/downstream/

This is the principal adult Biomodal analysis project.

It is also one of the richest sources of existing multimodal work.

Start with:

    scripts/viz_sections/_shared_config.R
    scripts/viz_sections/run_all_sections.sh
    modality/metadata.tsv
    modality/outputs/run-5/
    docs/PAPER_RESULTS_SYNTHESIS.md
    docs/results/
    docs/UPDATE.md
    plots/visualizations/
    plots/visualizations/tables/

The _shared_config.R file identifies many of the actual input files,
including the relevant methylation outputs, experimental peak files,
RNA results, reference data, and signal tracks.

The adult project calls its main deep-sequencing analysis run-5.

The supplied metadata contains eight samples, four per genotype,
with two males and two females per genotype across two batches.

The recorded adult gene-body DMR command includes sex and batch
as covariates.

Some written summaries describe only the inclusion of sex. Consult
the recorded command when reproducing a particular comparison.

The primary 5mC and 5hmC outputs are under:

    modality/outputs/run-5/outputs_CG/Results/

The relevant gene annotation includes:

    gencode.vM25.mouse.genes.annotation/

Other annotations include promoters, transcription start site
regions, CpG islands, shores, and shelves.

The modality output directories often contain JSON metadata with
the executed command and associated inputs.

These records are particularly useful when identifying the relevant
analysis version.

#### Important historical documentation issue

The adult summary_statistics.txt contains a hardcoded four-sample
description originating in section_09_summary.R.

The run-5 configuration, sample sheet, and associated QC materials
identify eight samples.

The previous PAPER_RESULTS_SYNTHESIS.md also documents this issue.

Use the actual sample metadata and recorded execution information.
There is no need to repeatedly investigate the stale header.

The synthesis document also contains historical statements about
the absence of P12 DUET data. The later early-modality project
contains P12 results.

#### H3K36 methylation

Relevant adult DiffBind materials are present under:

    peaks/03_2026_H3K36me2 files/
    peaks/03_2026_H3K36me3 files/

The shared configurations describe H3K36me2 results from MACS2
narrow peaks and H3K36me3 results from SEACR stringent peaks.

The existing analyses include gene-body, boundary, and combined
H3K36 investigations.

These are relevant to the alternative explanations discussed in
the R01.

### early-modality/

This project contains P12 genotype analyses, control and mutant
developmental comparisons, adult follow-up investigations, and
recent work requested during meetings with Cole.

The name of the repository does not determine the age of every
dataset it contains.

Start with:

    CONTEXT.md
    viz_sections/_shared_config.R
    run_viz_sections.sh
    Results/
    Reports/
    data/
    hpc/
    timecourse/
    docs/
    html/
    todo.md

The existing CONTEXT.md introduces an earlier state of this
particular repository. Some sections have become outdated.

The P12 sample configuration includes eight samples, four per
genotype, with both sexes represented.

The P12 samples use identifiers containing P12 and replicate
suffixes such as -1 and -2.

The current configuration labels these samples as batch 3.

The recorded P12 gene-body differential comparison includes sex
as a covariate.

Useful reference walkthroughs include:

    html/early_modality_walkthrough.html
    html/timecourse_walkthrough.html
    html/ctrl_reference_walkthrough.html
    html/downstream_analyses_walkthrough.html
    html/cpg_island_developmental_walkthrough.html
    html/cpg_island_genotype_late_walkthrough.html
    html/escaper_go_walkthrough.html

These walkthroughs can help you quickly understand the existing
analyses and discover figures worth examining.

Check their coverage against current scripts and outputs.

#### Developmental analysis

Start with:

    timecourse/CONTEXT.md
    timecourse/scripts/_timecourse_config.R
    timecourse/run_timecourse_sections.sh
    timecourse/outputs_CG_ctrl_timecourse/
    timecourse/outputs_CG_mut_timecourse/
    timecourse/plots/

Useful scripts include:

    section_90_cross_genotype_overlap.R
    section_91_mutant_unique_enrichment.R
    section_92_k119ub_timecourse_enrichment.R
    section_93_mecp2_aging_timecourse.R
    section_94_hmc_rise_lost_in_mutant.R
    section_95_ratio_heatmap_and_pca.R
    section_96_cpg_island_cross_genotype.R
    section_99_ctrl_reference_figures.R

These are within timecourse/scripts/.

The timecourse project reuses the P12 and adult Biomodal cohorts.

Its principal comparisons examine developmental changes separately
within controls and mutants.

The recorded timecourse commands include sex as a covariate and use
the condition order P12 P60.

#### Adult H2AK119ub peak methylation

An important recent investigation is:

    viz_sections/section_102_k119ub_peak_methylation.R

Its input materials include:

    Results/k119ub_adult_peaks.annotation/
    Results/k119ub_p12_peaks.annotation/
    data/PI/adult/

The adult region definitions include:

    K119ub_fullpeak_up.bed
    K119ub_fullpeak_down.bed
    K119ub_fullpeak_invariant.bed

The adult custom-region analysis uses methylation measurements
within the H2AK119ub peak regions themselves.

This differs from associating a peak with a gene and examining
methylation across that entire gene body.

Existing and recently developed sections examine:

- DMR enrichment among different H2AK119ub categories.
- Per-sample regional methylation fractions.
- Effect sizes among significant regions.
- Methylation change distributions across all peaks.
- Concordance between changes in 5mC and 5hmC.
- Relationships with H2AK119ub signal.
- Overlap with genomic annotation classes.
- Gene-body-overlapping and outside-gene-body peak populations.

Check the current execution status of the newest sections before
depending on their results.

In the December 17 discussion, Cole recalled an odds ratio near three
for increased H2AK119ub and increased 5mC. Jai wanted to know what
fraction of loci actually moved together. His 20% example was
hypothetical. Trace the reported odds ratio to the original table
before citing a value (12-17-transcript.md, lines 152–167 and 212).

Section 102 offers several ways to revisit that discussion.

| Panel | Question |
|---|---|
| 102e | How often does significant 5mC or 5hmC gain or loss occur at gained or lost H2AK119ub peaks relative to invariant peaks? |
| 102j | How do 5mC and 5hmC log2 fold changes vary together within each H2AK119ub category? |
| 102k | Among peaks matched by coordinates, how often do the H2AK119ub fold change and 5mC difference have the same sign? |
| 102i and 102l | How do the patterns differ inside and outside gene bodies? |

For Jai's question about ubiquitination and 5mC, start with 102k.
Check which peaks entered each comparison. A large relative enrichment
in 102e and a response at a minority of peaks can both be true.

### emseq-repo/

The dedicated non-CG methylation project.

The original laptop checkout was located under Documents/VS_Code/.
The synchronized directory is repos/emseq-repo/. The separate
mariner_hi-c/biomodal/emseq/ directory remains part of that repository.

Useful starting files:

    handoff.md
    scripts/submit_mch_pipeline.sh
    scripts/submit_ca_pipeline.sh
    scripts/mch_aggregate_sample.R
    scripts/mch_differential.R
    scripts/mch_dmrseq.R
    scripts/mch_integration.R

Useful result locations include:

    results/genebody/
    results/ca_genebody/
    results/integration/
    results/plots/
    results/ca_plots/

The gene-body mCH analysis includes:

    mch_analysis_summary.txt
    mch_differential_results.tsv
    mch_sample_matrix.tsv

The project has separate processing for combined CH measurements
and CA-specific investigations.

The established gene-body pipeline combines CHH and CHG information,
aggregates counts, and uses edgeR quasi-likelihood testing with
coverage incorporated through an offset.

It also contains an approach to region-level discovery using dmrseq.

Existing integration outputs include:

    cg_hmc_mch_threeway.tsv
    cg_mch_correlation.tsv
    cg_mch_quadrant_counts.tsv
    genelength_interaction_model.tsv
    k119ub_overlap_fisher.tsv
    k119ub_direction_wilcoxon.tsv
    mecp2_overlap_fisher.tsv
    mecp2_direction_wilcoxon.tsv
    fgsea_neuronal.tsv
    integration_summary.txt

The directory adult_mecp2_vs_h2aub/ contains additional investigations
of MeCP2 and H2AK119ub.

Some earlier EM-seq and WGBS data and method comparisons also reside
under mariner_hi-c/biomodal/.

Establish the relationship between these materials before combining
them.

## 11. Previous scientific investigations

This section is an index of research opportunities and existing work.

Use it to discover analyses that may contribute to your investigation.

Do not interpret it as a completion checklist.

### Adult Biomodal visualization sections

The directory:

    mariner_hi-c/biomodal/downstream/scripts/viz_sections/

contains a substantial collection of individual R analyses.

The corresponding results often appear in:

    plots/visualizations/
    plots/visualizations/tables/
    docs/results/

The filenames and section numbers provide a convenient way to
navigate between code, figures, and documentation.

The following guide describes their principal subjects.

| Sections | Existing analytical work |
|---|---|
| 01–09 | Quality control, sample correlations, differential methylation, effect sizes, coordinated changes, and enrichment. |
| 10–16 | Chromatin states, MeCP2, accessibility, loops, H2AK119ub, and 5hmC relationships. |
| 17–19 | H2AK119ub association, quantitative BigWig signal, and H3K27ac peak analysis. |
| 20–21 | RNA-seq relationships and discordant methylation changes. |
| 22–26 | Modified cytosine ratios, baseline 5hmC, DNMT3A hypotheses, and comparisons with TET perturbation. |
| 27–31 | Loop anchors, A/B compartments, Polycomb targets, coordinated methylation, and MeCP2. |
| 32–37 | Historical CHG exploration, multimark DiffBind integration, and permutation analyses. |
| 38–41 | H3K36me3, H3K36me2, and attempts to distinguish methyltransferase-associated explanations. |
| 42–50 | Gene ranking, allele-specific methylation, comparative BAP1 work, genome browser loci, CTCF, CpG islands, and motif analysis. |
| 51–58 | Historical non-CG exploration, CG measurements, TAD organization, and MeCP2-related analyses. Check the source of non-CG measurements carefully. |
| 59–63 | MeCP2 and H2AK119ub quadrants, enrichment, stoichiometry, multivariable regression, and combined visualizations. |
| 64–71 | Global summaries, measurement scale, subcompartments, chromatin-stratified methylation, and MeCP2 relationships. |
| 72–78 | Neuronal gene characterization, chromatin remodeling, MeCP2 signal reconciliation, developmental binding, and neuronal specificity. |
| 79–88 | Manuscript-oriented figures and summaries of the proposed methylation phenotype and mechanisms. |
| 89–91 | Subcompartment and PC1 comparisons, 5hmC gradients, compartment transitions, and modified cytosine balance. |
| 92 | Comparison of non-CG measurement methods. |
| 93 | Grant-related figures. |

Some analyses are repeated in early-modality/viz_sections/ with
different inputs, modifications, or intended applications.

Use the repository and filename together when referring to a section.

### Investigations worth knowing about

The following are examples of existing work that may be particularly
useful for multimodal discovery.

Their presence here carries no requirement to prioritize them.

#### Relationships between loop anchors and methylation

Relevant adult Biomodal sections:

    section_27_methylation_hic_loop_anchor_integration.R
    section_29_ab_compartment_methylation_mapping.R
    section_31_mecp2_loop_anchor_integration.R
    section_35_permutation_atac_loops.R
    section_36_permutation_domains.R
    section_47_ctcf_anchor_methylation_overlay.R

The laboratory has already investigated overlap between differential
loops and methylation changes, including associations with H2AK119ub.

Examine the existing questions and results before deciding what
additional information would be useful.

Some questions concern gene-level enrichment. Others concern local
signal at anchors, the identity of interacting partners, or the
relationship between a regulatory element and its target gene.

These differences can lead to substantially different biological
interpretations.

#### MeCP2 binding and chromatin state

Relevant adult Biomodal sections:

    section_59_quadrant_log2_scatter.R
    section_60_mecp2_status_epigenetic_profiles.R
    section_62_multifeature_chromatin_regression.R
    section_63_mecp2_master_heatmap.R
    section_65_mecp2_methylation_scale.R
    section_67_mecp2_k119ub_unmethylated.R
    section_71_mc_hmc_ratio_mecp2_k119ub.R
    section_75_mecp2_signal_reconciliation.R
    section_83_mecp2_redistribution.R
    section_86_mecp2_chromatin_reader.R

Some analyses investigate MeCP2-GST signal at individual binding
peaks. Others aggregate changes across gene bodies or classify genes
according to overlapping differential peaks.

Section 62 compares models incorporating chromatin measurements and
CG methylation.

Section 75 examines differences between the direction of aggregate
gene-body signal and the counts of differential binding peaks.

Sections 83 and 86 assemble results from several earlier analyses
for manuscript-oriented figures.

Inspect the underlying tables and original analyses when evaluating
their interpretation.

In particular, a gene with no significant CG methylation difference
may still have a meaningful change in CG methylation, a localized
change below the gene-body resolution, or a change in non-CG
methylation.

#### Chromatin compartments and DNA methylation

Relevant sections:

    section_66_subcompartment_methylation.R
    section_89_subcompartment_pc1_crossvalidation.R
    section_90_5hmc_subcompartment_gradient_mechanism.R
    section_91_compartment_shift_stoichiometry.R

The laboratory has examined methylation changes across subcompartments,
continuous compartment scores, compartment switching, and differences
between 5mC and 5hmC behavior.

Existing tables include:

    90_per_gene_pc1_assignment.tsv
    90_pc1_regression_coefficients.tsv
    90_gradient_steepness_bootstrap.tsv
    90_interaction_test.tsv
    90_variance_partition.tsv
    91_per_gene_shift_stoichiometry.tsv
    91_shift_methylation_summary.tsv
    91_stoichiometric_ratios.tsv

Some historical analyses also use mediation terminology and propose
a mechanistic order of events.

Examine the causal assumptions before relying on those interpretations.

#### Normal developmental trajectories

Relevant materials include:

    early-modality/timecourse/
    early-modality/PLAN-cross-genotype-timecourse.md
    early-modality/viz_sections/section_94_tet_slc_expression.R
    lab_notes/timecourse-ferguson-meeting.md

The existing timecourse work examines developmental methylation
changes within each genotype, shared and distinct populations,
and their relationship to the adult phenotype.

The separate section_94_tet_slc_expression.R examines expression
measurements for TET enzymes and selected vitamin C transporters.

Take care with duplicated section numbers.

    timecourse/scripts/section_94_hmc_rise_lost_in_mutant.R

and

    viz_sections/section_94_tet_slc_expression.R

answer different questions.

#### B-compartment escapers

The early-modality project contains an investigation of H3K27ac
peaks that gain signal in mutant samples despite their assignment
to the B compartment.

Relevant scripts:

    viz_sections/section_95_escaper_methylation.R
    viz_sections/section_96_escaper_histone_vs_rna.R

The existing scripts describe a selected population of 113 peaks.

They examine methylation, histone modifications, and transcription
in relation to these loci.

Other relevant materials include escapers_FINAL.csv and the
escaper walkthroughs under html/.

The biological meaning of this population depends on how the
compartment, peak, and change criteria were defined.

#### CpG islands, gene bodies, and exons

Relevant existing work includes:

    section_40_cpg_island_developmental.R
    section_96_cpg_island_cross_genotype.R
    section_97_cpg_island_methylation.R
    section_99_exon_metagene.R
    section_99b_exon_metagene_adult.R

The first two occur in the timecourse scripts.
The remaining scripts occur in early-modality/viz_sections/.

The laboratory has examined different genomic resolutions,
including individual CpG islands, gene bodies, exon boundaries,
and individual regulatory regions.

A gene-body average can conceal localized changes at a promoter,
exon, regulatory element, or intragenic region.

#### Enhancer activity and physical contacts

The ABC project contains investigations that explicitly separate
components of enhancer-gene predictions.

Useful scripts include:

    abc/scripts/step9b_paired_anchor_analysis.R
    abc/scripts/step10_k119ub_abc_correlation.R
    abc/scripts/step11_enhancer_subset_analysis.R
    abc/scripts/step12_activity_contact_scatter.R
    abc/scripts/step13_discordant_gene_analysis.R
    abc/scripts/step14_loop_type_at_enhancer_subsets.R
    abc/scripts/step15_abc_component_vs_expression.R
    abc/scripts/step16_k119ub_filtered_scatter.R

These materials may help investigate why apparently similar local
chromatin changes have different transcriptional consequences.

They also provide existing enhancer-gene assignments that can be
compared with other approaches.

## 12. Technical conventions and known complications

The following information comes from previous project work,
laboratory methods, and historical AI memories.

These notes should help you avoid repeating known mistakes.

### Different timepoints can share similar filenames

The repository early-modality contains both early and adult work.

The mariner_hi-c peak and BigWig directories include substantial
adult material.

Some HPC directories use early-output and late-output to reflect
processing history. The names alone may provide an unreliable
indication of sample age.

Use the established configurations, sample metadata, and recorded
commands to identify the relevant dataset.

Some measurements are available for only one genotype or timepoint.
For example, the existing P12 configuration includes a control
H3K4me3 track without a corresponding mutant entry in that set.

A missing comparison limits what can be concluded from that
particular measurement.

### Biological replication and pooling

The BAP1 manuscript reports different replicate counts across its
principal assays.

| Measurement | Early samples per genotype | Adult samples per genotype |
|---|---:|---:|
| H2AK119ub CUT&RUN | 4 | 6 |
| H3K27ac CUT&RUN | 4 | 5 |
| H3K27me3 CUT&RUN | 4 | 4 |
| Nuclear RNA-seq | 5 | 7 |
| ATAC-seq | See available records | 6 |
| Hi-C | 3 | 3 |
| Principal Biomodal genotype comparisons | 4 | 4 |

The first five rows summarize the supplied BAP1 manuscript.
Hi-C and Biomodal counts come from their respective project materials.

These values provide orientation. Other experiments and updated
releases can have different sample counts.

The grant describes preliminary methylation studies in which
individual samples contained equimolar DNA pooled from three
biological replicates.

Establish which cohorts used this design when it matters.

A pool with one library-level measurement supplies one observed
sample for that analysis. Do not multiply the number of independent
measurements by the number of contributing animals.

Likewise, equal replicate counts across assays do not establish
that the same animals contributed to each assay.

Cross-modality relationships at the genomic level can be investigated
even when samples are independent. Individual-level relationships
require appropriate sample correspondence.

### CUT&RUN normalization

The laboratory frequently uses a percentile-based normalization
procedure referred to as Roman normalization.

Files with names ending in .rnorm.bw are associated with this
procedure.

The BAP1 manuscript describes normalization using the heights of
high-percentile peaks after excluding known alignment artifacts.

It also distinguishes:

- Non-normalized BAM inputs to differential peak analysis.
- Normalized signal tracks used for visualization.
- Quantification of normalized signal within predefined regions.

The appropriate input depends on the intended measurement.

Confirm how an existing track was generated when a conclusion
depends on absolute abundance, global changes, or normalization.

Avoid normalizing an existing measurement again without understanding
its current scale.

### Peak definitions

The laboratory has used multiple peak callers and region definitions,
including:

- SEACR.
- MACS2 narrow.
- MACS2 broad.
- Individual sample peaks.
- Consensus peaks.
- Summit-centered intervals.
- Full peak regions.
- Regions defined using another assay or annotation.

The supplied manuscript methods describe several of these approaches
for different purposes.

For example, the current methylation outline mentions SEACR in its
DiffBind methods and MACS2 broad in its figure preparation notes.

The relevant BED records, pipeline inputs, and scripts can help
establish which peak definition contributed to a particular analysis.

A full peak, a 401 bp summit window, and a gene overlapping that peak
are different genomic units.

### Genomic annotation and coordinates

The principal reference genome is mm10 (GRCm38).

Many analyses use GENCODE vM25. Others use UCSC knownGene, RefSeq,
Entrez identifiers, or TxDb annotations.

Confirm the relevant definitions when joining data across projects.

Pay attention to:

- BED and GRanges coordinate conventions.
- Gene and transcript identifiers.
- Version suffixes on Ensembl identifiers.
- Gene symbols shared by multiple records.
- Alternative transcription start sites.
- Chromosome naming.
- Overlapping genes and regulatory annotations.
- One-to-many relationships between peaks, genes, and loops.
- Different region widths and resolution.

Gene identity and experimental sample identity are separate issues.

A repeated gene symbol in a table can represent multiple genomic
records. Understand those records before aggregating them.

### Math1-Cre-associated genomic artifacts

The laboratory has identified specific regions associated with the
Math1-Cre transgene and linked genetic background.

The current supplied file is:

    mariner_hi-c/tads/cre_artifact_blacklist.bed

It contains three regions:

    chr6    64725000    64735000    Atoh1_locus
    chr8    49660000    49835000    Math1cre_insertion_site
    chr8    30000000    43000000    Math1cre_haplotype_block

Read the current BED file and associated audit documentation when
using these regions.

The repository contains results with labels including:

    crefiltered
    cre_removed

Establish the exact filtering behavior of the selected version.

The Cre-associated exclusions are distinct from conventional
genome assembly gaps, general alignment blacklists, and the
laboratory's signal normalization blacklist.

Pay particular attention to apparent genotype differences near
these regions and interactions involving them.

### Selection of significant regions

A recurring issue in the existing work concerns which observations
enter a figure or statistical comparison.

For example, plotting the distribution of methylation differences
only among significant DMRs can create an apparent depletion of
values near zero.

A recent discussion with Cole motivated examining the complete
distribution of methylation changes at H2AK119ub peaks, including
regions without significant DMRs.

The relevant script is:

    early-modality/viz_sections/section_102_k119ub_peak_methylation.R

The original significant-region analysis and the full-distribution
analysis answer different questions.

Pay attention to the underlying population when reusing previous
figures or interpreting an apparent biological pattern.

Related issues include comparisons selected on both variables,
classification of nonsignificant loci as unchanged, and conclusions
based on the fraction of significant observations without considering
effect sizes or statistical power.

### Genomic properties and dependence

Several features of these data can influence more than one analysis.

Examples include:

- Gene length.
- CpG and CH density.
- Baseline methylation.
- Read coverage and mappability.
- Regulatory element density.
- Chromatin accessibility.
- Baseline transcription.
- Genomic distance.
- Contact frequency.
- Local chromatin state.
- Membership in broad genomic domains.

Long genes can contain more measured cytosines, more regulatory
elements, more peaks, and more opportunities to overlap loop
anchors.

Chromatin features are spatially correlated.

Measurements associated with a shared anchor or overlapping genomic
regions can remain dependent even when they occupy separate rows
in a table.

Choose comparison populations and statistical approaches appropriate
to the scientific question.

Preserving a biological relationship of interest can be as important
as accounting for a confounder. Avoid mechanically adjusting away
a potential mediator or defining the comparison in a way that
removes the phenomenon under investigation.

### Methodological disagreements

If an existing method appears questionable, establish its actual
behavior and the consequences of the issue.

An unconventional method may have an experimental justification.

An established method may be inappropriate for a particular
application.

Where possible, quantify how much an alternative changes the
scientific conclusion.

A methodological problem that materially changes the biological
interpretation deserves considerable attention.

A difference in implementation that leaves the relevant result
unchanged can usually be documented and set aside.

## 13. Laboratory discussions and recent research history

The laboratory's understanding has evolved as additional experiments
and analyses became available.

Search relevant laboratory notes, Slack discussions, and Granola
transcripts when they can help establish:

- Why an experiment was performed.
- Which dataset a researcher intended to use.
- How a particular region or sample was defined.
- Which observations surprised the laboratory.
- What Cole has already considered.
- Which questions remain unresolved.
- Whether an analysis was completed, superseded, or revisited.
- Whether additional data are available.

Useful starting documents in lab_notes/ include:

    astra-goal.md
    12-17-transcript.md
    12-17-meeting.md
    timecourse-ferguson-meeting.md
    k119ub-hmc-timecourse.md
    timecourse-cgn-literature.md
    histonemods-vs-methylation.md
    methylation-figs-11-12.md
    open-methylation-items.md
    new-ferg-analyses-methylome.md
    loops-pipeline-findings.md
    emseq-biomodal-results.md
    emseq-mch-mecp2-ub.md
    wgbs-vs-emseq.md
    noncg_mecp2_literature_map.md
    lit_review-bap1.md
    sub-cmpt-methylation-val.md
    tad-methylation.md

These documents vary considerably in age, authorship, and reliability.

Some contain direct meeting transcripts. Others contain preliminary
interpretations, historical questions, copied AI conversations, or
instructions for a particular earlier workflow.

Prefer the relevant original discussion when establishing what
Cole or Zara actually said.

The lab_notes directory also contains material unrelated to this
research. Restrict your exploration to relevant scientific and
technical context.

### December 17 discussion of the methylation paper

Use 12-17-transcript.md for the discussion with Cole and Jai.
12-17-meeting.md is Granola's AI-generated summary. The transcript
occasionally splits one sentence across speakers. Read adjacent turns
when attribution matters.

Jai and Cole discussed leading with the prediction that 5mC changes
in the same direction as H2AK119ub, then examining how 5hmC changes
relative to 5mC. Jai also suggested opening with MeCP2 and moving from
global patterns to specific genomic elements. Cole asked Jai to develop
an outline with Zara. The order was still open. The proposed emphasis
on 5mC applies to the paper. Astra's investigation retains its broader
scope (lines 317–374).

Jai raised the possibility of tagging BAP1 and mapping where BAP1 and
DNMT3A bind. The lab also plans to examine combined Bap1 and Dnmt3a
mutants. Both speakers anticipated that the result could be difficult
to interpret. Check availability before assuming these data exist.
Cole described the substantial time and resources needed to reconstruct
the proposed sequence of reactions with purified components. Consider
those constraints when explaining which follow-up evidence could
distinguish mechanisms (lines 197–224 and 239–317).

### Recent subjects of interest

Recent discussions and analyses include:

- Developmental acquisition of 5hmC.
- The relationship between normal maturation and the adult Bap1
  genotype effect.
- Methylation changes directly within H2AK119ub peaks.
- Differences between gene-body and intergenic methylation.
- CpG islands and their relationship to surrounding chromatin.
- Methylation around exons.
- Chromatin and transcription at apparent B-compartment escapers.
- Relationships between neuronal gene identity, H2AK119ub,
  MeCP2-GST, and DNA methylation.
- Interpretation of coordinated changes in 5mC and 5hmC.
- The contribution of non-CG methylation to the observed phenotype.

You may discover more recent questions and analyses during your
investigation.

A recent request from Cole can provide useful evidence of scientific
interest without becoming a mandatory assignment for this project.

## 14. Scientific literature

The existing manuscripts and grant contain extensive references.

Use them as starting points for your own literature investigation.

Read the relevant primary publications before relying on their
scientific conclusions. Check author names, publication status,
experimental systems, and the actual evidence.

The following subjects are particularly relevant.

### Neuronal Polycomb regulation

Start with the laboratory's work on the developmental relationship
between PRC1, PRC2, and euchromatic regulatory elements.

Investigate the literature on:

- H2AK119ub in postmitotic neurons.
- Canonical and non-canonical PRC1.
- H2AK119ub-dependent PRC2 recruitment.
- BAP1 and ASXL-containing complexes.
- PRC1 redistribution and limiting pools of chromatin regulators.
- Polycomb-mediated chromatin contacts.
- BAP1-dependent chromatin changes in other cell types.

The BAP1 manuscript discusses comparisons with embryonic stem cells,
oocytes, and other experimental systems.

Differences between these systems and mature neurons may be
scientifically informative.

### DNMT3A targeting

The R01 references biochemical, structural, and genetic evidence
concerning DNMT3A1 interaction with H2AK119ub and recognition of
H3K36 methylation.

Particularly useful starting points include grant references 6–10,
31–32, and 61–62, where the necessary bibliographic information
is available.

Investigate the evidence concerning:

- DNMT3A1 and DNMT3A2.
- The DNMT3A1 N-terminal region.
- Recognition of ubiquitinated nucleosomes.
- PWWP-dependent H3K36me2 recognition.
- Regional and local methylation patterns.
- The relationship between chromatin topology and neuronal
  methylation.
- Redistribution of methyltransferases following perturbation.

### Neuronal DNA methylation and hydroxymethylation

Useful starting authors and studies include:

- Kriaucionis and Heintz on the abundance of neuronal 5hmC.
- Szulwach et al. on developmental 5hmC dynamics.
- Mellén et al. on 5hmC and functional demethylation in postmitotic
  neurons.
- Stoyanova et al. on TET-dependent neuronal differentiation.
- Studies of neuronal methylation across development and cell types.
- Studies of TET perturbation and redistribution of DNA methylation.

Examine the cellular populations, genomic resolution, and measurement
technologies used in each study.

### MeCP2 and non-CG methylation

Relevant research includes:

- Gabel et al. on methylation-dependent regulation of long genes.
- Work on MeCP2 recognition of methylated CA and CAC sequences.
- Lagger et al. on sequence-specific MeCP2 recognition.
- Tillotson et al. on the functional importance of non-CG recognition.
- Clemens et al. on MeCP2, enhancer regulation, and chromosome
  topology.
- Luo et al. and other single-cell methylome studies of neuronal
  identity.
- Work on neuronal subtype-specific methylation and the postnatal
  establishment of mCH.

The relationship among neuronal methylation, chromatin topology,
and enhancer regulation may be especially relevant to the available
combination of measurements.

### Three-dimensional genome organization

Investigate relevant primary literature on:

- Polycomb-dependent contacts and chromatin compaction.
- Enhancer-promoter communication.
- Activity-by-Contact models.
- Regulatory interactions within and across domains.
- Relationships between transcription and genome organization.
- CTCF, cohesin, and loop extrusion.
- DNA methylation and sequence-specific architectural protein binding.
- Chromatin compartment establishment during neuronal maturation.
- The relationship between local chromatin modifications and
  megabase-scale organization.

Seek recent work in addition to the references already present
in the laboratory's documents.

Search for findings that could challenge the proposed explanations.

A study demonstrating an interaction in cancer cells, embryonic
stem cells, or reconstituted nucleosomes may establish biochemical
plausibility without establishing the same consequence in mature
neurons.

Explain the relevance of each important source to the biological
system under investigation.

## 15. Some opportunities for discovery

The following ideas arose during preparation of this investigation.

Several reflect questions in the laboratory's manuscripts and grant.
Others reflect Zara's interests or suggestions from an earlier Astra
session.

They are optional.

You may decide that entirely different questions deserve your
attention.

### Why do similar primary changes have different consequences?

Jai's question in section 1 suggests a comparison. Among regions with
similar H2AK119ub gains and similar starting chromatin states, where
does 5mC increase? Where does it change little or move the other way?
Do developmental history, transcription or the behavior of interacting
loci help explain those differences? Does the same explanation hold
where H2AK119ub falls?

One useful outcome would be to identify where the lab's prediction
holds, where it fails and what distinguishes those regions. Another
would be to show how much of the agreement a broader state change
can explain. Neither result alone establishes the order of events.

Some regions gain H2AK119ub and lose H3K27ac while retaining little
H3K27me3.

Others gain H2AK119ub and acquire H3K27me3, sometimes alongside
substantial transcriptional changes.

What distinguishes these populations?

Baseline methylation, methylation change, chromatin contacts,
developmental trajectories, transcription, regulatory identity, or
other properties could contribute.

The existing manuscript explicitly identifies this question.

### Does the behavior of an interacting locus matter?

Two regulatory elements might undergo very similar local changes
while their associated genes respond differently.

The identity of the interacting partner, the behavior of the other
anchor, the structure of the surrounding domain, or changes in other
regulatory contacts could help explain the difference.

The existing loop, anchor-span, ABC, methylation, and RNA materials
provide several ways to examine this question.

Consider what information genome organization contributes beyond
local measurements.

### Is the adult phenotype related to normal maturation?

The laboratory has observed substantial differences in the behavior
of early and adult mutant samples.

One possibility is that BAP1 loss interferes with the establishment
of mature neuronal chromatin.

Other possibilities include exaggeration of normal developmental
changes, altered timing, or the emergence of a distinct regulatory
state.

Different genomic populations may follow different patterns.

Examine the relationships with appropriate consideration of the
experimental design, shared measurements, and available developmental
resolution.

### Can local and regional methylation changes be distinguished?

The R01 proposes different contributions from H2AK119ub and
H3K36me2.

The Hi-C data provide information about the broader genomic context
in which local changes occur.

It may be useful to distinguish methylation differences associated
with individual regulatory elements from differences shared across
large genomic regions.

Examine whether the relationships remain consistent across genomic
scales and experimental measurements.

### What does MeCP2-GST actually tell us in this system?

The existing work offers several partially overlapping explanations
of MeCP2-GST signal.

Consider relationships with CG methylation, hydroxymethylation,
non-CG methylation, sequence context, accessibility, chromatin
modifications, and genome organization.

The existing analysis of CG methylation and chromatin features,
together with the dedicated EM-seq investigation, provides a useful
starting point.

A well-supported clarification of the measurement itself could
substantially improve the laboratory's scientific interpretation.

### What distinguishes unusually preserved or unexpected responses?

The laboratory already expects some heterochromatic loci to respond
in the direction opposite to the dominant euchromatic phenotype.

Zara has specifically pointed out that the existence of this
reciprocal response is familiar to the laboratory.

A potentially more informative question concerns regions with
comparable initial chromatin states and similar primary perturbations
that nevertheless exhibit different downstream responses.

For example, some loci might accumulate comparable H2AK119ub while
experiencing very different changes in accessibility, methylation,
contacts, or transcription.

Establish whether apparent preservation reflects a genuinely small
effect, insufficient precision, or the selection criteria used to
define the population.

### Can old observations acquire new meaning?

One project may contain an observation that appeared unremarkable
when considered alone.

Another project may supply a measurement, biological explanation,
or comparison that changes its significance.

Look for opportunities to connect existing work across the boundaries
of the original projects.

Consider contradictory observations, unexpected negative results,
and figures that received relatively little attention.

A useful scientific explanation may already be distributed across
several existing analyses.

## 16. Preserve and expand this context

This document introduces the research program at the beginning of
your investigation.

As you work, develop a more accurate and complete account of the
actual materials available to you.

Maintain the research context and memory described in AGENTS.md
and WORKSPACE.md.

Preserve useful information about:

- Experimental design and cohort relationships.
- Dataset locations and relevant analysis versions.
- Measurement definitions and comparison directions.
- Existing investigations and their evidence.
- Relevant laboratory discussions.
- Scientific literature.
- Important limitations and technical discoveries.
- Questions that have already been resolved.
- Questions that remain open.

Make this information available to your subagents and scientific
collaborators.

Use focused retrieval and delegated exploration when reviewing the
large collection of existing work.

You do not need to load every script, report, and laboratory note into
your own context before beginning scientific investigation.

Develop sufficient understanding to make good decisions, then deepen
that understanding as the research requires.

Your findings may substantially change our account of this biology.

If they do, show us why.

We are interested in what these experiments can teach us, including
the things we did not think to ask.
