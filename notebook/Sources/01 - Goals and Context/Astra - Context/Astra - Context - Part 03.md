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
