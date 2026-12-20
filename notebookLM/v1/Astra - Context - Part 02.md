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

