# Review - Cell Identity - Overview

<!-- reviews/cell_identity/README.md -->
# Rechecking the Eomes result

The [source study](../../investigations/cell_identity/README.md) is a defensible bulk-locus observation. Two independent atlases make it difficult to assign the large RNA drop entirely to unipolar brush cells. Neither supplies the genotype contrast in each cell type. The Eomes gene body and its immediate surroundings give opposite answers for the fate of modified CG. Regions in the [tracks](../../investigations/cell_identity/figures/tracks.pdf) were chosen after looking at this locus.

* I [recalculated](check.py) the adult atlas proportions, the maximum contribution of a simple loss of UBC-derived Eomes and the spliced and coding-sequence RNA counts. The 14,496 granule and 763 UBC counts out of 15,579 total Eomes UMIs agree with independent targeted sums. These proportional calculations reuse the same reference labels and do not certify cellular origin. [Reference contributions](rna_sources.tsv)
* Direct queries of the original 32 DNA fraction tracks recover all [384 values](dna.tsv.gz), including the two contrasts with the interior, within 0.000001 percentage point. The downstream minus interior contrast becomes −31.69 points in adults. The fixed promoter's classified sum changes only +0.25 points. I checked [72 promoter values](promoter.tsv) by exact BigWig integration across the histone, RING1B and ATAC tracks. These give the reported increases in H3K27me3 signal at both ages and a large adult RING1B increase. The fixed-window H2AK119ub shift is small and imprecise. I inspected the three full figures.
* The [initial attempt](../../logs/eomes_audit.log) stopped at non-integer endpoints in the input because two **differences** have no coordinates. The corrected checks recalculate these differences explicitly. [Run log](../../logs/eomes_bw_verified.log). To repeat after the source study, use `source research/code/activate.sh` and `"$PY" research/reviews/cell_identity/check.py` from the workspace.


---

# Review - Stage - Overview

<!-- reviews/stage/README.md -->
# Rechecking the age comparison

I independently parsed the four original regional DMR files and compared control and mutant means. Of 20,971 common genomic records, 1,019 passed the laboratory cutoff for both forms at both ages. 509 kept the predominant young combination while 278 went from that combination to its opposite.

The [program](verify.py) separately checks the mm10 coding gene intervals against GENCODE vM25 and removes intervals touching either artifact list. It uses the primary analysis's eligibility list for the 20-CpG threshold, then directly queries the original P20 H3K27ac BigWig with exact interval means. The resulting [five groups](quintiles.tsv) reproduce all 1,221 genes and their response counts. I also checked eight randomly chosen genes per fifth against all 32 5mCG and 5hmCG library BigWigs. An inner join of the dyads measured in all libraries gives the original common-CpG count in each of the 40 genes. All 160 stage-by-modification effects agree within 0.000003 percentage points. [Details](cpg_check.tsv) · [Execution log](../../logs/independent_switch.log).

These checks address implementation. They do not validate whether a fitted DMR p-value is adequately calibrated or whether the mutation acts in a specific cell type. See [the model comparison](../../investigations/assay_model/README.md) and [the second acetylation reference](../../investigations/progression/README.md).

To repeat, use `source research/code/activate.sh` then `"$PY" research/reviews/stage/verify.py` from the workspace once the [main analysis](../../investigations/progression/methods.md) has produced its gene tables.


---

# Review - Alternatives - Assessment

<!-- research/reviews/alternatives/assessment.md -->
# What changed after the review

I provided a restricted description of the spatial, regional and first cell-reference analyses. The [prompt](prompt.txt), [raw response](answer.json), [readable answer](response.md), [launcher](../../code/consult.sh) and [execution log](../../logs/consult_alternatives.log) preserve the consultation. The requested model was claude-opus-5-5. The launcher reported **778 output tokens for claude-opus-5-5 and 6,140 for claude-opus-4-8**. This is a mixed record. I cannot assign a particular sentence to either model. Zara had previously accepted the available model. No independent tool access was granted. The reviewer could criticize the analysis but could not check original measurements.

## Criticism that mattered

**Cell states outside the reference panel.** The reviewer rightly stressed that an adult reference will not cover a potential immature granule-cell population. I tested the lab's own bulk P12 control and mutant preparations as additional candidate sources and found that these did not restore a joint fit at ATAC centers and flanks. They are imperfect proxies for an immature state. I calculated a lower bound for the amount of unrestricted extra material that could make the observed regional contrasts compatible. The quantitative difficulty of fitting the spatial pattern depends strongly on whether absolute levels and plausible cellular representation are required. [Tests and caveats](../../investigations/composition/README.md). Cell-state composition remains open.

**Instability of marker weights.** Excluding measured regulatory regions can remove discriminating information. I explicitly compared fitted granule-cell weights from two marker panels and from the two arms separately. The weights are unstable. The held-out controls provide evidence of real cell differences at some markers in both panels. The additional comparison of regulatory vs quiet windows matched using one reference half gave a 5.46–5.60 point difference in the genotype response. The other reference half shows clear residual imbalance. This test supports different behavior across genomic contexts without identifying the responsible cell population. [Public references and marker design](../../investigations/composition/methods.md).

**Matched negative controls.** The suggested comparison to regions matched on GC, CpGs, accessibility and other starting context was productive. The 5hmCG spatial contrast at ATAC losses remains 4.47 points greater than that in a balanced comparison population. Matching H3K27ac changes reduces this substantially. An independent split of the adult ATAC collections and a fresh ranking at positions supplied by two normal studies reproduce a gradient extending well beyond a set of significant peaks. [All comparisons](../../investigations/specificity/README.md).

## Corrections and limits

The critique misread several parts of the calculation. I checked the following against the source tables and code.

1. The [14.40,14.96] interval uses four sex-by-batch contrasts and 3 degrees of freedom. It describes the difference between lower- and higher-ATAC groups at their **centers**. It does not use CpGs as independent replicates. Those differences are 14.76, 14.72, 14.42 and 14.82 points. The interval does depend on a parametric assumption. A sign test with four observations has a two-sided minimum of 0.125. [Input values](../../investigations/composition/results/atac_sex_batch_differences.tsv) and [all 16 assignments](../../investigations/composition/results/atac_genotype_flips.tsv).
2. The common dyad mask requires support across all 16 evoC libraries. The adult numerator and denominator use only adult measurements. The reviewer conflated common coverage with age pooling.
3. The 12-class mixture constraints used profiles measured **in the regions being tested**. The marker-prediction exercise used separate regions. Granule cells have especially low total modification at both ATAC center sets. This level difference across cell types alone cannot distinguish a chemical bias from a genotype effect. A fixed sequence-specific bias common to genotypes cancels in expectation, while a bias that interacts with batch, genotype, observed proportions or assay saturation can matter. I did not find independent evidence for the review's specific assertion about secondary structure in this experiment.
4. The shallow WGBS pilot supports greater central combined modification at ATAC losses. It cannot replicate a shift specific to 5hmCG and shares animals with evoC. A common location and an independent chemistry are useful without independent biological replication.
5. 5mCG and 5hmCG enter both the classified sum and hydroxymethylated share. The measurement identities and [symmetric decomposition](../../investigations/spatial/README.md) explain how apparent opposition arises. The [regional analysis](../../investigations/contacts/cg_response.md) already shows individual 5mCG and 5hmCG changes. Distinct statistical associations do not imply two independent biochemical processes, as the review suggested. Further count-level and position-specific checks remain worthwhile.


---

# Review - Design - Assessment

<!-- research/reviews/design/assessment.md -->
# Assessment of the first critique

I requested a restricted consultation before interpreting within-element profiles. [Prompt](prompt.txt) · [Original output](answer.json) · [Scientific response](response.md) · [Launcher log](../../logs/consult_design.log). Claude Code 2.1.352 received the request for claude-opus-5-5. Its JSON assigns zero output to 5.5 and all reported output to claude-opus-4-8. It reports two safety stops, no tool searches, no subagents and no permission denials. The status alone is insufficient evidence of the model. Zara was informed and approved use of the available model.

The reviewer gave appropriate priority to biological replication, differing call support, methylation composition, core and flank comparisons, developmental timing, cell mixture and the alternative of activity loss. I implemented paired spatial contrasts based on libraries, a [reference-derived developmental analysis](../../investigations/development/README.md), [control chemistry checks](../../investigations/assay_qc/README.md) and the [composition reference panel](../../investigations/composition/). Further within-activity and signal-matched comparisons remain worthwhile.

I disagree with the presumption that the two-mark increase diagnoses cell mixture or that mapping to a developmental axis establishes timing. The prior [Purkinje evidence](https://doi.org/10.7554/eLife.66973) itself supplies an alternative interpretation. A genotype-independent platform effect cancels in a within-stage contrast, although version-by-genotype dependence remains possible. MeCP2-GST is an exogenous affinity reagent with a strong non-CG association in these data. It cannot independently validate an isolated 5mCG change without additional assumptions. Likewise, disappearance after conditioning on possible downstream variables does not prove that H2AK119ub is causally irrelevant. Surviving every proposed computational test would still establish an association rather than direct recruitment.


---

# Review - Direction - Assessment

<!-- reviews/direction/assessment.md -->
# Which conclusions survive the strand review?

The evidence for the normal regional pattern is stronger than the evidence for the Bap1 genotype effect. I am testing the latter against the coverage masks, age-dependent trajectories and variation among cell classes. The [review](response.md) raises all three issues. The reviewer is right to recommend a more direct test of orientation under saturation. I disagree about what measurements of two individual DNA strands can establish.

I supplied [the full restricted question](prompt.txt) with the relevant measurements. The [consultation record](answer.json) reports output from claude-opus-4-8 only (18,144 output tokens), with zero from the requested claude-opus-5-5. [Run log](../../logs/consult_direction.log). This was a written review of my explanation. The reviewer had no tool or file access.

1. If both strands sample the *same molecular population* without differential recovery, the difference of their population means equals the difference between the two probabilities that exactly one strand is modified. The symmetric states cancel. A nonzero true difference therefore places a lower bound on the frequency of asymmetric molecules. However, our ordinary WGBS reads do not let us recover the denominator of a molecular orientation ratio. Measuring two DNA strands in the same nucleus still allows two different homologs. A discordant pair in one nucleus is an observed discordant **pair of calls**. I reject the review's stronger description as a direct count of molecular hemi states. I can examine the relative allocation among observed discordant pairs. A change in that allocation need not measure a change in maintenance or establishment on duplexes.
2. A fixed technical strand bias can vary with the underlying state, including crossing zero as 5mCG and 5hmCG change. Similarity across three chemistries, two samples per age and held-out chromosomes helps, but it does not prove a particular biochemical mechanism. Even a rejection of a fixed strand odds offset leaves alternatives including cell mixtures and other sequence-dependent processes. The observed molecules need not be at a chemical steady state.
3. The control and mutant pilot estimates using two measured strands contain no imputation. The larger analysis of single calls assumes either a suitable estimate of the dyad mean or cancellation of errors with strand choice. In fact, assuming the *other strand* equals the reference would give only half the proposed difference. The reviewer correctly highlights selection on unmeasured differences as a concern. It requires tests in real missingness patterns. The apparent −0.58 control is a coefficient in the smaller paired analysis. Dividing it by the result from a different population with many more observations cannot estimate an artifact fraction. I will compare well-matched controls and assess precision. I retain the low-coverage sample, show its denominators and analyze the first donor comparison separately. The fourth measurement is much less precise, not empty.
4. The review mixes units twice. A 10.33-point *difference of two region-specific differences* in a subset of 8-mers is not the slope on one SD of an oriented DNMT3A preference difference. The same issue precludes calling the pilot effect one quarter of the normal lifetime decline. The review also uses a hypothetical neuronal proportion shift for which we have no direct histological measure in these samples. Recompute the actual comparable slopes on common support in the [reference cells](../../investigations/direction/results/atlas_classes.tsv) before calculating mixture bounds.
5. The early and late external mice are unrelated to the study animals. Regional collinearity or a similar slope in another perturbation can indicate a shared susceptibility. Neither isolates a change in biological age. Use disjoint samples and chromosome omissions to estimate how reliably age-related features can be measured, compare both strands and total modification together, and bound what the external trajectory explains. The proposed knockout controls are already in progress. A change in other slopes after Dnmt3a loss is plausible. Non-CG substrates have different preferences and no symmetric CpG partner for the proposed within-dyad comparison. A separate non-CG test is supportive at most and is secondary in line with [Zara's instructions](../../memory/communications.md).
6. The main model already includes both de novo scores, an ordinal DNMT1 score, one TET score, and two shifted controls. GC and additional CpG counts over the same 8-mer cancel exactly between strands. Adjacent motifs, longer-range composition, tissue-specific methylation states and locus-dependent recovery can still matter. I will test exact motif controls, disjoint animal measurements and conditional or stratified comparisons without treating sequence preference as a biochemical intervention.

This is the initial assessment, before the additional tests. See [the prespecified and subsequent questions](../../investigations/direction/predictions.md).
