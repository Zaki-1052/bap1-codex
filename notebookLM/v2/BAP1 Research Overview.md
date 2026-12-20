# BAP1 Research Overview

<!-- research/README.md -->
# BAP1 and maturation of the cerebellar genome

## Phase 2 · Where active genes lose 5hmCG

**Start with [SYNTHESIS.md](SYNTHESIS.md)** or the [four-page lab brief](Synthesis.pdf). [Open the searchable reader](Synthesis.html) · [Browse 2,922 genes locally](synthesis/genes.html) · [First figure](synthesis/figures/scale_contrast.pdf) · [Manuscript decisions](synthesis/papers.md) · [Checks and reproduction](synthesis/README.md) · [Inputs](manifests/inputs.tsv) · [Current status](STATUS.md)

Across genes ranked by H3K27ac in an independent normal reference, the 5hmCG gap between the highest and lowest fifths narrows from 17.15 to 14.47 points after Bap1 deletion. **Within the top 584 genes it widens**, from 6.25 to 8.04 points between high and low positions. The more acetylated regions gain modified CG and lose less 5hmCG, even as they lose more of the 5hmCG share. [Evidence and limits](investigations/gene_contacts/scale.md).

Gene activity helps predict the chemical balance along a gene. Local chromatin helps predict where the total changes. The strongest H3K27me3 sites also show weaker [distant contact preference](reviews/synthesis_contacts/README.md) by P13. The [regulated centers](investigations/discordance/cores.md) challenge a single developmental delay. An [EM-seq and WGBS comparison](investigations/gene_contacts/chemistry_check.md) supports the local increase in total modified CG. The experiments leave open how the changes arise within individual neurons.

I recommend matching granule-lineage states and measuring both DNA forms with RNA and accessibility, adding an intermediate cohort near P21. The present studies share samples, including the same 24 donors for both adult DNA assays. No decision or transfer is needed to read the results.

For current Hi-C decisions use [the later version check](reviews/synthesis_contacts/versions.md) and [the 2E replacement](synthesis/hic/README.md). These postdate the earlier paper note. [History and instructions](memory/communications.md#phase-2-handover) · [Scientific register](memory/hypotheses.md#phase-2-biological-synthesis) · [Independent reviews](memory/delegates.md#phase-2-initial-focused-checks) · [Fable review](reviews/FABLE_REVIEW.md).

---

## Earlier reports and their original recommendations

The following overview, `Review.html`, `Review.pdf`, `FINDINGS.md`, the earlier Hi-C note and the Opus report record previous stages. Each describes the files and evidence at that point. The new account and manuscript decisions above supersede earlier advice where the interpretation or the laboratory version changed.

> **Opus 5.5 continuation (December 19, 2026):** start with [OPUS_REPORT.md](OPUS_REPORT.md). The closing audit of lab, Astra and Opus analyses is summarized in [reviews/opus_audit/SUMMARY.md](reviews/opus_audit/SUMMARY.md). It asks where H2AK119ub goes after Bap1 loss and finds that the lab's percentile normalization shifts every mutant library (H2AK119ub −0.28 log2). The rest of this page is Astra's record, unchanged.

**Two groups of regions normally go from about 31% to 64% modified CG. In adult Bap1 mutants one reaches 55%, the other 69%.** The first group gains H3K4me3 and RING1B. The second loses H3K27ac. Both have less 5hmCG than controls. Even after matching the increase in H2AK119ub from raw fragment counts, their total modified CG changes in opposite directions.

A second feature of the phenotype became visible when Zara provided the two DNA strands separately. **The strand favored by the local sequence loses part of its advantage in both groups**, including where the total rises. Two sequencing chemistries agree on the average. The same 24 adult mice contributed to both assays. Individual CpG changes agree weakly at this depth.

[Two-page summary](Review.pdf) · [Open the offline reader](Review.html) · [Scientific report](FINDINGS.md) · [Corrections for the next draft](reviews/final/README.md) · [Verify the principal results locally](verification/README.md) · [Status](STATUS.md)

![Changes in total modification and sequence-associated strand bias at the same CpGs](verification/same_sites.png)

[Download this figure](verification/same_sites.pdf) · [Data and interpretation](verification/README.md) · [BED files for the two groups, CpG coordinates and weights](verification/README.md#inspect-the-exact-regions). The figure restricts the comparison to the same sampled CpGs in both assays. It retains 63–66% of the matched window weight. The 55% and 69% above describe the larger window analysis.

## Figures to read next

| Question | Figure and evidence |
|---|---|
| Does the amount of H2AK119ub gain predict the DNA response? | [Normal DNA match](investigations/regulatory_dna/figures/matched.pdf) · [Raw H2AK119ub](investigations/masking/figures/matched_reads.pdf) · [Same genes and neighborhoods](investigations/regulatory_dna/geography.md) |
| Which strand and chemical form change? | [P12 and adult mutants](investigations/evoc_strands/figures/chemistry.pdf) · [Independent normal P7–P21 series](investigations/granule_dna/complete.md) · [Timing alternatives](investigations/evoc_strands/timing.md) |
| Could the samples just look younger? | [3D organization and DNA](investigations/architecture/figures/matched.pdf) · [Granule states and accessibility](investigations/state_mixture/figures/opposite.pdf) · [Mixture limits](reviews/integrated/assessment.md) |
| Which genes lose RNA? | [Three histone changes](investigations/polycomb/figures/three_marks.pdf) · [Long genes and splicing](investigations/long_genes/figures/relative.pdf) · [Age and sample size](reviews/final/rna/rna_comparison.pdf) |

The studies show genomic associations in bulk mouse cerebellum enriched for granule nuclei. The marker groups cover a minority of normally gaining regions. More extensive adjustment for other chromatin responses reduces their separation and can leave both averages negative. These data cannot establish cell autonomy, DNMT3A recruitment, TET activity or an ordered biochemical pathway.

## Hi-C note and review handoffs

**[Hi-C note for Cole and Challana](paper/Hi-C-review.pdf)** · [Editable copy](paper/Hi-C-review.docx) · [142 comparisons](paper/Hi-C-comparisons.xlsx) · [Version history and evidence](paper/README.md). The latest lab scripts reproduce the reference tables. A separate local layout may use another version. All 96 revised chromatin associations kept their direction in the [uncapped full-peak analysis](memory/fullpeaks.md).

[Independent review handoff](memory/handoffs/reviewers.md) · [Next Astra session](memory/handoffs/next_session.md).

## Before using the existing figures

[Check the histone manuscript](reviews/final/histone/README.md) and [Hi-C panels](reviews/audit_contacts/panels.md) before reusing their permutation evidence. The archived histone runs matching the Methods have an incorrect randomization background. The legends describe other analyses. I could not verify the actual submitted artwork. [The version guide](reviews/histone_overlap/versions.md) identifies which plots to check. The current Hi-C 4G labels have already been corrected. Retire the [§74 odds ratio of 5.16](reviews/final/gst.md). Use the [corrected DNA intervals](reviews/final/coordinates/README.md) for new gene and peak comparisons.

No additional data transfer is needed to review these results. The most useful next evidence would be an independent, lineage-resolved cohort measuring both DNA forms and strands at the same positions. [Proposed tests](FINDINGS.md#interpretation-and-next-tests).

[How to rerun each study](REPRODUCE.md) · [Inputs](manifests/inputs.tsv) · [Cohorts](investigations/cohorts/README.md) · [Grant experiments and pilots](manifests/grant_scope.md) · [Retained data](manifests/retained_files.tsv) · [Literature](literature/README.md) · [Hypotheses and negative results](memory/hypotheses.md) · [Reviews](memory/delegates.md) · [Research memory](memory/MEMORY.md) · [Continuation](CONTINUATION.md)
