<!-- reviews/design/response.md -->

# Critique: distinguishing direct H2AK119ub–methylation coupling from confounds

## First, the significance model is not a biology detector

The vendor's count-level "significance" conflates effect size with coverage and CpG density. A peak set with higher read depth or denser CpGs will generate more significant calls at identical true effects. The headline contrast (5mC-gain significant in 35.7% of gained peaks vs 15.1% of non-significant peaks) is therefore uninterpretable until you show the covered-depth and CpG-count distributions are matched between the two peak sets. **Re-do every enrichment as an odds ratio with per-region coverage and CpG density as covariates, and report effect sizes (Δfraction), not counts.** If the enrichment survives coverage matching, it is real; if it collapses, the whole table is a power artifact. The weaker 5hmC enrichment (1.6× vs 2.4×) is exactly what a power-driven signal looks like.

## The magnitudes are inside the noise floor

Genome-wide shifts of +0.32/−0.40 pp, with total modified fraction roughly constant, are consistent with redistribution — or with nothing. These numbers are within the range produced by evoC/EM-seq conversion variation and by a few-percent change in nuclear composition. Before any locus-level story, establish the null: conversion efficiency per library, spike-in controls, and the between-pool variance (you have only pools of three mice, so biological variance is largely hidden). If per-library conversion differs by ~0.3 pp, the genome-wide result is explained.

## The P12/adult reversal may be a platform artifact, not development

P12 was a separate run/version; adult is two balanced batches. A direction reversal across stages that coincides with a platform change is a batch effect until proven otherwise. **Do not interpret the sign flip biologically until you can reproduce the adult direction on the P12 platform (or vice versa) on shared samples, or show the reversal holds within the adult batches at a developmental sub-contrast.**

## Four confounds and the contrasts that separate them

**1. Loss of activity (most likely alternative).** H2AK119ub rises where H3K27ac is lost. The clean way to break the correlation is a 2×2: regions that (gain ub / don't) × (lose H3K27ac / don't), using ATAC and H3K27ac. If methylation change tracks H3K27ac/accessibility loss *regardless of ub*, and ub adds nothing within the H3K27ac-loss stratum, the effect is activity, not ub. Equally test ub-gain regions with preserved H3K27ac — direct coupling predicts methylation change there too.

**2. Diminished oxidation.** 5mC↑/5hmC↓ alone is ambiguous between de novo methylation and a TET oxidation block. The 945 peaks where *both* rise argue against a global oxidation deficit, as does unchanged TET transcript (though transcript ≠ activity). Discriminate by the 5hmC/5mC ratio and by whether 5mC gain occurs at CpGs that never carried 5hmC. Use MeCP2-GST (orthogonal 5mC reader) to confirm 5mC gain independent of the evoC chemistry.

**3. Developmental asynchrony.** Bap1 loss may stall granule maturation, making adult mutant resemble younger WT. **Build a WT methylation/RNA developmental axis and project the mutant onto it.** If mutant adult sits at a younger WT position at these loci, the "ub effect" is maturation timing. This also explains the stage reversal naturally.

**4. Cell mixture — the hypothesis most likely to be missed.** Bulk enriched nuclei with Math1-Cre: incomplete recombination, a shifted granule:interneuron:glia ratio, or an arrested subpopulation each produce small genome-wide shifts *and* can create simultaneous 5mC and 5hmC "gains" (different cell types averaged). A ~3% composition change reproduces 0.3 pp. **Deconvolve composition from ATAC and RNA reference signatures and ask whether the genome-wide shift and the peak enrichments survive composition adjustment.** The simultaneous rise of both marks at 945 peaks is a composition signature until excluded.

## Spatial contrasts worth running

- Metaprofiles centered on ub-peak summits with flanks: direct deposition predicts methylation change spatially coincident with the ub domain and its boundaries, not merely correlated at gene level.
- Partition by domain width (broad PRC-type vs narrow active-element ub) and by Ring1B-loss vs H3K27ac-loss subclasses — these have opposite activity meanings and should dissociate if the signal is activity-driven.
- Within accessible elements: core vs shoulder methylation, and strand/allele symmetry of CpG methylation (asymmetry flags technical or hemimethylation effects).

## Pitfalls in the planned common-CpG approach

Restricting to CpGs covered in *all* libraries selects high-coverage, CpG-island/accessible loci — a non-random set that over-represents promoters and under-represents heterochromatin, biasing every "chromosomal context" conclusion. Report the covered-CpG distribution against the genome and weight/stratify accordingly. Because samples are unmatched across assays, you cannot do paired per-sample tests; keep assay-overlap analyses as region-level associations and never imply causality from co-location.

## Tests against untouched data

- **Hi-C compartments:** does 5mC gain simply follow A→B compartment switching? If methylation change is predicted by compartment, it is a chromosomal-context effect, not ub-templating.
- **H3K36me2/3:** the DNMT3 recruitment reader. With no valid DNMT occupancy, H3K36me2 is your best proxy for de novo machinery; direct methylation gain should co-localize.
- **H2A.Z and H3K27me3:** separate PRC1-ub from PRC2-coupled routes.
- **MeCP2-GST and ATAC:** orthogonal 5mC confirmation and activity readout.

## What would falsify the strong claim

The claim "H2AK119ub directly promotes CpG methylation" should be rejected if the peak enrichment vanishes under coverage/CpG matching; if it is fully predicted by H3K27ac/accessibility loss; if it tracks A/B compartment switching; if composition deconvolution removes it; if the mutant adult methylome maps onto younger WT; or if the stage reversal tracks platform version. Surviving all six — with spatial coincidence at domain boundaries and effect in the H3K27ac-preserved stratum — is the minimum for a direct interpretation.
