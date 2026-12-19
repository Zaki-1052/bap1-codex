<!-- research/README.md -->
# BAP1 and neuronal maturation

**New.** [A 17-point separation at sites that normally gain modified CG](investigations/direction/mixture.md) exceeds the range attainable by mixing the measured mature cell profiles. [Differences between strands](investigations/direction/README.md) track the normal developmental direction, even within granule nuclei. [Normal mice](investigations/direction/figures/orientation.pdf) · [Two ages](investigations/direction/figures/chemistry_age.pdf) · [Four-mouse Bap1 pilot](investigations/direction/figures/pilot.pdf). The pilot suggests weaker strand preference after Bap1 loss. Enzyme attribution remains uncertain. [Optional small CpG check](investigations/direction/external_check/README.md).

**Regions that normally gain or lose DNA modification to reach the same adult level separate after Bap1 loss.** Adult controls have about 48.5% modified CG in both groups. Adult mutants have 50.0% and 56.3%. The difference recurs in both shallow WGBS comparisons in four mice who also contributed to the other assay. Much of it narrows when we also match normal DNA and acetylation from independent developmental studies.

Start with the [figure and observed pools](investigations/acquisition/figures/age_response.pdf), [chromatin and absolute frequencies](investigations/acquisition/figures/marks.pdf) and [the study](investigations/acquisition/README.md). See [how the broader comparison changes the interpretation](investigations/acquisition/broader_match.md). The [two-step counterexample](investigations/kinetics/figures/paths.pdf) explains why unusually high 5hmCG alone cannot exclude an earlier developmental state.

**At a subset of sites that gain RING1B, Bap1 mutants acquire less than half the normal increase in modified CG.** The same genomic positions are sensitive to DNMT3A1 loss in cortical neurons. The cortical response alone explains little of the selectivity in cerebellum. [Start with the developmental comparison](investigations/valleys/README.md) and its [figure](investigations/valleys/figures/acquisition.pdf).

At peaks where H2AK119ub and RING1B both increase, normal activity distinguishes opposite DNA responses. [The measured distributions](investigations/ring_dna/figures/dual_gains.pdf) and [the matched comparisons](investigations/ring_dna/README.md) qualify a simple coupling between ubiquitination and methylation. The [H3K4me3 increase at distant elements](investigations/acquisition/activation.md) extends beyond those peaks. [A reference masking issue](investigations/masking/README.md) prompted a new read analysis.

**Which CpGs gain more modification?** The [neighboring CpG study](investigations/sequence/README.md) detects a small preference for DNMT3A-favored sequences where H3K27ac falls. Allowing for the underlying amount of modified DNA changes the apparent relationship. [Within one long gene](investigations/inside_genes/README.md), the segments with the largest and smallest H3K36me2 responses have nearly identical mean changes in total modified CG.

**Check coverage before interpreting Auts2, Rims1 or Nrxn2.** The [coverage figure](investigations/evoc_support/figures/patches.pdf) and [count audit](investigations/evoc_support/README.md) show a near-total loss of evoC measurements in their gene bodies at reference patch alignments. The [other lab's sorted cortical EM-seq data](investigations/sequence/em_check.md) have a separate concern about recovery of the methylated control. Broader validation is underway.

Start with the [scientific findings](FINDINGS.md). The strongest current observations and qualifications are here.

1. **Which genes switch?** [Gene trajectories](investigations/progression/README.md) · [Figure](investigations/progression/figures/acetylation_outcomes.pdf) · [New counts](investigations/counts/README.md) · [Opposition to normal development](investigations/progression/age.md)
2. **How much of the profile can baseline chemistry explain?** [Matched positions](investigations/dyads/README.md) · [Figure](investigations/dyads/figures/starting_levels.pdf) · [Independent counting check](investigations/dyads/figures/same_cpg.pdf) · [Cell-mixture limits](investigations/composition/exact.md)
3. **What else changes in the same regions?** [Matched 3D development](investigations/architecture/figures/matched.pdf) · [Enhancer contacts](investigations/nuclear/trans.md) · [Regional effects and nuclear RNA](investigations/contacts/cg_response.md) · [Eomes](investigations/cell_identity/README.md)
4. **Which earlier claims need revision?** [DMR uncertainty](investigations/assay_model/README.md) · [Tet comparison](reviews/tet_legacy/README.md) · [RNA](investigations/rna/REPORT.md) · [H3K27me1 annotation](reviews/merged_genes/README.md) · [Hi-C direction](investigations/contacts/audit.md) · [pUC19](investigations/assay_qc/README.md)

These are interim results in enriched Math1-Cre mouse cerebellar samples. Effects are mutant minus control unless stated. No single enzymatic mechanism or cell-intrinsic sequence of events has been established. Zara's new adult counts have arrived and passed the [release comparison](investigations/counts/versions.md). No further transfer is required for the current analyses.

* [Current work](STATUS.md), [priorities](PLAN.md), [research memory](memory/MEMORY.md), [hypotheses and outcomes](memory/hypotheses.md) and [continuation](CONTINUATION.md)
* [Pools and shared animals](investigations/cohorts/README.md), [shared methods](code/core/README.md), [input inventory](manifests/inputs.tsv), [retained files](manifests/retained_files.tsv) and [environments](environments/)
* [Literature](literature/README.md), [Independent criticism](reviews/dyads/assessment.md) and [scope at launch](setup/README.md)
* [Methylation and MeCP2-GST](investigations/noncg/README.md), [Hi-C](investigations/contacts/README.md), [cell-state references](investigations/lineage/README.md), [raw fragments](investigations/fragments/README.md), [H2A.Z](investigations/variant/README.md) and [Polycomb](investigations/polycomb/README.md)

The downloadable material is self-contained for reading. Running the full analyses requires the source datasets and reference files listed in the individual methods.
