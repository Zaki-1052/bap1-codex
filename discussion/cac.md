<!-- discussion/cac.md -->
# Why does CAC show up twice in the BAP1 story?

In adult Bap1-mutant cerebellum, changes at CAC sites help us tell where the total amount of modified CG changes. They also explain much of the signal from the recombinant MeCP2 probe that appeared puzzling when we looked only at CG.

Read **C**AC as the first C followed by A and C. It belongs to CA and, more broadly, non-CG cytosines. EM-seq measures the fraction that survives conversion as C. Both 5mC and 5hmC contribute. [Conversion uncertainty](../investigations/noncg/technical.md) makes regional contrasts more credible than an absolute global shift. All changes below are mutant minus control.

## Slide 8. What changes in the same neighborhood?

![Adult female CG changes ordered by male CAC change or juvenile compartment change](../reviews/synthesis_region_check/results/profiles.png)

Read down the left column. The same 85,645 genomic regions, each 25 kb, are sorted by adult CAC change in two male mutants and two male controls. The vertical axes use evoC in four separate female pools of three mice each. Total counts all modified CG. Share asks what fraction of the modifications assigned to 5mC or 5hmC are 5hmC.

Total rises with CAC (r = .392). Share bends down at the far right despite a weak overall linear relationship (r = .009). In the top 857 regions, mean 5mCG rises 4.49 percentage points and 5hmCG falls 0.53 points. Total rises 3.96 points. A swap between the two forms cannot account for this. On the right, sorting by P13 compartment change instead reveals a much stronger gradient in share (r = .439). These patterns can arise from a single perturbation with context-dependent effects.

[Design and denominators](../reviews/synthesis_region_check/methods.md) · [Correlations](../reviews/synthesis_region_check/results/response_rank.tsv) · [Tail means](../reviews/synthesis_region_check/results/quantile_means.tsv) · [H2AK119ub and CAC](../investigations/discordance/regional.md#why-cac-changes-the-interpretation-of-a-ubiquitin-gain)

## Slide 17. What could the probe be detecting?

![CAC changes in adult GST peaks, sequencing checks and developmental comparison](../investigations/noncg/figures/readout.png)

Start with the distributions relative to zero. Group the 401 bp windows by GST change, then ask which way CAC moved at the same covered sites. CAC rose in 7,395 of 7,518 gains and fell in 1,099 of 1,194 losses. These are directions of group estimates. Among gains with no reference CpG in the window, 623 of 634 showed a CAC rise.

The [neighbor comparison](../investigations/noncg/README.md#2-a-test-that-distinguishes-sequence-preference-from-a-regional-shift) adds evidence for local sequence preference. The adult mutant shift favored CAC-rich over CTC-rich neighbors by about 10% more in high-change than low-change regions matched locally for CpG count and other sequence features. Access and cleavage can still change probe recovery. Endogenous MeCP2 occupancy and direct recruitment of DNMT3A1 remain open questions.

[Peak counts](../investigations/noncg/results/combined_prevalence.tsv) · [Prediction on held-out chromosomes](../investigations/noncg/results/GST401_sensitivity.tsv) · [Prior binding experiments](../investigations/noncg/records/literature.md#sequence-and-locus-specificity)
