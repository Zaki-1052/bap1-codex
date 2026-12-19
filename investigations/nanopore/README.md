<!-- investigations/nanopore/README.md -->
# Normal developmental direction predicts which strand of a CpG carries more modification

**When sequence preferences for DNMT3A and TET point to the same strand, that strand carries 4.21 percentage points more modified CG in regions of normal gain and 2.94 points less in regions of normal loss.** The separation is 7.15 [6.76, 7.54] points in the 15 chromosomes reserved after the initial pilot. The two mice separately give 7.151 and 7.154. Chromosome intervals hold the mice fixed.

These measurements come from *unperturbed* eight-week whole cerebella sequenced by nanopore. The 500 bp developmental labels come from different P12 and adult controls in the Bap1 experiment. At each CpG I compared strand frequencies. Between gain and loss I matched exact 8-base sequences and the other mouse's total modification and 5hmCG. The measured mouse still shows some imbalance.

![DNA strand preference by developmental direction](figures/orientation.png)

[Figure PDF](figures/orientation.pdf) · [Underlying values](results/orientation_figure.tsv) · [Full comparison, alternative explanations and counts](strand.md)

These data constrain the interpretation of DNA changes after Bap1 loss in three ways.

1. **A 5hmCG decrease is ambiguous.** In normal-loss regions a stronger TET substrate score predicts less 5hmCG per DNA call, alongside a higher 5hmCG share of the remaining modified CG. Depletion of total modified DNA accounts for the sign switch in the fitted amounts. The pattern holds on average even though only a minority of individual sites show both signs in both mice. [Amounts, shares and individual sites](amount.md) · [Figure](figures/composition.pdf)
2. **The tissue matters.** Where the cortex loses modified CG but cerebellum is stable, the H slope across neighboring CpGs is −1.57 in cortical ACE-seq and +1.13 in cerebellar nanopore. Reversing the tissue labels gives +2.00 and −2.45. The strand comparison in cortex remains positive across all cortical losses together. It becomes negative in the subset ending below 40% total. Much of the cortical contrast follows the endpoint. [Independent tissues, technology and disagreement](tissues.md) · [Figure](figures/tissues.pdf)
3. **The large Bap1 effects remain regional.** Restricting the laboratory data to the same well-covered CpGs leaves an adult deficit of 10.20 points at normal gains with higher H3K4me3 and RING1B and an excess of 17.99 points at normal losses with lower H3K27ac. Within the first group, stronger normal modification on the DNMT3A-favored strand predicts a slightly *smaller* genotype deficit. I had expected the opposite. Adding two directional predictors improves chromosome-held-out variance explained by only 0.27 percentage point, falling to 0.02 with additional controls. [Genotype estimates and held-out predictions](bap1.md)

The nanopore caller rejects different fractions of observations on opposite strands. Arbitrary allocation of the missing calls could remove the measured reversal. The [primary investigator's independent WGBS check](../direction/results/strand_WGBS.tsv.gz) finds the same total-modification direction in two seven-week cerebella, which weighs against a nanopore-only explanation. [Measurement tests](measurement.md) · [Direct counts, calibration and raw-read availability](inputs.md)

A mixture of cells with equal modification frequencies on the two strands of each dyad would preserve that equality under equal sampling and faithful detection. The observed asymmetry could involve a subset of cells, alleles or genomic contexts, or unequal sampling or calling. The pileups do not identify the joint state of the two cytosines on one molecule. Neither sequence preference nor these associations locate a reaction by a particular enzyme.

[Study chronology](history.md) · [Methods](methods.md) · [Reproduction and inventory](reproduce.md) · [Literature](literature.md) · [Handoff](handoff.md)
