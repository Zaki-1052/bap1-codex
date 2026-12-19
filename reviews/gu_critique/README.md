<!-- reviews/gu_critique/README.md -->
# What can the Gu cortical methylomes support?

**Keep the evidence of DNMT3A1 and N-terminal sensitivity. Qualify the absolute neuronal levels, sequence associations, small genotype effects and comparisons across tissues.** The sorted-library control predicts which mouse sequences have low apparent modification even when the published TET score is fixed. A measurement component is likely. These data don't identify its exact cause or size.

[Predictions and timing](predictions.md) · [Methods, commands and checks](methods.md) · [Original analysis](../../investigations/sequence/em_check.md)

## An alternative explanation and two tests

Genuine differences between whole cortex and neuronal nuclei could combine with an unusually undermethylated pUC19 stock. In that case a low spike estimate could exaggerate the evidence for a measurement problem in mouse DNA. Two observations weigh against a simple version of this explanation.

1. In previously unused sorted control blocks, 1,306 of 1,381 pUC19 fragments with at least 10 filtered CpGs had both C and T calls at those CpGs. Of 23,697 CpG calls in 1,707 fragments, 17,246 retained C. The eight libraries range from 71.71% to 75.17%. An admixture of entirely modified and entirely unmodified fragments alone fits poorly. Variable modification of individual sites in the starting stock remains possible. [Counts by library](heldout_qc.tsv).
2. I used **only mutant-library pUC19** to predict the WT sorted minus whole-cortex difference. At 399,009 of 589,517 sites with ≥85% apparent modification in each of 12 Li libraries, the plasmid represented the six-base sequence around the CpG. The correlation across eight-base sequence means, weighted by mouse site count, was 0.801. Each 10-point difference in plasmid recovery predicted a 7.36-point difference in that genomic gap. In 146,466 of 214,302 Li-low sites the slope was −0.28 per 10 points. [Estimates](context_fits_heldout.tsv) · [Sequences](sixmers_heldout.tsv).

Then I held all six inner bases fixed, comparing only sequences differing at the third base on either side. This fixes the six-base TET scores exactly. In 41,039 high sites with 115 shared eight-base sequences in 44 informative families, the sorted minus whole gap still changed by 2.45 points per 10 plasmid points (r = 0.425). The slope ranged from 2.03 to 3.29 after dropping each family. Whole cortex alone gave −0.05. The low-site gap gave +0.05 in 12,953 sites. [Within-family results](within_heldout.tsv) · [Underlying values](within_words_heldout.tsv.gz) · [Earlier blocks](within_quarter.tsv).

The orientation also transfers. When I excluded the tested genotype from the plasmid measurements, each 10-point difference between the plasmid strands at matched six-base contexts predicted +3.54 to +4.11 points between genomic strands in all eight sorted libraries and −0.46 to −0.06 in all eight whole-cortex libraries. This uses opposite strands of one genomic position in different molecules. [Strand estimates](strand_fits_heldout.tsv). The stricter comparison within six-base families is weaker, with some positive whole-cortex slopes and one sorted Dnmt3a1 KO slope below the highest whole-cortex slope.

Shared sequence-dependent protection or read recovery explains the correspondence more economically than coincident plasmid and neuron biology. Coverage, mapping, upstream handling, cell composition and biological strand asymmetry could contribute. Joint coverage selects a subset of CpGs. Neither the plasmid starting state nor the genomic 5mC to 5hmC ratio is known here. The control checks reuse the same libraries and mouse outcomes. No genomic correction follows from the fitted slopes.

## What survives in the Bap1 comparison?

At 401 bp summit windows I required the same dyads in both Gu series and all Ferguson DNA libraries. For the early-only subset I also kept the original P39 Li requirement. Entries are mutant minus WT in percentage points. The difference column subtracts below-cutoff sites from gains. The 95% chromosome intervals condition on the measured libraries.

| Population and mutant | Material | RING1B gain | RING1B below cutoff | Difference |
|---|---|---:|---:|---:|
| Early-only RING1B, Dnmt3a1 KO | Sorted | −23.66 | −21.77 | −1.88 [−5.50, +1.73] |
| Same | Whole | −18.20 | −17.86 | −0.34 [−3.35, +2.67] |
| Early-only RING1B, N-terminal deletion | Sorted | −10.12 | −9.17 | −0.95 [−3.80, +1.89] |
| Same | Whole | −8.64 | −8.42 | −0.22 [−2.05, +1.61] |
| H2AK119ub gains, Dnmt3a1 KO | Sorted | −18.50 | −12.09 | −6.40 [−8.54, −4.27] |
| Same | Whole | −14.04 | −9.98 | −4.06 [−5.85, −2.27] |

Early-only comparisons include 109–112 gains and 397–414 below across four control assignments. The H2AK119ub comparison includes 366 and 3,042. The latter groups have different WT levels. Their separation can't establish specific DNMT3A1 recruitment. Both early-only groups are susceptible, with little evidence for stronger susceptibility at the Bap1-sensitive gains. This supports the [valley interpretation](../../investigations/valleys/README.md). Matching on noisy sorted cortical measurements still leaves room for residual confounding. [All effects, pair ranges and denominators](summit_effects.tsv) · [Per summit](summits.tsv.gz).

**Dnmt3a2 deserves more caution.** Across 4,661,389 common sites in the sequence analysis, Dnmt3a2 KO gave +0.31 sorted and −0.73 whole. All four mutant-WT pairings in each material had the same sign within that material. In all 589 covered RING1B gains, estimates were +0.18 and −1.69. Among 9,605 below-cutoff peaks, estimates were −0.14 and −0.57. The whole-cortex difference was −1.12 [−2.11, −0.13]. This exploratory contrast has two libraries per genotype and shares WT libraries across perturbations. It supports describing a smaller, series-dependent estimate. A true null or a neuron-specific mechanism remains uncertain.

In the later sorted blocks, mean pUC19 C retention across the two libraries was 72.05% for WT, 73.18% for Dnmt3a1 KO, 72.21% for Dnmt3a2 KO and 73.76% for N-terminal deletion. These differences overlap the scale of small genomic effects, with broad uncertainty even under fragment resampling. Lambda retained C in 2,485/282,779 CG observations, from 0.68% to 1.03% per library. Neither control estimates genotype-specific measurement error in the genome.

Across the shared sequence grid, the lowest and highest quarters of six-base contexts ranked by pUC19 recovery gave Dnmt3a1 effects of −5.59 and −11.14 sorted, versus −6.09 and −8.80 whole. A common multiplicative recovery defect can change the magnitude of a genotype effect even if both genotypes have identical recovery. Real sequence associations also remain possible, given that the whole-cortex gradient persists. [Site counts and all four quarters](genotype_bins_heldout.tsv). A common assay bias alone doesn't explain a large within-series loss.

## Proposed updates to the hypothesis and literature records

* Sequence-dependent measurement in the sorted Gu series has support from foreign DNA and mouse genomic strands, including a test beyond the original biochemical score. Specific failure of TET2 and quantitative error at each genomic CpG remain hypotheses. I found no reason to discard the large genotype contrasts at shared sites or to revise the main Bap1 observations.
* [Gu et al., Nature Genetics 2022](https://doi.org/10.1038/s41588-022-01063-6), Figs. 5–6, Extended Data 8 and [Methods](https://bpb-us-e2.wpmucdn.com/sites.uci.edu/dist/1/4505/files/2022/05/DNMT3A.pdf), report the same qualitative ordering of losses. They substitute whole-cortex FLAG ChIP for sorted neuronal DNMT3A1 occupancy. Their global C-to-T statistic doesn't directly test retention of methylated CpGs. I didn't reproduce their DMR calls, CpH results or expression links.
* [Comparing methylation levels assayed in GC-rich regions, BMC Genomics 2024](https://doi.org/10.1186/s12864-024-10605-7), Fig. 2 and discussion of Supplementary Fig. S5, specifically tested a TET2 motif in human samples without finding meaningful evidence of that bias. They report coverage and GC effects. Their comparison differs from the quantitative six-base score and plasmid analysis here. [Adam et al., Communications Biology 2022](https://doi.org/10.1038/s42003-022-03033-4) measured TET preference in substrate libraries, which justifies treating flanking sequence as a candidate predictor. It can't identify the deficient step in a particular library.
