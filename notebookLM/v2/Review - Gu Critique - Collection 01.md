# Review - Gu Critique - Overview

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


---

# Review - Gu Critique - Methods

<!-- reviews/gu_critique/methods.md -->
# Audit methods and reproduction

This is an independent review requested by primary Astra. The task was to challenge the interpretation of a putative sequence-dependent assay effect in the Gu cortical EM-seq data and check its implications for the Bap1 investigation. Reviewer thread `01a28c7c-aa87-7703-88fb-5403e1c98431` from CODEX_THREAD_ID. Work performed December 19, 2026. [Report](README.md) · [Analysis chronology](predictions.md).

## Design and inputs

Gu et al. describe individual biological replicates with matched DNA and RNA in each material. The [sample roster](../../investigations/sequence/results/gu_sequencing.tsv) has two P21 mice per genotype per material. I found no basis to pair a sorted and a whole sample by replicate number. The series [SOFT file](../../investigations/ring_dna/results/external_files.tsv) lists separate submission dates (January and November 2021), which can't establish library batch or preparation dates. The [whole](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5005415) and [sorted](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5683981) entries use a generic Bisulfite-Seq category. Both explicitly name EM-Seq under processing. The sorted entries omit the kit in the extraction field, so `emseq_protocol=False` in the roster reflects a string match, as seen in [gu_tissue.py](../../investigations/sequence/gu_tissue.py). The paper explicitly assigns NEBNext EM-seq to both. It reports BSMAP on mm9, duplicate removal, unique proper pairs, combined CpG strands and depth ≥5. [Table S2](../../investigations/sequence/results/gu_control_file.tsv) and the Methods refer to C-to-T conversion. I couldn't verify the exact count denominator of that statistic.

The original sequence [reproduction instructions](../../investigations/sequence/reproduce.md), [valley methods](../../investigations/valleys/methods.md) and [summit inputs](../../investigations/ring_dna/methods.md) specify how to generate the upstream products. The compressed summaries in this directory let readers repeat the final contrasts without reprocessing the sequencing files.

## Technical comparisons

1. [collect.py](collect.py) reads the same mouse event files under `work/retained/sequence/em_genome` as [strand_signature.py](../../investigations/sequence/strand_signature.py). For each sample and chromosome it checks file identity, sorts packed position, orientation, mate, offset and insert keys, takes the first event from a repeated key, forms one mean per orientation of each position with R1 preferred over R2, and retains opposite strands with usable eight-base contexts. This recomputes the published audit statistic on paired placements. It doesn't independently map the reads. I verified dyad counts and both strand sums for every chromosome and library against [the upstream file](../../investigations/sequence/results/genomic_strands_complete_sums.tsv.gz). [Recomputed by context](mouse.tsv.gz) · [Log and software versions](collect.log).
2. [heldout.py](heldout.py) uses the original paired control matches under `work/retained/sequence/em_ranges`. It checks the hash of each input, the SRA identifier, blocks and reference. Deduplication uses strand, start and inferred insert per control genome and run, including earlier spots. Earlier blocks contain the first 2M pairs and 10M starting at the quarter mark. I reproduced the pUC19 position counts in [the earlier table](../../investigations/sequence/results/gu_positive_quarter.tsv.gz) at Q20 with 10 cycles and 10 fragment-end bases excluded on each side. For a further 10M pairs each at the halfway and three-quarter marks, I used Q30 and 15 bases at both ends of read and fragment. Each spot contributes once per fragment offset with R1 preferred. I recovered 8mers from the plus-strand plasmid reference with circular coordinates and reverse-complemented as needed. [Block hashes and execution](heldout.log) · [Control calls by site](heldout.tsv.gz) · [Counts](heldout_qc.tsv). Intervals resample fragments within library and control, 2,000 draws, seed 7630. These condition on starting material, measured libraries and recovered plasmid regions. The [vendor's QC indicator](https://www.neb.com/en-us/tools-and-resources/troubleshooting-guides/em-seq-troubleshooting-guide) refers to 500 mapped reads. Filtered fragment counts in these partial blocks have a different denominator. I made no vendor pass or fail calls.
3. [transfer.py](transfer.py) pools retained and total positive-control calls by oriented four-, six- or eight-base sequence, excluding the tested genotype. For the WT gap I used mutant-library pUC19 only. For genomic mutant versus WT tests I excluded both WT and that mutant. The latter tests rank the 88 of 136 distinct reverse-complement pairs of six-base contexts with observations, split into equal-sized quarters per contrast. Q1 has low recovery. NA in the spike column marks groups including unsupported contexts. Sensitivity rows with `mask=True` exclude pUC19 dyads 216–328 (zero-based), following [the initial control analysis](../../investigations/sequence/em_controls.py). The site-weighted [Gu matrix](../../investigations/sequence/results/gu_genomic_contexts.tsv.gz) sums percentages over the same CpGs in all 16 libraries. It includes singleton sites in a surviving 500 bp window. Thus it covers 4,661,389 sites, whereas the primary within-window analysis uses 4,465,507 and weights each window equally. Li-high here means the `constitutive` panel, all 12 ≥85%. Li-low requires both P0 and P39 control means below 10%. Both require ≥5 coverage in each P39 library and ≥2 in each P0 library, following [the upstream definitions](../../investigations/sequence/tissue_compare.py).
4. For genomic levels, average the two oriented plasmid rates equally. For strand contrasts, subtract the complementary rate. Combine genomic reverse complements into one eight-base sequence mean, changing the sign of strand contrasts when reversed. Regression and correlation weight each such mean by represented genomic sites. Strand slopes use zero intercept, equivalent to adding the inverted comparison for each observation. Partial estimates adjust for the mean TET score on 5mC and TET2 separately, each with a square, for the genomic levels. Strand estimates adjust for differences of the mean TET score and of its square across strands. [Control transfer](context_fits_heldout.tsv) · [Strands](strand_fits_heldout.tsv) · [Earlier context](context_fits_quarter.tsv) and [strand results](strand_fits_quarter.tsv). Correlations reflect variation across sequence means. Neither repeated occurrences of one word nor separate genomic sites are independent mice.
5. [within.py](within.py) asks a secondary question after the context analyses. I subtracted the genomic-site-weighted mean of each six-base family from its eight-base means for both predictor and response. Only families with ≥2 distinct eight-base words contributed. For the strand analysis the inner six bases determine orientation and palindromic inner words drop out. Leave-one-family-out slopes assess dependence on individual families. The later blocks reuse the DNA samples and the genomic data. They only test sensitivity to sampling of control spots. [Later log](within_heldout.log) · [Earlier log](within_quarter.log).
6. [compare.py](compare.py) reads [the new per-summit means](summits.tsv.gz), computed in collect.py from [sorted](../../investigations/ring_dna/results/gu_joint.tsv) and [whole](../../investigations/sequence/results/gu_cortex_grid.tsv) dyads and [P39 depth](../../investigations/valleys/results/li_P39_sources.tsv). Original `sorted` support requires all eight sorted measurements on the Ferguson grid. `joint` adds all eight whole-cortex samples. The `_Li` suffix adds the four P39 samples at depth ≥5 and restricts the contrasts to the P12-only state. The center is ±200 bp inclusive, averaging across sites within each center and then equally across eligible centers. I reused [summit labels](../../investigations/ring_dna/results/anchors.tsv.gz) and [segment assignments](../../investigations/valleys/results/fate_assignments.parquet), averaged over four control assignments and recomputed estimates omitting one autosome at a time. The 95% interval uses the 18/19 jackknife multiplier and t critical value on 18 df. Pair ranges span four possible mutant minus WT library comparisons, or two library means for WT. [Original results matched](compare.log) within 0.00001 point.

## Commands

Run from the workspace root with upstream inputs in place. Each final command exited 0. The first collection ran to completion but a literal state lookup for early_only found no rows. The actual categorical labels are no_remnant and retained_part. I corrected the definition to use explicit region IDs, checked it against both labels and regenerated the full table including Ub summits. [Initial log](collect_initial.log). The [first transfer](transfer_initial.log) ran without the strand option while event collection completed. The replacement outputs include strands.

~~~bash
set -e
source research/code/activate.sh
export TMPDIR="$WORK/scratch/gu_critique" XDG_CACHE_HOME="$WORK/scratch/gu_critique/cache"
export MPLCONFIGDIR="$WORK/scratch/gu_critique/mpl" POLARS_MAX_THREADS=2
mkdir -p "$TMPDIR"
cd "$RESEARCH/reviews/gu_critique"
"$PY" -u collect.py > collect.log 2>&1
"$PY" -u compare.py > compare.log 2>&1
"$PY" -u transfer.py quarter --strand > transfer_quarter.log 2>&1
"$PY" -u within.py quarter > within_quarter.log 2>&1
"$PY" -u heldout.py > heldout.log 2>&1
"$PY" -u transfer.py heldout --strand > transfer_heldout.log 2>&1
"$PY" -u within.py heldout > within_heldout.log 2>&1
~~~
