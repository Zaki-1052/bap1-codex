# Study - Valleys - Chromatin

<!-- investigations/valleys/chromatin.md -->
# A focal H3K4me3 increase at sites with a local DNA deficit

**The adult RING1B gain sites that are normally low in modified CG only at P12 show an unexpected combination.** In adult mutants, H3K4me3 and ATAC increase especially at the centers, and the H3K27me3 increase extends into the flanks. Acetylation is sensitive to how fragments are summarized. This suggests a reason to examine promoter-like features and loss of normal DNA acquisition together.

The relevant [site selection](README.md) did not use H3K4me3, H3K27ac, ATAC or H3K27me3. It did use adult RING1B gain calls. Most of the same Bap1 libraries have been used in other analyses here. I observed the early-only RING1B DNA deficit, then inspected the available normalized signal tracks and chose this set for the raw analyses. I did not predict an H3K4me3 shift of this size. [Analysis sequence](predictions.md).

## The same sites in every assay

I count the midpoint of high-quality autosomal fragments after collapsing duplicates by the same pair of endpoints. The center is ±500 bp. Flanks comprise both intervals at distances 501–2,000 bp. Each row gives the mutant minus control difference in the log₂ of mean fragment CPM at the center, and the change in the log₂ ratio of that center signal to both flanks combined. The last column subtracts this latter effect at the 533–557 RING1B peaks below cutoff that met the same early-only criterion. The 143–145 gain sites are the same as in the [developmental analysis](figures/acquisition.pdf).

| Assay | Libraries per genotype | Change at center | Center relative to flanks [95% library interval] | Extra center enrichment vs below cutoff |
|---|---:|---:|---:|---:|
| H3K4me3, adult | 3 | +1.204 | +0.834 [0.704,0.964] | +0.481 [0.354,0.607] |
| ATAC, adult | 6 | +0.685 | +0.512 [0.378,0.647] | +0.530 [0.409,0.651] |
| H3K27ac, adult | 5 | +0.122 | +0.235 [0.134,0.336] | +0.157 [0.090,0.223] |
| H3K27me3, adult | 4 | +0.437 | −0.051 [−0.167,+0.065] | −0.030 [−0.144,+0.083] |
| RING1B, adult, primary | 3 | +1.473 | +0.316 [0.178,0.454] | +0.311 [0.146,0.477] |
| RING1B, additional pair | 1 | +0.871 | +0.138 | +0.223 |
| H3K27ac, P12 | 4 | −0.306 | +0.027 [−0.039,+0.092] | +0.028 [−0.011,+0.068] |
| H3K27me3, P12 | 4 | +0.314 | −0.017 [−0.063,+0.030] | −0.058 [−0.082,−0.034] |

The center signal uses library scaling. Ratios within one library cancel a uniform scaling factor. [All filters and group differences](results/base_raw_effects.tsv.gz) · [Individual library summaries](results/base_raw_libraries.tsv.gz) · [Values for all four assignments](results/base_raw_splits.tsv.gz) · [Per-peak comparisons](results/chromatin_per_peak.parquet).

At these sites the adult acetylation estimate in log₂ CPM has a 95% library interval [−0.059,+0.302]. With the below-cutoff set as comparator the relative effect is +0.522 [0.396,0.648]. The comparator itself changes by −0.400, so the larger contrast is not evidence of a large absolute increase in the first group. H3K27me3 was already relatively higher in mutants at P12. The H3K4me3 series does not have the same replicated early contrast.

### How many sites move together?

For the first of the four assignments, adult H3K4me3 is higher by point estimate at 128/144 RING1B gain sites. At 98/144 all three included mutants exceed every control. At 126/144 ATAC is higher, 118/144 have higher H3K27ac and 109/144 have higher H3K27me3. Positive changes in the last three assays coexist at 73/144 loci, 60 of which have more than five points less total modified CG in the held-out adult DNA pools. Only two loci show complete library separation in each of these last three assays at once. [Complete counts by filter, distance and split](results/concordance.tsv). These are directions and ordering, without a per-site FDR claim. This particular four-way frequency does not additionally require H3K4me3 gain.

The RING1B enrichment was selected on these same data. Co-located changes in separate bulk assays cannot establish the existence of a bivalent nucleosome or the presence of both modifications in one cell. Evidence for increased local accessibility, immunoreactivity and reduced methylation leaves open local differences in recovery, cell mixture and more than one cell-intrinsic response. Three libraries per group can give strong separation of averages with little information on the frequency of individual effects. P68 H3K4me3 Ctrl1 lacks a comparable mutant so the model uses three matched-by-collection controls (P50, P60, P60) and three mutants of those ages. There are only 12 assignments within the two collections.

### Methods and checks

All samples use the [documented laboratory reference](../masking/README.md) in this version. [Population and coverage](methods.md), [chromatin sample table](results/fragments_base.tsv), [RING1B runs](../ring_dna/results/ring_fragments.tsv). I used the original P12 and ATAC alignments and newly realigned adult histone samples with [the same fragment reader](../fragments/README.md) as the activation study. The [Polycomb processing record](../polycomb/reference_check.md) covers the P12 and adult H3K27me3 data. The common [midpoint counter](../fragments/recount.py) verifies 342 count windows for each library with direct predicates. I recorded MAPQ ≥30, unfiltered proper pairs, MAPQ ≥30 with duplicate collapse, and the latter broken into three length groups. The [per-library count driver](fragments.py) reports a pandas method object in a progress print for the duplicate total. The stored QC uses the numeric dictionary values and the analysis reads that numeric column. I checked the counts and sample membership on disk.

Each laboratory observation at a group is the mean of that library's scores across four cross assignments of DNA control pools. These use overlapping sites and are not biological replicates. The model fits a collection indicator along with genotype where balanced collections are available. The adult H3K4me3 panel excludes the unmatched record before modelling. The primary RING1B comparison uses a Welch test and its earlier pair supplies only a direction. [Library reader and statistics](read_support.py) · [Concordance](chromatin.py).

The following commands depend on the original and reprocessed fragment sets and the conditional analysis in [the methods](methods.md). They use all 53 libraries in the base panel plus the eight RING1B fragment files.

~~~bash
source research/code/activate.sh
d="$RESEARCH/investigations/valleys"
"$PY" "$d/fragments.py" base
"$PY" "$d/chromatin.py" base
~~~

[Recount](../../logs/valley_read_profiles_part1.log) · [First comparisons](../../logs/valley_chromatin.log). Inspect the [planned tests](predictions.md) before assigning a specific promoter mechanism.

The [direct K4 and ATAC co-occurrence check](results/k4_atac.tsv) after inspecting these averages finds positive adult changes at exactly the same coordinates for 116/144 in the first split, of which 85 also show a held-out adult DNA deficit over five points. In the other assignments these numbers are 112/143 (83), 114/145 (83) and 110/144 (85). The [audit](activation_check.py) also verified that the short, single-nucleosome-length and long fragment classes add to each recorded duplicate-collapsed total. [Output](../../logs/valley_k4_check.log). For the H3K4me3 contrast relative to the flanks, the additional enrichment over RING1B-below-cutoff sites is +0.481 in the unadjusted population but **+0.113** [+0.014,+0.213] log₂ after matching on starting DNA, chromatin and H2AK119ub. The ordering within 3+3 H3K4me3 libraries gives a smallest allowed two-sided assignment fraction of 2/12, reached by both comparisons.


---

# Study - Valleys - Methods

<!-- investigations/valleys/methods.md -->
# Methods for the acquisition study

[Report](README.md) · [Predictions](predictions.md) · [Independent source check of the main summit population](../../reviews/ring_dna/direct.py) · [Core reference preparation](../../code/core/README.md)

## What is a transient low-modification region?

For each age I separated the controls in advance into two groups with one female pool and one male pool each. P12 group 1 has the suffix 1, P12 group 2 the suffix 2. Adults are separated by sequencing batch, which also corresponds to different cohorts. See [library identities](../../manifests/evoc_samples.tsv) and [donors](../cohorts/README.md). I summed the modified CG and unmodified CG counts from each pair of **control** pools at each position for segmentation only. The stored positions are zero-based plus strand cytosines. Counts are available across all autosomes before imposing the 16-sample restriction used for comparison. [Inputs](results/controls.tsv).

* [MethylSeekR](https://doi.org/10.1093/nar/gkt599) 1.46.0 receives GRanges on mm10 representing the corresponding one-based C. I used segmentUMRsLMRs with coverage at least five, mean over three neighboring sites, and a threshold of seven sites. It drops short stretches under the methylation cutoff, then fills short gaps, and defines each region by the rounded midpoints of the two CpGs across each edge. This uses the package's built-in endpoint rule. The primary maximum local mean is 30%. I also used 50%. Both cutoffs are held fixed across ages. These choices define strata for a prediction, without claiming a false discovery rate for individual regions. The single-cytosine status or the average within a subsequently drawn window can disagree with the regional label.
* The package classifies regions with at least 30 reference CGs as UMR and smaller regions as LMR. The main analysis combines both. Following the published [Li et al. study](https://elifesciences.org/articles/66909) I also required UMRs at least 5 kb long and at most 15% read-weighted mean for the large-valley comparison. A denser version additionally requires at least 5 covered sites/kb and no gap above 1 kb between consecutive observed sites. A further 3.5 kb and 10% comparison is inspired by [Jeong et al.](https://doi.org/10.1038/ng.2836) in mouse hematopoietic stem cells, with our own segmentation and density threshold. Neither comparison reproduces their complete procedures. I did not run a separate model of partially methylated domains, apply an atlas of strain variants or infer the presence of regulatory elements from the segmentation. I excluded intersections with the lab Cre blacklist, standard blacklist, and supplied sequence gaps. A gap inside a short-region rule and a missing genome sequence are different. The supplied gap BED is registered in the [region validation log](../../logs/segment_all_regions.log).
* I separately checked the number of CGs, exact midpoint coordinates, summed numerator and denominator, unweighted site means, and membership counts for every region against the binary control input. [Segment manifests](results/segments_all.tsv) · [Totals](results/region_counts.tsv) · [All large-region observations](results/long_low.tsv.gz). Lowercase n is the number of covered CGs retained by the segmentation. Uppercase N is the total number of corresponding observed cytosines over the two pools. The screening phase uses a mean of fractions instead of a ratio of sums. In particular, the printed 30% is not a bound on every region's overall fraction.
* For each control assignment, an early-only summit has a central base in an eligible P12 segment and outside the adult eligible segments. A retained part means the P12 segment overlaps any eligible adult segment, with the summit itself excluded from all such adult segments. If there is no overlap at all I call it no remnant. These are **two observations of genomic position**. The procedure does not directly observe physical shrinkage or single cells. The implementation checks exact membership of the two binary masks and distinguishes distance from a segment's end (last included base) from distance to another segment. [Every summit's assignment](results/fate_assignments.parquet).

## Estimating change without reusing control pools

For a choice of P12 and adult reference halves, compare P12 controls and mutants from the other P12 half, and adult controls and mutants from the other adult batch. This gives two pools per genotype and age. No mutant enters the segmentation. The chromatin labels are selected on adult genotype changes, so their own differences are expected. The assay-specific ages and shared cohorts are in the [RING1B methods](../ring_dna/methods.md).

At each summit the values are mean per-site percentages on the same CpGs under every condition. Total includes all modified calls. At each age the genotype effect is mutant minus control. The direct interaction subtracts the P12 effect from the adult one. The spatial effect is the change in the 401 bp center minus that in both flanks, 501–2,000 bp. I used four crossed assignments of halves, averaged the resulting measurements, and give the range across assignments. Many regions and all pools recur, so four estimates do not give four independent experiments. The 95% genomic intervals are jackknives over 19 autosomes (18/19 factor and t quantile on 18 degrees of freedom). They recompute the statistic at each chromosomal omission, averaging the four loops before calculating the error. They condition on these measured libraries. Effects, site counts and intervals are descriptive in a substantial exploratory search.

[Per-assignment estimates](results/fate_splits.tsv.gz) · [Pooled and genomic uncertainty](results/fate.tsv.gz) · [Additional masks](results/strata_summary.tsv.gz). The relative frequency in [contribution.py](contribution.py) compares mean proportions in the two peak groups. The contribution to the total is a sum of signed per-summit changes for the early-only sites divided by the number of **all** RING1B gain sites. The fraction of the net decrease divides by the corresponding signed sum across all RING1B gains before averaging across folds. The five-point signs are estimates in held-out pools. Neither the peak labels nor the five-point criterion establishes certainty of a change at each locus.

I use [overlap weighting](../ring_dna/methods.md#comparability) again within the early-only group to compare the RING1B gain and below-cutoff peaks. Each weight is estimated anew in each split and at each chromosome omission using [conditional.py](conditional.py). The DNA terms are control total and 5hmCG at the center and flank at both ages, with square and square-root terms for the two core totals. Location adds sequence, reference visibility, distance to genes and islands and the earlier RING1B control. Prior state adds young control acetylation, H3K27me3 and H2AK119ub, adult control marks, ATAC and K36me2 and the normal P10 and P20 ChIP controls. Adding H2AK119ub then balances the adult control and adult genotype response in log₂(1 + signal) in ±500 bp. The most adjusted estimate adds changes in H3K27ac, ATAC, H3K27me3 and H3K36me2 on that same scale. Cohort sharing and conditioning on possible downstream effects make all of these associations descriptive. [Fits](results/conditional_observations.tsv.gz) · [Retained weights](results/conditional_weights.parquet) · [Balance](results/conditional_balance.tsv.gz) · [Chromosome omissions](results/conditional_omissions.tsv.gz).

## Cortical data

* [Li et al.](https://doi.org/10.7554/eLife.66909) measured INTACT-labeled frontal cortical pyramidal nuclei in a Neurod6-Cre deletion model. The [sample reconciliation](../ring_dna/results/li_methylc_sources.tsv) resolves an important ambiguity. GEO contains four earlier HiSeq 4000 samples, GSM4209238–41. Their cKO entries are marked technical. All four explicitly state that they were excluded from the paper. The four published P39 DNA samples are GSM6346236–39 on NovaSeq 6000. Their [supplement](../ring_dna/results/external_files.tsv) specifies tissue pooled from two animals per sample, two independent measurements per genotype. P0 has six control and two mutant libraries, one animal each. This is consistent with statements in the [paper](https://elifesciences.org/articles/66909) about biological replication. The separate P39 H3K27me3 experiments use two preparations of two animals each per genotype.
* The [official GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE141587) gives one-based allC positions. I read only CG rows as paired, double-stranded dyads, adding the two observed counts at the reference C or complementary G. The [C++ parser](../ring_dna/li_cg.cpp) uses explicit strand, chromosome, depth and integrity checks. The [Python stage](../ring_dna/li_cg.py) checks the first 4,000 CG records of each source independently, confirms sort order, methylated and total counts, reference correspondence and saved arrays, and retains the compressed per-CpG counts. The expected input size is 52.54 GB across the twelve published files. The pipeline works with one compressed input at a time, verifies the gzip checksum and source size and records SHA-256 before removing the working copy after validation. Retained P39 file identities, sums and genomic averages are in the [P39 audit](results/li_P39_sources.tsv). The two controls have 73.34% and 72.06% methylated counts across autosomal CG observations. The two mutants have 60.15% and 60.14%. These reflect bisulfite resistance, not a split between 5mC and 5hmC.
* [GEO region files](../ring_dna/results/li_regions_bed.tsv) use zero-based BED positions. I compared every reported coordinate with the eight relevant sheets from the supplementary workbooks. All [eight sets agree](results/li_supplement_check.tsv). H3K27me3 region names have different prefixes. Every first and last base of the three autosomal DMR sets matches the expected C or complementary G of an mm10 CpG. [Checks](results/li_dmr_ends.tsv). Pooled coverage on the two strands, including the partner base of each terminal dyad, recovers a strong correlation (.974) with the authors' reported change on 217,130 autosomal hypomethylated regions. The median absolute difference is 0.13 points and the 99th percentile is 9.40 points. This is not exact reconstruction. End dyads, the use of individual strands and possible site filtering can affect these values. I did not replace the authors' DMR classifications with new ones. [Agreement](results/li_reported_levels.tsv) · [Largest residual cKO values by change](results/li_weakest.tsv). Our primary cross-study comparison uses fixed identical CpGs, independent of these calls.
* [Gu et al.](https://doi.org/10.1038/s41588-022-01063-6) used EM-seq on P21 sorted cortical neuronal nuclei. There are two biological libraries per genotype. We used the [mm9 coordinates](../ring_dna/methods.md#reproduction) only after reciprocal two-base conversion and checking reference CpG sequence. The first comparison requires coverage ≥5 on each Li P39 library and all 16 Ferguson Lab observations. Adding all eight Gu profiles reduces joint availability from 18,111,587 to 10,827,556 dyads. The plotted comparison requires one such dyad within a 401 bp window. External genotypes are compared to the appropriate control within each study. The additional matching on cortical measures uses Li WT levels and genotype difference, Gu WT levels, Dnmt3a1 difference and deletion of the N-terminal region. Equivalent effects across studies should not be expected given tissue, sorting and allele differences.
* Cortical chromatin [source data and quality checks](../ring_dna/results/external_signal_qc.tsv) link to individual deposited signals. I compare summaries in 401, 1,001 and 2,001 bp windows in the original assembly. Normal IgG or input and ChIP samples are not generally available on a per-animal basis. For Gu, P18 FLAG ChIP and P21 C-terminal antibody ChIP were performed in **whole cortex**, while P21 histone profiles and EM-seq were measured in neuronal nuclei. Antibody and age differences limit comparisons. The input-relative summaries use log₂(signal + 0.25) subtraction. Reaction kinetics and occupancy in mutant cerebellum cannot be inferred. [All external summaries](results/external_chromatin.tsv.gz).

## Reproduction

Follow the [RING1B comparison](../ring_dna/methods.md), including common positions, calibrated count profiles and mapping of the summit centers to mm9. The following scripts write only under the specified project layout. Set the external paths through the [common environment](../../code/activate.sh). The first line installs six packages in a separate library under work/environments using pinned source versions and MD5s from CRAN and Bioconductor 3.20. The control inputs and pooled counts are stored under work/retained/valleys. The segmentation helper opens a null R device for the package's built-in density diagnostic. We do not use that quantity for inference.

~~~bash
bash research/environments/segmentation.sh
source research/code/activate.sh
d="$RESEARCH/investigations/valleys"
q="$RESEARCH/investigations/ring_dna"
mkdir -p "$WORK/retained/valleys/controls" "$WORK/retained/valleys/segments" "$d/results"
"$PY" "$d/prepare.py"
for mode in check all
do
    env R_LIBS_USER="$WORK/environments/segmentation-R:$R_LIBS_USER" "$MARINER/bin/Rscript" --vanilla "$d/segment.R" "$mode"
    "$PY" "$d/reference.py" "$mode"
done
"$PY" "$d/reference.py" map
"$PY" "$d/strata.py"
"$PY" "$d/fate.py"
"$PY" "$q/li_sources.py"
g++ -std=c++17 -Wall -Wextra -O3 -I"$MARINER/include" "$q/li_cg.cpp" -o "$WORK/retained/ring_dna/li_cg" -L"$MARINER/lib" -Wl,-rpath,"$MARINER/lib" -lz
"$PY" "$q/li_cg.py"
"$PY" "$q/cortex_signal.py"
"$PY" "$d/li_matrix.py" P39
"$PY" "$d/li_regions.py"
"$PY" "$d/external.py" P39
"$PY" "$d/contribution.py"
"$PY" "$d/conditional.py"
"$PY" "$d/figure.py"
~~~

The P39 stages can proceed after successful processing of the four P39 files by li_cg.py. The complete P0 stage will be recorded separately. [Install](../../logs/segment_r_install.log) · [Count preparation](../../logs/valley_controls.log) · [Pilot](../../logs/segment_chr19.log) · [All segments](../../logs/valley_methylseek_part1.log) · [Independent validation](../../logs/segment_all_regions.log) · [Summit assignments](../../logs/segment_anchors.log) · [Initial survey](../../logs/valley_strata.log) · [Fates](../../logs/valley_fate.log) · [GEO metadata](../../logs/li_methylc_retry.log) · [Count processing](../../logs/li_cg_first_status.tsv) · [Native ChIP](../../logs/ring_cortex_signal_part1.log) · [Region check](../../logs/li_cortical_paper.log) · [Joint support](../../logs/cortical_joint_P39.log) · [Direct results](../../logs/cortex_p39_effects.log) · [Frequencies](../../logs/valley_frequency.log) · [Weighting](../../logs/valley_matched.log) · [Inspected figure](../../logs/valley_plot_spacing.log).

### Completed P0 comparison

When all twelve published allC files have passed li_cg.py, repeat the two calculations for all P0 and P39 libraries. These write new outputs. P0 requires coverage ≥2 in all eight libraries and P39 requires coverage ≥5 in each of the four published libraries. The P0 and P39 sets differ in technical processing. The change in genotype differences does not estimate a longitudinal effect.

~~~bash
source research/code/activate.sh
d="$RESEARCH/investigations/valleys"
"$PY" "$d/li_matrix.py" all
"$PY" "$d/external.py" all
~~~

[Input checks](results/li_all_sources.tsv) · [Coverage](results/li_all_grid.tsv) · [Matrix manifest](results/li_all_manifest.tsv) · [Joint count log](../../logs/cortical_joint_all.log) · [Analysis log](../../logs/cortex_full_effects.log).
