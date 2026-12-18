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
