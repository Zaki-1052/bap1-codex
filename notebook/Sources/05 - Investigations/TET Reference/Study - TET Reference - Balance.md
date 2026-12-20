<!-- investigations/tet_reference/balance.md -->
# Does the spatial effect survive matching the developmental backgrounds?

**Yes for the relative shift at later-accessible Purkinje sites.** Across the broader age-defined regions, a 5hmCG response concentrated at the center remains after matching coverage and pre-TKO reference state. In the same analysis there is little evidence for a consistent negative effect at the flanks. The latter depends strongly on which WT sample enters.

The spatial response here means the adult mutant-minus-control change in 5hmCG in the central 401 bp minus its change in the flanks 501–2,000 bp away. Intervals below resample chromosomes, fixing the libraries. A single TKO pair cannot quantify between-mouse uncertainty. [Full raw methods](full_methods.md) · [Why quality matters](chemistry.md)

## Two ways to handle coverage

A stringent assay intersection may select very different sites from a read-weighted aggregate. I compared both using the full set of PC-late ATAC regions. These analyses count each CpG once within the set even if two windows overlap, giving priority to the core. The core and flank can have different contributing elements. The [companion test](full.md) instead keeps both windows paired at the same elements, requires common published PC and evoC coverage and weights elements equally.

The table shows signed BS − OxBS differences in percentage points, averaging the two WT profiles equally except where counts are pooled. R1 and R2 are the two technical ends of a fragment. Mixed uses R1 where it covers a strand and R2 otherwise. These comparisons use the same Q20 filter on both genotypes.

| Reads and support | Core | Flank | Spatial change [95%] |
|---|---:|---:|---:|
| R1, same 2,019 core and 10,591 flank dyads across all six raw channels | +3.03 | −0.40 | +3.43 [0.57, 5.96] |
| R2, same 2,126 and 10,863 dyads | +6.53 | +1.34 | +5.19 [1.87, 8.32] |
| Mixed, same 16,097 and 74,279 dyads | +4.85 | +0.33 | +4.53 [3.44, 5.66] |
| Mixed, same 3,307 and 17,691 strand positions | +2.54 | +0.16 | +2.38 [0.37, 4.47] |
| R1, WT counts pooled, 7,434 and 36,939 dyads | +4.43 | +0.22 | +4.22 [3.34, 5.11] |
| R1, PC P7 and density matched within windows | +4.43 | +0.37 | +4.06 [3.16, 4.83] |
| R2, PC P7 and density matched within windows | +5.53 | +1.65 | +3.89 [3.06, 4.85] |
| Mixed, PC P7 and density matched within windows | +4.64 | +0.57 | +4.07 [3.51, 4.68] |

The P7 method groups raw observations by opposite-strand PC P7 M and S and local CpG density. The common mass of each stratum is the harmonic mean of the six channel totals. It retains sites that lack some channels, but cannot guarantee matching on unmeasured aspects of the underlying CpGs. For R1 the six core counts in TKO OxBS, TKO BS, WT1 OxBS, WT1 BS, WT2 OxBS and WT2 BS order are 52,713, 68,051, 189,316, 276,092, 153,435 and 210,429. At the flanks they are 268,903, 337,532, 964,628, 1,433,509, 739,406 and 1,045,140. [All methods](results/direct_contrasts.tsv.gz) · [Exact-position sums](results/direct_position_sums.tsv.gz) · [Stratum counts](results/direct_bins.parquet) · [Independent checks](results/direct_checks.tsv)

The direction can reverse if one subtracts the means of unmatched read sets. With R1 and the same eligibility mask but no density or reference adjustment, the apparent spatial change is −2.57. Matching on density alone gives +2.79, and additionally matching on P7 gives +4.06. The flank itself differs by −2.33 versus WT1 and +3.08 versus WT2 under this last definition. R2 gives −0.14 and +3.43. A negative flank response requires stronger evidence.

## One common background across both histories and both windows

![Jointly balanced reference histories](figures/history.png)

[Vector figure](figures/history.pdf) · [Source data](results/history_primary_effects.tsv) · [Figure code](code/history_plot.py)

The prior comparison balances assays within a window, letting the center and flank have different baseline distributions. To test whether developmental timing adds information beyond these distributions, I next balanced the six channels × two windows × two histories together. Each of 40 shared strata contributes the same mass to every one of those 24 groups. This changes which loci and sequence contexts matter. For the lab comparison I applied those same stratum weights to available evoC dyads, dividing a dyad's unit weight across its represented P7 strands. This uses the same distributions at the same reference panels. It does not require identical individual CpGs in the two studies.

| Normal history used to define late minus early | TKO spatial change difference | Bap1 spatial change difference |
|---|---:|---:|
| Purkinje ATAC (P0, P56) | +3.05 [1.60, 4.51] | +0.20 [0.11, 0.29] |
| Frank cerebellar H3K27ac (P7, P60) | −0.25 [−4.53, 3.54] | +4.30 [3.97, 4.64] |
| Sorted granule-cell H3K27ac (P10, P20) | +0.41 [−1.84, 2.72] | +2.28 [2.00, 2.59] |

I compared the history effects directly with identical chromosome draws. In TKO the Purkinje history effect exceeds the sorted granule effect by +2.64 [0.39, 4.97] points, and the Frank effect by +3.30 [−0.53, 7.38]. In Bap1 those differences are −2.08 [−2.38, −1.82] and −4.09 [−4.45, −3.74]. Using the four Bap1 differences within sex and batch instead gives [−2.38, −1.78] and [−4.39, −3.80]. There is no corresponding biological interval for the TKO. These comparisons do not isolate lineage from differences in stage, assay and regional definition.

Using the PC ATAC classes, the TKO result is +3.44 versus WT1 and +2.67 versus WT2. It is +3.03 with R2 alone, +2.93 with both ends, +3.07 with repeated R1 endpoints, and +3.14 and +3.15 in the two R1 halves after deduplication. Within PC-late elements, those missing in both P7 peak files do not clearly differ from those called in both (−0.41 [−2.33, 1.43]). The data distinguish activation history more clearly than a particular P7 threshold.

The stronger claim of an opposite ordering at specifically discordant Frank and PC sites is much less secure than this broader comparison. The corresponding R1 estimate after joint balancing is −0.31 [−13.99, 14.09] in TKO, with a minimum effective count of only 232. The processed comparison at those sites is a lead that this raw check cannot resolve.

[Site and gene comparisons](results/history_balance.tsv.gz) · [Channel support](results/history_support.tsv.gz) · [Matched lab effects by pool](results/history_primary_effects.tsv) · [Lab support](results/history_primary_support.tsv) · [PC code](code/history_balance.py) · [Comparison code](code/history_lab.py)

## Does the Q20 issue overturn the historical ordering?

No. I repeated the balanced R1 comparison using the same WT thresholds and changing only the TKO rule. The TKO late-minus-early spatial H contrast is +3.12 [1.60, 4.65] without a central quality requirement in either TKO assay, +3.24 [1.69, 4.83] using only the last three quarters of each TKO archive without that requirement and +3.16 [1.71, 4.65] after restoring Q20 to those later reads. This check discards early observations **before** duplicate assignment. The spatial contrast also remains larger for PC history than for sorted granule history, by +2.90, +3.52 and +3.24 respectively. The corresponding contrasts against Frank history remain imprecise. The absolute signs at a single window still require caution. See [alternate estimates](results/history_alternate_effects.tsv), [lab support on each alternative](results/history_alternate_support.tsv) and [the read-order diagnostic](chemistry.md).

There is a useful comparison at genes. With the R1 matching rule applied to both gene classes, the raw TKO H contrast is +0.47 [−0.51, 1.52] for long active versus long genes below the two RNA thresholds and +0.01 [−0.72, 0.73] versus shorter active genes. The analogous TKO difference between the [matched Bap1 response tails](genes.md) is −0.07 [−1.59, 1.29]. TKO differences are more negative for the upper versus lower quarter of 5hmCG gain during PC maturation (−3.19 [−4.29, −1.96]), while the quarter split using lab maturation gives +0.32 [−1.26, 1.77]. The PC comparison uses partly shared WT reads in its selection and test. Its direction is also evident in disjoint developmental and genotype dyad halves in the [processed comparison](results/gene_groups.tsv.gz). A role for local normal state is plausible, with limited evidence for a transferable gene ranking.
