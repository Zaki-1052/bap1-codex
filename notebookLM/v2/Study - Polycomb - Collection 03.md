# Study - Polycomb - Early

<!-- investigations/polycomb/early.md -->
# How early can we detect the H3K27me3 divergence?

**A large majority of the 54 sites with new adult H3K27me3 peak coverage already had evidence of increased H3K27me3 at P12.** At P12, 20 of the 54 had a mutant-only peak, while 43 had a higher fragment count at a 5% false discovery rate threshold. A peak call is a poor way to date the onset of a chromatin change.

![H3K27me3 peak coverage, P12 signal and adult RING1B](figures/ring_history.png)

[PDF](figures/ring_history.pdf) · [Figure source](code/plot_rings.py) · [Every P12 classification](results/history_sites.tsv.gz) · [The 54 sites](results/history_acquired.tsv) · [Adult RING1B analysis](ring.md)

## Three histories at a site defined by its adult response

All 4,752 sites in the main set have adult H2AK119ub gains. Their summits fall within an adult control H3K27ac peak but outside a control H3K27me3 peak. We call a site newly covered in adults if its summit is also inside a mutant H3K27me3 peak. This is a comparison of genotypes. It does not require the entire surrounding domain to be free of H3K27me3 at any age.

| P12 consensus H3K27me3 at the summit | Of 54 adult newly covered sites | P12 increase in raw counts | P12 increase under all eight count and scaling choices |
|---|---:|---:|---:|
| Both genotypes | 8 | 3/8 | 1/8 |
| Mutant only | 20 | 20/20 | 16/20 |
| Control only | 0 | — | — |
| Neither genotype | 26 | 20/26 | 18/26 |
| Total | 54 | 43/54 | 35/54 |

The eight sites with P12 coverage in both groups could reflect retention of an early mark lost during normal maturation. There were 151 other primary sites with P12 control coverage. Among the 20 sites with newly detected peaks at both ages, 16 had no P12 control peak in any individual library and support from at least one mutant in **each** P12 collection. Conversely, among the 128 P12 mutant-only peaks in the full 4,752, only 20 also met the adult peak criterion. This asymmetry cautions against assuming either the arrival or the disappearance of a biological signal solely from peak membership.

[Exact summaries](results/history_overview.tsv) · [Independent peak-list reconstructions](results/history_support.tsv) · [Source paths and hashes](results/history_sources.tsv)

The P12 and adult observations come from separate ages, with substantial reuse of data for related analyses. For this comparison I selected the 54 from adult H3K27me3 peaks and then examined them at P12. The [joint predictor](README.md) also uses P12 H3K27me3. Testing P12 signal in groups selected by that joint predictor would be circular.

| P12 outcome | Sites newly covered in adults | All remaining sites | Relative frequency [chromosome interval] |
|---|---:|---:|---:|
| Mutant-only peak at the summit | 20/54 | 108/4,698 | 16.11 [9.88, 23.12] |
| No control peak in any library, mutant-only peak with support in each collection | 16/54 | 78/4,698 | 17.85 [10.84, 26.53] |
| Higher raw signal in both collection comparisons | 50/54 | 2,817/4,698 | 1.54 [1.37, 1.67] |
| Higher in the primary count model at FDR < 0.05 | 43/54 | 1,048/4,698 | 3.57 [2.98, 4.03] |
| Higher under all eight count and scaling choices at FDR < 0.05 | 35/54 | 564/4,698 | 5.40 [4.19, 6.57] |
| Lower in the primary count model at FDR < 0.05 | 0/54 | 34/4,698 | No events in the first group |

The chromosome intervals resample 19 autosomes with all calls and sample-level estimates fixed. Most of the P12 increases in the primary set (1,048/1,091) occur outside the 54 adult events. Each of the 54 hits a different adult mutant consensus peak. The remaining 4,698 are a heterogeneous comparison set, including sites with substantial signal despite no peak coverage.

[All frequencies and alternatives](results/history_rates.tsv) · [Raw counts in every window](results/raw_early_active_map30.tsv.gz) · [Both signal directions](results/raw_early_change_summary.tsv) · [Robustness classification](results/raw_early_robust_summary.tsv)

## How much does the number of calls depend on scaling?

I used all 9,132 eligible autosomal H2AK119ub summits inside adult control H3K27ac peaks as the primary testing family, including the 5,037 H2AK119ub gains, 535 losses and 3,560 other estimates. This defines the tests without an H3K27me3 outcome threshold. Each P12 H3K27me3 library was quantified in the same ±2 kb windows. The public metadata and BAMs identify two collections with two libraries per genotype per collection. Three animals per genotype are female and one is male. Within the 4,752-site subset, median total fragment counts across the four libraries are 69 in controls and 73 in mutants. Depth differs among libraries, so the model uses individual offsets.

The primary edgeR quasi-likelihood fit includes collection date and genotype. I used autosomal MAPQ ≥30 proper fragment midpoint counts with no deduplication. Among the 4,752, 3,904 estimates are positive and 848 negative, with median log₂ fold change +0.469. There are 1,091 increases and 34 decreases at FDR < 0.05. A more demanding threshold test against change of at most twofold gives 72 increases. Normalization by 191,429 disjoint 10 kb genomic bins leaves 623 increases and a median +0.265. Normalizing by the median at historical late H3K27me3 reference regions gives 1,440 and +0.657. The eight versions combine two endpoint definitions (all eligible pairs and one pair per genomic endpoint combination) with four offsets (total eligible autosomal fragments, unweighted TMM on those genomic bins, late reference median and late reference median excluding overlaps with the active panel). I used the bin counts away from the active, historical H3K27ac and historical H3K27me3 windows and masks. Shared control windows and normalization assumptions prevent interpreting a proportion of gains as a change in total nuclear histone abundance.

I required at least 15 fragments across libraries, fitted robust quasi-likelihood models with [edgeR 4.4.0](https://doi.org/10.1093/nar/gkaf018), and used Benjamini–Hochberg adjustment with filtered windows retained in the multiplicity denominator. The twofold test uses the worst-case null in `glmTreat`. The genomic-bin normalization follows the approach discussed in [Lun and Smyth](https://doi.org/10.1093/nar/gkv1191), leaving out precision weights that can overweight enriched bins. The 4,752-site results are a subset of the 9,132 tests. The FDR target refers to that family in a specified analysis. The alternative analyses use related counts and do not provide independent biological replications or a separate false discovery guarantee for the intersection.

[Sources and library metadata](results/raw_early_samples.tsv) · [Depth and normalization](results/raw_early_normalization.tsv) · [All fitted effects](results/raw_early_change.tsv.gz) · [QC and degrees of freedom](results/raw_early_change_qc.tsv) · [Independent count check](code/precision_input.py) · [Model](code/precision_models.R) · [Tabulation](code/precision_summary.py) · [History](code/early_history.py)

## Why the four-pair peak lists matter

The P12 H3K27ac instance sheet lists only three samples per genotype. Reconstruction from those files recovers 15,236/27,997 control intervals and 8,317/23,139 mutant intervals of the archived consensus. A separate historical four-pair sheet has the exact filenames of the current peak files in another folder. Using all four pairs reconstructs every archived interval. H3K27me3 and H2AK119ub both have complete four-pair lists with all archived intervals recovered. The extra intervals produced by the reconstruction were not substituted for archived coordinates. The raw P12 H3K27me3 sample labels also agree with their corresponding tracks. The [P56 warning](legacy.md) concerns a separate older adult run.

[Initial sample-sheet assertion](logs/history_early.log) · [Resolution](logs/history_ac_sets.log) · [P12 read-to-track correlations](results/fragment_identity_early.tsv) · [Adult consensus](results/consensus_coverage.tsv)


---

# Study - Polycomb - Examples

<!-- investigations/polycomb/examples.md -->
# What do the manuscript examples establish?

**The Lsamp and Zbtb20 gene-body changes are clear in the mapped reads, even though their main intervals are absent from the archived H3K27me1 comparison.** The Rims1 and Mctp1 examples concern regulatory regions outside those genes. The interpretation depends on measuring a gene, a candidate enhancer or membership in a peak list.

The manuscript contrasts active H2AK119ub gains with low H3K27me3 near Mctp1 and Rims1 (Fig. 2G) against correlated H2AK119ub and H3K27me3 gains near Lsamp and Zbtb20 (Figs. 3D and 4A). The exact positions of those browser-view examples remain uncertain. I used every qualifying site under the definitions below, without selecting on the H3K27me3 response. These candidates should be distinguished from [the three Fig. S5D profiles](me1_design.md#direct-test-of-the-manuscript-illustrations), whose plotted coordinates could be recovered directly.

## Whole-gene measurements

The denominators and count models are described in [the gene study](methyl_states.md). The first three chromatin columns are edgeR log₂ mutant/control effects on retained, disjoint coding-gene regions including introns. The H3K36me2 column is a change in the genotype average of log₂(1 + normalized plotting signal), based on all six samples per genotype. The RNA estimates come from the [whole-gene joint RNA model](../rna/REPORT.md) at vM10-matched gene IDs. Bold estimates indicate FDR <0.05 in their respective analyses. H3K36me2 has no such test in this table.

| Gene | Adult H3K27me1 | Adult H3K27me3 | Adult H3K27ac | Adult H3K36me2 | P11–12 RNA | Adult RNA |
|---|---:|---:|---:|---:|---:|---:|
| Lsamp | **−1.117** | **+0.993** | **−0.950** | +0.265 | −0.041 | **−0.717** |
| Zbtb20 | **−1.300** | **+3.179** | **−1.095** | +0.040 | −0.059 | **−1.088** |
| Rims1 | +0.094 | +0.216 | +0.143 | +0.173 | +0.049 | −0.066 |
| Mctp1 | **−0.414** | −0.118 | **−0.237** | +0.348 | **−0.411** | **−0.640** |
| Syt1 | **−1.950** | **+3.023** | **−2.098** | +0.045 | **−1.710** | **−2.151** |
| Reck | **+1.615** | +0.211 | **+0.275** | −0.083 | −0.239 | +0.006 |
| Plxnb1 | **+1.842** | +0.362 | **+0.359** | −0.059 | +0.360 | +0.173 |
| Elovl2 | **+1.838** | −0.089 | +0.157 | −0.122 | −0.012 | −0.022 |

The RNA genotype-by-age estimates are −0.676 for Lsamp and −1.028 for Zbtb20, with adjusted P of 6.5 × 10⁻⁸ and 3.8 × 10⁻⁹. By P12, Zbtb20 already has increased H3K27me3 (+0.869, adjusted P = 0.00088). For Lsamp the corresponding estimate is +0.128 (adjusted P = 0.71). The early nuclear RNA estimates for those two genes have adjusted P near one. This does not prove the changes were zero. In Syt1, large RNA losses are already apparent at the earlier stage. The change of effect between ages has adjusted P = 0.15. Mctp1 shows an RNA decrease without a corresponding whole-gene H3K27me3 increase.

The last three genes are the H3K27me1 increase examples in Fig. S5D. For two, there is also evidence of an increase in **relative H3K27ac** in this analysis. Their adjusted P values are 0.043 for Reck and 0.021 for Plxnb1. The magnitude of an increase and the final level within the full interval are different questions. At the original Plxnb1 RefSeq interval, a mutant H2AK119ub consensus peak also covers 14.9% of the sequence. These observations qualify a general claim of little other chromatin signal. [Peak and read distributions in the full set of intervals](marker_context.md)

[All numerical estimates, false discovery rates, retained lengths and held-chromosome predictions](results/paper_profile_initial_genes.tsv) · [Coding interval assignments](results/h3k27me1_examples.tsv) · [Original assay contexts](results/marker_checked_initial_examples.tsv) · [Reconstruction](code/paper_profile.py)

## Local candidates

For Lsamp and Zbtb20 I required a summit within the vM25 gene span. For Rims1 and Mctp1 I searched the upstream 500 kb in transcript direction and required the summit itself to be outside every annotated vM25 gene, including noncoding genes. In all four cases the summit must have a significant adult H2AK119ub gain and be inside a control H3K27ac peak. I also recorded whether the whole ±2 kb interval cleared all genes, whether acetylation was significantly lower and whether the site met the [primary 4,752-site criteria](README.md).

The table uses the raw adult H3K27me3 count model. A supported increase refers to a genotype effect at a summit-centered 4,001 bp window. The endpoint test separately asks whether the mutant level can be distinguished from the lower decile of the signal in [an earlier late H3K27me3 set](adult.md). These sites share some windows and surrounding sequence. Counts across each selected neighborhood describe that locus and are not independent replications.

| Locus | Candidates | Supported H3K27me3 increases | Median log₂ change among fitted | Mutant endpoint below / above / unresolved / not fitted | H3K36me2 positive estimates |
|---|---:|---:|---:|---:|---:|
| Lsamp body | 22 | 20/22 | +2.769 | 22 / 0 / 0 / 0 | 22/22 |
| Zbtb20 body | 17 | 17/17 | +3.244 | 13 / 1 / 3 / 0 | 9/17 |
| Rims1 upstream | 5 | 2/5 | +1.184 | 5 / 0 / 0 / 0 | 5/5 |
| Mctp1 upstream | 4 | 0/4 | +0.423 | 3 / 0 / 0 / 1 | 4/4 |

None of the 48 candidate **points** lies in an adult mutant H3K27me3 consensus peak. Each candidate with a fitted H3K27me3 effect has a positive estimate. The Zbtb20 candidate ub_443 at zero-based chr16 position 43,505,942 has +3.332 log₂ and the only supported endpoint above the benchmark. At Lsamp all 22 candidates show H3K36me2 increases, with median +0.484 by the six-sample comparison. This combination of gains illustrates that the inverse association after matching is probabilistic. A single mark does not specify the local response.

For the Rims1 neighborhood two candidates have supported increases at chr1 positions 22,987,682 and 23,258,047. Their fold estimates are +1.335 and +1.370, with adjusted P 0.010 and 0.039, yet both end below the reference. Of the four Mctp1 candidates, ub_1377 lies within a promoter-interacting fragment in the [separate P7 granule-precursor study](pif.md). It has too few adult H3K27me3 counts for the fitted comparison. That P7 fragment does not identify the exact adult enhancer or establish regulation of Mctp1.

Thus the illustrations are consistent with different relative signal profiles and generally low final H3K27me3 at the upstream candidates. A browser view does not establish PRC2 independence, the absence of a small increase, the target gene, or a causal effect of coincident marks on expression.

[All candidate sites and effects](results/paper_profile_initial_candidates.tsv) · [Alternative criteria and counts](results/paper_profile_initial_counts.tsv) · [All 139 initial positions](results/paper_site_candidates.tsv) · [Independent P7 promoter contacts](results/paper_site_contacts.tsv) · [Selection and readout code](code/paper_examples.py)



---

# Study - Polycomb - Marker Context

<!-- investigations/polycomb/marker_context.md -->
# Where do the other marks occur in regions that gain H3K27me1?

**The clearest distinction is low H3K27me3.** In mutant cerebellum, H3K27ac and H2AK119ub peaks occur in about half of the merged RefSeq regions that gained H3K27me1. These peaks often sit near transcription starts. Farther inside the same regions, H3K27ac peaks become uncommon. A minority of each interval can contain the other marks even where a 50–100 kb browser view looks sparse.

The [paper](manuscript.md) describes the three Fig. S5D examples as nearly devoid of the other marks and generalizes this description to the regions with increased H3K27me1. I looked for three different things in the same intervals. Is there any called enrichment? How much of the region does it cover? How strong is the signal across the region or in a particular part of it? There is no common molecular concentration scale across antibodies.

## The historical intervals

The [source analysis](manuscript.md) describes 20,519 nonmitochondrial intervals. There are 19,633 on autosomes. I retained the original unshifted BED spans and the original calls, 441 increases and 339 decreases at FDR <0.05. The remaining 18,853 measured intervals form the comparison group. They include imprecise estimates. None of the three other marks entered the statistical criterion for an H3K27me1 increase. Study-wide interval definition and assignment were influenced by coordinates, technical masks and H3K27me1 support.

For each other mark I called an overlap at one or more shared bases with a peak supported in at least two mutant libraries, retaining consensus regions of at least 200 bp. The four H3K27me3, five H3K27ac and six H2AK119ub samples give different detection probabilities. For this reason each comparison uses the same mark and genotype on both sides. Chromosome intervals are 2.5th and 97.5th percentiles of 3,000 draws of 19 autosomes with replacement. The calls, eligibility and any matching weights are held fixed. These intervals quantify genomic variation in this sample panel.

| Mutant outcome | H3K27me1 increases | Other measured regions | Relative frequency [chromosome interval] |
|---|---:|---:|---:|
| Any H3K27me3 peak | 35/441 (7.9%) | 3,149/18,853 (16.7%) | 0.48 [0.31, 0.65] |
| Any H3K27ac peak | 228/441 (51.7%) | 7,674/18,853 (40.7%) | 1.27 [1.14, 1.41] |
| Any H2AK119ub peak | 203/441 (46.0%) | 6,639/18,853 (35.2%) | 1.31 [1.15, 1.46] |
| None of the three | 136/441 (30.8%) | 7,446/18,853 (39.5%) | 0.78 [0.64, 0.92] |
| Each mark covers <10% of the span | 344/441 (78.0%) | 12,453/18,853 (66.1%) | 1.18 [1.12, 1.25] |

The mean fraction of sequence in peaks is 0.38% versus 4.77% for H3K27me3, 7.28% versus 7.59% for H3K27ac and 6.08% versus 8.87% for H2AK119ub. The differences, in percentage points, are −4.39 [−5.01, −3.91], −0.31 [−2.31, +1.89] and −2.78 [−4.40, −1.06]. Intervals count equally irrespective of length. The last row is a descriptive threshold for low fractional coverage. It does not require the union of all three marks to cover <10%.

**Length strongly affects any-overlap comparisons.** Median span is 35,380 bp for increases, 68,677 bp for decreases and 15,258 bp for the other regions. After balancing sequence and annotation in 440 increases versus 18,808 other intervals, the weighted frequency of any mutant H3K27ac peak is 51.6% versus 53.7% (raw counts 227/440 versus 7,655/18,808), ratio 0.96 [0.87, 1.07]. For H2AK119ub it is 45.7% versus 49.1% (202/440 versus 6,616/18,808), ratio 0.93 [0.82, 1.04]. The corresponding H3K27me3 comparison remains 7.9% versus 22.7% (35/440 versus 3,138/18,808), ratio 0.35 [0.23, 0.47]. As a result, the fraction lacking any of the three peaks is *higher* in the balanced comparison than in matched controls, 31.0% versus 22.2% (136/440 versus 7,433/18,808), ratio 1.39 [1.17, 1.60].

The choice of comparator matters too. Of 339 H3K27me1 decreases, 29 lack all three other peaks, compared with 136 of 441 increases. The ratio of unweighted frequencies is 3.61 [2.39, 5.91]. This agrees with the original observation of different chromatin contexts in the two tails, while leaving substantial overlap of each with other marks.

[Counts, frequencies and alternatives](results/marker_checked_calls_rates.tsv) · [Fraction of bases in peaks](results/marker_checked_calls_means.tsv) · [Support and balance](results/marker_checked_calls_support.tsv) · [Source code](code/marker_readouts.py)

### Which H2AK119ub consensus is this?

I reconstructed every autosomal interval in the eight archived sets from individual-library SEACR peaks. At any point of eligible overlap I required the indicated number of libraries, merged adjacent points, used the minimum contiguous length, then removed regions overlapping the original assembly-gap and Cre masks. The order of these two exclusions has no effect here because a touched region is removed as a whole. I preserved the full archival coordinate comparisons, including 0–19 extra non-autosomal records depending on the mark.

| Archived files | Individual sources in sample-sheet order | Minimum support | Matched control / mutant autosomal intervals |
|---|---|---:|---:|
| H3K27me3 | 1–4 in both arms | 2 | 15,091 / 14,978 |
| H3K27ac | 2–6 in both arms | 2 | 19,105 / 23,009 |
| H2AK119ub v3 | 3–6 in both arms | 2 | 27,635 / 25,740 |
| H2AK119ub without suffix | Control 2 and 3, mutant 2–6 | 1 in control, 2 in mutant | 32,986 / 28,071 |

The unsuffixed H2AK119ub control set matches the merged union of those two inputs without imposing an additional 200 bp cutoff. The other seven sets match at the two-source, 200 bp rule. These are exact coordinate reconstructions. They do not establish which commands generated the archives. The asymmetry makes that pair a poor choice for comparing control with mutant peak presence. For my primary overlap analysis I used all six samples of each genotype with the same 2-of-6 and 200 bp rule. Using v3 gives 196/441 versus 6,301/18,853 mutant H2AK119ub hits, ratio 1.33 [1.16, 1.50]. The asymmetric file gives 199/441 versus 6,447/18,853, ratio 1.32 [1.16, 1.48].

[Source hashes](results/marker_region_sources.tsv) · [Interval search](results/marker_interval_sizes.tsv) · [Reconstruction by chromosome set](results/marker_consensus_recovery.tsv) · [Code](code/marker_recovery.py) · [Matched definitions](results/marker_same_threshold.bed.tsv.gz) · [Per-interval coverage](results/marker_recovered.tsv.gz)

## Signal in raw reads

I counted properly paired fragments with minimum mate MAPQ ≥30 by the lower midpoint on the autosomes. For density I divided by the library's passing autosomal depth in millions and the interval's span in kb. I ranked the mean density of each interval within each assay and genotype among all 19,633 intervals.

* H3K27me3 density in mutant samples averages 0.151 in the gain regions versus 0.720 elsewhere. Mean percentiles are 37.8 versus 50.2. Only 22/441 versus 4,815/18,853 lie in the upper quarter, ratio 0.20 [0.10, 0.29]. Most increases also lie above the bottom quarter. Only 131/441 versus 4,745/18,853 fall below that cutoff, ratio 1.18 [1.03, 1.35].
* Mutant H3K27ac averages 0.858 versus 0.935. Mean percentiles are 50.5 versus 49.8. Fewer intervals occur in either tail. There are 73/441 versus 4,760/18,853 in the upper quarter, ratio 0.66 [0.51, 0.83], and 61/441 versus 4,832/18,853 in the lower quarter, ratio 0.54 [0.41, 0.67]. The average differs when restricting to regions with measurable interiors, as shown below.

The H3K27me1 comparison itself recovers higher signal in the selected regions in mutants. The mean log₂ ratio of average densities is +1.051 [0.862, 1.240] across four mutant libraries versus +0.224 [0.183, 0.264] in controls. These groups were defined by a differential analysis of the same libraries, so this part serves as a direction check.

[Means and ranks](results/marker_checked_initial_means.tsv) · [Observed counts and ratios](results/marker_checked_initial_rates.tsv) · [Per-library estimates](results/marker_checked_initial_libraries.tsv.gz) · [Relative signal in each group](results/marker_checked_initial_effects.tsv)

## Peaks near transcript boundaries

I divided every interval into bases within 2 kb of any transcript start, remaining bases within 2 kb of an end, and an interior at least 2,001 bp from both. I included annotated noncoding and alternative starts from 43,783 autosomal transcripts in the exact RefSeq input and 135,182 autosomal transcripts in GENCODE vM25. Each base contributes to only one part. These are genomic distances to annotated starts. Transcription in this tissue need not use that promoter.

Both the promoter and interior must retain ≥1 kb to compare them. This selects 370/441 gain intervals and 12,057/18,853 comparisons, before excluding unresolved bases for matching. I balanced both lengths on the log scale in addition to the other covariates. This analysis includes all 370 gains and 12,014 others. The effective numbers after weighting are 370 and 7,104. Raw counts describe the unweighted members, with weighted percentages and relative frequencies for the adjusted comparison.

| Mutant peak location | H3K27me1 increases | Other measured intervals | Weighted percentages | Weighted relative frequency [chromosome interval] |
|---|---:|---:|---:|---:|
| H3K27me3 near a start | 31/370 | 2,010/12,014 | 8.4 vs 18.7 | 0.45 [0.28, 0.63] |
| H3K27me3 interior | 16/370 | 1,495/12,014 | 4.3 vs 13.9 | 0.31 [0.18, 0.43] |
| H3K27ac near a start | 180/370 | 5,376/12,014 | 48.6 vs 53.5 | 0.91 [0.81, 1.01] |
| H3K27ac interior | 41/370 | 2,185/12,014 | 11.0 vs 26.3 | 0.42 [0.28, 0.56] |
| H2AK119ub near a start | 169/370 | 4,405/12,014 | 45.7 vs 43.9 | 1.04 [0.94, 1.14] |
| H2AK119ub interior | 97/370 | 2,982/12,014 | 26.1 vs 31.9 | 0.82 [0.70, 0.96] |

In the original 370 intervals, 180 of the 183 containing mutant H3K27ac peaks have at least one peak near an annotated start. Some also have a peak in the interior. This localization explains how an interval often overlapping an active mark can contain mostly unmarked sequence.

The within-library counts tell a related story. The mean log₂ ratio of H3K27ac density for gains versus the weighted comparison is −0.534 [−0.629, −0.439] near starts and −1.044 [−1.304, −0.783] in interiors. The interior minus promoter difference is −0.509 [−0.753, −0.265] among the five mutant libraries and [−0.752, −0.195] across chromosomes. H3K27me3 is lower near starts (−1.375) and away from either boundary (−1.619). Its additional interior difference is less certain (−0.244 [−0.503, +0.016], chromosome interval [−0.566, +0.063]).

I checked the position assignment in the three matched mutant H3K4me3 libraries, using the three matched controls and omitting the unmatched control for that assay. Within the gain intervals the mean log₂ interior-to-promoter density ratio is −5.11 [−5.41, −4.82]. The corresponding ratio in comparison intervals is −3.83 [−4.02, −3.72]. Mutant promoter density alone differs by +0.005 [−0.087, +0.098]. In contrast, within the gain intervals mutant H3K27me1 density is much closer between the two positions, −0.174 [−0.209, −0.138].

### Why does acetylation look lower in this subset?

The 71 increases that do not qualify for this comparison all have fewer than 1,000 bp of interior. Fifty-five have none at all. Their median interval length is 4,786 bp, versus 42,741 bp for the 370 increases with both types of sequence. The omitted 71 have mean mutant H3K27ac density 2.646, versus 0.515 in the retained 370. They contribute 49.7% of the sum of the 441 region-level densities. This is a property of the equally weighted density comparison. It does not mean they contributed half the mapped fragments.

In the comparable 6,796 omitted intervals of the other group, mean H3K27ac density is 1.231. The log₂ ratio of these group means for the short or boundary-dense regions is **+1.10 [0.64, 1.44]** across chromosomes. Even when I cap each region's density at the pooled 95th percentile within this subset, the log₂ ratio is +1.03 [0.69, 1.33]. These unadjusted comparisons are sensitive to the kinds of genes represented. H3K27me3 is much less sensitive to this restriction, with means of 0.151 among both omitted and retained H3K27me1 increases.

As a visibility check I retained only intervals where the laboratory alignment reference hides at most half the sequence in each part. This leaves 314 gains and 9,279 comparison intervals. In the interior, the unweighted mutant H3K27ac log₂ ratio of average densities is −0.85 [−1.13, −0.47] and the corresponding H3K27me3 ratio is −1.97 [−2.28, −1.67]. The full cohort with both parts gives −0.71 [−0.98, −0.34] and −1.87 [−2.18, −1.56]. These are ratios after averaging over libraries. The above matched analyses use the mean of ratios on the log scale.

[Membership and contribution](results/marker_mass_initial_membership.tsv) · [Within-set distributions](results/marker_mass_initial_levels.tsv) · [Sensitivity by visibility and density](results/marker_mass_initial_contrasts.tsv) · [Three Fig. S5D examples](results/marker_mass_initial_examples.tsv) · [Computation](code/marker_distribution.py)

[Transcript inputs](results/marker_parts_transcripts.tsv) · [Disjoint segments](results/marker_parts.tsv.gz) · [Every region](results/marker_parts_sites.tsv.gz) · [Individual-library checks](results/marker_parts_ac_checks.tsv) · [Support](results/marker_parts_initial_support.tsv) · [Peak coverage](results/marker_parts_initial_coverage.tsv) · [Density comparisons](results/marker_parts_initial_effects.tsv) · [Every sample](results/marker_parts_initial_libraries.tsv.gz) · [Partition and direct counting](code/marker_parts.py) · [Tests](code/marker_part_tests.py)

## Matching and limitations

These are overlap-weighted contrasts. The first matched analysis uses log interval length, GC, CpG density, fraction of bases additionally hidden in the laboratory Bowtie2 reference, log transcript count, coding membership, representation on both strands, multiple coding annotation and chromosome. I include the squares of the first four. The positional comparison adds log promoter and interior lengths and their squares. Other versions add the original control H3K27me1 estimate or retain only regions with an unambiguous coding gene in both annotations. Regions containing unresolved reference sequence are excluded from matched analyses to avoid a stratum with no H3K27me1 decreases. The matched models equalize specified moments of the measured features. They need not equalize their full distributions.

Raw levels and reported peak coverage are separate measurements of these intervals using the same biological material. Library intervals for each condition use the observed per-library log ratios and a Student t reference. A genotype interaction adds collection and sex where estimable. Estimates in a single genotype do not require an assumed mouse pair. These intervals do not include uncertainty from selecting the H3K27me1 changes. Reads that map to the masked reference sample only part of each interval, particularly outside promoters. Changes in representation and cut-site preference could affect relative abundance. Signal here describes bulk material. It cannot establish colocalization on the same histone or in the same neuron.

