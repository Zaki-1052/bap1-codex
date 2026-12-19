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
