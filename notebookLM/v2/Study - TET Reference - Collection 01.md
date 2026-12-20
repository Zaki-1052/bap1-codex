# Study - TET Reference - Balance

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


---

# Study - TET Reference - Genes

<!-- investigations/tet_reference/genes.md -->
# Do the most Bap1-sensitive active genes also respond most to TET deletion?

**The Bap1 ranking holds across batches far better than it transfers to the TKO.** The full six-channel Bap1 versus TKO 5hmCG changes correlate at ρ = 0.028 in 764 jointly active long genes. There is a promising difference in one set of matched genes, but reversing the training and test samples weakens it.

The laboratory already found prominent changes in active gene bodies. A useful external reference should help identify *which* active genes are sensitive. I started with jointly expressed long genes to reduce the risk of comparing genes active only in one lineage. This doesn't match developmental history within the broadly expressed class. [Genes and references](results/gene_regions.tsv.gz) · [Exact criteria](methods.md) · [Unadjusted and split-sample groups](results/gene_groups.tsv.gz)

## Site and gene are different units

Using signed BS − OxBS on identical dyads in every sample, TKO − mean WT 5hmCG is +0.45 points in these genes, but it ranges from −1.26 to +2.17 between the two WT comparisons. Raw TKO differences in the BS sum are +5.07 [4.71, 5.43], positive for 634 of 764 genes, and negative for 122. The rest have ties. In Bap1 at these same dyads, 5mCG changes by +0.84 and 5hmCG by −1.17 (sum −0.33). The corresponding correlations between the two experiments are 0.067 for 5mCG and 0.028 for 5hmCG. These estimates cover 54,709 CpG occurrences. [Per-group values](results/same_regions_both.tsv.gz) · [Same-dyad correlations](results/same_correlations_both.tsv). The control and estimation sensitivities in the [technical comparison](full.md) are important for these numbers.

## Can we find a transferable tail?

In one half of the assay, I computed adult Bap1 5hmCG changes using batch 1 and one randomly assigned half of CpGs. Within joint strata from quartiles of GC RNA, quartiles of PC RNA and thirds of gene length, I chose the lower and upper quarters of that difference. The tails contain 172 genes each. Their lower-minus-upper difference in 5hmCG is −3.38 points in training and −2.35 in batch 2 on the other dyads. This held-out response supports recurrence at the gene level.

The stratification left a difference in mean length (211 versus 269 kb) and control 5hmCG. [Training and test values](results/transfer_genes.tsv.gz). I therefore selected 100 pairs minimizing total squared distance on standardized covariates, allowing no gene reuse. They include log length, log density of jointly covered CpGs, log(1 + CPM) for PC and GC and eight training-half DNA measurements. The latter are m and h at the two PC control ages, plus equal genotype means at both lab ages. Genotype means reduce the specific coupling between a control level and a difference from that level, but can include downstream effects. The largest absolute standardized mean discrepancy falls from 0.46 to 0.20 across the 12 measurements. [Selection code](code/transfer_genes.py) · [Assignment](code/pair_genes.py) · [Pairs](results/raw_gene_pairs.tsv) · [Balance](results/raw_gene_balance.tsv)

Held-out Bap1 differences distinguish these two matched classes by −1.91 points. On the full matched six-channel assay, the TKO response in these same 100 versus 100 genes differs by +2.53 [0.89, 3.94] in 5mCG and −1.68 [−3.38, 0.03] in 5hmCG. That looks promising. But the continuous association is weak, and those contrasts become +1.29 [−0.28, 2.79] and −1.04 [−2.58, 0.52] when pooling controls before requiring coverage.

This motivated a [reverse split](code/alternate_genes.py), training on batch 2 and the other half of CpGs. In the two sets of 100 selected by the second split, held-out Bap1 differences remain distinct (−2.21). The corresponding six-channel TKO differences are −0.01 for 5mCG and +0.24 for 5hmCG. Only 34 strong-tail and 42 weak-tail genes recur after rematching. The pooled-control 5hmCG difference remains negative (−0.96). All estimates are in [alternate_genes.tsv](results/alternate_genes.tsv), with [both pairings](results/alternate_pairs.tsv). Numerical gene IDs in that table are zero-based rows of the [region file](results/gene_regions.tsv.gz).

The exploratory splits reuse samples and provide no independent biological replication. The intervals resample genomic blocks and do not repeat gene selection or matching. They do not include uncertainty about the TKO animal population. The analysis supports heterogeneity in Bap1 sensitivity among active long genes. How much of that ordering is TET-dependent remains unresolved.


---

# Study - TET Reference - History

<!-- investigations/tet_reference/history.md -->
# What generated the binary TET response?

**Withdraw the numerical claim that Bap1 loss recreates 3–9% of a Tet triple-knockout effect.** In section 26, most genes labeled as losing every hydroxymethylated call still have positive 5hmCG signal in the source data. Reducing the simulated number of measured positions while holding wild-type composition constant nearly reproduces the reported result.

![The coverage artifact](figures/coverage.png)

[Vector figure](figures/coverage.pdf) · [Code](code/legacy_plot.py) · [Reconstruction](code/grid.py) · [Denominator test](code/legacy.py) · [Estimates](results/floor.tsv) · [Verification](logs/floor_ties.log)

## What the original comparison tested

[Original interpretation](historical/section_22_26_tet_dnmt3a_mechanism.md) · [Preprocessing](historical/preprocess_tet_ko_bigwig.R) · [Section 26](historical/section_26_tet_ko_comparison.R) · [Gene inputs](historical/tet_ko_gene_signal.tsv) · [Matched genes](historical/tet_ko_comparison_matched_genes.tsv) · [Reported statistics](historical/tet_ko_comparison_summary.tsv)

Within the synchronized `mariner_hi-c/biomodal/downstream/` repository, `docs/results/section_22_26_tet_dnmt3a_mechanism.md` lines 108–121 interprets a graded Bap1 effect compared with a predominantly binary TET response. It cites 68.5% of genes losing 5hmCG completely in the TET experiment, 3.3% absolute attenuation and 8.7% relative attenuation. The same absolute attenuation entered panel E in section 81, confirmed by `logs/a4/81_tet_mechanism.txt` lines 62–64.

The TET dataset is [Stoyanova et al., 2021](https://doi.org/10.7554/eLife.66973), [GSE166423](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE166423). López-Moyado et al. is an attribution error in the historical code and notes. The paper studies Purkinje cells with a Pcp2-Cre deletion of Tet1, Tet2 and Tet3 beginning around P7. Hydroxymethylation acquired earlier can persist. Even an ideally measured knockout need not erase 5hmCG at every locus.

I inspected `scripts/preprocess_tet_ko_bigwig.R` and `scripts/viz_sections/section_26_tet_ko_comparison.R`. The former imports single-base scores and averages weighted coverage over a whole gene, treating unobserved positions and non-CpG bases as zero (lines 159–164). If those two averages are M and H, the share H/(M + H) cancels the common length. But lines 202–212 set the ratio to zero whenever **M + H < 0.01 per gene base**.

That threshold acts on both CpG density and track coverage. It hits the sparser experimental track much harder. Across autosomes the adult control profiles cover 36,195,549 strand positions and the knockout covers 9,009,655. The average gene can fall below 0.01 even when many individual calls are positive. In Lypla1, the stored adult knockout averages are 0.002612 and 0.001025. The sum triggers the rule and a share near 0.282 becomes zero. The control share remains 0.3175, creating the appearance of complete loss. [Recomputed quantities by gene](results/legacy_remade.tsv.gz) · [Coverage](results/coverage.tsv)

Section 26 joins by symbol and computes a relative difference with a second floor on the control share. The historical comparison includes chrX. Of 20,851 matched genes, 14,292 have relative change −1. In **14,077 of those 14,292**, the table used to make that call has positive knockout H. Also, 5,602 of 5,632 genes with a stored control share of zero have positive control H. Rounded input values limit reconstruction near the cutoff. Eight matched names have a start discrepancy beyond the expected one-base convention. These small discrepancies cannot explain the result.

## Reproducing and perturbing the calculation

For 19,988 matched autosomal genes I imported the deposited scores in Python, converted the coordinates reported in `data/tet_ko_gene_signal.tsv` from 1-based inclusive to BED intervals, summed scores over covered positions of each strand, divided by gene length and reapplied the floor. Every original control and knockout 5mCG, 5hmCG and share value matched to the reported six-decimal precision. This verifies how the calculation arose. The next steps change one input or rule at a time.

| Calculation | Evaluable genes | Relative change −1 | Median TKO − WT share, points | Spearman ρ with historical Bap1 difference |
|---|---:|---:|---:|---:|
| Original rule | 19,988 | 13,862 | −26.43 | 0.217 |
| Same WT composition at TKO record density | 19,988 | 13,496 | −26.00 | 0.201 |
| Recompute shares without floor | 19,796 | 642 | +0.12 | 0.116 |

In the second row I multiplied each control M and H by the gene's ratio of knockout to control record counts, then applied the original rule to the resulting averages. Zero records produce zero under the original rule. No knockout modification scores enter this counterfactual. The modest apparent correlation with Bap1 can therefore arise even with no TET-dependent change in composition. The second row shows a sufficient artifact. It does not imply that the true changes are zero.

Removing the floor alone leaves a different set of cytosines in the two experimental groups and a low-depth measurement problem. The 642 remaining gene-level changes of −1 are estimates at those positions, often with few records, and cannot establish complete biological loss. The [matched comparisons](README.md) address coverage and use the actual changes at jointly covered CpGs.

## Consequences for the laboratory

The 3.3% and 8.7% comparisons, distributional contrasts, relative-loss categories and residual analyses from section 26 are unsuitable for mechanistic inference. The TET scatter comparisons in sections 61f and 78d also read the same delta column (lines 597–618 and 352–377 of their visualization scripts). Remove or replace that evidence and the corresponding section 81e attenuation panel. The [input hashes](results/input_hashes.tsv) identify the source files.

The error is specific to the external calculation. It leaves the internal Bap1 measurements intact. Separately, predicting a Bap1 change from control 5hmCG cannot identify the causal enzyme. There is a shared control in a control-versus-change regression. Baseline abundance can predict which changes exceed a threshold even for other mechanisms. The 5hmCG fraction depends on both deposition and oxidation dynamics, and the share of the modified pool measures composition. Neither measures catalytic flux. This audit did not refit the other sections' mechanistic models.
