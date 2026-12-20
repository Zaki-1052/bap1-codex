# Study - TET Reference - Chemistry

<!-- investigations/tet_reference/chemistry.md -->
# A quality filter selected C and T unequally in the TKO

**In the first seven million TKO read pairs, more than 40% of retained C calls failed a base-quality filter that removed fewer than 5% of T calls.** The controls show little comparable loss. This is why the initial prefix comparison can't establish an absolute 5hmCG change and why I repeated the TKO processing.

## What is observed

I repeated the exact internal 64-base matching on the first seven million R1 sequences in all six P56 archives without looking at the central quality. All hits require an unambiguous A/C/G/T sequence, the unique converted key and compatibility with directional conversion throughout. I then counted how many events survive Q ≥20, a nominal error probability of 1% or less. The table uses raw site events before collapsing duplicates or filtering for the mate. The same read may contribute multiple CpGs.

| Channel | Eligible events | C passing | T passing | Change in observed C percentage |
|---|---:|---:|---:|---:|
| TKO BS | 771,924 | 57.1% | 95.3% | −10.08 |
| TKO OxBS | 1,047,384 | 56.5% | 95.3% | −12.02 |
| WT1 BS | 973,227 | 96.0% | 97.0% | −0.22 |
| WT1 OxBS | 898,975 | 96.1% | 96.6% | −0.14 |
| WT2 BS | 1,078,642 | 99.0% | 99.3% | −0.05 |
| WT2 OxBS | 1,029,943 | 99.4% | 99.6% | −0.05 |

[Counts](results/quality_impact.tsv) · [By cycle](results/quality_cycles.tsv) · [Matching](code/quality.cpp) · [Calculation](code/quality_summary.py)

The effect depends on genomic context. Restricting to one observation per start in the TKO prefixes, the filter changes BS and OxBS by −12.28 and −9.00 points at PC-late centers and by −10.00 and −10.64 at flanks. These changes are conditional on raw coverage. The two assays sample different spatial distributions even within a single set. Don't subtract these numbers to estimate the biological change. A low score doesn't necessarily mean the base is wrong, and keeping every low-scored base may also introduce errors.

[TKO BS](results/SRR13665300_blocks.tsv.gz) and [TKO OxBS](results/SRR13665299_blocks.tsv.gz) show abrupt changes in retained-C level and exact-hit counts with read order. The largest shifts are in the initial blocks. For example, in OxBS the R1 ratio of C to exact events changes from about 0.30 in the first eighth to about 0.42 thereafter, before inferring a partner or removing duplicates. In BS the analogous ratio is 0.65–0.68 in the first three sixteenths, near 0.77 afterwards. This doesn't assign a lane or technical cause to a block.

## The controls are physically present

[The sequencing controls in Stoyanova et al., Figure 1 supplement 1G](https://cdn.elifesciences.org/articles/66973/elife-66973-fig1-figsupp1-v1.jpg) cover both developmental replicates at P0, P7 and adult. The graph shows some difference in mC recovery between adult BS replicates. A separate TKO calibration is not shown in that panel. [Figure 4 supplement 1](https://cdn.elifesciences.org/articles/66973/elife-66973-fig4-figsupp1-v1.jpg) reports deletion confirmation and profiling quality. It does not establish a second public TKO DNA pair. Its Tet transcript graph uses log₂ TPM, regardless of the legend's reference to proteins. The [second supplement](https://cdn.elifesciences.org/articles/66973/elife-66973-fig4-figsupp2-v1.jpg) shows reporter onset and gene-body profiles.

I retrieved the public CEGX [control sequences and modified base annotations](https://github.com/cegx-ds/cegx_bsExpress/tree/df3ab7977775243ae227cfe7714fdce9469f1f4c/control_reference). The paper cites an earlier Bitbucket location. The [vendor wrapper](https://github.com/cegx-ds/cegx_bsexpress_docker/blob/04888f25496d3bc347d8d4d1b1310ba09c795a13/local_auto_bsExpress) uses R1. I located the SQ1hmC, SQ3hmC, SQ6hmC, SQC and SQmC templates in each R1 prefix by the unique central 30 bases after C and T were collapsed, checking both template orientations and counts at each annotated base. The SQfC description contains a non-base entry, so I omitted that template entirely. The [search script](code/spike.py) reports hits at each offset and rates for C, 5mC and 5hmC at each template position. This is an independent diagnostic. It does not reproduce the vendor's complete filtering protocol or infer concentrations from the number of synthetic molecules in a library.

With a Q20 requirement inside cycles [6,70), the measured percentages of annotated bases called C were as follows. For a control 5hmC one expects high C retention in BS and little in OxBS. Unmodified C should rarely be retained in either. The direction of both channels is unambiguous.

| Library | Matching reads | C | 5mC | 5hmC |
|---|---:|---:|---:|---:|
| TKO BS | 5,337 | 0.63 | 94.20 | 94.48 |
| TKO OxBS | 2,342 | 0.66 | 95.32 | 3.22 |
| WT1 BS | 360 | 0.75 | 96.16 | 93.07 |
| WT1 OxBS | 327 | 0.55 | 97.39 | 3.60 |
| WT2 BS | 126,725 | 0.47 | 97.17 | 97.27 |
| WT2 OxBS | 120,732 | 0.51 | 97.42 | 4.16 |

[Counts, denominators and other control subsets](results/spike_both_rates.tsv). The rates use multiple positions on the same read. The control reads have a fixed, synthetic sequence context and may be PCR copies. WT1 has only 404 and 278 eligible 5hmC base observations in BS and OxBS. The reconstructed numbers differ from exact values one might infer visually from the paper. The titles, replicate order, filtering, coverage and subset of control bases can matter. I found no basis for applying an undocumented global rescaling to the deposited tracks.

## What if the measured control efficiencies applied to genomic CpGs?

[chemistry.py](code/chemistry.py) treats observed retained-C frequencies as a linear mixture of unmodified C, M and H. For each assay, subtract the unmodified retention rate. The coefficients of M and H are the differences between their respective rates and the unmodified rate. Invert the resulting 2 × 2 matrix for each condition. I did not impose a boundary at zero. The calculation uses separate WT controls, then averages the WT estimates. The model assumes the three measured states are sufficient and control response rates apply to genomic sites. Both assumptions are questionable. For R2 or the combined coverage calculation it also borrows R1 efficiencies.

Holding all six channels and the same anchors fixed, the adjusted PC-late center estimate is +4.18 versus +3.53 unadjusted. At flanks it is +1.81 versus +1.41. The spatial estimate is +2.37 versus +2.12. The additional choices of all bases, CG bases only, strand-specific rates and equal-position rates give spatial estimates from +1.39 to +2.95. The long-gene H estimate changes from +0.45 to +0.72 and ranges from −0.29 to +2.92 over those choices. The unadjusted comparison at islands already hypomethylated at P0 and P7 gives +0.07, or +0.20 with the Q20 correction. This weak signal at low baseline modification cannot rule out bias elsewhere.

[Both WT samples](results/spike_both_sensitivity.tsv.gz) · [WT1 alone](results/spike_WT1_sensitivity.tsv.gz) · [WT2 alone](results/spike_WT2_sensitivity.tsv.gz). These are sensitivity calculations at fixed correction coefficients. They do not propagate uncertainty in the control rates.

## A second pass through the complete TKO archives

![Read-order dependence of quality selection](figures/quality.png)

[Vector figure](figures/quality.pdf) · [Underlying counts and rates](results/q20_blocks.tsv) · [Rescan code](code/rescan.py) · [Quality sensitivity](code/rescan_summary.py)

The initial issue affected both chemistry channels in the early blocks of the TKO runs. I repeated the full calculation on the same two normalized public archives, preserving the central quality of every mapped exact event. The rescan first reproduced the complete Q20 count grids for both mates, chromosome by chromosome. It also recovered the modal-offset control counts from the 7M ENA spot checks. [BS rescan](logs/rescan_pack_300.log) · [OxBS rescan](logs/rescan_pack_299.log)

In the first three sixteenths of TKO BS, only 52–59% of C calls on R1 hits with mapped partners pass Q20. More than 95% of T calls pass. The first two sixteenths of TKO OxBS show a similar imbalance. In the last three quarters, imposing Q20 changes the observed C proportion in each read-order block by less than one point in either R1 assay. The controls show why this discrepancy need not reflect a large transition in the underlying chemistry. At the modal control start, OxBS retention of annotated 5hmC is 6.0% before and 3.0% after filtering in the first block, and 6.0% before and 5.8% after in the last block. BS retention of annotated 5hmC is 97.4% before and 94.8% after in the first block, and 97.6% before and 97.4% after in the last. These counts compare all readable bases with the internal high-quality rule, so both cycle inclusion and quality can contribute. [Control counts](results/block_controls.tsv)

I therefore retained three alternative TKO grids. The first retains every compatible exact match regardless of central quality. The second and third discard the first quarter of the spots before duplicate assignment, and respectively omit or retain Q20. The WT libraries remain at Q20. The same quality diagnostic showed much smaller shifts in their prefixes. This sensitivity changes only one side of the comparison and does not eliminate all biases. The [balanced history effect](balance.md) is similar under these alternatives.

## How much does the technical issue change the result?

**Holding the original joint positions fixed, removing the TKO quality threshold changes the spatial H estimate by −0.03 points [−0.17, +0.13].** The shifts at the center and flanks are similar, +0.15 and +0.18. This uses the 4,744 PC-late elements and equal WT means in the six-channel, R1-preferred analysis. The corresponding long-gene H change moves by +0.04 points.

Requiring all four TKO processing choices to cover the same positions leaves 4,146 PC-late elements. Their spatial estimates are +2.07 with Q20, +2.10 without it, +2.13 after omitting the first quarter without Q20 and +2.11 after omitting the first quarter with Q20. By contrast, letting new observations enter after dropping Q20 raises the eligible count to 4,988 sites and gives +2.92 [0.09, 5.61], versus +2.12 [−0.71, 4.85] at the original 4,744 sites. Changing eligibility matters more than the change in measurement on shared dyads.

The large early quality difference is real. It makes a prefix comparison hazardous and should be reported alongside this reanalysis. I found little evidence that it accounts for the developmental contrast in the full data. This does not exclude residual chemistry bias or differences between WT controls.

[All support choices and estimates](results/quality_support.tsv.gz) · [Chromosome sums](results/quality_support_by_chrom.tsv.gz) · [Alternate history tests](results/history_alternate_effects.tsv)


---

# Study - TET Reference - Full

<!-- investigations/tet_reference/full.md -->
# The same CpGs can give different answers about TET loss

**The raw data support more total modified CG at centers of later-accessible Purkinje sites. The direction of a small 5hmCG change at the flanks and in long genes depends on the choice of control.** Constraining per-CpG estimates of 5hmCG to be nonnegative inflates the TKO-minus-control difference more in the center than in the flanks. Much of the difference between the signed estimate and the published tracks can arise at this step.

I analyzed the complete P56 DNA series in [GSE166423](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE166423), 1,013,558,894 paired spots over six public accessions. There are two WT pairs of assays and one TKO pair. I extracted unique, exact converted CpG matches requiring agreement with the opposite read and removed duplicates by inferred fragment endpoints. This provides an assay-level check using the original material, with substantially different filtering from the authors' pipeline. [Extraction, assumptions and verification](full_methods.md)

![Effect of control choice and clipping at the same positions](figures/technical.png)

[Vector figure](figures/technical.pdf) · [Figure data](results/technical_plot.tsv) · [All estimates](results/technical_both.tsv.gz) · [Per-chromosome measurements](results/technical_both_by_chrom.tsv.gz)

## First hold the sites and raw observations fixed

The figure gives the most direct comparison of control choice and clipping because all six raw channels cover the same CpGs. The two mates provide distinct technical views of a library. For this coverage sensitivity I chose the first mate (R1) at a cytosine when available, otherwise R2, counting no molecule twice at the same cytosine. I required central base quality ≥20. I combined strands at the dyad level for raw observations. For the published tracks, I required that at least one strand be present across all PC profiles and used only common strands. All of the lab's evoC pools also cover each retained dyad.

That leaves **4,744 of 48,105** later-accessible PC elements with coverage in both windows. There are 6,905 dyad occurrences in the central 401 bp and 12,549 at 501–2,000 bp. The 764 long active genes retain 54,709 dyad occurrences. The primary display gives each region equal weight. Overlapping regions can include the same dyad. This sparse intersection defines a particular population and does not estimate the prevalence of the pattern across every ATAC peak.

Each completed assay measures a proportion of reads retaining C. Define M as the OxBS proportion and S as the BS proportion. The signed H estimate is S − M. Real H concentrations cannot be negative, but sampling noise often gives a negative difference at an individual position. Setting such estimates to zero before averaging can bias regional H. It can also bias the genotype **difference**, because coverage differs between groups.

| TKO minus WT, percentage points | Center | Flanks | Center minus flanks | Long active genes |
|---|---:|---:|---:|---:|
| Signed H vs WT1 | +2.83 | −1.10 | +3.93 | −1.26 |
| Signed H vs WT2 | +4.23 | +3.92 | +0.31 | +2.17 |
| Signed H vs equal WT mean | +3.53 | +1.41 | +2.12 | +0.45 |
| Signed H with WT counts pooled per channel | +3.53 | +1.15 | +2.38 | +0.41 |
| Set negative H to zero after pooling WT counts | +8.45 | +3.97 | +4.48 | +2.64 |
| Published 5hmCG at these positions | +8.56 | +4.18 | +4.38 | +2.54 |
| Signed M with WT counts pooled | +11.21 | +7.09 | +4.12 | +4.69 |
| Signed S with WT counts pooled | +14.74 | +8.24 | +6.50 | +5.10 |

With pooled counts, clipping alone changes the center difference by **+4.92 points** [4.05, 6.00] and the flank difference by +2.82 [2.40, 3.21]. It adds +2.10 [1.01, 3.40] to the spatial contrast. The remaining discrepancy with the published spatial contrast is −0.10 [−1.98, 1.47]. On active long genes, clipping adds +2.23 [2.09, 2.38], with a residual of −0.10 [−0.46, 0.25].

These are arithmetic effects on fixed observations. The similarity after clipping does not establish which WT merge algorithm produced the published tracks, or that their true bias equals these values. Applying the constraint to WT1 and WT2 separately before averaging gives +6.46 at the center, +1.92 at the flanks and +1.22 in long genes. More information is available on the effect of the measurement rule than on the authors' exact merge.

All bracketed intervals in this report resample the 19 autosomes as blocks with **libraries held fixed**. The same TKO enters each comparison. The two control profiles can differ biologically and technically. The WT2 − WT1 difference in signed H is −1.40 [−2.72, −0.21] at centers, −5.02 [−6.15, −3.92] at flanks and −3.42 [−3.93, −2.82] in long genes. These differences are substantial compared with the estimated genotype response. Separate extraction chemistry, read length, source material or library composition could matter. A different control alone suffices to reverse the signs at flanks and long genes.

## Now vary the sampled population

1. **Separate controls with their own support.** Requiring only WT1 and TKO coverage gives 7,274 paired late sites. H changes by +2.98 at centers and −2.08 at flanks. Clipping both raw measurements gives +7.59 and +0.06. The same-position published estimates are +8.30 and +3.47. For the flanks, the individual TKO estimate moves from 24.82% to 30.75% when clipped, very close to the deposited 30.57%. WT1 instead moves from 26.90% to 30.70%. The merged control track is 27.10%. The apparent negative flank in the first complete WT1 analysis depends on which WT pair is used. Using WT2's own coverage and the same rules gives +5.57 and +2.87 points. [WT1](results/technical_WT1.tsv.gz) · [WT2](results/technical_WT2.tsv.gz)
2. **Pool before requiring coverage.** If either WT contributes within each channel, more sites pass. Raw TKO differences at PC-late anchors are +4.63 at centers and −0.45 at flanks, versus +8.95 and +3.56 in the deposited tracks. WT channels can now derive from different mice at some sites. This supports sensitivity to sample composition and coverage even apart from the control label.
3. **Single mates.** Using only R1 and requiring all six channels leaves 207 of the 48,105 late sites. The signed H change using an equal mean of controls is +7.21 at centers [0.87, 14.85], −2.42 in flanks [−7.62, 3.23] and +9.63 spatially [0.28, 18.76]. R2 leaves 217 sites and gives +9.72, +0.19 and +9.53, with similarly wide intervals. They do not measure exactly the same sites. The broader coverage sensitivity in the figure gives a much smaller spatial difference of +2.12 [−0.71, 4.85]. [All paired region contrasts and support](results/same_regions_both.tsv.gz)
4. **Require the same strand.** Using R1 then R2 and requiring the very same strand in all six channels and all published PC tracks leaves only 598 paired sites. The pooled signed center and flank estimates are −0.58 and −2.48. The corresponding published changes are +7.98 and +2.61. This is a warning against assuming a universal positive center H difference. The strand requirement also changes which regions enter.
5. **Change weights or duplicate handling.** Holding the six-channel dyad support in the figure, weighting by CpG occurrence gives the signed pooled H differences +3.52 and +0.54 at centers and flanks. Weighting each channel by its own read depth instead gives +4.06 and +3.85, almost no spatial contrast. With R1 alone and pooled WT support, including repeated endpoints changes +4.19 and +1.09 to +4.42 and +1.25. Although the TKO has many redundant observations, this last change is modest when each represented CpG retains equal weight within a region.

## The Bap1 question

A robust TKO analog would predict more than a common sign in the center. It should describe which long genes change, how the 5hmCG response distributes beyond the center and whether changes in total modified CG track the changes in 5mCG. Among the 764 long genes active in both systems, the full six-channel signed TKO estimate of H change correlates only at ρ = 0.028 with the same-dyad Bap1 effect. Requiring 25 dyads leaves 668 genes and gives ρ = 0.020. The same raw TKO estimate correlates at 0.633 with the deposited TKO change at these positions, although they reuse reads. [Gene comparisons](results/same_correlations_both.tsv)

The TKO shows a clear estimated increase in S in these genes. Bap1 measurements of the modified pool are much more stable, consistent with a greater role for reciprocal change in the two species. The assay, age, cell type and exposure differ. These contrasts show why a direct numerical attenuation model is untenable. They do not distinguish an altered TET contribution in granule cells from other explanations of the Bap1 phenotype.

See [the sequencing-control audit](chemistry.md), [the broader coverage comparison](balance.md) and [the reversed gene selection](genes.md).

## Why a positive center difference can coexist with a lower share

The lab's spatial analysis uses H = S × f, with f the 5hmCG share of the modified pool. I repeated that identity using ratios of regional group means. For changes between control and mutant, the contribution of pool size is the change in S times the average of the two f values. The contribution of composition is the change in f times the average of the two S values. This is an arithmetic decomposition. Neither term is a biochemical rate.

On the matched six-channel set, using an equal mean of the two controls and the signed estimate, PC-late centers move from 16.28% H in a 38.82% modified pool to 19.80% H in a 53.45% pool. The H share falls from 41.93% to 37.05% of the pool. **The larger modified pool contributes +5.78 points of H and the fall in share contributes −2.25.** In flanks the terms are +2.90 and −1.49. The rise in the pool offsets the smaller share in both windows. In long genes the corresponding changes in H are +1.71 and −1.26. Bap1 effects on the same gene positions give −0.08 and −1.09. Similar net decreases in the share therefore conceal different amounts of total modified DNA.

Those share changes also depend on support and control. Across the long active genes the TKO change in the ratio of means is −2.56 points [−3.25, −1.91] for the six-channel comparison. With each control's own overlap it is −7.18 versus WT1 and +0.99 versus WT2. Using only six-channel genes with at least 25 common dyads leaves 668, including 393 negative TKO share differences and 539 negative Bap1 share differences. The gene-level rank correlation is 0.040. Seven genes have a raw H estimate below zero in at least one PC condition, illustrating the limitations of individual signs. [Decomposition](results/composition.tsv.gz) · [Signs](results/share_signs.tsv) · [Code](code/composition.py)

## What recurs at common late sites?

Both experiments show a pattern of increased central modified DNA at sites that develop later in both lineages. In the 252 sites with joint six-channel support and both late classifications, normal maturation decreases central 5mCG by 11.10 points in the PC tracks and by 25.95 in lab controls. The PC TKO-minus-mean WT BS estimate rises by +18.56 [13.99, 24.21] and the Bap1 classified sum rises by +6.22. H estimates are +5.86 [−1.11, 14.09] and +2.04 [1.34, 2.76], respectively. These intervals sample genomic locations at fixed libraries. The same set also has higher mean flanking H in both perturbations. It does not securely establish an opposite flank effect.

The underlying selection matters. A normal PC ATAC change and normal granule H3K27ac change select a subset of regulatory regions undergoing development in each reference. They do not identify the same stage or the same event in a single lineage. [Class means](results/same_regions_both.tsv.gz), [directional 5hmCG comparison](results/composition.tsv.gz) and [earlier, wider reference](README.md).
