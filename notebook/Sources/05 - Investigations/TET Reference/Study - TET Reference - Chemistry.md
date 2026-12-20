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
