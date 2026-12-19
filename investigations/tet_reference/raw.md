<!-- investigations/tet_reference/raw.md -->
# How robust is the TKO pattern to sequencing and estimation?

**The initial read-level test supports a larger 5hmCG increase in the center of later-accessible PC sites than in the flanks.** Absolute changes are sensitive to what each channel samples. There is no clear evidence for a TKO loss of flanking 5hmCG analogous to the adult Bap1 loss at Frank-late elements.

This is a check of measurement and analytical choices within the same public experiment. These reads are part of the material behind the PC profiles. There is one TKO assay pair. The two control pairs in GEO are distinct from the separate floxed RNA controls. [Full article](https://doi.org/10.7554/eLife.66973) · [Original processing](https://github.com/estoyanova/EStoyanova_eLife_2021/blob/4c2fa6c102e4f868fc91e0dcb0b8c7155b8f8712/OxBS_processing.R)

## First pass through the reads

I chose the first seven million read-1 sequences in each of SRR13665299 (TKO OxBS), SRR13665300 (TKO BS), SRR13665291 (WT1 OxBS), and SRR13665297 (WT1 BS). Those four libraries each have 76 cycles per mate. [Prefix sizes, hashes and source URLs](results/prefixes.tsv). The files end inside compressed streams. Every analyzed FASTQ record is complete. This is a prefix sample with potential lane and read-order biases.

[map40.cpp](code/map40.cpp) scans the major mm10 sequences including X, Y and mitochondrial in both orientations. The lookup keys are 40-mers with CG at offsets 19–20 (zero-based). I collapse C and T in both reads and oriented reference. A base-3 encoding of all 40 positions fits in an unsigned 64-bit integer. The index contains only autosomal CpGs where this reduced sequence occurs exactly once anywhere in the scanned reference. The second pass checks all potential competitors, including TG, and leaves [34,252,436 unique strand positions](logs/index_fixed.log). No nonreference contigs are in this index.

For R1 I examine positions 6–69 of each read and count hits at any eligible CG with a unique match at the internal 40 bases and a central quality ≥20. A C contributes one modified observation and T one unmodified observation for that channel. Using only cytosines as seeds would miss unmethylated sites. I retain the first observation per genomic dyad, strand and offset to reduce duplicates. That approximation can discard independent fragments with identical starts. The sensitivity with all hits is labeled `all`.

[raw.py](code/raw.py) checks the first 100,000 reads of each library against the FASTA and read IDs, including call, mapping orientation, base quality and duplicate status. [longmatch.cpp](code/longmatch.cpp) then independently checks every emitted position against both the original sequence and read and flags an exact directional match over all internal 64 bases, allowing only C in the reference to become T. This stricter rule rejects errors outside the internal 40 bases and a genomic T matched to read C. I used the original first-occurrence rule before applying this filter. [All hits and strict counts](logs/longmatch.log)

### Does the TKO track actually correspond to the listed library?

At raw calls where both strands of a reference dyad have published estimates, I correlated the binary call with the corresponding published quantity on the same and on the opposite strand. The opposite strand retains local biological correlation without the same read. For TKO OxBS the correlations with TKO M are 0.899 vs 0.577 (201,437 observed events). For TKO BS the corresponding correlations with TKO S are 0.910 vs 0.781 (72,628 events). With the adult WT estimates, raw TKO same-strand correlations are close to the opposite-strand values. Together with the original filenames this supports correspondence of the reported single pair. It does not prove the genotype or purity of the animals. [TKO OxBS](results/tkOx_match.tsv) · [TKO BS](results/tkBs_match.tsv) · [WT1 OxBS](results/wtOx_match.tsv) · [WT1 BS](results/wtBs_match.tsv)

### Why naive subtraction fails

The two TKO channels cover very different portions of the genome. At TKO OxBS read positions with both strands measured in adult WT, WT S averages 46.1%. At TKO BS positions, WT S averages 67.8%. A naive difference in raw channel means would compare different reference distributions. Signal also drifts across the first seven million reads in half-million-read blocks. [OxBS drift](results/tkOx_qc.tsv) · [BS drift](results/tkBs_qc.tsv). This motivated the controls below and the full-library analysis.

[raw_profiles.py](code/raw_profiles.py) and [calibrate.py](code/calibrate.py) count a read-site occurrence once within a regional set, giving cores priority over flanks of any anchor in that same set. Gene sets use the union of covered positions across genes. This differs from the equal-region means used in the main profile comparison. The read analysis uses all qualifying source anchors without requiring a paired evoC call in each window. No unobserved cytosine is counted as zero.

For the coverage sensitivity I required opposite-strand P7 and WT adult estimates, removed duplicate starts, and selected exact internal 64 bp matches. For each region class and window, I matched the four genotype-by-channel read collections by CpG density (number of dyads within ±100 bp, breaks at 3, 6 and 10), P7 S and P7 M (breaks at 0.15, 0.5 and 0.85). Within each of the 64 strata, use the harmonic mean of the four counts as the mass contributed by **each** channel, zero where any is absent. I compared unadjusted and reference-adjusted signals, subtracting opposite-strand WT or P7 estimates from each observation before computing genotype differences in each assay.

| PC-late TKO minus WT1, points | Center | Flank | Center minus flank |
|---|---:|---:|---:|
| Raw BS minus OxBS without matching | +2.83 | +5.53 | −2.70 |
| Matched to P7 and density | +3.87 | +0.52 | +3.35 |
| Matched plus P7 subtraction | +4.19 | +0.58 | +3.60 |
| Matched plus WT subtraction | +4.49 | +0.96 | +3.54 |
| Density matched plus P7 subtraction | +3.68 | −0.51 | +4.19 |

Rows have common eligibility criteria and differ in weighting or subtraction. Before weighting, the retained numbers in the P7 matched row are 8,712, 6,629, 9,295 and 10,542 core observations respectively in TKO OxBS, TKO BS, WT1 OxBS and WT1 BS. Flank counts are 41,191, 29,694, 47,867 and 53,285. The WT-adjusted center change includes +6.23 points in OxBS and +10.72 points in BS, giving +4.49 in estimated H. The spatial H interval is [1.24, 5.81] across resampled autosomes. Across all PC-early anchors, the analogous estimate is −1.24 [−2.87, 0.16]. [Support and intervals](results/raw_support.tsv.gz) · [Prefix halves, unpaired and other sensitivity analyses](results/raw_contrasts.tsv.gz).

No adjustment guarantees that the same CpGs occur in the same proportions across channels. Neither study's DNA measurement provides a direct flux. Reads used for the WT comparison overlap the WT profile preparation and residual dependence may remain even on opposite strands. The prevalence of fully modified sites and site coverage vary across genomic contexts.

## Extending to the complete accessions

The [full primary analysis](full.md) supersedes the prefix test. The [NCBI runs](results/ncbi_runs.tsv) give the original FASTQ names, source URLs and normalized SRA hashes. Across 1,013,558,894 public paired spots I repeated the internal 64 bp measurement at the same read cycles, now with both WT pairs and an independent R2 check. WT2 has 151 cycles per mate, so using the full read length there could introduce differential filtering. Use [the checkpoint](checkpoint.md) for execution status.
