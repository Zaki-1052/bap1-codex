# Study - Polycomb - Reference Check

<!-- investigations/polycomb/reference_check.md -->
# How sensitive is the result to the alignment reference?

**The laboratory mm10 alignment index contains 1,047,471,934 extra N bases across the 19 autosomes.** That removes specified sequence at 42.53% of the 2,462,745,373 autosomal positions. The impact on an estimate of genotype change depends on the reads that disappear and where those fragments lie.

The difference emerged in a [public mESC comparison](conway_plan.md). A low rate of proper, uniquely mapped read pairs persisted under a second alignment method. [Direct extraction of all 66 contigs from the index](code/reference_mask.py) using Bowtie 2.5.4 confirmed exact agreement with the adjacent FASTA. The full [per-contig sequence digests](results/reference_mask_by_chrom.tsv) show that at every non-N position in the supplied index on the 22 shared chromosomes, the uppercase sequence agrees with the unmasked genome used for base-level analyses. The original index contains additional hard masking. The term **full** here still allows gaps in the assembly. The [concurrent primary study](../masking/results/sequence.tsv) checked all 66 sequences in the independently obtained [UCSC mm10 Bowtie index](../masking/results/index_files.tsv) against a second mm10 export and verified the contig digests. Contig ordering differs between indices. Our C++ readers use the header to match by chromosome name.

[Lab and study inputs](results/reference_mask_inputs.tsv) · [Exact index comparison](logs/reference_mask.log) · [Paired index hashes](results/mask_h3k27_indices.tsv) · [Full-reference sequence checks](../masking/results/unmasked_index.tsv) · [Method chronology](questions.md)

## How much hidden sequence is in the study intervals?

I located every contiguous run of positions at which the two reference FASTAs differ and verified that each difference has N in the original index. Positions below are the fractions within the same regions used for the [K36 timing analysis](timing.md) and [individual genes](genes.md). Fractions do not incorporate sample coverage.

| Interval | Number | Mean fraction | Median fraction | Intervals at least half masked |
|---|---:|---:|---:|---:|
| 4,001 bp at H2AK119ub gains in control H3K27ac peaks | 5,037 | 17.5% | 15.7% | 58 |
| 1–2 kb left | 4,437 | 23.5% | 19.1% | 488 |
| 1–2 kb right | 4,437 | 23.2% | 19.5% | 394 |
| 3–10 kb left | 4,437 | 33.7% | 30.9% | 753 |
| 3–10 kb right | 4,437 | 33.7% | 30.9% | 747 |
| 11–50 kb left | 4,437 | 36.7% | 35.5% | 685 |
| 11–50 kb right | 4,437 | 36.8% | 35.4% | 742 |
| Matched intragenic sites | 701 | 15.7% | 14.4% | 6 |
| Starts of these genes | 701 | 12.2% | 9.7% | 12 |
| Other interior sequence | 701 | 32.7% | 32.8% | 22 |

Only 53 of the 5,037 central intervals had no additional N bases. None was completely hidden. Six 1–2 kb sides and two 3–10 kb sides were entirely hidden. These are eligible under the original shared genome gap and region mask. Within a fragment the relevant sequence is primarily where the mates align. A read pair can span an additional N tract without overlapping it at either sequenced end. Conversely, an alignment elsewhere may cease to be unique when more reference sequence becomes available. Simply dividing signal by the visible fraction ignores both issues.

[All masks and quantiles](results/mask_unit_summary.tsv) · [Individual locations](results/mask_windows.tsv.gz) · [Grouped regions](results/mask_units.tsv.gz) · [Segment inventory](results/mask_segments.tsv) · [Extraction and checks](code/mask_intervals.py) · [Execution](logs/mask_intervals.log)

## A direct check on the same 5,000 pairs

I took the first 5,000 post-trimming pairs from the selected reads of adult H3K27me3 control library 1. Under both references a custom compiled parser and pysam agreed for each spot, the original compact reader agreed on every autosomal fragment, and the two segments of 1,732 and 3,268 spots gave the same results as mapping the complete 5,000. The full index gave 4,499 proper autosomal pairs at minimum MAPQ 30, compared with 2,494 for the supplied index. Agreement on the coordinates of retained pairs was high. All 2,492 pairs passing in both had the same chromosome, outer coordinates and mate-one orientation.

| Contact with an additional N tract, measured on the full alignment | Pairs passing the full reference | Also pass the original | Fail the original |
|---|---:|---:|---:|
| Neither mate nor the gap between mates | 2,363 | 2,362 | 1 |
| Only the gap between mates | 11 | 11 | 0 |
| One mate | 625 | 109 | 516 |
| Both mates | 1,500 | 10 | 1,490 |

This small check captures a technical cause of the mapping difference for these reads. All but one of the 2,007 pairs newly retained under the full index overlap a changed sequence tract in at least one aligned mate. A mate's aligned interval includes any reference positions deleted in the CIGAR. The comparison uses the full interval, without counting how many sequenced letters changed. I verified these categories by direct substring comparison for each retained spot under both references. The outcomes of the same 5,000 reads with the two references are paired. The table cannot estimate an animal-level effect or the amount of change in H3K27me3.

[Mapper proof](results/mask_h3k27_parser.tsv) · [Read states](results/mask_probe_states.tsv) · [Length-specific recovery](results/mask_probe_recovery.tsv) · [Alignment validation](code/mask_verify.py) · [Independent sequence test](code/mask_pilot.py)

## Planned checks over each cohort

The parent requested the paired reference test on the laboratory H3K27me3 cohort. I use the same 16 public libraries as the P12 and adult H3K27me3 studies. Each has its own accession, genotype, sex, age and collection date. This is a second measurement of the same material. To compare two references fairly, I sample two million complete spots per library, trim them once, then retain those same mate pairs for both versions of the genome.

For each verified NCBI normalized SRA run, an independent NumPy default generator with entropy [64863, numeric accession] selects a random circular portion of 125,000 spots in each of 16 equal-width strata of archive order. The selected spots are in the original order, their names are replaced by numerical spot IDs, and both SRA mate numbers and lengths are checked. I require the recorded NCBI file size, MD5 and successful vdb-validate before use. All original mate filenames and source MD5s were reconciled with the same run IDs in the paired [sample table](results/mask_h3k27_libraries.tsv). Archive order can depend on physical sequencing order, which motivates assessing results across strata. Sampling preserves complete mates and does not create biological replication. The identifiers and sequence processing of these normalized archives need not match each laboratory FASTQ byte for byte.

I use fastp 1.0.1 with paired adapter detection, poly-G trimming and a 20 nt length threshold. Bowtie 2.5.4 with dovetailing allowed, Phred+33 and seed 1 reads the same post-trim files under both references. The workflow requires monotonicity of sorted spot IDs, both mate records, matching reference names, valid endpoints and equal post-trim IDs. Fragments are counted once at the left middle base of an even-width fragment. The main comparison uses all proper autosomal fragments at minimum MAPQ 30. A second calculation keeps one pair per distinct combination of chromosome and outer endpoints.

I expect many additional aligned fragments at the wider intervals and a smaller increase in depth at active centers. I cannot predict whether the effect on the **relative signal change** will be comparable to the effect on depth. I will measure the same log₂ ratios of weighted means under each reference at the existing joint and K36 assignments. The key tests concern high versus low H3K36me2, size of the adult-minus-P12 interaction, the two sides of a given summit, and the relative effect inside individual genes. I will compare reference changes **within each original library** before assessing genotype and age differences. This preserves covariance from the shared paired reads. The original eligibility and weights stay fixed. Even a perfect reproduction would leave open bias from using the original hard-masked tracks to choose the sites.

[Source checks](logs/mask_roster.log) · [Read selection](code/mask_samples.py) · [Parser source](code/mask_pairs.cpp) · [Compiled version](logs/mask_compile.log) · [Dual alignment](code/mask_compare.py) · [Direct fragment comparison](code/mask_quantify.py) · [Driver](logs/mask_orchestration.txt)

### What the alignment algorithms permit

The [Bowtie 2 manual](https://bowtie-bio.sourceforge.net/bowtie2/manual.shtml#ambiguous-characters) explains why a short overlap with N can still map when an unambiguous seed is available. In the 5,000-pair test there were 119 such full-index pairs with one or both mates touching the altered intervals and passing quality thresholds in both references. The [Bowtie 1 manual](https://bowtie-bio.sourceforge.net/manual.shtml#alignment) describes its more stringent treatment of reference ambiguities. I used Bowtie 1 in the separate ESC study and Bowtie 2 for the laboratory comparisons. This distinction and the differences in read lengths preclude transferring one recovery rate across assays.

## The chance of a new peak is higher in windows with more visible sequence

Among the 4,752 primary 4,001 bp windows, the 54 newly covered by a mutant H3K27me3 peak had 6.40% newly hidden bases on average. The other 4,698 had 17.55%. The difference is −11.15 percentage points [−12.68, −9.59] across chromosomes. This contrasts with the smaller difference between the high and low H3K36me2 response groups in the main [age comparison](timing.md) (+0.56 points [−0.42, +1.48]). Even among the two jointly matched extremes the difference is −1.08 [−2.92, +0.54].

| Hidden fraction in window | New H3K27me3 peaks | Above H3K27me3 reference threshold | Change greater than 1 in log₂(1 + signal) |
|---|---:|---:|---:|
| ≤ 5% | 36/667 | 59/667 | 132/667 |
| > 5% to 10% | 6/805 | 24/805 | 127/805 |
| > 10% to 20% | 8/1,555 | 31/1,555 | 189/1,555 |
| > 20% to 30% | 3/1,034 | 7/1,034 | 115/1,034 |
| > 30% | 1/691 | 1/691 | 49/691 |

A bias in which regions can be called is plausible. These intervals can also differ in underlying chromatin activity, sequence and genomic position. To check how much this changes the main event comparisons, I used overlap weighting to balance nine features between groups. They were the hidden fraction at three widths, the square of the broad fraction, the relative lengths of the longest clear stretch and the clear stretch over the summit, number of unmasked segments, and two estimates of paired sequence availability. The last two ask what fraction of 4,001 possible midpoints would have **no** newly hidden bases over two 101 bp end reads of a 180 or 350 bp fragment. These are strict reference diagnostics. The [direct pair check](#a-direct-check-on-the-same-5000-pairs) shows that some reads crossing N positions can still map.

[All features](results/visibility_summit.tsv.gz) · [Estimates at prior comparisons](results/mask_weighted_hidden.tsv) · [Strata](results/visibility_tiers.tsv) · [Sequence calculation](code/visibility.py) · [Weights and restrictions](code/visibility_events.py)

### Joint score

Here the groups are the 694 sites high in P12 H3K27me3 response and low in adult H3K36me2 response, and the other 4,058 sites. The observed counts are 41/694 and 13/4,058. Percentages after weighting are estimates at a common distribution of the matching variables and need not agree with the observed counts. Intervals here use a delete-one-autosome jackknife, refitting the weights after each omission, including for the unadjusted rate comparison.

| Balance | High joint score | Others | Relative frequency [chromosome interval] |
|---|---:|---:|---:|
| None | 5.91% | 0.32% | 18.44 [8.49, 40.08] |
| Reference visibility | 5.76% | 0.41% | 13.95 [6.41, 30.37] |
| Chromatin and sequence | 4.57% | 1.29% | 3.55 [1.27, 9.90] |
| Chromatin, sequence and visibility | 4.39% | 1.32% | 3.32 [1.26, 8.76] |

The ratio of relative frequencies with versus without visibility matching is 0.76 [0.68, 0.84] initially, and 0.94 [0.83, 1.05] on adding visibility to chromatin and sequence. The latter comparison has effective sample sizes of 647 and 1,819 after matching. The context match balances the H2AK119ub fold and starting level, local H2AK119ub and H3K27ac responses, starting H3K27ac, ATAC, P12 H3K27me3, adult H3K36me2, the provisional H3K27me1 measurement, H2A.Z and PC1, GC, CpG count and distance to an annotated transcription start. These include other post-perturbation measurements. They define a conditional comparison without establishing independent mechanisms.

Within sites in the upper P12 third, the result for additionally having low H3K36me2 change is 41/694 versus 6/890. The ratio after visibility adjustment is 7.16 [1.69, 30.36], and after additional context adjustment 4.46 [0.79, 25.39]. Within sites in the low adult H3K36me2 third, the corresponding additional P12 comparison is 41/694 versus 5/865. The ratios are 8.80 [2.40, 32.28] and 2.62 [0.72, 9.52]. These small event counts limit the evidence for separate effects on detection.

### RING1B at the newly covered sites

There are [19/54 versus 75/4,698 RING1B differential gains](ring.md). Balancing reference visibility shifts the relative frequency from 22.04 [14.59, 33.30] to 24.48 [14.02, 42.76]. The ratio of the two estimates is 1.11 [0.78, 1.58]. Adding the same chromatin and sequence context gives 6.58 [2.53, 17.09]. Further balancing an early-batch RING1B control and starting H3K27me3 gives 9.68 [2.18, 43.12], with effective sample sizes of 36 and 93. Including the adult H3K36me2 and P12 H3K27me3 changes also leaves little support and produces a relative frequency of 5.81 with an interval from 0.07 to 489. The most extensive adjustment is inconclusive.

In other words, measured reference visibility alone seems insufficient to account for the higher rate of RING1B responses among these new peaks. The size of the signal contrast depends on how other features are balanced. The original unweighted difference in the log₂ ratio of mean counts is +1.15 [0.43, 1.87] across three primary pairs. With the same chromatin, sequence, control RING1B, starting H3K27me3 and visibility match it is +0.65 [0.52, 0.78]. A different match excluding starting H3K27me3 gave a smaller estimate in the [initial analysis](ring.md). All choices and estimates are retained. The intervals between libraries condition on these particular sites.

[All conditional frequencies](results/visibility_events.tsv) · [Simple subsets](results/visibility_restrictions.tsv) · [Primary RING1B signal](results/visibility_ring_signal.tsv) · [Chromosome refits](results/visibility_omissions.tsv.gz) · [Site weights](results/visibility_weights.tsv.gz) · [Execution and comparison with prior numbers](logs/visibility_events.log)

## Does this resolve the H3K36me3 measurement issue?

The [two hundred quiet sites](specificity.md) have 19.54% newly masked sequence and the 124 expressed gene windows have 25.00%. I balanced on the same nine visibility features together with GC, CpG count and their squared terms. The fraction is then 18.95% in each group. The effective sample sizes are 143 and 86. In that comparison the mean quiet-to-expressed signal ratio is 1.247 [0.984, 1.576] across chromosomes for the six adult control H3K36me3 CUT&RUN tracks and 0.376 [0.345, 0.408] for the independent P21 granule H3K36me3 ChIP. There remains a pronounced difference between these assay profiles at the same positions. Whether the weighted ratio in adult CUT&RUN is generally above 1 across genomic locations is less clear. The 173 quiet sites with no adult RNA reads give 1.258 and 0.377 under the same specification. Reference availability does not resolve the biological or antibody interpretation of these signals.

[Assay ratios](results/visibility_quiet_ratios.tsv) · [Support](results/visibility_quiet_support.tsv) · [Weights](results/visibility_quiet_weights.tsv.gz) · [Code](code/visibility_quiet.py)

### First paired library after all two million spots

For adult H3K27me3 control 1, 1,967,003 selected pairs passed trimming. Of these, 955,708 passed the historical reference and MAPQ filter and 1,750,852 passed the same filter on the full sequence. Of the 955,067 passing under both references, 954,953 had identical outer coordinates, chromosome and orientation. Of 795,785 new high-quality pairs, 795,766 touch sequence present only on the full reference in at least one aligned read interval. Only one of the 8,648 high-quality pairs spanning such sequence in the inter-mate gap alone was lost under the historical alignment. The broad consistency of fragment coordinates sharpens the question of where **additional** fragments occur. These are a single adult control and no genotype comparison has been made from these data alone.

[Counts](results/mask_pilot_metrics.tsv) · [Quality transitions](results/mask_pilot_states.tsv) · [By length and mask exposure](results/mask_pilot_recovery.tsv) · [Assignment checks](logs/mask_counts_pilot.log)

### The eight adult H3K27me3 measurements

All eight sample-specific subsets were aligned to both reference sequences. Together, 15,739,788 of 16 million selected pairs passed trimming. The number of proper autosomal pairs with minimum mate MAPQ ≥30 rose from 7,677,177 (48.8%) to 13,816,251 (87.8%). The full reference added 6,144,115 qualifying pairs, 6,143,988 of which touched newly visible sequence in the reference span of at least one mate. Among 7,672,136 high-quality pairs on both references, 7,671,347 had identical chromosome, outer coordinates and orientation. Another 5,041 qualified only on the masked index. This is primarily a change in **coverage**, with relatively few substitutions of genomic position.

Despite this large shift in the retained reads, the main directions at the original genomic positions are similar. Each number below is the change from control to mutant in log₂ of a ratio of weighted mean H3K27me3 densities. The numerator is the higher H3K36me2 change group or side except where indicated. The fourth column uses differences between the two mappings in each library, preserving the covariance of their estimates.

| Fixed comparison | Masked | Full | Full minus masked [library interval] |
|---|---:|---:|---:|
| Primary 4,752 active H2AK119ub gain summits | −1.069 | −0.995 | +0.075 [−0.022, +0.171] |
| High P12 H3K27me3 and low adult H3K36me2 versus opposite | +1.527 | +1.380 | −0.147 [−0.311, +0.017] |
| Newly covered by H3K27me3 versus remaining 4,698 | +0.948 | +0.903 | −0.045 [−0.117, +0.027] |
| Sides at 1–2 kb | −0.297 | −0.271 | +0.026 [−0.027, +0.080] |
| Sides at 3–10 kb | −0.307 | −0.294 | +0.013 [−0.107, +0.132] |
| Sides at 11–50 kb | −0.541 | −0.502 | +0.039 [−0.019, +0.097] |
| Two internal 25 kb positions per long gene | −0.383 | −0.373 | +0.010 [−0.002, +0.022] |
| Same 25 kb design, chosen by H3K27me1 | −0.088 | −0.088 | +0.000 [−0.021, +0.022] |
| Highest versus lowest H3K27me1 change quarter among expressed long genes | −1.149 | −1.148 | +0.000 [−0.073, +0.073] |

The primary H3K36me2 contrast weakens by +0.075, with a separate chromosome interval of [+0.019, +0.127]. The joint predictor comparison falls by 0.147, with chromosome interval [−0.240, −0.035] for the signed difference. In both cases the interval over the four age- and collection-matched library strata also permits a zero difference. In the long-gene comparisons I used the collection-adjusted genotype model with two controls and two mutants in the P61 collection, one of each at P68 and P50. All comparisons use the same genomic weights in both alignments. These are the same fragments and animals as in the corresponding sequencing studies. This test evaluates a reference choice and subset of the reads at fixed positions. It does not reselect H2AK119ub or H3K36me2 changes or establish the sensitivity of new peak discovery.

[Per-library transitions](results/mask_adult_metrics.tsv) · [Reference overlap by mate and fragment length](results/mask_adult_recovery.tsv) · [Paired spot assignments](results/mask_adult_states.tsv) · [Subset reads and digests](results/mask_adult_proofs.tsv) · [Chromosome and sample effects](results/mask_adult_effects.tsv) · [Per-arm counts](results/mask_adult_samples.tsv.gz) · [Gene comparisons](results/within_mask_adult_effects.tsv) · [Gene counts](results/within_mask_adult_counts.tsv.gz) · [Verification at the original 5,037 centers](results/within_mask_adult_checks.tsv) · [Methods](code/within_mask.py)


## Completed subset of the early comparison

[The paired-reference and equal-depth comparison](scale_check.md#what-is-changed-by-an-alternate-alignment-reference) uses both P12 controls and mutants from the first collection, all female. The first control from the second P12 collection also passed the alignment checks, but had no processed mutant in that collection. This is the smaller technical comparison supported by the early stop. The [13 actual profiles](results/mask_subset_sources.tsv) and [balanced sample measurements](results/mask_subset_samples.tsv.gz) preserve that distinction.

