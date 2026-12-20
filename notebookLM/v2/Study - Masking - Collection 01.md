# Study - Masking - Overview

<!-- investigations/masking/README.md -->
# The two mm10 references differ in which bases are visible

**The laboratory Bowtie2 index has an additional 1,047,471,934 autosomal Ns relative to the BSgenome mm10 sequence.** This affects 42.53% of autosomal positions. Of the 20,383,623 reference CpGs used to define the DNA grid, 12,562,357 have sequence at both bases in the laboratory reference. The bases are identical wherever both references specify sequence. This is a difference in the masking of the genome within the same assembly.

This affects what reads an assay can recover and where its peaks can be called. It does not follow that the observed differences between mutants and controls are artifacts. The same sequence was available to both genotypes under a given alignment procedure. The implications for specific biological contrasts require checking the measurements at the same sites.

## Evidence about the references

The Polycomb investigation first raised this issue during a control experiment. Its [direct reconstruction](../polycomb/reference_check.md) of the Bowtie2 index identified the exact [collocated laboratory FASTA sequence](../polycomb/results/reference_mask_by_chrom.tsv). I compared each of those contigs to the corresponding sequence from BSgenome.Mmusculus.UCSC.mm10 1.4.3. All 66 names and lengths agree. [Per-contig hashes and counts](results/sequence.tsv) · [Input identities](results/reference_checks.tsv).

* [BAM headers](results/alignment_sources.tsv) from **108 verified paths** name the same index prefix in their Bowtie2 commands. These comprise 12 ATAC, 8 P12 H3K27ac, 8 P12 H3K27me3, 8 early H2AK119ub, 8 RING1B, 34 H2A.Z-family and 30 GST libraries. The 30 include different stages and supporting files beyond the main differential analysis. I found none of the original trimmed read pairs at their header paths. All eight sorted RING1B BAMs have zero unmapped records in their index. The other 54 unique paths inspected from adult DPA sheets were missing at the specified locations. This does not establish absence from lab storage or prove that every lab alignment used this reference. Reprocessing the available public data tests a controlled reference change.
* The [Bowtie2 distribution](https://bowtie-bio.sourceforge.net/bowtie2/index.shtml) has a UCSC mm10 index. Its [manifest](results/bowtie_manifest.json) leaves the original build command and version unknown. I checked all ZIP CRCs and [digests](results/index_files.tsv), verified [dictionary hashes](results/dictionary.tsv) and recovered [all 66 actual sequences](results/unmasked_index.tsv) with bowtie2-inspect. They match the BSgenome export. Contig order differs across the FASTA, dictionary and index. All joins use names. The first sequential dictionary-order assertion failed and was replaced with a name and length match and a check on each sequence. I stored the new index in private working storage.
* Reference masking differs from mappability. More sequence can make an alignment ambiguous as well as restore alignments. A masked dyad can lie in the insert between two unmasked read ends. A coverage track can smooth or extend signal over a masked base. No site's measured signal was set to zero based on its mask in this analysis.

## Recalculate DNA on positions visible to chromatin assays

The exact common DNA grid contains 18,698,728 dyads. Among them 11,996,824 have readable bases at both positions in the index, while 9,446,470 have no Ns in either base or within 75 bp on either side. The latter test requires 152 contiguous bases. I retained each primary summit as long as it had at least one eligible dyad in each of its center and flank windows. I also compared all sites in the exact same retained summits to separate changes in membership from changes in CpG distribution.

| Measurement and group | All DNA sites | Both CpG bases readable | Also readable ±75 bp |
|---|---:|---:|---:|
| Core minus flank 5hmCG, ATAC loss | +7.49 (3,782) | +7.35 (3,759) | +7.21 (3,642) |
| Core minus flank 5hmCG, ATAC gain | −2.00 (8,266) | −2.03 (8,225) | −2.04 (8,044) |
| Core total modification, H2AK119ub gain | +3.09 (15,567) | +3.08 (15,512) | +3.07 (15,296) |
| Core total modification, RING1B gain | −4.52 (756) | −4.50 (755) | −4.46 (752) |
| H2AK119ub gain inside RING1B gain | −2.14 (484) | −2.16 (484) | −2.25 (478) |

Parentheses give summit counts. Effects are adult mutant minus control, percentage points. In the ATAC loss group, 95.2% of the center bases and 70.3% of the 501–2,000 bp flank bases have specified sequence. Only 37 out of 3,782 complete 4,001 bp windows have no Ns. This helps explain why excluding entire windows severely reduces support and selects different loci. The above contrasts retain their main direction and magnitude under base-level restrictions.

[Coverage](results/coverage.tsv) · [Counts by chromosome](results/dna_mask.tsv) · [Library observations, matched selection and intervals](results/cg_effects.tsv.gz) · [Method of inference](../ring_dna/methods.md). I also checked the identity that summing the two disjoint sets of bases recovers the original sums in every region and sample.

## Remapping

The [paired raw comparison](paired.md) holds the same biological libraries, QC, trimming approach, mapping options and fragment definition and changes the reference to the full sequence. H3K27ac, normal H3K4me3 and [the H2AK119ub comparison](ubiquitin.md) are complete. Changing the H2AK119ub mapping reference yielded 185.05 million unique high-quality autosomal fragments instead of 101.11 million from the same three pairs of libraries. The difference in DNA changes remained close to 15 percentage points after equalizing gains on both mappings. [Figure](figures/matched_reads.pdf). The full-reference files remain separate from all laboratory-reference results. In the [first H3K27me3 subset check](../polycomb/reference_check.md), almost all the additional mapped fragments touched newly visible sequence. The read retention difference alone cannot set the size or direction of a change in a genotype contrast.

## How to repeat this analysis

Source the [private environment](../../code/activate.sh) and start from the [core preparation](../../code/core/README.md), [raw fragments](../fragments/README.md), [atlas](../lineage/README.md) and the [common control DNA and Gu mapping](../ring_dna/methods.md) through joint.py. The original BAM sources are in the [early and adult chromatin](../fragments/README.md), [variant](../variant/README.md) and [Polycomb](../polycomb/ring.md) analyses. The BED interval classifications are already fixed. Use a fresh workspace for re-export. The code intentionally prevents overwriting a preexisting reference.

~~~bash
source research/code/activate.sh
d="$RESEARCH/investigations/masking"
mkdir -p "$WORK/reference_data/mm10_full" "$WORK/scratch/masking" "$WORK/retained/masking" "$d/results"
"$MARINER/bin/Rscript" --vanilla "$d/export.R"
"$PY" "$d/index.py"
"$PY" "$d/audit_reference.py" fasta
"$PY" "$d/dictionary.py"
"$PY" "$d/audit_reference.py" inspect
"$PY" "$d/headers.py"
"$PY" "$d/panels.py"
"$PY" "$d/compare.py"
~~~

[Original references checked](../../logs/mouse_bowtie_indices.log) · [Export](../../logs/mask_full_reference.log) · [Download](../../logs/mask_index_official.log) · [Sequence](../../logs/mask_fasta_audit.log) · [First dictionary](../../logs/mask_dictionary.log) · [By name](../../logs/mask_dictionary_names.log) · [New index reconstruction](../../logs/mask_index_recover_part1.log) · [BAM commands](../../logs/mask_bam_sources.log) · [CpGs](../../logs/mask_sites_part1.log) · [Effects](../../logs/mask_compare.log).

[Remapping driver](remap.py) uses the original [public library pipeline](../fragments/align.py) with distinct output, scratch and index paths. It requires the same hashes and input sizes as the original. Every new input read count and fastp summary is compared to the earlier run. I also record whether all compressed, trimmed FASTQ hashes agree. The planned ten-library H3K27ac repetition was reduced to the balanced [two-pair check](paired.md) following Zara's updated scope. The initial drivers assigned four and five threads to different stages. [First pair](../../logs/mask_ac_first_status.tsv) · [Remaining eight](../../logs/mask_ac_others_status.tsv). Never start two jobs on the same run in the same working directory.


---

# Study - Masking - Paired

<!-- investigations/masking/paired.md -->
# What changes on remapping the same chromatin fragments?

**Large changes in usable sequence do not automatically change the principal contrasts.** At the same external early and late sites, H3K27ac changes by −0.446 on the lab index and −0.470 on full mm10 in the matched two-pair comparison. In different, normal mice, H3K4me3 changes with age at selected RING1B positions under either mapping. In low-depth windows, the choice of statistic can change even the direction of an estimate.

[What differs between the two references](README.md) · [Choice of studies before paired results](plan.md) · [Original preparation](../fragments/README.md).

## H2AK119ub in Bap1 mice

[All 12 numbered libraries and remapping six on identical fragments](ubiquitin.md) · [Figure](figures/matched_reads.pdf). The calibrated raw-change comparison gives −7.46 and +7.36 points in total modified CG at similar H2AK119ub increases. The higher H3K4me3 and RING1B and lower H3K27ac groups were selected in other experiments. Both additional reference mappings and disjoint H2AK119ub library comparisons support this distinction between the groups. Disjoint selections do not equalize all remaining signal in the held-out libraries.

## H3K27ac in Bap1 mice

I kept the same reads in four existing libraries, controls and mutants 1 and 2, spanning two collections. Both are male pairs at P68 and P63. The laboratory-reference data for [all five adult pairs](../fragments/README.md) give a change of −0.518 [−0.690,−0.345] in the relative signal at 5,524 late and 4,986 early H3K27ac sites defined from [Frank et al.](../development/README.md). Here is the same ratio on the paired subset, using the log₂ of the mean retained fragments per late site divided by the mean per early site in the same library. The common scale cancels. This is a technical comparison, with only two biological pairs.

| Laboratory reference | Control | Mutant | Change | Full mm10 control | Full mm10 mutant | Change |
|---|---:|---:|---:|---:|---:|---:|
| Pair 1 | 3.002 | 2.671 | −0.331 | 3.123 | 2.770 | −0.353 |
| Pair 2 | 2.960 | 2.399 | −0.561 | 3.073 | 2.486 | −0.587 |
| Mean change | | | −0.446 | | | −0.470 |

There are 7.63–11.09 million distinct high-quality autosomal fragments per library on the lab index and 12.05–18.41 million on full mm10. These use fixed 1,001 bp summit windows. I independently recovered 96/96 summary values from the archived acetylation analysis (two marker sets, four libraries, two distances and six read definitions). [Coverage](results/paired_counts_ac_2.tsv) · [Library values](results/landmarks_ac_2_libraries.tsv.gz) · [All treatment contrasts](results/landmarks_ac_2_effects.tsv).

In the [large comparison of DNA windows](../regulatory_dna/README.md), the two selected chromatin groups have H3K27ac changes of +0.355 and −0.934 by these two pairs under the first mapping, +0.335 and −0.860 after remapping. Their difference decreases from +1.288 to +1.195. These are weighted equally by window within each normal DNA selection. With the [positive H2AK119ub screen and weights](../regulatory_dna/geography.md) the corresponding separations are 1.229 and 1.127. **The groups were selected in part by this measurement.** In particular, the second requires a decrease in the full acetylation series. The informative result is the comparison across mapping procedures. [Counts](results/paired_ac_2_counts.tsv.gz) · [By sample](results/paired_ac_2_samples.tsv.gz) · [Sensitivities and chromosome intervals](results/paired_ac_2_effects.tsv.gz).

## H3K4me3 in normal mice

I reprocessed all four [Parmar et al.](https://doi.org/10.1371/journal.pgen.1011843) H3K4me3 libraries, two P12 and two P94 males. Age and collection differ together. Each library supplied exactly the same trimmed reads for both mappings. This is a comparison of normal ages. The genotype study's adult H3K4me3 measurements come from a different experiment.

At the distal RING1B gain summits that are in low-modification regions only in young **controls**, the ratio of central to flanking H3K4me3 signal is greater at P94. In the first assignment, the 100 summits have 227 and 279 central high-quality fragments across the two lab-index P12 libraries, versus 1,030 and 743 at P94. Flank counts are 286 and 321 versus 546 and 417. The log₂ density ratio increases by 1.185, averaging all four assignments. The increase is 1.363 after remapping the reads. Compare the equally selected, distal RING1B sites below the gain or loss cutoff (317 in the first assignment). The **difference between the age changes** is +0.719 under the first mapping and +0.686 after remapping. The same signal comparison remains positive when I retain duplicates or restrict to each fragment length band. The FDR category comes from the separate Bap1 RING1B data. The sites were not selected for an H3K4me3 difference in these normal mice.

| Library | Log₂ center / flank, RING1B gains | Difference vs below cutoff | Full mm10 center / flank | Full mm10 difference |
|---|---:|---:|---:|---:|
| P12 1 | 1.250 | +0.067 | 0.868 | +0.091 |
| P12 2 | 1.340 | +0.028 | 0.941 | +0.044 |
| P94 1 | 2.548 | +0.779 | 2.319 | +0.748 |
| P94 2 | 2.412 | +0.754 | 2.216 | +0.759 |

This adds to the observation of [higher H3K4me3 and ATAC in adult mutants](../valleys/chromatin.md). In the independent normal atlas, accessibility at many of these positions is greater in earlier granule states. It would be unsafe to infer a corresponding high **early H3K4me3** state from those observations. In the measured age series the aggregate H3K4me3 signal actually goes up relative to its flanks. Only two libraries represent each reference age. At P12 the lab index retains about 2.0–3.0 million distinct high-quality fragments per sample, compared with 4.1–5.4 million in the later samples. Library composition, signal-to-background ratio and cell mixture could all change. These are cross-sectional measurements. They cannot determine whether a mutant granule neuron retained an earlier chromatin state.

[Source metadata](../acquisition/results/normal/H3K4me3_metadata.tsv) · [Mapping QC](../acquisition/results/normal/H3K4me3_samples.tsv) · [Denominators](results/paired_counts_normal.tsv) · [Summit counts](results/landmarks_normal_counts.tsv.gz) · [Library ratios](results/landmarks_normal_libraries.tsv.gz) · [Contrasts](results/landmarks_normal_effects.tsv).

### A caution from the full window set

In the first assignment only 1,935/3,138 KR and 3,154/7,037 Ac windows have at least six distinct high-quality fragments across the four normal H3K4me3 libraries on the laboratory index. KR refers to higher H3K4me3 and RING1B in the adult Bap1 study, Ac to lower H3K27ac, excluding their overlap. These are labels from a separate experiment. For the change with normal age, the average of per-window log₂ ratios is −0.347 and −0.462 in KR and Ac. The log₂ ratio of the across-window means is +0.006 and +0.130. On full mm10 the estimates are −0.148 and −0.325, versus +0.229 and +0.314 respectively. In each case I average the four assignments and include 0.25 on the CPM scale. A sparse distribution with a high tail can change one measure more than the other. The difference in mean log ratios between KR and Ac falls to +0.045 [−0.171,+0.262] and +0.013 [−0.182,+0.209] respectively when using the positive H2AK119ub weights. These chromosome intervals condition on the libraries. A general age-dependent difference between the groups remains unclear. [Coverage](results/paired_normal_counts.tsv.gz) · [All effects](results/paired_normal_effects.tsv.gz) · [By library](results/paired_normal_samples.tsv.gz).

## Technical procedure

* The [normal reader](../acquisition/normal_h3k4.py) links metadata and the deposited experiment labels rather than trusting spreadsheet formula-like titles. It checks SRA archives, trimmed mates, references and all sample counts. The [public chromatin reader](../fragments/align.py) and [paired remap](remap.py) use the same mapper, seed and fragment parser. The active matched set was fixed in the [closing plan](plan.md) after reducing the earlier planned expansion. I retained the extra full-reference third mutant H3K27ac result and the interrupted acquisition logs but did not include an unmatched comparison.
* [contrasts.py](contrasts.py) hashes each new fragment file, reconstructs 250 bp bins by midpoint, checks library totals and selected individual intervals directly and requires equality with published raw sample sizes. The [comparison](comparison.py) uses 500 and 1,000 bp DNA-centered windows and flanks of total length 3,000 bp. The 1,000 bp central signal uses fragment CPM. Scale 500 bp and flank windows to counts per kb before applying the pseudocount. The main filter requires both mates with MAPQ ≥30 and collapses repeated outer coordinates. Field log_ratio averages log₂ differences between group mean CPM plus 0.25 per position. Field mean_log averages the transformed values across libraries before subtraction. Field aggregate applies the log₂ ratio only after taking weighted regional means. Positive and negative count criteria require >0.5 or <−0.5 and ≥3 pooled counts per included library pair. The raw count fields ignore weights. A positive weight defines a contributing window. Weighted genomic intervals delete autosomes and renormalize the fixed weights.
* The [independent landmark reader](landmarks.py) uses the original ±500 bp centers (1,001 bp) and 501–2,000 bp flanks. It drops duplicates independently in pandas, rechecks all library totals, counts sorted midpoints and verifies selected intervals by direct coordinate predicates. For each library it divides the center count density by that in the flanks and takes the log₂ without a pseudocount. The RING1B sets use [the frozen summit assignments](../acquisition/results/ring_early_only.parquet) and average the four resulting log₂ values. This gives a library estimate of a ratio of pooled densities. It does not estimate the fraction of individual sites at which that ratio rises.

From the [original data](../fragments/README.md), [full reference](README.md) and [regional analysis](../regulatory_dna/methods.md), including the [summit data](../acquisition/activation.md), [local H2AK119ub weights](../regulatory_dna/geography.md) and [source checks](../polycomb/normal.md), run these after the indicated fragment processing. See the per-library logs for the interrupted attempts. The compact original H3K27ac validation uses a coverage cache initialized by `contrasts.py start`. This is an optional precomputation. The main commands read the same inputs directly when no such cache exists.

~~~bash
source research/code/activate.sh
m="$RESEARCH/investigations/masking"
"$PY" -u "$RESEARCH/investigations/acquisition/normal_h3k4.py" H3K4me3 --threads 3
"$PY" -u "$m/remap.py" H3K27ac_late --threads 4 --accessions SRR37101556 SRR37101562 SRR37101555 SRR37101561
for tag in ac_2 normal
do
    "$PY" -u "$m/contrasts.py" "$tag"
    "$PY" -u "$m/comparison.py" "$tag"
    "$PY" -u "$m/landmarks.py" "$tag"
done
~~~

[Normal reads](../../logs/acq_normal_small_status.tsv) · [Final library](../../logs/acq_normal_small_part4.log) · [Normal counts](../../logs/verify_raw_normal_contrasts_part1.log) · [Age comparisons](../../logs/verify_raw_normal_comparison_part1.log) · [Normal landmarks](../../logs/verify_raw_normal_landmarks_part1.log) · [H3K27ac results](../../logs/paired_ac_compare_part1.log) · [Landmark remeasurement](../../logs/landmarks_ac_signals.log). [An initial invocation](../../logs/landmarks_ac_pair.log) stopped on an unavailable column in the anchor roster. I loaded the original control acetylation definition from the coordinate-checked property table and verified the exact 100 and 384 groups.


---

# Study - Masking - Ubiquitin

<!-- investigations/masking/ubiquitin.md -->
# The opposing DNA changes survive matching on raw H2AK119ub counts

**Both groups gained about 0.75 log₂ units of relative H2AK119ub. In one, total modified CG was lower by 7.46 points. In the other, it was higher by 7.36.** I selected on read counts, without requiring a differential peak or using the H2AK119ub plotting tracks. The separation remained close to 15 points after changing the reference genome mask. The size of the H2AK119ub gain alone is a poor guide to the direction of the DNA response at these sites.

![Adult H2AK119ub and DNA changes on matched windows](figures/matched_reads.png)

[Vector PDF](figures/matched_reads.pdf) · [Library data](results/checked_libraries.tsv.gz) · [Cumulative distributions](results/checked_curves.tsv.gz) · [DNA pool differences](results/plotted_dna.tsv) · [Sensitivity estimates](results/plotted_sensitivity.tsv) · [Plot code](figure.py)

Use the [main study](../regulatory_dna/README.md) for the broader comparison without a positive H2AK119ub criterion. The [original quantitative adjustment](../regulatory_dna/geography.md) used an overlap with a differential H2AK119ub peak and a central increase by relative BigWig signal. This new calculation was planned [after seeing those results](plan.md). It retests the measurement and comparison. The mice are the same.

## What the raw reads add

I realigned 529,257,626 public paired-end spots from the 12 late H2AK119ub libraries. The analysis retained 519,807,883 trimmed pairs and 207,592,597 unique high-quality autosomal fragments on the laboratory index. I counted midpoints in 1 kb centered on each 500 bp DNA window and divided by each library's corresponding total in millions. Define the H2AK119ub change as log₂ of the mean mutant CPM plus 0.25 minus log₂ of the mean control CPM plus 0.25. The primary filter requires both mates with MAPQ ≥30 and collapses fragments with the same outer coordinates. The label “unique” refers to these counts.

* I checked the source samples by subtracting the mean within each genotype at each of the 131,550 windows and correlating the remaining profiles between fragment and plotting tracks. Each public sample's closest match was its corresponding numbered signal. Correlations were .828–.938 with duplicate removal and .897–.959 without. The largest other correlation was .205. This is sample identification using shared material. [All 144 possible matches across the two filters](results/read_identity.tsv) · [Reproduction](landmarks.py).
* Before using raw results to reweight, I froze the previous weights on the positive H2AK119ub overlap set. **Every retained region has a positive H2AK119ub point estimate** on the six-pair raw count comparison. The weighted mean changes are +0.649 in both groups. The medians averaged over assignments are +0.609 and +0.601. The difference in mean log change is −0.001 [−0.034,+0.033] by chromosome omission. The contrast varies from +0.078 for short fragments to −0.046 in the 100–179 bp class. Without a new count adjustment this is already close agreement on the specified scale. The plotting tracks and raw counts derive from the same chromatin experiments.
* Selected full H2AK119ub sites behave as expected in the reprocessed material. For the 15,567 gain and 4,864 loss summits used in the separate RING1B study, the geometric-mean shift of central signal is +0.660 and −0.528 log₂. For the 484 overlapping a RING1B gain, shifts are +1.123 at the 100 with control acetylation peaks versus +0.689 at the other 384. The apparent difference in local H2AK119ub there was one reason to require explicit quantitative comparison in the new study. These marker sites were selected by differential status. [Source counts](results/landmarks_ub_6_counts.tsv.gz) · [Effects](results/landmarks_ub_6_effects.tsv).

[First mapping, six pairs](results/paired_counts_ub_6.tsv) · [Original treatment of public reads](../fragments/README.md) · [Complete summary by filter](results/paired_ub_6_effects.tsv.gz) · [Per library](results/paired_ub_6_samples.tsv.gz) · [Coverage and direction](results/paired_ub_6_counts.tsv.gz).

## Compare regions with matched increases

Retain the two disjoint marker groups defined elsewhere. Both gain at least 20 points of modified CG in a separate set of controls. KR has higher H3K4me3 and RING1B in the adult mutant. Ac has lower H3K27ac. Regions meeting both marker criteria are set aside. The H2AK119ub read screen requires a local change above +0.5 and ≥3 pooled fragments per included pair on average. That means ≥18 for the six pairs. In the paired-reference comparison I required the increase and the depth cutoff (≥9) on each mapping of the three pairs.

Match control DNA levels at both ages, sequence and annotation as in the [main calibrated comparison](../regulatory_dna/methods.md). Additionally match on the raw control signal, log change, their squares and their product for each required mapping. I re-estimated the weights for each test. All reported intervals below omit autosomes with the selected observations and weights fixed. These are genomic intervals and have no correction for the exploratory search.

| H2AK119ub selection and matching | KR total effect | Ac total effect | Difference [95% genomic interval], points |
|---|---:|---:|---:|
| Original relative signal and peak | −8.62 | +6.28 | −14.90 [−16.21,−13.58] |
| Original plus raw matching, all six pairs | −8.63 | +6.27 | −14.90 [−16.20,−13.61] |
| Original plus raw increase and matching, six pairs | −8.21 | +7.34 | −15.55 [−17.09,−14.01] |
| Raw increase and matching alone, six pairs | **−7.46** | **+7.36** | **−14.82 [−16.06,−13.58]** |
| Raw increase and matching alone, three pairs on both references | −7.26 | +7.70 | −14.96 [−16.34,−13.58] |
| Select and match on P50 and P55 | −7.25 | +7.29 | −14.54 [−15.84,−13.23] |
| Select and match on P60 and P68 | −7.59 | +7.73 | −15.32 [−16.40,−14.25] |

Here “alone” concerns only the H2AK119ub selection. DNA and the two marker definitions still enter. All positive H2AK119ub screens condition on the mutant measurement. This comparison does not estimate a dose response.

The six-pair raw selection gives 568–592 KR and 1,540–1,665 Ac windows across the eight assignments. The minimum effective counts are 322 and 486. The 5mCG changes are **−5.21 and +8.78 points**, and 5hmCG changes are −2.22 and −1.42. The total includes a small untyped fraction. The control total differs by +0.24 at P12 and −0.42 in adults. Held adult control 5hmCG still differs by −0.84. All four adult mutant-control differences are negative in KR (−7.74 to −6.91) and positive in Ac (+6.12 to +8.31). In the first female comparison 356/579 KR windows have a decrease greater than five points, 57/579 have such an increase and 166 are between. At Ac windows the corresponding counts are 111/1,559, 966/1,559 and 482. These are unweighted observed single-comparison differences on retained windows, with measurement noise in both pools.

The P50/P55 and P60/P68 screens each use three controls and three mutants and do not reuse H2AK119ub collections between selection and evaluation. Selecting with the first set gives a held-out mean H2AK119ub increase of +0.633 in KR and +0.655 in Ac, a difference of −0.022 [−0.070,+0.026]. Reversing the roles, the held-out increases are +0.594 and +0.724, a difference of **−0.130 [−0.172,−0.088]**. The held-out measurements confirm a rise on average. They also show that equalized values in one collection can conceal a difference in the other. Age, sex and collection vary together across these subsets. The DNA outcomes are reused. This is a reliability check and cannot demonstrate exact equality of latent chromatin changes.

[Six-pair assignments and counts](results/rematch_ub_6_assignments.tsv.gz) · [Support](results/rematch_ub_6_support.tsv.gz) · [Estimates](results/rematch_ub_6_estimates.tsv.gz) · [Individual weighted windows](results/rematch_ub_6_windows.parquet) · [Three-pair assignments](results/rematch_ub_3_assignments.tsv.gz) · [Support](results/rematch_ub_3_support.tsv.gz) · [Estimates](results/rematch_ub_3_estimates.tsv.gz) · [Individual windows](results/rematch_ub_3_windows.parquet).

### Could similar means conceal dissimilar distributions?

In the original raw comparison mean H2AK119ub changes were +0.754 in both arms. The weighted medians were +0.706 and +0.705, averaged over assignments. I additionally gave the groups equal mass within joint bins of raw control signal and raw change. With 0.25 and 0.10 log₂ bins the matched total difference is −14.91 [−16.00,−13.82]. With finer 0.10 and 0.05 bins, the minimum retained weight falls to 49% and the contrast is −15.05 [−16.17,−13.94]. Balance on control chemistry can worsen. On the three-pair study the same three bin widths applied to the full-index signal give differences between −14.71 and −15.15. This comparison uses the smaller original weight of each bin for each group, preserving relative weights inside it. It does not assert equal exposure at each pair of sites.

[All settings and held values](results/checked_support.tsv.gz) · [Estimates](results/checked_estimates.tsv.gz) · [Recount](raw_check.py) · [Verification](../../logs/audit_raw_exposure.log).

## Changing the mapping reference

Pairs 1, 2 and 6 contributed **the same 241,415,129 trimmed read pairs** to the two alignments. In these six libraries the laboratory mask retained 101,112,458 unique high-quality autosomal fragments versus 185,049,191 on full mm10. I checked every trimmed input hash. On the frozen weights the difference of the two groups' H2AK119ub log changes was +0.015 under the first mapping and +0.019 under the second, a difference of +0.003 [−0.004,+0.010]. For the 15,567 and 4,864 summits described above the difference between groups in central signal changes was +1.269 versus +1.263. The separate DNA contrast on raw positive selections on both maps uses the same adjusted H2AK119ub change of +0.815 on the lab index and +0.776 on the full one for both KR and Ac.

[Identical specimens](results/paired_counts_ub_3.tsv) · [Effects on windows](results/paired_ub_3_effects.tsv.gz) · [Library measurements](results/paired_ub_3_samples.tsv.gz) · [Landmarks](results/landmarks_ub_3_effects.tsv) · [Other marks](paired.md) · [Underlying sequence](README.md).

This test concerns read recovery and matching at previously evaluated positions. It does not repeat whole-genome peak calling on both references. New loci may appear in the additional readable sequence. The H3K4me3 and RING1B group definitions still come from their original mapping. No absolute external normalization or new Bap1 animals enter this check.

## How to reproduce this comparison

[Preparation and environment](../fragments/README.md) · [Reference hashes and prerequisites](README.md) · [Original DNA analysis](../regulatory_dna/methods.md) · [Geographic matching](../regulatory_dna/geography.md) · [Comparison and measurement definitions](paired.md#technical-procedure).

The archive contains the receipts and summary measurements. The large per-library files are in `work/retained/fragments` and `work/retained/masking/fragments`. On the instance, the verification command checks their identity against the primary receipts and confirms identical filtered mates on **all six** reprocessed libraries. On a fresh, relocated workspace produce the indexed reads and two mapping references following the links above. For a full rebuild create a fresh output copy with the original metadata file and the four `sra_part*.xml` files generated by [metadata.py](../fragments/metadata.py) under `work/downloads/bap1/`, but without old `SRR371015*_complete.json`, `*_trim.json`, `*_mates.json` and `*_conversion.json` receipts for these 12 inputs, or a prior full-reference `implementation.json` pointing at a different engine. Keep this distributed evidence intact. A receipt is valid only with the matching large file in its recorded work area. The mapper refuses to use a different binary or index under existing reference receipts.

~~~bash
source research/code/activate.sh
m="$RESEARCH/investigations/masking"
# For a clean acquisition only, run the following before verify
# "$PY" -u "$m/prepare_ub.py" build --threads 5
"$PY" -u "$m/prepare_ub.py" verify
for tag in ub_6 ub_3
do
    "$PY" -u "$m/contrasts.py" "$tag"
    "$PY" -u "$m/comparison.py" "$tag"
    "$PY" -u "$m/landmarks.py" "$tag"
    "$PY" -u "$m/rematch.py" "$tag"
done
"$PY" -u "$m/raw_check.py"
"$PY" -u "$m/figure.py"
"$PY" -u "$RESEARCH/reviews/final/staging_test.py"
~~~

The [combined acquisition entry](prepare_ub.py) serializes the [original machinery](../fragments/align.py) and [shared read pass](remap_shared.py). The original analysis ran the individual library jobs, with [immutable staging](share_trim.py) and extra workers on disjoint chunks, including [lab specimen 66](../../logs/ub_sra_66_status.tsv), [full specimen 75](../../logs/mask_ub_stage_75_status.tsv) and [each exact command](../../logs/). The serial entry point's [verification mode](../../logs/raw_ub_verify_files.log) succeeded on all 18 archived outputs. The first attempt stopped on two modules with the same name ([log](../../logs/raw_ub_complete.log)). I made module location explicit. I have not downloaded and realigned the same data a second time with the new serial wrapper.

In four full remaps the original staging script linked the mates but omitted two transient fastp reports. After the frozen engine had written and checked the compressed coordinates and receipt, removing the absent scratch report raised an exception. I repeated each validation with the same implementation. All trimmed inputs and final product hashes matched. See [63](../../logs/mask_ub_verify_63.log), [67](../../logs/mask_ub_verify_67.log), [69](../../logs/mask_ub_verify_69.log) and [75](../../logs/mask_ub_verify_75.log). The [revised staging helper](share_trim.py) includes the reports alongside the trimmed reads and leaves the original mapper unchanged. A [synthetic test](../../reviews/final/staging_test.py) confirmed that either worker can remove its own scratch links first, and that changing one mate still fails the hash check. [Test log](../../logs/staging_verified.log) · [Original helper](../../reviews/final/initial/share_trim.py.txt).

The [recount](raw_check.py) independently reconstructed all retained per-library input values, DNA effects and coverage criteria for the 78,985 and 38,910 positive-weight rows, including repeated assignments and specifications. It checked 195 and 117 estimates and their delete-chromosome intervals. These row counts are **not** numbers of independent loci. [Group summaries](results/checked_support.tsv.gz). The design is unrandomized and selects post-deletion chromatin states.

[Counts, all pairs](../../logs/verify_raw_ub_6_contrasts_part1.log) · [Comparison](../../logs/verify_raw_ub_6_comparison_part1.log) · [Landmarks](../../logs/verify_raw_ub_6_landmarks_part1.log) · [Raw match](../../logs/verify_raw_ub_6_rematch_part1.log) · [Counts, both maps](../../logs/verify_raw_ub_3_contrasts_part1.log) · [Comparison](../../logs/verify_raw_ub_3_comparison_part1.log) · [Landmarks](../../logs/verify_raw_ub_3_landmarks_part1.log) · [Both-map match](../../logs/verify_raw_ub_3_rematch_part1.log) · [Plot](../../logs/remap_figure_labels.log). The joblib warning on the raw match announces serial execution. No assignment was skipped.
