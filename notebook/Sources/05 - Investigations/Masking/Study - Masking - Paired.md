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
