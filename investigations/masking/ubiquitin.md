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
