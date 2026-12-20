# Study - Assay Qc - Overview

<!-- investigations/assay_qc/README.md -->
# Why the pUC19 control tracks genotype

**The apparent failure of CpG protection in mutant EM-seq libraries is concentrated in a short stretch of pUC19.** The same stretch accounts for most of the apparent excess of modified calls in the opposite control chemistry, evoC. Genotype-specific reads that extend past this sequence also occur in ATAC and H3K27ac libraries. That points to a second source of DNA aligning to the control.

The lab should review this sequence before using pUC19 to judge conversion or exclude these mutant libraries. The evidence also changes the interpretation of an earlier evoC non-CG analysis. It does not resolve whether the genomic non-CG calls are accurate.

![The two chemistries and their anomalous pUC19 signal](spike_in.png)

[Vector figure](spike_in.pdf) · [Plot code](figure.py) · [evoC libraries](puc19_samples.tsv) · [EM-seq libraries](em_mask_samples.tsv) · [Checks in other assays](../noncg/results/puc19_summary.tsv)

## What made the control suspicious?

The [EM-seq project metadata](../noncg/results/deep_meta.tsv) recorded pUC19 CpG protection between 98.1% and 98.7% for four controls, but 79.6% to 90.2% for four mutants. The initial interpretation could have been an assay failure. That would matter for a global methylation shift. The [September discussion](https://ferguson-lab-hq.slack.com/archives/C0A7T48DQL8/p1788645288237429) distinguished the CpG metric from the CH conversion control. These answer different questions. The [kit manufacturer](https://www.neb.com/en/faqs/what-levels-of-conversion-are-typical-with-the-control-dnas-supplied-in-the-em-seq-kit) specifies CpG-methylated pUC19 and unmethylated lambda for EM-seq. The [evoC controls](https://software-docs.biomodal.com/projects/data-interpretation-guide/en/1.5/reference.html) have the opposite methylation states. See the genotype labels and measured sensitivities in the [evoC manifest](../../manifests/evoc_samples.tsv).

The non-CG investigation found a mutant-specific excess of unmapped mates on pUC19. This prompted a search for DNA from outside the spike-in. I examined actual adult evoC control alignments before receiving the EM-seq per-site CpG files. This sequence of checks is in the [test record](../../memory/hypotheses.md).

## What the reads show

The evoC 200× downsampled, deduplicated control BAMs contain 11,067 alignments to pUC19 across four mutants and 11,076 across four controls. I found reads whose alignments start at 237 or end at 309, with at least 10 bases clipped at the corresponding end. Positions throughout this analysis are zero-based, end-exclusive. Soft clipping means a sequenced part of the read extends beyond the aligned part. The evidence comes from the recurrence of **both the boundary and the same adjoining sequence**.

* All four mutant libraries contained these alignments (6, 8, 9 and 10 reads). None of the four controls did. At the left boundary, 21 of 21 reads with at least 20 clipped bases share those 20 bases. At the right boundary, 16 of 16 match. Both patterns occur in all four mutants. [Clip length and sequence agreement](clip_hashes.tsv). A read can cross both boundaries.
* These 33 reads contribute **61 of 87 apparent 5mCG calls** on mutant pUC19, with 3 additional 5hmCG calls. Their 196 callable CG bases contribute 64 modified calls. Outside these reads, there are 26 5mCG calls in 79,102 callable mutant CGs versus 25 in 79,393 controls. Total apparent modification counts then become 70 and 66. The calls within a read are dependent, so they should not be counted as 196 independent molecular events.
* Re-reading every aligned base and its modification tag matched the count tables at all 346 strand positions in every adult library. This is an independent computation on the same alignments. The two earlier runs used the first four sample identifiers and supply technical context only. Older BAM-index timestamp warnings do not affect the sequential scan. [Read-level evidence](puc19_reads.tsv.gz) · [Per-position counts](puc19_cg.tsv.gz) · [Implementation](puc19.py) · [Log](../../logs/puc19_initial.log).
* In a separate search of 20 libraries, the non-CG analyst required adjacent matches to the expected clipped sequence (20 bases) and the pUC19 side (31 bases). This yielded 38 read pairs in 6/6 mutant adult ATAC libraries and 108 in 4/4 mutant early H3K27ac libraries. There were no matches in 6 control ATAC or 4 control H3K27ac libraries. Collapsing exact read-pair sequences within each library left 29 and 90, respectively. Matches to portions of pUC19 alone were common even in some controls. [Read-pair counts](../noncg/results/puc19_summary.tsv) · [Validation code](../noncg/code/control_qc.py). This independent sequencing evidence cannot be explained by the methylation chemistry alone.

## The opposite control chemistry tests the same location

Zara supplied [eight EM-seq tables](em_inputs.tsv) after the evoC boundaries had been identified. Each contains 346 strands at 173 CpG dyads. Integer counts recovered from methylKit coverage and the two-decimal percentages are unique at these depths. The original per-sample rates agree to the recorded precision. Over the seven dyads fully inside the evoC segment, mutant coverage is 3.16–6.38 times the expectation derived from the control depth profile. Corresponding leave-one-out control ratios range from 0.83 to 1.16. See [predicted vs actual depth](em_coverage_excess.tsv).

| pUC19 strand positions retained | Controls | Mutants | Difference in percentage points (95% interval) |
|---|---:|---:|---:|
| All 346 | 98.54% | 85.26% | −13.28 [−20.24, −6.32] |
| 331 after excluding the 72 bp | 98.61% | 96.10% | −2.51 [−4.42, −0.61] |
| 330 after excluding either strand of any touching CG | 98.62% | 97.80% | −0.82 [−1.71, +0.07] |
| 326 after adding 10 bp at each end | 98.63% | 98.41% | −0.22 [−0.81, +0.36] |

I weighted by read coverage within each library, then averaged the four libraries per genotype. The intervals use Welch's t with four library observations on each side, conditional on the selected windows. A CpG straddles position 237. Removing just the aligned bases retains one strand of that dyad. I examined the 10 bp margin after seeing the elevated coverage and low protection at nearby positions, so that margin is exploratory. The large signal also attenuates with equal weights per position and a range of margin choices. [Full sweep](em_mask_summary.tsv) · [Original measurements and recovered counts](em_control_calls.tsv.gz) · [Code](deep_control.py) · [Log](../../logs/deep_control.log).

The residual signal permits modest differences. The eight source tables give positions and counts. They lack read-level evidence of physical linkage, so this test alone cannot prove that every anomalous EM-seq call comes from the same DNA fragment.

## Which interpretation changes?

Zara's [previous analysis](previous_atlas_comparison.py) regressed adult autosomal evoC CHG and CHH signal on the false positive rate computed as one minus pUC19 **modC** specificity. The [saved output](previous_output_excerpt.txt) and [plot](previous_regression.png) are from `mariner_hi-c/biomodal/non_cg_analysis/comparison/`. A subsequent note in `lab_notes/grant-prelim.md`, line 29, interpreted the close fit of the genotype gaps as evidence of conversion confounding.

![Original and junction-filtered regression](regression_check.png)

[Vector figure](regression_check.pdf) · [All fits and leave-one-out results](regression.tsv)

I reproduced the original slope and R² for both contexts. For CHG, the fitted slope times the genotype difference in pUC19 error was +0.0323 points, close to the actual +0.0315. After excluding the junction reads it becomes +0.00076. R² falls from 0.709 to 0.015. For CHH it falls from 0.492 to 0.033. The corresponding fitted difference falls from +0.0250 to +0.00105 points against +0.0246 observed. The genomic measurements never changed. Leaving out any one library keeps the revised CHG R² below 0.075 and the revised CHH R² below 0.158.

That regression cannot establish that the differences in CH come from conversion. It applied a CpG control to CH, regressed two genotype-associated quantities across eight libraries, and used a control contaminated by genotype-linked reads. Other technical reasons for distrusting evoC CH remain. This check does not change the observed genomic CG fractions, and the published laboratory EM-seq gene analysis used lambda CH as its covariate. No EM-seq genotype effect should be corrected by dividing by the original pUC19 CpG rate.

## What remains open

The [Math1-Cre strain](https://www.jax.org/strain/011104) is a plausible source of the extra sequence because the controls lack Cre. The [MGI record](https://www.informatics.jax.org/allele/MGI%3A3775845) describes the transgene but does not establish this junction. Alternatives include another DNA source linked to genotype or handling. Reads spanning from the anomalous sequence to an identifiable transgene or unique host sequence would resolve its origin. A separate Cre-positive, Bap1-intact control would help. Retain the historical pUC19 rates, inspect whole-control coverage and report the masked sensitivity next to them in future runs. A mask alone is insufficient to validate conversion in any new dataset.

## Reproduction

From the workspace root, source `research/code/activate.sh`. Use the private Python listed in the [environment record](../../environments/astra-initial.txt). Execute the following in order. The non-CG investigation must supply its `deep_meta.tsv` before step 3 and `puc19_summary.tsv` before the figure. Steps 1 and 2 only require [the archived sources](inputs.tsv).

```bash
source research/code/activate.sh
q=research/investigations/assay_qc
"$PY" "$q/clip_identity.py"
"$PY" "$q/puc19.py"
"$PY" "$q/deep_control.py"
"$PY" "$q/figure.py"
```

See the [junction hash log](../../logs/clip_hashes.log), [figure log](../../logs/qc_figure.log) and [non-CG checkpoint](../noncg/checkpoint.md). The figures were inspected as rendered PDFs. Only aggregate or hashed sequence evidence accompanies the research directory.
