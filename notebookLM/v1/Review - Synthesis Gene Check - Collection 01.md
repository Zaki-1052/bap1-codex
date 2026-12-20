# Review - Synthesis Gene Check - Overview

<!-- reviews/synthesis_gene_check/README.md -->
# Opposite average changes in 5hmCG can hide a shared response along a gene

**In adult Bap1 mutants the 5hmCG fraction rises at H2AK119ub gain peaks and falls elsewhere in the same genes. Yet the change in the hydroxymethylated share of modified CG at those peaks tracks the rest of the gene, even compared with equally distant positions in a different gene.** These observations support a local change in the amount of modified CG superimposed on a more widely shared change in composition. They leave open which enzymes or cell states produced them.

This review independently reconstructs [the Phase 2 chemical analysis](../../investigations/discordance/chemistry.md) and extends it with a targeted test of spatial dependence. I saw the primary results before designing the checks. [Questions and timing](plan.md) · [Methods and reproduction](methods.md) · [Audit](logs/portable_final.log) · [Proposed register entry](register.md)

## What travels with the gene?

The fraction of CGs measured as 5hmCG is H. The 5hmCG **share** is H divided by the sum of 5mCG and 5hmCG. A larger amount of modified DNA can therefore raise H even if the share falls. All changes below are mutant minus control in cerebellar nuclei enriched for granule cells.

![CpGs matched for distance from a measured H2AK119ub gain peak and their changes in 5hmCG share](figures/mirror.png)

[PDF](figures/mirror.pdf) · [Paired changes by batch](results/figure_points.tsv) · [Coordinates of the gain CpGs](results/mirror_anchors.tsv.gz) · [Coordinates compared](results/mirror_pairs.tsv.gz) · [All estimates](results/mirror_test.tsv) · [Figure code](code/figure.py)

I compared changes in the 5hmCG share at a gain peak with changes among CpGs outside the gain peaks in the **same** gene and in **another** gene. I paired the latter two sets on opposite sides of the peak, within 100 bp of equal distance. Across the 746 informative gene pairs the median mean distance was 59 kb. No gene or measured position recurs in another pair. The two DNA batches give separate measurements for the peak and comparison CpGs, with two pools per genotype per batch.

| Peak batch and comparison batch | Pairs | Same gene ρ | Other gene ρ | Difference [95% chromosome interval] |
|---|---:|---:|---:|---:|
| 1 and 2 | 746 | .387 | .113 | .275 [.152, .397] |
| 2 and 1 | 746 | .427 | .161 | .265 [.188, .342] |
| 1 and 2, adjusted for context | 704 | .292 | .074 | .217 [.088, .346] |
| 2 and 1, adjusted for context | 704 | .305 | .079 | .226 [.133, .319] |

The differences are calculated before rounding. The adjustments include control nuclear RNA, P12 control chemistry, gene lengths, position, coverage by ATAC peaks and the number of measured CpGs. They cannot remove every difference between genes. For example, the genes containing the selected peaks are longer (median 104 kb versus 42 kb). The two batch assignments reuse the same eight libraries. The genomic intervals describe sensitivity to location with those samples fixed.

**A regional change shared equally at a given distance from the peak misses something.** The gene containing the peak carries information about changes in the measured chemical balance. Directional changes in local chromatin, transcription, stable differences between gene classes and mixtures of cell states could all contribute. Comparable tests also favor sites in the same gene for total CG and 5mCG. There is no basis here to assign this pattern specifically to TET, RNA or a gene boundary.

* Among 590 pairs with both adjusted RNA effects available, the change in peak share tracks its gene's nuclear RNA better than the other gene's RNA (ρ .306 and .048, difference .258 [.173, .344]). The **DNA positions** were matched for distance. The two transcription start sites could be very different distances away. Adding both RNA changes and context to the DNA comparison leaves gaps of .159 and .156. Measurement error and conditioning on a possible response complicate interpretation.
* An important qualification comes from 352 pairs with similar control RNA. The unadjusted differences fall to .115 [−.025, .255] and .216 [.131, .301]. Conditioning on measured adult DNA from controls of the other sex further weakens a separate, lower-precision test. The four single-sex estimates decline from .125–.186 to .046–.138, with two chromosome intervals crossing zero. Each split uses just **one pool per genotype** at each end. A starting-state explanation remains credible. [Methods](methods.md#distance-and-context) · [Model table](results/mirror_test.tsv)

## Why two regions can disagree in sign

Of the 2,351 original genes, 2,237 have measurable shares throughout. For each comparison within sex and batch, I partitioned the change in H into the effect of the change in total classified modification at the mean share and the effect of the change in share at the mean classified amount. Entries are means over genes in percentage points.

| Region | Change from amount | Change from composition | Net change in 5hmCG | Change in share |
|---|---:|---:|---:|---:|
| In the gain peaks | +0.835 | −0.460 | +0.376 | −2.392 |
| Elsewhere in those genes | +0.171 | −1.508 | −1.337 | −1.886 |

[Per-gene inputs](results/direct_regions.parquet) · [Both chemical forms, intervals and sensitivity tests](results/geography.tsv) · [Counts](results/same_gene_share.tsv). The identity holds before rounding. Amount and composition are arithmetic contributions measured in the same samples. They cannot be treated as separate biochemical pathways.

The share and H can move in different directions within genes too. **505 of 783** genes with higher H at gain peaks and lower H elsewhere, among those with measurable shares, have falling shares on both sides. For all 2,237 with measurable shares, the share changes in the two parts of each gene correlate across disjoint batches at ρ .559 and .571, depending on which batch supplied the gain peaks. The corresponding H correlations are positive but smaller (.240 and .251). The [distance test](#what-travels-with-the-gene) uses a more restricted set of paired positions. [Correlations](results/association.tsv) · [First neighboring-gene check](results/neighbor_ranks.tsv)

For all **2,351 genes**, 819 have a positive H estimate inside and a negative one elsewhere versus 149 in reverse. Both batches agree on the respective signs at 502 versus 61. This is evidence that both directions can occur within a gene. It does **not** mean that knowing H rose at a peak predicts that it fell elsewhere. Randomly pairing the two lists without regard to gene identity would give about 946 and 271 from their marginal counts. Both observed opposing patterns are less common. The comparison to random assignment is descriptive, with no claim of exchangeability. [Counts, ties and other filters](results/recurrence.tsv)

## Initial state and age constrain the explanation

The 2,351 genes' mean H contrast between peak and remainder is +1.718 points in adults and +0.005 at P12. The direct difference between age-specific genotype contrasts is **+1.713 [1.482, 1.944]** over pools. Removing positions within 2 kb of the gene start gives +1.670 [1.546, 1.794] in 1,525 genes. The site definitions are fixed across ages but selected using adult H2AK119ub, and the cohorts and batches differ. The data cannot locate the onset. [Pool and chromosome results](results/development.tsv)

* The within-gene H contrast persists when weighting by read depth (+1.725), including all called gains (+1.716) and requiring at least 100 typed modified observations per pool in both parts (+1.525). Restricting to positions in ATAC peaks in the 645 eligible genes reduces the difference to +0.121 [−0.099, .341 over chromosomes]. The unrestricted gap in these same genes is +2.090. This local contrast is sensitive to the underlying DNA population.
* Comparing only CpGs matched within gene on adult control total, adult control H and P12 control total leaves a gap of +0.676 or +0.736 in the other batch. The same 1,446 and 1,452 genes give +1.715 and +1.570 before matching their positions. Changing which genes enter explains little of the attenuation. The sign inside the peaks after matching is uncertain (−0.057 and +0.210). The measured control H remains 1.54–1.58 points higher inside. [All comparisons](results/geography.tsv)

## Checks on denominators and donors

I recovered all 20,593 autosomal gene and 40,852 peak intervals' integer counts and compared 398,016 same-gene quantities with the primary analysis. The maximum discrepancy is below 0.000009 point. Corrected clean populations before requiring typed denominators are 18,365 genes and 39,990 peaks. The primary investigator updated those two table cells. The outcome estimates were unchanged. [Direct counts](results/count_check.tsv) · [Paired checks](results/site_checks.tsv) · [Decomposition](results/decomposition.tsv) · [Rerun](logs/updated_contrasts.log)

In 3,171 nonoverlapping coding genes at least 50 kb long, the association of CA with total modified CG exceeds the association with 5hmCG share by .598 [.542, .654] using female CA and male CG, or .444 [.381, .506] with sexes reversed. This direct comparison of Spearman correlations uses different donors for CA and CG in each split. The two assays as a whole share [all 24 adult mice](../../investigations/cohorts/README.md). The CA signal has its own [conversion and scale limitations](../../investigations/noncg/technical.md). [Checks and comparisons](results/ca.tsv)


---

# Review - Synthesis Gene Check - Methods

<!-- reviews/synthesis_gene_check/methods.md -->
# How I checked the gene, peak and donor comparisons

[Scientific summary](README.md) · [Questions and timing](plan.md) · [Primary study](../../investigations/discordance/chemistry.md) · [Source count generation](../../investigations/counts/methods.md) · [Restored genomic endpoints](../final/coordinates/README.md)

## Data and replication

All genomic coordinates are GRCm38/mm10, zero-based with an exclusive right endpoint. A CpG is identified by the forward C. One pooled DNA library supplies one observation. P12 and adult samples each provide four pools per genotype, with one pool in each sex-by-batch stratum for adults. A P12 suffix is a sample identifier within sex. Each pool comprises three mice. Both adult DNA assays use the same 24 donors. I checked assignment using the [donor table](../../investigations/cohorts/results/deep_EM_evoC.tsv), [lab correspondence](../../investigations/cohorts/README.md) and [evoC report](../../manifests/evoc_samples.tsv). The 14 adult nuclear RNA libraries represent other collections. Links to RNA are genomic comparisons of bulk tissue, with no individual-level pairing.

[Input code](code/inputs.py) reads the corrected gene and peak BEDs, region-count tables and [expanded mask](../../investigations/discordance/results/mask.tsv.gz). It uses bioframe to determine overlaps independently of the original interval routines. Each start and end must match the corrected BEDs. Each coding span must match its GENCODE vM25 annotation, including the versioned gene ID. Gene isolation means no overlap with any **other protein-coding span** in the gene annotation. Noncoding genes can overlap. All autosomal intervals enter the endpoint reconstruction. The analysis excludes the Cre intervals, an extended 30–72 Mb interval on chr8, reference gaps and the lab artifact list. Adult gain peaks are full H2AK119ub intervals in the lab selection, with an upward DiffBind direction at FDR < .05. A positive relative fold change need not be an absolute gain in molecules per nucleus.

### Whole intervals and association with CA

I used the [integer arrays](results/dna_inputs.tsv) and summed observations directly per interval at sites with mean adult depth ≥10. In each library the usable depth is num_modC + num_C. The region must have positive usable depth in all adult libraries. I recovered every site's contribution at the level of the aggregate counts for 20,593 genes and 40,852 peaks, including ineligible and masked intervals. [Arithmetic and site support](code/dna.py) · [Reconstructed populations](results/count_check.tsv) · [Execution log](logs/checked_dna.log).

The sum of assigned fractions S is (num_mC + num_hmC) divided by usable depth. Total modified T instead uses num_modC. S can be slightly lower because of untyped modified calls. M and H refer to 5mCG and 5hmCG divided by usable depth. The share f is H/S. For each matched comparison,

~~~
ΔH = midpoint(f) × ΔS + midpoint(S) × Δf
ΔM = [1 − midpoint(f)] × ΔS − midpoint(S) × Δf
~~~

The two terms describe amount and composition respectively. The midpoint is the mean of the control and mutant values for that region and stratum. S, M and H are percentages and f here is a fraction. F in tables is the change in f in percentage points. H_amount and H_composition sum to the measured ΔH. The corresponding 5mCG terms are amount and composition. [Independent implementation](code/decomposition.py) · [Population means and products between batches](results/decomposition.tsv) · [Primary estimates](../../investigations/discordance/results/composition.tsv). I calculated the coefficients through the 5mCG share M/S and checked both identities. The control and mutant must have positive S for the shares. The implementation verifies all 448 individual means in the primary [other-batch and other-sex direction screens](../../investigations/discordance/results/composition_splits.tsv) and the eligibility of the interval populations used in the main account.

For CA I recomputed single-pool fractions from [counts by gene](../../investigations/noncg/results/deep_counts.tsv.gz). I checked all CH and CA counts, depths and site totals against the 16 corresponding laboratory aggregate files and verified the coordinate mapping and sex and batch assignments. For the 3,171 long, isolated coding genes I retrieved the [original adjusted CA and edgeR results](../../investigations/noncg/results/deep_gene.tsv.gz), checked the coefficient adjusting for sex and λ rate using a full-rank least-squares fit, and recalculated the CA differences and rank associations. I did not rerun the historical edgeR pipeline. The paired differences in [these correlations](results/ca.tsv) are calculated before chromosome omission to retain their covariance. [Raw input hashes](results/decomposition_raw_inputs.tsv) · [Execution](logs/updated_contrasts.log). The **merged CAC** estimate uses grouped site measurements, in contrast to sample-specific CA. CA includes CAC. The [non-CG study](../../investigations/noncg/METHODS.md) describes coverage, controls and statistical models.

### Matched regions inside each gene

I intersected observation support on both adult releases and the P12 counts, using the original [fixed grid](../../investigations/counts/versions.md). There are 18,698,728 common CpGs. The old support alone would include 27 additional sites. The new positive-depth rule alone would include 29 additional sites. [Reconciliation](results/support.tsv) · [Code](code/support.py). The regular within-gene comparison uses equal weight per position and gene, with a check using per-pool read-weighted fractions.

I merged intervals independently using bioframe, applied the union of eligible clean gain peaks to the sorted positions and iterated over each eligible, clean, isolated protein-coding gene. Of 14,391 such spans, 2,351 contain at least ten shared CpGs both inside and outside the gain peaks. The other positions can include below-cutoff peaks, loss peaks and regulatory DNA. Including all gain calls in [the original H2AK119ub table](../../results/core/ub.tsv.gz), even those missing from the measured PI set, adds 161 gain CpGs across eligible isolated genes and leaves 2,353 qualifying genes. The body sensitivity removes positions at most 2 kb from the gene's annotated 5′ end, counting from the low-coordinate start for plus-strand genes and the last included base for minus-strand genes. It does not exclude every alternative promoter. The ATAC subset uses any clean peak from [the ATAC analysis](../../results/core/atac.tsv.gz), regardless of direction. It is a selected comparison and can include peaks defined by mutant measurements.

For within-gene control matching, two controls of one batch define bins of 5 points in T and H plus 10 points in early T using the P12 controls with corresponding suffixes. Include the endpoint 100 in the highest bin. Use separate comparisons matching only T or T plus H. Preserve the original single-precision rounding when assigning bins. For each observed bin use the smaller count of inside and outside sites as its mass. Give the sites of each arm equal weight inside the bin. Normalize by the gene's total common mass, requiring at least ten. I use direct per-site weights, not the primary grouped calculation. The other adult batch supplies the outcome. The label fold 1 or 2 identifies the evaluation batch. Only the adult outcomes in this test are evaluated on held data. Any P12 estimates in these control-matched rows are descriptive and use the selection controls again. For each comparison I recomputed the unrestricted results within the retained genes on the same evaluation libraries, to distinguish changes in the gene set from changes in positions and weights.

[Sample-level direct measurements](results/direct_regions.parquet) use M0 through M7 and analogous H and T fields. Index order is female control batches 1 and 2, male control batches 1 and 2, female mutant batches 1 and 2, then male mutant batches 1 and 2. The prefix P gives P12 analogues using suffixes in place of batches. Read-weighted rates are stored under read_ for unrestricted genes. Some fields are undefined for other rows. The min_typed sensitivity concerns the minimum count of assigned modified observations per library, applied to **unweighted** comparisons. [Differences from primary implementation](results/site_checks.tsv) · [Chromosome and sample contrasts](results/geography.tsv) · [Checks](logs/site_checks.log).

The sign screen treats changes within 10⁻¹⁰ point of zero as ties. A batch passes when the means of its two sex-specific contrasts meet the sign criteria. all_four requires all four stratum-specific contrasts to meet the criteria. With n genes, i inside increases and j outside decreases, arbitrary independent reassignment of the outside list yields i × j / n expected joint occurrences. This is a marginal reference for interpreting the counts, not an inference model for genomic independence. [Recurrence](results/recurrence.tsv) · [Joint share changes](results/same_gene_share.tsv) · [Implementation](code/site_tests.py).

### Distance and context

The first [nearby-gene comparison](code/neighbors.py) greedily pairs genes within 1 Mb by minimizing midpoint distance, using each measured gene once. On the 867 [pairs](results/neighbor_pairs.tsv) with defined shares the median distance is 189 kb. I compared actual to exchanged pairings on exactly the same set of genes and also tested left-minus-right contrasts. [Results](results/neighbor_ranks.tsv). A distance difference could explain part of the result.

The [follow-up](code/mirror.py) matches distances within 100 bp for individual CGs. It uses only shared CGs from the retained Phase 2 per-chromosome genic tables. I first checked all 2,351 prior gene means against my direct extraction. Every qualifying gain peak overlapping a focal gene is represented by all common CGs **within the part of the peak inside that gene**. The anchor coordinate is the mean of their positions. Require at least ten positions there. The other two sets of CpGs must meet all of the following conditions.

1. Both are outside the eligible gain peaks, inside clean isolated coding genes and farther than 2 kb from their respective annotated starts.
2. Both are between 5 and 500 kb from the focal coordinate, at least 1 kb beyond the farthest included anchor CG. One is in the focal gene, the other in a different gene on the opposite side of the peak. The comparison gene need not contain its own measurable H2AK119ub gain peak.
3. The reflected positions are mutual nearest neighbors within 100 bp, with ties going to the smaller coordinate. Since each pair lies on opposite sides of all measured peak CGs, distance to their mean position equals mean distance to all the measured peak CGs.
4. Keep at least ten such position pairs involving the same two genes. Greedily select candidates with the largest harmonic mean of the numbers of focal and matched CGs. Break ties by gain interval start and then gene row IDs. Prevent reuse of any gene, peak or CG.

Across 5,191 candidate anchor intervals and 2,926 eligible assignments, 777 disjoint pairs of genes qualified before requiring positive S in all three regions in all eight adult libraries. This restriction left 746 pairs, 41,533 peak CGs and 102,221 paired positions per arm. The median of per-pair mean distances was 59,025 bp. The median of per-pair mean distance mismatches was 22.6 bp. [Selection counts](results/mirror_support.tsv) · [Coordinates](results/mirror_pairs.tsv.gz) · [Independent integer readback](code/direct_mirror.py) · [Readback checks](results/mirror_checks.tsv) · [Final sample-level data](results/direct_mirror.parquet). The column prefixes are anchor_, same_ and neighbor_ followed by M, H or T and a library index. Indices 0–7 give P12 and 8–15 adult, in [the original order](../../investigations/acquisition/results/libraries.tsv).

[Estimation code](code/mirror_test.py) averages each DNA quantity across the same positions within each library. The share is calculated from the two regional means. I estimated the peak response in one batch and the two matched responses in the other. I computed the difference in Spearman correlations by exchanging only the matched response positions. In sensitivity analyses I used the partial correlation between residualized ranks. The same covariates were projected out of the peak, within-gene and other-gene rank vectors. The main adjusted model includes both genes' control RNA and length, the numbers of anchor and paired CGs, mean radius, and each region's P12 control T and H, mean distance to the TSS and fraction in clean ATAC peaks. ATAC peaks may include sites identified in mutants. These are context controls rather than a claim that every variable predates deletion. The adjustment uses a linear rank projection and does not balance the full distribution of any covariate. [Inputs](results/mirror_covariates.tsv) · [Estimates](results/mirror_test.tsv).

* n25 requires at least 25 anchor and 25 paired positions. both_measured requires both genes in the original 2,351. These constraints are applied after the assignment.
* Nuclear RNA uses the mean of the [seven controls’ TPMs](../../investigations/rna/tables/salmon_all_gene_tpm.tsv) and the [adjusted genotype coefficient](../../investigations/rna/tables/salmon_adult_adjusted_genes.tsv). The RNA quantification used GENCODE vM10 and the DNA spans use vM25. The first comparison used exact versioned IDs with verified coordinates. For distances I retained nonduplicated stable IDs with the same chromosome and strand, protein-coding annotations in both and ≥80% of each span represented in the overlap. The strict_versions check also requires the same versioned identifier. I did not substitute zero for unmeasured genes. close_expression limits differences in log₂(1 + control TPM) to at most two. RNA_change_partial adds both adjusted RNA coefficients to the main context controls. The accompanying anchor_vs_RNA rows compare the peak in all adult DNA samples to the focal and other genes' RNA coefficients directly.
* In the lower-precision adult control test, Mctrl means that male adult controls supply T and H adjustment covariates for each of the three regions. The effects then use the female libraries alone. Fctrl reverses those roles. Each comparison uses the designated sex from the specified peak batch and the same sex from the other batch for the matched positions. The main adjustment is kept. Compare before_ to condition_ with identical data.

### Uncertainty and figure

[Age comparison](results/development.tsv) reports means and intervals across four sex-by-batch contrasts (sex-by-suffix in P12). With the controls fixed by the original design, the genomic locations remain fixed across ages. For each age I used a t interval with three degrees of freedom over the four stratum contrasts. For the age difference I used a Welch interval, with independent variance terms for the two ages. The design cannot separate chronological age, preparation and cohort. The analysis selected adult chromatin using another assay. It does not test the generality of this contrast at peaks selected in P12.

For spatial sensitivity I removed all observations on one autosome at a time, recalculated the statistic including ranks and adjustment, and formed the 95% interval using the standard error √[(18/19) × sum of squared deviations of the 19 omissions from their mean] and a t multiplier with 18 degrees of freedom. This holds the observed pools, selection and pairing fixed. The intervals are nominal after an exploratory search and do not test a causal model.

[Figure code](code/figure.py) uses the [746 batch contrasts](results/figure_points.tsv), [matched sites](results/mirror_pairs.tsv.gz) and [peak sites](results/mirror_anchors.tsv.gz). Panel A shows the pair minimizing the sum of absolute log ratios of peak count, comparison count and mean radius to their medians. Row 23,382 is the peak row identifier, not a rank. Prep and Popdc3 were selected by geometry without reference to methylation changes. Popdc3 continues to the right beyond the plotted region. Panel B ranks ΔF within each series separately. Panel C uses valid, all_controls_partial, close_expression and RNA_change_partial. The [PNG](figures/mirror.png) and the [rendered PDF](figures/mirror.pdf) were inspected. The portable script verifies all plotted data and all eight intervals using an independent QR projection on the saved measurements.

## Reproduction

In a complete local research copy, run the read-only verification with Python, NumPy, SciPy, pandas and PyArrow.

~~~bash
python reviews/synthesis_gene_check/code/verify.py
~~~

The check verifies the accessible source hashes, age and sign counts, the two arithmetic contributions to 5hmCG, coordinate matching, direct raw rank correlations, all plotted values and interval labels. [Log](logs/portable_final.log) · [Independent calculation](code/verify.py). Hashes identify the exact distributed inputs. A local regeneration of inputs with different file encoding will require checking their values first.

For full recomputation use a fresh working copy, from the workspace root with the [private environment](../../code/activate.sh), the [fixed-position, gene and RNA stages](../../investigations/discordance/reproduce.md), regional [EM calculations](../../investigations/noncg/METHODS.md) and the [adult RNA analysis](../../investigations/rna/REPORT.md). The complete steps read the [integer and grid inputs](results/dna_inputs.tsv), [per-gene EM materials](results/decomposition_raw_inputs.tsv) and [retained Phase 2 site tables](results/mirror_inputs.tsv) identified by their relative paths and hashes. The first five scripts can skip the large inputs if one uses the distributed direct_regions.parquet table for the per-gene check, omits the raw flag for decomposition and skips support.py and dna.py. The last two analytical stages can use the distributed direct_mirror.parquet without running either mirror extraction. Do not overwrite the original evidence.

~~~bash
source research/code/activate.sh
cd "$RESEARCH/reviews/synthesis_gene_check"
bash code/run.sh rerun_support code/support.py
bash code/run.sh rerun_dna code/dna.py
bash code/run.sh rerun_count code/decomposition.py --raw
bash code/run.sh rerun_sites code/site_tests.py
bash code/run.sh rerun_neighbors code/neighbors.py
bash code/run.sh rerun_mirror_selection code/mirror.py
bash code/run.sh rerun_mirror_direct code/direct_mirror.py
bash code/run.sh rerun_mirror_stats code/mirror_test.py
bash code/run.sh rerun_plot code/figure.py
bash code/run.sh rerun_check code/verify.py
~~~

[Execution wrapper and versions](code/run.sh) · [Sample-level and mask inputs](code/inputs.py) · [All logs](logs/) · [DNA checks](logs/checked_dna.log) · [Sample and decomposition checks](logs/updated_contrasts.log) · [Sign and RNA estimates](logs/site_checks.log) · [Initial nearby-gene comparison](logs/neighbors.log) · [Spatial selection](logs/mirror.log) · [Integer reconstruction](logs/mirror_direct.log) · [Adjusted comparisons](logs/mirror_sensitivity.log) · [Final figure](logs/plot_final.log). I used Python 3.12.16, pandas 2.3.3, NumPy 2.3.5, SciPy 1.18.1, bioframe 0.8.0, PyArrow 20.0.0 and Matplotlib 3.11.2. The analyses use deterministic operations and no random sampling.

### Discrepancies and failed attempts

* The [initial run](logs/direct_dna.log) used attribute access for the sample column, conflicting with a pandas method. The [next run](logs/independent_dna.log) required the positive-count mask alone to equal the two-release support. The [explicit comparison](logs/support.log) confirmed the prior [release difference](../../investigations/counts/versions.md). The corrected input intersection matched every chromosome.
* [The first comparison](logs/count_contrasts.log) needed an explicit numeric dtype for a mixed comparison row. [The second pass](logs/verified_contrasts.log) confirmed the means and revealed that the before field in all_clean already required typed observations. The primary investigator corrected these denominators and preserved [the prior calculation](../../investigations/discordance/logs/before_denominators/). The [initial input hashes](logs/initial/decomposition_raw_inputs.tsv) identify that copy. I rechecked the corrected before fields and numerical estimates.
* A [strict inequality check](logs/mirror_test.log) on the first selected table found that separately rounded single-precision T, M and H could leave T below M+H by up to 0.0000023 point. The [double-precision reconstruction](logs/mirror_direct.log) used the original integers at every retained position. It confirmed the coordinates and passed the inequality. The [first estimates](logs/mirror_double.log) and [archived code and table](logs/initial/) precede only the extra single-sex comparisons that hold adjustment fixed before adding adult control DNA. An initial [plot](logs/plot.log) was relabeled to make the extended gene, genotype and intervals clearer. No selected coordinates or outcomes changed.

### Local-copy validation

I [replayed the portable check](logs/replay.log) in an isolated 132 MB copy containing only the review code, reviewed values and its registered portable inputs, without the large on-instance arrays. The [copy script](code/replay.py) also checked link targets. It only removes its own reproducible scratch copy after a successful verification. To repeat from the review directory in a separate copy, use `bash code/run.sh rerun_replay code/replay.py`.
