# Study - Gene Contacts - Activity

<!-- investigations/gene_contacts/activity.md -->
# The normal gene and the local element predict different parts of the response

**A gene average captures much more of the repeatable change in 5hmCG share than of the change in total modified CG.** Normal granule-cell expression helps predict the first even in other animals. Normal local acetylation helps predict where total CG changes within a gene. These findings give a reason to report a DNA change both at the gene and at its regulatory regions.

[Gene identity and contacts](README.md) · [Decisions](plan.md) · [Analysis and reproduction](methods.md) · [New chemistry in the same genes](../discordance/chemistry.md)

![Gene contributions and the acetylation comparison](../../synthesis/figures/gene_scale.png)

[Figure PDF](../../synthesis/figures/gene_scale.pdf) · [SVG](../../synthesis/figures/gene_scale.svg) · [Variance table](results/anatomy.tsv) · [Per-pool contrasts](results/local_effects.tsv). Within a panel all measures use the same intervals. The right panel needs a usable external RNA identifier for the comparison with the prediction models below. These labels identify acetylation in another study of normal development.

## What is shared within a gene?

Among the 71,200 distinct 5 kb intervals participating in the contact test, 63,547 belong to 3,020 protein-coding genes with at least six informative intervals. That set includes both focal genes and partner genes. It favors longer, well-covered, nonoverlapping transcription units. Results refer to measured parts of these genes.

I compared adult mutant minus control in the first DNA batch to the corresponding change in the second. Their covariance has two parts. One measures agreement between **gene means**. The other measures agreement in which positions **within each gene** depart from that mean. Every gene has equal weight. This partition reduces the mechanical contribution of independent measurement noise in a single batch. Shared assay bias, heterogeneous tissue and finite sampling remain relevant.

| DNA measurement | Between-gene covariance | Within-gene covariance | Percentage between genes [95% genomic interval] |
|---|---:|---:|---:|
| 5hmCG share | 5.216 | 1.751 | 74.9 [73.8, 76.0] |
| 5hmCG | 2.840 | 1.394 | 67.1 [65.6, 68.6] |
| 5mCG | 6.008 | 3.366 | 64.1 [62.7, 65.5] |
| Total modified CG | 2.322 | 3.335 | 41.0 [38.8, 43.3] |

Covariances are in squared percentage points. The share and total differ by **33.8 points [31.3, 36.3]** in the last column. The two batches correlate similarly for these outcomes, .732 and .764. Giving each bin equal weight gives 71.7% and 34.3%. Among the 969 genes with at least twenty bins the equal-gene values are 71.8% and 32.4%. Restricting to short contributions of two to five bins gives 83.9% and 60.0%. The size of the group matters because small groups retain more local variation in their means. [All sensitivities](results/anatomy.tsv) · [Calculation](code/anatomy.py).

This decomposition by itself does not establish a boundary at a gene. Neighboring positions resemble one another even across a boundary. That is why the [equal-distance comparison](README.md) matters.

## Why normal expression matters when the other gene has more contacts

In the contact test, I compared adult mutant effects at the same 5 kb positions to RNA expression from independently sampled normal cerebellar cell states in [Sepp et al.](https://doi.org/10.1038/s41586-023-06884-x). The reference is a donor average, with two donors at each of P7, P14 and nine weeks. The analysis uses the authors’ defined granule state. [Donors](../perturbation_rna/results/sepp_specificity_samples.tsv) · [Construction](../perturbation_rna/sepp_specificity.py).

For 16,295 comparisons at 424 focal genes where P13 Hi-C favors the other partner by >1.5-fold, the two genes differ by ≥2 units of log₂(mean adult granule CPM + 0.5). I compared the two partners, orienting each comparison by their normal expression in that external study.

* In the more expressed gene, **5hmCG share falls by 2.41 points**. In the less expressed one it falls by 0.62. The difference is −1.79 [−2.19, −1.39] points, with the four DNA pool estimates from −2.00 to −1.56. The difference in total modified CG is +0.21 [−0.03, +0.44] points.
* The share difference is negative both when the higher-expression partner is in the focal gene (−1.38) and when it lies in the other gene (−2.92). The two subsets include 321 and 112 focal genes. A focal gene can occur with different partners. Preference for the same gene by >1.5-fold gives a share difference of −2.19 in 1,332 focal genes.
* Comparing genes with similar expression within one unit reduces the strong-disagreement set to 195 focal genes. The share still has a same-gene advantage of +.153 [.062, .243]. Subtracting a model of continuous RNA levels from each position's outcome gives a smaller estimate on a different set of genes.

[Means and direction](results/expression_amplitude.tsv) · [Conditional groups](results/expression_groups.tsv). Bulk estimates cannot identify the contribution of each cell type. An expression pattern that distinguishes granule neurons from other cells could also mark a sensitivity to their changing representation.

### Can expression or a normal chromatin measurement explain the two advantages?

I subtracted the part of each observed DNA change that a regression trained on other chromosomes predicted. I then repeated the two-partner test. This keeps the DNA batches separate at the two ends. The subsets below all have the same 28,169 comparisons in 592 genes with >1.5-fold P13 preference for the other gene. They include only regions with usable expression and control measurements. The difference between share and total changes with that restriction.

| Before comparing the partners, remove the prediction from | Share advantage | Total advantage | Share minus total |
|---|---:|---:|---:|
| No predictors | +.206 | −.114 | +.320 |
| Gene geometry, sequence coverage and P12 control DNA | +.193 | −.053 | +.245 |
| Previous baseline plus normal RNA from other cell classes | +.131 | −.053 | +.184 |
| Same baseline plus normal granule-cell RNA | +.047 | −.059 | +.106 |
| Same baseline plus normal granule H3K27ac | +.153 | +.038 | +.115 |
| Same baseline plus both RNA sources and H3K27ac | +.066 | +.029 | +.037 |

[Estimates](results/reference_comparisons.tsv) · [Model terms and performance](results/reference_model.tsv). The last difference has a genomic interval of −.019 to +.092. With the same external RNA and H3K27ac predictors and geometry, leaving out the lab's P12 DNA, the difference is +.058 [.008, .108]. These two tests use the same loci.

The granule RNA profile is the stronger gene-level predictor for the share. The H3K27ac profiles are measured *at the positions* in labeled granule nuclei from [Zhao et al.](https://doi.org/10.1038/s41556-026-02043-2), near P10, P14 and P20. Subtracting them particularly affects the advantage for total. A gene-level predictor assigns a common prediction to parts of one gene. Its success across chromosomes is informative. Attenuation of the within-gene correlation is partly expected when a common predicted component is removed.

With 552 focal genes supplying more complete lab readouts, the raw gap between advantages is .351. It becomes .268 after geometry and P12 DNA, .121 after adding control RNA and .112 after adding RNA changes too. With control chromatin, PC1 and the recorded genotype changes it is .058 [−.019, .136]. Measurements of adult control chemistry from the opposite sex also narrow the difference. These smaller groups have one DNA pool per genotype, sex and batch. They cannot exclude a contribution of baseline chemistry or measurement imprecision. [Both sexes](results/residuals_all.tsv) · [Female responses](results/residuals_female.tsv) · [Male responses](results/residuals_male.tsv).

## Put the measurements on the same grid

To separate *assay* from *averaging*, I counted nuclear RNA in the same 5 kb bins as the histone and DNA measurements. All 14 BAM hashes and labels match the earlier RNA work. Summing the counts back to 25 kb gives correlations above .9999 for log(1 + count). Some fragments cross boundaries and are assigned differently. Of the original 71,200 bins, 6,512 have zero control counts. [Counts](results/rna_5kb.parquet) · [Source checks](results/rna_bams.tsv).

For 2,922 genes with at least six bins and external RNA identifiers I calculated a mean and a within-gene deviation for each measurement. I used the same 62,567 positions for every comparison. Predictors in the table are **control measurements**. For the changes in DNA, I fit coefficients to one batch on 18 chromosomes and predicted the other batch on the remaining chromosome. I rotated through the 19 autosomes and reversed the batches.

| Improvement in Q² over position, coverage and P12 DNA | Between genes, total CG | Within genes, total CG | Between genes, 5hmCG share | Within genes, 5hmCG share |
|---|---:|---:|---:|---:|
| Lab nuclear RNA | .027 / .020 | .0002 / .0001 | .209 / .208 | .007 / .007 |
| Lab H3K27ac | .108 / .102 | .076 / .077 | .264 / .262 | .023 / .021 |
| External H3K27ac, three ages | .203 / .206 | .152 / .164 | .251 / .271 | .023 / .030 |
| External granule RNA | .033 / .033 | — | .246 / .239 | — |
| External granule and other RNA plus H3K27ac | .236 / .242 | .152 / .164 | .318 / .326 | .023 / .030 |

[Scores, denominators and genomic intervals](results/scale_q2.tsv) · [Terms](results/scale_terms.tsv) · [Full design](methods.md#two-spatial-scales). Each cell shows batch 1 then batch 2 as the outcome. The scales and their residual variances differ. The dashes denote a gene measurement with no within-gene variation. The comparison concerns observed variability at the indicated scale. It cannot rank enzyme activities.

* Restricting the analysis to 1,946 genes with at least six positions having ≥50 control RNA fragments gives .178 / .189 within-gene gains for total using external H3K27ac. Local RNA contributes .0001 / .0002. Gene-level RNA remains informative for the share (.146 / .149).
* With external and control profiles already included, adding the adult H2AK119ub change after adult RNA, ATAC and H3K27ac changes adds .054 / .055 **between genes** for total versus .001 / .0003 for the share. Its extra value for within-gene total is .006 / .007. In contrast, adding all three activity changes last gives .120 / .132 between genes for the share. These quantities overlap with other predictors. Intronic nuclear RNA is an imperfect proxy for transcription, and resolution and coverage still differ across assays.

## What changes within an individual gene?

I used the late normal ChIP profile for illustration after seeing its higher predictive value. Compare the highest and lowest fifths of the available 5 kb positions within each gene. Mutant minus control in total modified CG is **+1.04 points in the higher-acetylation fifth and −0.68 in the lower**. The gap is +1.72 [1.58, 1.86]. It is positive by point estimate in 2,109/2,922 genes, above a point in 1,427 and below −1 in 335. The other 1,160 fall within those margins. All four pooled comparisons are positive. The analogous gap after ranking by P10 signal is +1.35. Changing from the P10 to the P20 selection increases the gap by +.37 [.31, .43]. These are different selections on the same animals.

In the same comparison 5hmCG falls by −.92 versus −1.27. Its share falls by −1.93 versus −1.31. **Here high normal acetylation predicts a larger share loss but a smaller loss measured among all CGs.** The higher-acetylation fifth has much less modified CG in adult controls (77.2% versus 87.2%). The difference in reference signal is 0.68 log₂ units on the offset scale.

Selecting a high–low pair at similar control total and 5hmCG at both ages leaves 1,079 or 1,083 genes, with held differences in total of +.34 and +.42. Tightening the match leaves just 468 or 490 genes. The differences are now +.02 [−.14, .18] and +.10 [−.07, .27]. Much of the attenuation occurs simply by limiting the genes. Before selecting the closest positions in those same genes, the gaps are +.46 and +.37. The P20 signal contrast drops to .23 and .23 in the final pairs. The adult ubiquitin change also differs by only −.04 and −.09 percentile points.

[Source contrasts](results/local_effects.tsv) · [Matched support and age comparison](results/local_checks.tsv) · [Which positions enter](results/selection_pairs.parquet). The normal ChIP signal predicts susceptibility. This comparison cannot show that acetylation has an additional causal role at fixed DNA chemistry or specify a P20 critical period. The two measures vary together in the population, and forcing one to be similar restricts the range of the other.

## A later check on this interpretation

The [same normal ranking applied to both scales](scale.md) exposes an exception. The adult 5hmCG gap narrows between genes but widens within the highest fifth. Matching on actual local H3K27ac largely removes the evidence for extra susceptibility of those genes. The [interactive viewer](../../synthesis/genes.html) includes all 2,922 genes.


---

# Study - Gene Contacts - Scale Methods

<!-- investigations/gene_contacts/scale_methods.md -->
# Reproducing the comparison across scales

[Results](scale.md) · [Analysis decisions](scale_plan.md) · [Grid and sample definitions](methods.md) · [Local gene viewer](../../synthesis/genes.html) · [Independent implementation](../../reviews/synthesis_scale_check/README.md)

## How to check the results locally

From a downloaded copy of `research/`, set TMPDIR to a writable scratch directory. Run in the [Python environment](logs/contrast_age.log) with NumPy, pandas, PyArrow, SciPy, h5py and Matplotlib. In the AWS workspace, sourcing [activate.sh](../../code/activate.sh) sets TMPDIR and the private Python path. For a full replay from distributed measurements, including the viewer, run

~~~bash
python -B synthesis/code/replay_scale.py --viewer
~~~

[Actual replay](../../synthesis/logs/reproduction_scale.log) · [Program](../../synthesis/code/replay_scale.py). The replay works in a new temporary directory. It copies the [four starting tables](results/scale_change_inputs.tsv), programs, and for the viewer the [annotation](../../results/core/genes.tsv.gz) and [chromatin tables](results/states.parquet). It checks the numerical outputs, including the independent reconstruction, against the distributed ones. For compressed text it compares the uncompressed contents. The other files, including the regenerated vector figure and HTML, matched byte for byte on the recorded versions. A different rendering library can affect byte identity without changing values. This procedure needs no external study downloads or access to the source laboratory. It does not reconstruct the upstream genome alignment.

## How the positions were chosen

Use the established [common-site 5 kb panel](methods.md#populations) on mm10 with the expanded artifact mask. Each interval is inside a nonoverlapping coding gene and contributes in at least one position of an equidistant Hi-C comparison. Use the intersection with the 2,922 genes in the [previous comparison](activity.md) that have at least six eligible positions and external RNA. The [sample key](../acquisition/results/libraries.tsv) includes four pools per genotype at P12 and in adults. Each bin has at least ten shared CGs measured in all 16 libraries. The share denominator is positive throughout this population. CpGs have equal weight within a bin. A gene mean averages the sampled positions of the gene, which can leave gaps. It is different from the gene-body fraction in the genome-wide differential analysis. No loop significance threshold, mutant chromatin response or DNA effect selected these bins.

**External references.** [Zhao et al.](https://doi.org/10.1038/s41556-026-02043-2) supplied the granule-cell control H3K27ac ChIP track for the main ranking. P20 means 14 days after P6 labeling. For the [Laas preprint](https://doi.org/10.64898/2026.05.05.722847) I used the P7 and P21 [mm10 ChIP and input BigWigs](../polycomb/results/laas_original_files.tsv). Their DNA methylation tracks have a different coordinate history. I measured mean per-base intensity over each complete interval, checking the file hashes and chromosome lengths against the [prior assay source record](../progression/results/independent_qc.tsv). I compared the block extraction with 684 interval summaries using the unzoomed BigWig statistics. [Source values](results/secondary.parquet) · [Queries](results/secondary_checks.tsv) · [Input hashes](results/secondary_inputs.tsv). Only one public sample record per track, no uncertainty from the ranking studies in the intervals below.

The main score is log₂(P20 mean + 0.05), inherited from [S10](code/reference.py). P10 and P14 follow the same convention. For the second study use log₂[(IP + 0.01)/(input + 0.01)] in each bin as in [progression](../progression/check_switch.py). I checked the IP and input ranks separately. For the laboratory ranking use mean adult control percentile at 5 kb from [states.py](code/states.py). Chromatin changes in these tables refer to the corresponding mutant minus control percentile points over the 71,200-position parent grid. Different marks and reference preparations need not have comparable signal scales.

**Weighting.** Rank genes on the average score. For the between-gene contrast average the highest and lowest floor(N/5) gene means separately, then subtract. For the within comparison, choose floor(n/5) sampled bins at each end of each gene's ranking, where n is that gene's count. The bin input order breaks cutoff ties. Compare the two tail means in each gene before averaging genes. The separate slopes are least-squares slopes either between means or with each gene's mean removed from both quantities, weighting each bin as 1/n. Each slope uses all positions in its eligible group. The primary fifth thresholds and the choice to subdivide the sample further preceded different stages of inspection. [Chronology](scale_plan.md).

* `shared` limits the within-gene comparison to genes in either extreme fifth. `long` requires at least twenty intervals. `many_CGs` requires at least 25 CGs per interval. `interior` requires at least 20 kb between bin midpoint and annotated gene start. Recheck the six-position rule. [Complete selection weights for the full cohort](results/scale_weights.parquet).
* For the [distribution across genes](results/scale_fifths.tsv), retain 584 in each extreme fifth and round interior cut positions to the nearest integer. Fifth 0 is the full set. In [the sample table](results/fifth_samples.tsv.gz) fifth −1 is the 2,338 outside the top fifth. There the size in bins gives the **total** in those genes before local tails. The [independent table](../../reviews/synthesis_scale_check/top_summary.tsv) gives the actual bin counts per tail. `per_CG` weights the same bin estimates by common CG count within each gene's tail. This still averages the bin-level share ratios.
* For [genes with similar local scores](results/scale_overlap.tsv), place high-tail and low-tail mean scores into joint cells using floor(score / width). For each group in a cell use the smaller group count as total mass, equally divided over the genes in that group. Normalize the resulting weights within each group. The `full`, `common` and `weighted` rows retain, respectively, all eligible genes, just those from cells representing both groups and the latter with weights applied. Effective N is the reciprocal of the sum of squared normalized weights. The gene rankings by P21 or adult RNA use the same local bins when the local score is P20. Expression is log₂(mean adult granule CPM + 0.5) from [Sepp et al.](https://doi.org/10.1038/s41586-023-06884-x). None of these balances fixes the entire exposure distribution or baseline DNA.

## Separating the two terms

M and H are percentages of all CGs typed as 5mCG and 5hmCG. S is their sum and F = 100 H / S. T includes all calls for modified CG, including a small proportion whose type was unresolved. For two libraries, write Δ for mutant minus control and mean for the midpoint of their two values.

~~~text
ΔH = mean(F) × ΔS / 100 + mean(S) × ΔF / 100
~~~

Apply this identity at each position, then average separately over positions, libraries and groups. In adults use each of the four sex-by-batch mutant and control contrasts. At P12 average the contributions over all within-sex choices of the two pools, giving equal total weight to each library. Those pairings do not add replication. The [independent reviewer](../../reviews/synthesis_scale_check/verify.py) instead changed each quantity in turn and averaged both orders.

For each group or signed contrast, calculate one value for each of 16 libraries. The primary P12 estimates fit a linear model with sex and genotype, with 5 residual degrees of freedom. Adult intervals use the four differences within sex and batch, with 3 degrees of freedom. Age interactions use independent stage variances with Welch–Satterthwaite degrees of freedom. These nominal t intervals reflect pooled-sample variability conditional on the selected positions and model. No age main effect separates assay release from biological age. The P12 labels do not define the same individuals as the adult labels.

The 95% genomic intervals use the population SD of all 19 chromosome omissions multiplied by √18 and the 97.5th percentile of t with 18 degrees of freedom. In the fifth summaries and frequency ratios I keep the groups fixed and renormalize after omitting a chromosome. For the joint limits I rerank after each omission. Ratio intervals use log ratios. The [sign table](results/scale_counts.tsv) counts positive, negative and combined directions in the full means and separately requiring recurrence in both adult batches. Ratios concern the frequency of a sign, including weak estimates and genes with unequal precision. Neither interval covers all exploratory choices or uncertainty in the definition of normal activity.

## What a common curve can fit

Take a measurement x at each 5 kb position in controls. Let w be high-minus-low weights with sum zero. Consider any nondecreasing curve g for which no gap increases in points. In sorted order, each successive increment of g is between zero and the corresponding increment of x. A constant part of g cancels.

The change in a weighted mean difference from one such increment equals the increment times the sum of weights **above** that cut. For a single contrast, the largest possible result takes the whole increment when the upper weight sum is positive and zero otherwise. This gives the integral of the positive part of the difference of survival probabilities. The minimum uses the negative part. Ties have zero increment. Both solutions are attainable by piecewise linear functions. I evaluated individual control pools and the mean of their position profiles. The separate [review implementation](../../reviews/synthesis_scale_check/verify.py) integrates over quantiles instead.

For two contrasts, use the same curve at both scales. Each cut permits a two-dimensional contribution (a, b) multiplied by any number between zero and one, where a and b are the between- and within-gene upper weight sums times the corresponding control increment. Fix the first sum to the measured mutant between-gene value. Reflect vectors with negative a about their endpoints and correct the starting point. Segments with a = 0 can contribute their positive b at no cost to the first constraint. Allocate the remaining required first-coordinate distance in order of decreasing b/a, splitting the last contribution if needed. If a lower ratio took an allocation instead, moving that allocation to the larger ratio could only improve the result. This gives the exact maximum. Reverse b for the minimum. Report an absent conditional limit if the first sum is already infeasible.

* [Primary calculation](code/scale_joint.py) · [All rows](results/scale_joint.tsv.gz) · [Omission intervals](results/scale_joint_range.tsv). `local=top` uses only the highest gene fifth for the within contrast but still compares highest and lowest fifths for the between contrast. `assignment=0` uses average profiles. 1–4 denote adult female batches 1–2 then male batches 1–2. The `interaction` field in the **joint range** table is within minus between at one age. In the main **scale change** table, `stage=interaction` always means adult minus P12.
* [Independent numerical checks](code/scale_bound_check.py). I checked both ends for all 16 pooled adult combinations against the constrained linear program and its separately implemented dual. The dual minimizes price times required between contrast plus the sum of positive values of b minus price times a. It sorts the other way and reads the frozen weights. A further 144 checks compare against direct linear programs in the transformed measurements on small, tied synthetic inputs. [Numerical agreement](logs/dual_check.log) · [Dual results](results/scale_dual.tsv) · [Interior point](logs/joint_ipm_nopresolve.log).
* These bounds apply to **measured** 5 kb scores. Merging or summarizing latent values before transforming them can change the attainable ranges. A function of both S and F, or one applied separately by cell or gene, belongs to a different class. A joint fit of two summary statistics would fall short of fitting a genome. Failure, in turn, cannot identify the molecular pathway. For an explicit gene-specific counterexample see the [independent assessment](../../reviews/synthesis_scale_check/README.md).

## Source files, stages and execution history

To rerun from the external tracks use a separate copy of the research directory plus the laboratory and public data in [S10 methods](methods.md#rebuild-the-analysis). Prepare the 5 kb study including the scale input. The additional four reference BigWigs are in `work/retained/polycomb/laas_bw/` and identified by their [public accessions](../polycomb/results/laas_original_files.tsv). For the reviewed outputs use [the new program versions](code/) with the same sources. From the workspace root the stage commands are

~~~bash
source research/code/activate.sh
cd research/investigations/gene_contacts
bash code/run.sh new_reference code/secondary.py
bash code/run.sh new_contrast code/scale_change.py
bash code/run.sh new_fifths code/scale_strata.py
bash code/run.sh new_counts code/scale_counts.py
bash code/run.sh new_support code/scale_support.py
bash code/run.sh new_joint code/scale_joint.py
bash code/run.sh new_interior_check code/scale_ipm.py
bash code/run.sh new_dual_check code/scale_bound_check.py
cd ../../synthesis
bash code/run.sh new_figure code/contrast_figure.py
bash code/run.sh new_genes code/explore.py
bash code/run.sh new_browser code/explore_test.py
~~~

[Reference log](logs/secondary.log) · [Rankings and means](logs/contrast_age.log) · [Fifths](logs/strata_age.log) · [Recurrence](logs/recurrence.log) · [Matching](logs/overlap.log) · [Joint](logs/joint_age.log) · [Reviewer](../../reviews/synthesis_scale_check/README.md#audit-and-reproduction). The first joint and interior-point code is available in revision `5633c45`. The first [interior-point check](logs/joint_ipm.log) was interrupted with status 143 after eight successful subproblems. No output table came from that run. Skipping HiGHS presolve for this already reduced linear program greatly shortened the calculation. The [completed check](results/scale_ipm.tsv.gz) agreed on all rows with the original run using presolve. Minor cleanup of the ranking code removed an unused argument and a dictionary mutation. The [isolated run](../../synthesis/logs/reproduction_scale.log) reproduced all tables.

[Figure code](../../synthesis/code/contrast_figure.py) · [Source hashes](../../synthesis/data/contrast_sources.sha256) · [Gene viewer builder](../../synthesis/code/explore.py) · [Browser test](../../synthesis/code/explore_test.py) · [Result](../../synthesis/logs/genes_read.log). Browser tests use Firefox with a local throwaway profile and no web server. Embedded bin observations retain their full input precision. Scores for display use single precision. I checked all source values and inspected both desktop and narrow layouts.
