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
