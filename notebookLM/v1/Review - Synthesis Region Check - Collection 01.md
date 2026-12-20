# Review - Synthesis Region Check - Overview

<!-- reviews/synthesis_region_check/README.md -->
# One regional response with fixed proportions misses the data

**Across the same stretches of genome, different measurements distinguish how much CG is modified and what fraction of it is hydroxymethylated.** The male pilot EM-seq change in protected CAC tracks total modified CG in separate female DNA samples. The juvenile Hi-C compartment change tracks the adult female 5hmCG share. In most regions with the largest CAC increases, total CG rises and its 5hmCG share falls. These results support two useful descriptions of the phenotype. A single biological perturbation could still produce both.

[Regional study](../../investigations/discordance/regional.md) · [Question and prior evidence](plan.md) · [Independent checks and methods](methods.md) · [Results](results/)

![Adult female mutant minus control DNA across the same 85,645 bins ordered by male pilot change in CAC or P13 compartment change](results/profiles.png)

[PDF](results/profiles.pdf) · [SVG](results/profiles.svg) · [Figure values](results/figure.tsv) · [Code](code/plot.py). The two ordering measurements come from animals outside the female DNA pools. They refer to the same 25 kb regions. CAC and CG occupy different cytosines. In the right column, a higher PC1 difference means movement toward A. A region can move toward A without switching compartment.

## A restricted explanation fails

Suppose a single scalar describes the response at each region. Its consequences for total modified CG and for 5hmCG share are each proportional to that number with a constant offset. Under this model, noisy measurements of CAC and PC1 should favor the same DNA response in the same proportions, provided the DNA errors are uncorrelated with either predictor. The prediction does not require independent errors between 5hmCG share and total. Both use the same evoC counts.

| Across 85,645 jointly supported 25 kb bins | Pearson r with female Δtotal CG | Pearson r with female Δ5hmCG share |
|---|---:|---:|
| Male pilot EM-seq ΔCAC | .392 | .009 |
| P13 ΔPC1 | .037 | .439 |

The [determinant](results/response_rank.tsv) of this two-by-two table measures departure from proportionality. The model predicts zero. The observed value is **.172**, with a chromosome jackknife interval of .160 to .184. The 19 individual autosomes give [.111 to .215](results/response_rank_chrom.tsv). Replacing the share with the fraction of all CG classified as 5hmCG gives .172 as well. Subtracting local megabase means gives .160 for the first comparison. Substituting the change in H2AK119ub fragments for the EM-seq response gives .216. These are overlapping sensitivity checks on the same Bap1 study.

**The extent of separation depends on the starting state.** In a band of control DNA with 80–90% total and 5–15% share, the combinations that were weak above show substantial correlations too. Screening on one female control batch and evaluating the other gives r = .19 for CAC with share and .21 for PC1 with total in each rotation. The two determinants remain positive, .087 in 27,298 bins and .084 in 28,086 bins. Each held female batch has one pool per genotype. Selection can change the correlations. The [model and its assumptions](methods.md#a-test-of-proportional-responses) leave open varying sensitivity to a single perturbation, nonlinear relationships, cell composition effects and correlated technical errors.

## What the almost zero correlation conceals

The lower left panel bends down at the upper end. Female Δ5hmCG share averages −0.84 points at the 5th–10th percentiles of the male CAC change and −0.42 at the 85th–90th. It falls to −1.89 in the top 1%. In that last group the mean share is already high in controls (20.86%). A rise in typed modified CG can lower the share at constant 5hmCG. Here the 5hmCG mean also falls.

| In the top 857 of 85,645 bins by male pilot EM ΔCAC | Mean change | Chromosome interval |
|---|---:|---:|
| Female total modified CG, points | +3.96 | +3.56 to +4.37 |
| Female 5mCG, points | +4.49 | +3.86 to +5.12 |
| Female 5hmCG, points | −0.53 | −0.82 to −0.24 |
| Female 5hmCG share, points | −1.89 | −2.38 to −1.40 |
| Adult relative H2AK119ub, log₂ | +1.04 | +0.98 to +1.10 |
| Adult local nuclear RNA, log₂ | −0.34 | −0.40 to −0.27 |
| P13 PC1 | +0.018 | −0.005 to +0.040 |

[All percentiles and contributions to Pearson r](results/quantile_means.tsv). The near-zero correlation reflects cancellation. The top 1% alone contributes −.029 to the final r of +.009. Its direction agrees between female batches. This is a selected tail of a noisy predictor. It does not define a natural cutoff for DNA biology. When sorting by chromosome organization instead, the lowest and highest 1% of P13 ΔPC1 give mean female share responses of −3.61 and +1.01 points, while mean total responses are −0.05 and +0.28. The [group definitions](results/figure.tsv) depend on which predictor orders the bins.

**Does this combination occur in the same bins?** In the [post hoc sign check](results/signs.tsv), 581/857 (67.8%) have higher total and lower share, compared with 17,489/84,788 (20.6%) elsewhere. The prevalence ratio is 3.29 [3.06, 3.53 over chromosomes]. Only 15/857 have the reverse signs. Applying the joint rule separately to each of the two female batches gives 494/857 (57.6%) meeting it in both, compared with 10,366/84,788 (12.2%) elsewhere, a ratio of 4.71 [4.34, 5.12].

Much of this difference concerns total modification. The total estimate is positive in 832/857 versus 31,090/84,788 bins (2.65 [2.58, 2.72]). The **5hmCG fraction itself** is lower in 482/857 (56.2%) versus 51,295/84,788 (60.5%) elsewhere, a ratio of .93 [.86, 1.01]. A lower average and a smaller share therefore do not establish a greater prevalence of 5hmCG loss. Signs refer to point estimates without a significance screen. Total and share are calculated on overlapping counts.

The [rank correlation](results/metric_sensitivity.tsv) of merged deep ΔCAC with female Δshare is .192 versus Pearson r = .002. Allowing curvature in the [held-chromosome predictions](results/shape_gains.tsv), deep CAC adds .0407 to Q² for female share and .3579 for total over a constant predictor. With regional histones, RNA, accessibility, PC1 and other covariates already in the model, these gains are .0038 and .0939. The corresponding conditional numbers using only the male pilot EM measurement for CAC are .0009 and .0205. The CAC changes carry more information about total CG than about the share even when the model can accommodate curvature.

## Distinguishing RNA levels from RNA changes

In all 86,553 eligible bins, I refitted the [regional linear model](../../investigations/discordance/regional.md#what-each-measurement-adds) using independent code, then varied which RNA measurements it received. This part uses both male and female evoC pools.

| Adult DNA outcome | Added PC1 changes with no RNA | With RNA levels and counts | With RNA levels and changes |
|---|---:|---:|---:|
| Total modified CG | .0104 | .0092 | .0134 |
| 5hmCG share | .0368 | .0383 | .0100 |
| Protected CAC | .0127 | .0114 | .0133 |

[All models](results/model_gains.tsv) · [Predictors](results/variables.tsv) · [Individual chromosomes](results/refit_chrom.tsv). Numbers are gains in Q² from adding both age-specific PC1 contrasts. The H2AK119ub increment for total is similar across these three specifications (.0316, .0323, .0299). Adding the ten RNA change terms to a model that already contains RNA levels and PC1 adds .0742 for share, .0144 for total and .0033 for CAC. This restricts the original comparison in which removal of the whole RNA group removed levels and changes together. The shared information with PC1 for share largely concerns the changes. Relative nuclear abundance, RNA processing, cell state and compartment organization can all covary. These results cannot order the events. The [earlier RNA work](../../investigations/contacts/cg_response.md) uses different features, units and masks.

## Could shared animals or the unusual WGBS control explain this?

The deep tracks and adult evoC reuse the same [24 donor mice](../../investigations/cohorts/README.md). The early and adult H2AK119ub terms together improve total CG prediction by .0299 without the deep CAC change and .0024 with it. In the 85,645 pilot-supported bins, the corresponding comparison between male pilot DNA and female adult DNA is .0266 without the two pilots and .0154 with them. Including their CC changes instead gives .0266. Lower precision of the pilot measurements, donor overlap in the deep data or biological differences among cohorts could contribute to the attenuation gap.

The two pilot chemistries use the same four males. Their joint increment for female total CG is .0246. Removing the [anomalous control 3139](../../investigations/noncg/technical.md) from WGBS gives .0230, and removing it from both pilots gives .0166. Removing both H3K36 measurements from the original model gives .0263. Adding control DNA levels from a separate female batch yields .0219 for total and .0004–.0006 for share in each of the two batch rotations. [Model details](results/model_gains.tsv). Different chemistry and disjoint donors address specific biases. They leave genomic confounding, selection of sites measured in all libraries and unknown shared cell states.

## Verification and proposed register entry

All 66 primary and disjoint gains I refitted matched the [original estimates](results/refit_checks.tsv) within 1.2 × 10⁻¹⁵. From retained components, I recovered all 4,214,256 regional CG means, 322 rank correlations, both PC1 changes, local RNA and raw histone contrasts, the Opus map summaries and the DNA result at the 427 strongest eligible H3K27me3 regions. [Targeted direct CAC reads](results/cac_recount.tsv) and [all external checks](results/external_checks.tsv) support direction and coordinate assignment. [Methods and scope](methods.md) distinguish refitting from summarizing stored losses. These are checks of the calculation, with no new biological cohort.

**Proposed S4 follow-up.** After seeing the primary regional associations, test whether noisy linear measurements of one response with fixed loadings could suffice. Male EM ΔCAC and P13 ΔPC1 show different associations with adult female total and share (determinant .172 [.160, .184]). Dependence on starting DNA state and the curved ΔCAC–share relationship qualify any claim of independence. In the top 1% of male ΔCAC, female total rises 3.96 points while share falls 1.89. Most additional PC1 information for share overlaps RNA changes. This constrains proportionality and does not identify the number of causal mechanisms. [Decision record](plan.md) · [All tests](results/) · [Scripts](code/)


---

# Review - Synthesis Region Check - Methods

<!-- reviews/synthesis_region_check/methods.md -->
# Recount and independent fits

[Main review](README.md) · [Prior considerations and order of tests](plan.md) · [Regional study](../../investigations/discordance/regional.md) · [Study preparation](../../investigations/discordance/reproduce.md)

## Assays, units and provenance

All genomic coordinates are mouse mm10 zero-based half-open 25 kb autosomal bins. The [supplied panel](../../investigations/discordance/results/regional.parquet) starts from 87,797 bins with usable scores at both ages in the previous Hi-C analysis. I required at least ten jointly covered CpGs and 50 jointly measured CACs and excluded every bin touching the [mask](../../investigations/discordance/results/mask.tsv.gz), including the expanded chromosome 8 region. This reproduces the 86,553 eligible bins. Further restricting to available pair means for CAC and CC in each pilot chemistry leaves 85,645 bins. The contrast is mutant minus control in every assay.

* [The donor join](code/shared.py) checks [library offsets](../../investigations/acquisition/results/libraries.tsv) against [experimental conditions](../../manifests/evoc_samples.tsv), all 24 [adult donor IDs](../../investigations/cohorts/results/deep_EM_evoC.tsv), the condition, sex and batch of each 3-mouse pool, and [pilot alignment sex indicators](../../investigations/noncg/results/sex_and_overlap.tsv). Pilot mice 3139 and 3200 are controls, 3391 and 3201 mutants. They enter both pilot chemistries. One animal also enters each adult male pool of the deep EM and evoC assays. The four female outcome pools contain twelve other mice. P13 PC1 comes from juvenile libraries, three per genotype. The adult response of H3K36 comes from donors in adult DNA batch 2. The principal H3K36me2 comparison omits one pair following the [index conflict](../../investigations/cohorts/README.md). Some other assay relationships are incompletely known. The sex separation applies to the tested DNA predictor and DNA outcome.
* [The external check](code/sources.py) verifies the original HOMER column labels, each mean and both signed contrasts against the six library values at each age. It verifies every reference CG on the grid and uses the retained 16-library integer [count arrays](../../investigations/counts/methods.md) along with the earlier coverage grid to require support in all 16 libraries. For each genotype, each animal pool first contributes a per-bin mean of equal-weight CG fractions at the common positions. A CG with modified and unmodified counts S and C uses S + C as denominator. The 5mCG numerator M and 5hmCG numerator H sum to at most S. T includes all S, while share is the ratio of bin mean 5hmCG to mean typed modification (5mCG + 5hmCG). Library fractions are on a 0–100 scale. Separate sums and interval lookups recovered all 4,214,256 M, H and T entries (87,797 × 16 × 3). Maximum error was 2.63 × 10⁻⁹ percentage points. [Errors and counts](results/external_checks.tsv) · [External inputs](results/source_files.tsv) · [Source hashes for the large EM files](../../investigations/contacts/results/deep_files.tsv)
* For CAC the control and mutant tracks are compared at common positions within each pair. In the pilots those are the four ways to choose one of two controls and one of two mutants. The combined deep tracks use the intersection of the two genotype tracks. I independently searched both orientations of the reference sequence with a regular expression, then queried the BigWigs directly in five equally spaced eligible bins per chromosome (by sorted bin index). This recovered the published [deep and pilot EM changes](results/cac_recount.tsv) for 95 bins and the pilot WGBS changes at 45. Direct WGBS checks were restricted to chromosomes 1–9 given the known [BigWig ordering problem](../../investigations/noncg/code/pilot_extract.py). WGBS for the other chromosomes uses the prior UCSC extraction. I verified all pilot CAC and CC means against the retained four-pair [input](results/source_files.tsv). [Omitting control 3139](results/pilot_omission.parquet) leaves a single control against two mutants, with the same combination rule. Estimates of regional differences from these assays are more defensible than an absolute global change given [conversion uncertainty](../../investigations/noncg/technical.md).
* [The portable check](code/estimates.py) reconstructs principal fragment contrasts and levels from the [25 kb counts](../../investigations/discordance/results/grid_counts.parquet), [sample table](../../investigations/discordance/results/marks.tsv) and [readable depths](../../investigations/discordance/results/marks_qc.tsv). It averages log₂ counts per million after adding half a count, weighted equally by collection date for each stage and mark. Adult ATAC omits ATACmut1 and ATACctrl1. RNA change averages [log CPM](../../investigations/contacts/results/rna_bin_logcpm.tsv.gz) over seven adult mutant libraries and subtracts the mean over seven controls. The larger RNA group includes early, nearby and gene-level measurements from the [study mapping](../../investigations/contacts/code/rna_map.py). RNA reflects nuclear abundance. Differential transcription rates themselves were not measured.
* Equal-weight averages of the four [Opus date profiles](../../investigations/ub_composition/specific/results/regional_maps_1mb_by_date.tsv.gz) were linked by chromosome and integer megabase index to the 25 kb panel, with ≥200 kb of quiet territory, no listed Cre block in the megabase and ≥20 valid bins. I checked the two 25 kb populations, the wider map and the within-megabase associations using SciPy rank correlations, and all five fifths for 18 quantities. I also joined the [H3K27me3 grid](../synthesis_contacts/data/grid.tsv.gz) independently and recovered the changes in total, share, M, H and CAC in 427 out of 430 most strongly marked regions. [322 rank correlations](results/correlations.tsv) · [Test counts and maximum errors](results/portable_checks.tsv) · [Local inputs](results/portable_files.tsv)

## A test of proportional responses

For predictor vector X and DNA outcome vector Y consider the following model across locations j, with fixed vectors a, b, u and v. Errors can be correlated within X, or within Y. They have zero covariance with the scalar response z and zero cross-covariance from X to Y.

```
X(j) = a + u z(j) + error_X(j)
Y(j) = b + v z(j) + error_Y(j)
Cov(X, Y) = Var(z) u vᵀ
```

For any two predictors and any two outcomes, this matrix has rank at most one. Standardizing rows and columns to obtain Pearson correlations preserves rank, so the determinant of each 2 × 2 submatrix must be zero. This implication would also hold with a nonlinear predictor of z if the two outcomes retained fixed linear loadings on z and their residuals were uncorrelated with X. Shared state heterogeneity, nonlinear outcomes, measurement biases common across assays and cell mixtures can violate it. A fitted failure here cannot count the causal processes. Conditioning on baseline state can also induce associations.

[Implementation](code/rank.py) · [Correlation matrices and determinants](results/response_rank.tsv) · [Each chromosome and its omission](results/response_rank_chrom.tsv). I used the same 85,645 bins in every all-genome evaluation. The main X pair is the adult male pilot EM change in CAC and P13 PC1 change. Y is the adult female change in total CG and 5hmCG share, calculated from two pools per genotype. I repeated the calculation with 5hmCG or 5mCG as the second outcome. The [plan](plan.md) describes the alternative assays and screens. Within-megabase comparisons keep megabases with at least 20 pilot-eligible bins, then subtract each megabase mean from every variable. This step does not use the Opus map. The baseline screen uses bins with 80–90% total CG and 5–15% 5hmCG share in the named control source. Male controls overlap the pilot. Screening in the opposite female batch avoids overlap with either the female outcome or pilot. Single-batch female comparisons have one control and one mutant pool. These are sensitivity analyses with overlapping inputs.

I used chromosome-specific cross-products and verified each full matrix against a direct NumPy correlation. For 19 chromosomes the genomic intervals are the full estimate ± t₀.₉₇₅,₁₈ × √18 × population SD of the 19 delete-one estimates. Whole-chromosome omission captures some genomic heterogeneity. None of these genomic intervals measure uncertainty in effects across future animals, allow arbitrary dependence between chromosomes, or adjust for the exploratory search.

## Predictive comparisons

For the ridge model I used the archived [predictor lists](../../investigations/discordance/results/model_terms.tsv) and independently fit [scikit-learn models](code/models.py). Each autosome is held out once, with a training-only standardization, matched penalty 0.02 times the number of training bins and unpenalized intercept. I used the same definitions of change, timing and measured-fraction outcomes as the original. In each comparison I summed the squared prediction losses over the 19 disjoint test chromosomes and divided by the sum of squared deviations from the full population outcome mean. The gain is the loss reduction on this scale (ΔQ²). Jackknife summaries of the held-out losses retain fitted models and the reference mean, as in the original. [Prediction gains](results/model_gains.tsv) · [Fold losses](results/refit_chrom.tsv) · [Predictor lists](results/variables.tsv) · [Agreement](results/refit_checks.tsv)

The RNA group removes 23 features together, including abundance, changes, gene and neighborhood summaries, and products. In the sensitivity labeled RNA levels, I removed the ten change features and their products, retaining expression levels, counts, and their transformations. Levels include information from both genotypes. Developmental contrasts include controls. Measured responses are simultaneous regressors, with no assumption about causal order. The primary PC1 group includes both P13 and adult changes. Models retain PC1 averages. The H2AK119ub group includes both P12 and adult log fragment contrasts and retains both average levels. The additional baseline check adds measured total and share from the control pool in the other female batch. Original refits and new comparisons use precisely the variables shown in the [model definitions](results/variables.tsv).

The [aggregate tests](results/portable_checks.tsv) separately recover all 3,018 linear, 62 tree and 156 disjoint comparison summaries from the primary study's saved fold losses. I did not train new trees.

## Curvature and plotted values

The [metric check](results/metric_sensitivity.tsv) exposed the discrepancy between Pearson and Spearman associations with the 5hmCG share. For the [follow-up](code/shape.py) I divided all 85,645 bins into groups of 5 percentile points, splitting the two ends into 1% and 4% for each source of CAC information. I retained ties using average ranks. Contributions to Pearson r are sums of products of the two population-standardized variables in each group, each divided by 85,645. The contributions sum to r. These estimates reflect shared marginal distributions. A group's contribution is different from its own correlation. [All groups](results/quantile_means.tsv)

For each of the 19 held chromosomes, I fit ordinary least squares models of the female DNA response. The reference model used a constant or a linear combination of the same predictors as the full primary regional fit without CAC. I then added a linear term in the change of protected CAC and finally seven slope changes at its training percentiles 1, 5, 25, 50, 75, 95 and 99. Specifically, for each knot k I added max(ΔCAC − k, 0). Keeping terms unpenalized here allows comparison of exactly nested linear spaces. This fit differs from the previous ridge models. [Q² gains](results/shape_gains.tsv) · [Training thresholds](results/training_knots.tsv) · [Losses](results/shape_chrom.tsv)

The [figure](results/profiles.pdf) uses similar groups formed separately from the male pilot EM ΔCAC and P13 ΔPC1. The [plot script](code/plot.py) independently verifies each male EM group's size, female DNA mean and intervals against the quantile calculation. Its group x positions are the midpoints in percentile units. The circles and squares have a horizontal offset of 0.45 percentile for visibility. Each plotted mean gives equal weights to female batches 1 and 2. These plotted female contrasts use no pilot donor. Correlations are computed over individual bins, with no bin grouping in the correlation calculation. The [figure values](results/figure.tsv) include exact predictor ranges for both axes and group sizes. I inspected the rendered preview and the final PDF after clarifying the units. [Plot log](logs/plot_units.log)

## Signs behind the reported means

After seeing the upper 1% in the figure, I selected the same 857 bins by male ΔCAC and used [female CG point estimates](code/signs.py) to count strict positive or negative differences without statistical thresholding. I counted signs of the two-batch average, of each batch separately and agreement of both batches in individual bins. In the [sign results](results/signs.tsv), `second` is either share or H, with H the 5hmCG fraction of all CG. Prevalence ratios compare the selected upper 1% to the remaining 84,788 bins. I held the selected bin list fixed during chromosome omission and used log-scale omission error for ratios. These genomic estimates describe an exploratory, unadjusted association. Selection, measurement precision and the dependence of share on both chemical fractions affect their meaning.

## Reproduction

Run from the workspace root or an equivalent relocated copy containing the research directory. The replay needs the private [environment](../../environments/), or matching packages as listed in the logs. Use an output directory with no existing replay results and new log labels. The wrapper sets temporary storage in the private work tree, creates no external connections and refuses to overwrite logs or results.

```bash
source research/code/activate.sh
out="$WORK/scratch/synthesis_region_check/review_copy"
cd "$RESEARCH/reviews/synthesis_region_check"
bash code/run.sh estimates review_copy "$out"
bash code/run.sh rank review_copy "$out"
bash code/run.sh models review_copy "$out"
bash code/run.sh shape review_copy "$out"
bash code/run.sh plot review_copy "$out"
bash code/run.sh signs review_copy "$out"
```

The six portable stages use the existing research folder, including the omission matrix and original plot reference tables in this review. The [comparison script](code/check.sh) runs the same six stages in a clean output location and compares all 19 regenerated files against the distributed results. Use `bash code/check.sh other_label` with a fresh label for that option. The [first replay](logs/check_replay.log) covered the initial 18 products. The [final replay](logs/check_checked.log) includes the sign counts. To reproduce the input check and regenerate that matrix separately, use the external files listed in [the inventory](results/source_files.tsv) and run `bash code/run.sh sources review_copy "$out"`. Set `WORK`, `REPOS`, `LAB_RS` and `RESEARCH` to override input roots. The original read-only Hi-C root is `/data2/rs_256`. Source reconstruction depends on the earlier [cell and assay processing](../../investigations/discordance/reproduce.md) and [pilot preparation](../../investigations/noncg/METHODS.md). A replay in a new output directory reads the distributed omission matrix from this review. Compare the regenerated matrix by decoded values if the Parquet encoding differs. [Logs](logs/) contain timestamps, settings, source identities, exit statuses and checks. The wrapper grew to include the shape, figure and sign stages. Earlier versions are retained for [initial calculations](logs/run_pre_shape.sh.source), [shape](logs/run_pre_plot.sh.source) and [plotting](logs/run_pre_signs.sh.source). The initial [plan](logs/plan_initial.md.source), [addition before refitting](logs/plan_models.md.source) and [addition before curvature checks](logs/plan_shape.md.source) are preserved. No random simulations were used.

Use `bash code/verify.sh` to check source and output hashes, the figure data, links and job statuses without refitting. This [release check](logs/verify.log) requires the supplied results and logs and `pdftotext`. The [portable replay](logs/check_checked.log) reproduced all 19 outputs byte for byte in this environment. The four other outputs describe the external source audit.
