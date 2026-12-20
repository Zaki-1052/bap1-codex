# Study - Acquisition - Broader Match

<!-- investigations/acquisition/broader_match.md -->
# Can other normal measurements account for the difference?

**Much of the six-point contrast is shared with the normal maturation program.** Matching the adult control DNA endpoint in the Ferguson data leaves a large difference in the adult Bap1 response. Matching several additional normal measurements from independent mice substantially reduces that contrast. In one subset with good reference accessibility data the remaining estimate is small and uncertain.

This qualifies the [main result](README.md). An endpoint in one experiment can leave information about its normal history in many other measurements. The data support different outcomes at similar adult DNA levels. They do not establish a separate causal effect of methylation history, independent of the chromatin that changes with it.

## Comparable groups at successive levels of detail

I kept the finer groups used for the [matched figure](figures/age_response.pdf) and added a requirement of usable measurements in all the additional assays used in each panel. A comparison can give unequal mean acetylation in two groups that were closely balanced for both measured forms of DNA modification. I therefore reweighted regions while maintaining the same distribution of the fine DNA matching strata in each group. Each row below includes the matching information above it. The last two rows of the first table distinguish the controls from the genotype effects in the chromatin data.

All reported differences are **normal-loss minus normal-gain regions**, for the mutant-minus-control difference in adult modified CG. Intervals are 95% chromosome jackknives with the fitted weights fixed. The support column gives the lowest effective number of locations in the smaller arm across the eight assignments.

| Information added | Difference in adult response, points | Minimum effective size |
|---|---:|---:|
| Matched control DNA, restricted to covered positions | +6.45 [5.99,6.91] | 5,889 |
| Sequence, repeat, distance and annotation | +6.47 [5.94,6.99] | 5,341 |
| Seven-week cerebellar WGBS and TAB | +4.79 [4.26,5.32] | 3,603 |
| Both measurements at 79 weeks | +2.99 [2.44,3.55] | 3,135 |
| Normal acetylation, P7 and P60 plus P10, P14 and P20 | +1.45 [0.89,2.01] | 1,614 |
| Early lab control chromatin | +1.32 [0.62,2.03] | 1,350 |
| Adult lab control chromatin | +2.12 [1.38,2.86] | 1,195 |
| Adult chromatin changes | +3.45 [2.73,4.18] | 1,157 |

[All stages and outcome measurements](results/history_adjustments.tsv.gz) · [Per-assignment results](results/history_by_pool.tsv.gz) · [Every support check](results/history_support.tsv). With normal acetylation and both external DNA ages balanced, the two normal age changes in the lab still differ by 45.10 points. The held-out adult controls differ by −0.04 points in total and −0.62 in 5hmCG. The remaining adult response gap is +0.45 points for 5mCG and +0.98 for 5hmCG. In the original comparison those were +3.34 and +3.11.

The rise back to +3.45 after balancing adult chromatin changes deserves caution. The assay responses could be downstream of Bap1 loss, or influenced by the same unmeasured state differences. Matching the amount of change in each can amplify differences in other features, and the target population changes. A drop or increase across rows is **not a mediated fraction**. The correspondence between normal accessibility, turnover of DNA modification and acetylation is biologically interesting even if the individual effects cannot be isolated.

### Independent accessibility, RNA and Hi-C

A separate subset required an overlapping candidate element in the [normal cell atlas](../lineage/README.md). On this support the control-DNA comparison alone gives +6.79 [6.28,7.31]. Through matching early control chromatin as above it gives +0.84 [−0.24,1.92]. Balancing the external granule-lineage accessibility measurements as well gives +0.72 [−0.63,2.07]. Effective sizes fall to at least 353 and 394 per arm. The residual could be small. We cannot establish absence of a relationship.

In a different subset with regional measurements, both control levels and changes in bulk Hi-C PC1 and nuclear RNA are available. Adding those six quantities to the local adult measurements and changes moves the comparison from +3.51 to +3.57. That specific adjustment gives little indication of additional explanation by PC1 or RNA. Other contact patterns, nonlocal partners and intragenic transcription are separate questions. See [regional and RNA tests](../contacts/cg_response.md).

## Methods and checks

[Prediction chronology](predictions.md#does-developmental-direction-predict-the-response-beyond-other-molecular-profiles) · [Construction of covariates](covariates.py) · [Joint analysis](integration.py) · [Weighting](stratified.py).

I restricted the common panel to positions clean over 4 kb, with at least three shared dyads covered at depth three or higher throughout the He assays and with complete measurements for the selected variables. The two supplementary panels add their own coverage requirements. For each assignment the original stratum is defined by calibrated control adult total, adult 5hmCG and absolute developmental span. No tested lab DNA measurement enters calibration. After each restriction I recompute the minimum number of sites in either direction per stratum. This is the initial total weight for each arm in that stratum.

I fitted a logistic model of loss versus gain with one intercept per retained stratum and common standardized slopes for the named covariates. Within each stratum each initial weight is multiplied by the predicted probability of the opposite arm. The intercept score equations imply equal stratum mass between arms. A ridge of 0.0001 only on the slopes aids numerical stability. `stratified.py` implements a Newton update that eliminates the diagonal intercept block. I checked it against the explicit weighted binomial GLM implementation in statsmodels on four generated datasets without the small penalty. Maximum absolute weight disagreement was below 2 × 10⁻¹³. This checks numerical implementation. It does not validate the choice of controls. The fits on study data store residual imbalance, maximum weight, number of occupied strata and effective sizes.

The normal controls include sequence and annotation, WGBS and TAB at both He et al. ages, [normal acetylation](../nuclear/history.md), P12 control signals for H3K27ac, H3K27me3 and H2AK119ub plus an early reference for H3K4me3, and the adult H3K4me3, ATAC, H3K27ac, H3K27me3, H3K27me1, RING1B, H2AK119ub, H3K36me2 and H2A.Z controls. For H3K27me1 I use the four genotype-matched libraries per group and for H3K4me3 the comparable three. The H2AK119ub, K36me2 and H2A.Z measurements here use numbered relative signal tracks. They remain subject to [the original alignment mask](../masking/README.md). The current chromatin responses and coverage measurements should not be interpreted as independent assays of enzyme activity.

After [preparing the profiles](reproduce.md#additional-covariates), run the following.

~~~bash
source research/code/activate.sh
d="$RESEARCH/investigations/acquisition"
"$PY" "$d/stratified.py"
"$PY" "$d/integration.py"
~~~

[GLM verification](../../logs/acq_balance_check.log) · [Execution](../../logs/acq_history_adjustment.log) · [What changes with the external controls](outside.md).


---

# Study - Acquisition - Outside

<!-- investigations/acquisition/outside.md -->
# An assay check in four shared mice and a comparison with normal cerebellum

**The same direction of the adult genotype contrast recurs in the laboratory's shallow WGBS data.** After matching normal control endpoints in the evoC study, the difference between normal-loss and normal-gain regions was +6.48 points by evoC. The same comparison was +6.69 and +5.81 in two WGBS pairs.

A separate study raises an important qualification. The two groups that we matched on adult control chemistry differ in another laboratory's whole cerebellum at seven weeks, then converge at 79 weeks. Similarity at the selected control endpoint need not extend to another age, dissection or measurement method.

[Overview](README.md) · [Chromatin and WGBS plot](figures/marks.pdf) · [Individual sample results and support](results/outside_splits.tsv.gz) · [All estimates and intervals](results/outside.tsv.gz) · [Methods](methods.md#external-data)

## How much of the result recurs with a different assay?

The pilot WGBS data are shallow, particularly in the second pair. I required both genotypes to have counts at each included CpG. One common position suffices for a tile. Only some windows are covered by this check. Effects are adult mutant minus control in percentage points. The number in parentheses is the range of eligible windows over available split assignments for that assay. Pilot estimates average two P12 selections. The corresponding adult reference uses the batch that contributed **neither pilot donor in that pair**. The evoC figures for the first six rows use all common evoC dyads, regardless of pilot coverage, and average four assignments.

| Window set | evoC | WGBS pair 1 | WGBS pair 2 |
|---|---:|---:|---:|
| Normal gain, clean flanks | −1.65 (80,315–84,860) | −1.63 (40,969–41,624) | −0.35 (12,134–12,280) |
| Normal loss, clean flanks | +8.09 (15,601–16,400) | +5.62 (7,814–7,826) | +10.35 (2,105–2,127) |
| Gain with both RING1B and H3K4me3 increases | −10.01 (3,158–3,295) | −10.95 (1,610–1,630) | −3.80 (489–491) |
| Gain with neither increase | −0.69 (58,692–62,213) | −0.59 (29,923–30,429) | +0.30 (8,891–8,994) |
| Gain with lower H3K27ac | +6.62 (7,114–7,250) | +5.38 (3,583–3,708) | +6.27 (1,043–1,078) |
| Loss with lower H3K27ac | +17.99 (2,952–3,075) | +17.54 (1,478–1,501) | +19.56 (404–415) |
| Matched normal gain | +1.38 (14,213–17,207) | +0.66 (6,913–7,736) | +3.61 (2,007–2,272) |
| Matched normal loss | +7.85 (7,849–8,517) | +7.34 (3,964–3,983) | +9.42 (1,088–1,123) |

[Matched control effects](results/calibrated.tsv) · [Chromatin thresholds](results/reach.tsv.gz) · [Chromosome intervals and raw pilot effects](results/outside.tsv.gz). The matched loss-minus-gain intervals are [4.69,8.69] and [−0.44,12.07] for WGBS. They condition on each measured pair. They do not quantify between-mouse variability. Requiring at least one covered site in a region with sparse WGBS can give very noisy estimates for single windows.

The original [early-only RING1B summits](../valleys/README.md) give −17.56 [−27.64,−7.47] at 73–74 covered sites in pair 1 and −21.66 [−49.85,+6.53] at only 17–19 sites in pair 2. At the corresponding below-cutoff RING1B sites the estimates are −8.19 and +0.32, respectively. A directional check is reasonable. Strong evidence for a difference between these already small groups would require better coverage.

The four male pilot animals have identifiers 3139 and 3391 in batch 1, and 3200 and 3201 in batch 2. All four contributed to adult evoC pools. [Animal crosswalk](../cohorts/README.md). The WGBS and evoC numbers reflect different assays and, in part, the same animals. Agreement cannot count as biological replication of the mutation in another cohort. WGBS also cannot confirm the separate 5mCG and 5hmCG estimates.

## What does another laboratory measure at the same CGs?

[He et al.](https://doi.org/10.1126/sciadv.aba0521) studied cerebellum from two male C57BL/6J mice at seven weeks and two at 79 weeks. Their [GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE140125) supplies WGBS and TAB measurements. I used the actual count files. The paper also describes joint estimates constrained to nonnegative fractions and a prediction method based on other assays. Neither enters this analysis.

At a minimum of five calls in every mouse-assay combination, 14,513,316 reciprocal CpG dyads also have all 16 evoC observations. For the group means below, I require at least one such position in each selected window, and compare all assays at exactly those positions. The lab and other study differ in tissue preparation, exact age, genotype, sequencing and chemistry. In particular, the two reference ages are far apart.

| Normal group defined in lab DNA | Lab adult control total | WGBS 7 weeks | WGBS 79 weeks | TAB 7 weeks | TAB 79 weeks |
|---|---:|---:|---:|---:|---:|
| Gain, 77,763–82,119 | 71.09 | 62.01 | 69.63 | 18.20 | 22.99 |
| Loss, 15,391–16,177 | 36.52 | 38.26 | 34.16 | 19.66 | 18.92 |
| Matched gain, 13,749–16,635 | 48.73 | 41.76 | 46.04 | 18.41 | 24.15 |
| Matched loss, 7,746–8,393 | 47.75 | 48.58 | 45.07 | 22.55 | 23.38 |

These are assay-specific percentages. WGBS measures bisulfite resistance and TAB gives an estimate of 5hmCG subject to incomplete conversion. Differences between WGBS and TAB need not give a valid single-site 5mCG value. The paper explicitly discusses the depth needed to distinguish small amounts of 5hmC from technical background. No significance calls are made for the external CpGs.

The two 7-week mice show 7.87 and 5.76 points more modified CG at matched loss than gain sites. At 79 weeks these differences are −1.33 and −0.61. The 7-week TAB differences are +4.60 and +3.70. At 79 weeks they are −0.91 and −0.63. Requiring five jointly covered CpGs per window also gives convergence in the older mice. Within the laboratory the adult mutant difference between these populations still exceeds the control difference by 6.42 points on the He-covered subset. That comparison within the lab is the robust part. We cannot put the lab cohorts on a quantitative age scale by interleaving them with the public animals.

### Remove the laboratory adult control from the selection entirely

Using the two 7-week WGBS controls as the adult reference, I asked which windows differed from laboratory P12 controls by at least 20 points. Each window must now retain at least five cross-study CpGs. This is a comparison of ages **and** tissues and technologies. It leaves all lab adult subjects, and the other half of P12, for assessment.

* In 30,413–31,093 apparent gain windows, the lab controls gain 36.85 points, and adult mutants differ from controls by −1.30 [−1.62,−0.97].
* In 14,486–14,546 apparent loss windows, controls lose 28.05 and the adult genotype effect is +7.00 [6.63,7.36].
* The difference is +8.29 [7.97,8.62]. See `definition=external_age` in [the table](results/outside.tsv.gz). The earlier genotype comparison also remains independent of the two screening P12 pools.

## An attempted reversal of the analysis

If the selected 7- to 79-week age patterns are strong enough, sites identified by the later age interval alone should predict the direction in the Bap1 experiment. I screened on one younger and one older external animal, and compared the other pair without using the same mice in both roles. With at least three reads per assay and animal and five jointly measured CpGs, 1,350,979 windows qualify. An apparent ≥10 point WGBS increase identifies 110,038–197,860 windows, with **+4.19 points** in the other pair and −0.88 in adult Bap1. An apparent ≥10 point decrease identifies 41,804–49,438 windows. Their mean in the other pair actually shifts by **+0.51**, with all four split means positive. The adult Bap1 difference is +1.64.

Larger cutoffs partly address this. Screening on a 20-point drop gives −2.53 in the other animals and +4.46 in Bap1 adults. Screening on a 30-point drop gives −6.11 and +6.44, with only 202–422 windows. The corresponding ≥20-point rise gives +6.81 and −2.13. A selected late-life extreme is a noisy estimate, especially when the number of regions screened is large. In windows that appeared to change in opposite directions in the lab and the external study, the apparent public direction often failed in the other animals. These comparisons do not distinguish strong, truly opposing trajectories reliably.

[All directions, cutoffs and public profiles](results/public_age.tsv.gz) · [Individual assignments](results/public_age_splits.tsv.gz) · [Prediction record](predictions.md#changes-beyond-young-adulthood). A shared directional tendency is informative at an aggregate level. There is no external cohort with Bap1 loss in this comparison.


---

# Study - Acquisition - Methods

<!-- investigations/acquisition/methods.md -->
# Defining a normal trajectory without selecting the mutant response

[Biological findings](README.md) · [Marker screens](activation.md) · [Outside studies](outside.md) · [Study history](predictions.md) · [Assessment and independent count check](../../reviews/acquisition/assessment.md)

## DNA grid and library assignments

All intervals in the current analysis are zero-based and half-open on mm10, autosomes 1–19. I divided each chromosome on multiples of 500, including position zero as the start. At each CpG the measurement is the fraction of cytosine calls classified as 5mCG, 5hmCG or any modified CG. The denominator is `num_C + num_modC`. The latter count includes typed and untyped modified calls. The genomic coordinate is that of the plus-strand C. Each dyad has equal weight within the tile, each tile equal weight within the group, and each measured pool equal weight in its condition unless otherwise stated.

[Primary site grid](../../code/core/README.md) · [Adult exact export](../counts/versions.md) · [DNA library order](results/libraries.tsv) · [Animal and assay crosswalk](../cohorts/README.md). The original common track grid has 18,698,755 dyads across all 16 libraries. I require a positive denominator in all new count exports as well. Of the remaining 18,698,728 dyads, the 4,123,134 tiles clear of the lab Cre and general artifact BEDs, reference sequence gaps and Ns contain 18,152,660. Requiring ≥5 shared dyads gives 1,486,012 windows containing 11,838,557 dyads. [Counts and checksums](results/tiles.tsv). The separate 4 kb clearance rule for the chromatin analyses includes 1,478,795 windows, with exact counts in [the per-chromosome report](results/profiles_base.tsv). The historical hard mask is a separate [sensitivity analysis](../masking/README.md).

A screening pair of one female and one male **control pool** defines a reference at each age. P12 suffix 1 or 2 and adult batch 1 or 2 give four combinations (11, 12, 21, 22). I use one sex-balanced control pair at each age to screen on the age change, and the other pairs and their corresponding mutant groups to evaluate all effects. Two observations per condition contribute to evaluation within each assignment. A pool contains three individuals. Individual animals are not independently measured by this assay. Lab signs are mutant minus control or adult minus P12. The interaction is the adult genotype contrast minus the P12 genotype contrast.

The primary tails have changes of ≥20 or ≤−20 percentage points in normal DNA. `stable` means an estimated absolute shift ≤5 in the screening subset. It is not an equivalence test. For the separate MethylSeekR analysis, the class of a window is the low-region status of a strict majority of covered dyads, using only the screening controls. A tie gives the mixed class. `early30` means a strict majority within the 30% P12 mask and outside the corresponding adult mask. The [segment study](../valleys/methods.md) uses a different rule, asking about the central base of a RING1B or H2AK119ub peak.

[The four primary comparisons](results/trajectory_splits.tsv.gz) share genomic regions and pools with one another. I report their average, with the range in [the full results](results/trajectory.tsv.gz). An effect in a ratio of two means, such as the relative shortfall in normal change, uses the two averaged effects. A group contribution to a signed sum, such as the proportion due to RING1B and H3K4me3, uses the average of the four within-assignment fractions. These summaries answer different questions. A ratio of signed sums can exceed 100% or be negative. I also report counts above and below specified effect sizes and the contributions to the sum with positive changes set to zero. This last calculation includes negative sampling error. Alternative weights give equal total contribution to each uninterrupted stretch of adjacent selected windows or to each CpG dyad.

### Uncertainty and selection

For a genomic jackknife I omit each autosome, recompute the statistic including all assignments, and multiply the sum of squared deviations from the omission mean by 18/19. For intervals I use the square root of this quantity and a two-sided 95% t critical value with 18 degrees of freedom. Positive frequency ratios use the log scale. [Chromosome summaries](results/trajectory_chrom.tsv.gz) retain the sums needed for the calculations. The choice preserves nearby and overlapping observations on the same chromosome. It does not model uncertainty between mice. The effective units for variation across assay measurements are the libraries or measured pools. [Individual DNA contrasts](results/shortfall_pools.tsv) retain all sex and adult batch or early suffix differences.

Within a sex and batch (or P12 suffix), there are two possible assignments of the pool labels. [exchange.py](exchange.py) enumerates all 256 assignments across ages and repeats both the extreme selection and the held-out comparisons for each. We use the proportion with absolute statistic as large as that observed. This requires exchangeability within strata under no treatment effect. It is a diagnostic for biological sampling, conditional on these data and exposure definitions. Neither the early suffix nor the adult batch implies paired animals. [All assignments](results/exchange_assignments.tsv) · [Underlying comparisons](results/exchange_splits.tsv.gz). The discovery sequence and competing analytical choices matter. I do not treat nominal tail areas or chromosome intervals in this research as confirmation from new Bap1 cohorts.

## Matching normal history

The [original comparison](balance_age.py) defines bins of the measured values in the two screening pools. The primary widths are five points in adult total, 5hmCG and absolute developmental change. Other definitions include a 2.5-point width, bins of CpG count, GC content and fraction of the tile visible in the chromatin reference, comparisons on the initial level, and a comparison with a third group of apparently stable windows. For a stratum containing a members of one trajectory and b of the other, the stratum receives weight min(a,b). Sites within each arm receive the same share of the stratum weight. Strata without both directions do not contribute. [All estimates](results/balance_age.tsv) · [Assignment and omission results](results/balance_age_splits.tsv.gz) · [Coverage](results/balance_age_support.tsv).

I then used three control roles. The first two pools at each age define the selection above. The remaining controls provide separate calibration and evaluation measurements. When evaluating the female mutant and control pool difference, only the matched male control pools supply calibration observations. The reverse evaluation uses only the female calibration pools. Each of the four original splits has two sex assignments. No test pool enters its calibration model, even on other chromosomes. Each displayed pool value is the average over two reference choices at the other age. For a measurement on one chromosome I fit the calibration model on four other groups of chromosomes, assigning the 19 chromosomes to five folds in cyclic order.

* I predict an additional control's adult total, adult 5hmCG, and P12 total from the screening levels, their absolute differences between pools, age span and direction, coverage and fixed sequence measures. [Calibration implementation](calibrate.py). The quadratic fit uses all pairwise products and squares, standardization on training data only and ridge regression with penalty 5. The second fit uses separate shallow gradient-boosted trees for each outcome with 80 iterations, 15 leaves, minimum leaf size 90, fixed seed 90317.
* The illustrated comparison matches on predicted adult total, adult 5hmCG and the absolute difference between predicted P12 and adult total. Each bin has width 2.5 percentage points. I used this fine match because the measured adult control levels stayed closer than in coarser strata. Additional models test this choice. The weights deliver common stratum totals, without ensuring equal true levels or dispersion across both sets. [Models](results/calibration_models.tsv) · [Matched diagnostic tables](results/calibrated_splits.tsv) · [Balance and effective sizes](results/calibrated_support.tsv). The genomic jackknife recomputes the weights after each chromosome omission, keeping the fitted control predictions fixed.
* A second derivation from the count of sites in each arm recovered the 190,067 nonzero window weights across assignments, which include repeated locations. [Weights](results/age_weights.parquet) · [Recovery checks](../../logs/acq_age_weights.log). A [direct recount](../../reviews/acquisition/compare.py) applied the weights to independent region means. This checks arithmetic and library identity. It does not independently choose a matching algorithm.

## Genomic context

[Annotation files](results/annotations.tsv) include the mm10 UCSC RefSeq table (including predictions), both CpG island tracks, RepeatMasker and the robust FANTOM5 CAGE track. I also extracted all gene, transcript and exon records from the lab GENCODE vM25 GTF. The TSS is the lower interval boundary on the plus strand and the last included base on the minus strand. For CAGE, distance is to the nearest included base of a reported robust peak, regardless of tissue. [FANTOM5 atlas](https://doi.org/10.1038/nature13182) and [GRCm38 reprocessing](https://doi.org/10.1038/sdata.2017.107). The latter used re-mapped reads and a combination of converted and new peaks. A robust peak can report transcription outside canonical promoters. Distance to the atlas is a screen for previously detected starts anywhere in the mouse panel.

I used the text fields for tissue scores in the public UCSC bigBed as positive evidence only, retaining missing entries. [All 47 cerebellar labels](results/cage_samples.tsv) include an E18 title with an inconsistent E13 replicate abbreviation. No conclusion relies on this particular sample. The main 159,887 autosomal-peak distance screen makes no sample-specific choices. The first parse assumed a one-base thick interval, which failed at several rows, for example p6@Coro1b. I preserved both thick boundaries and used the entire peak interval. [First parse](../../logs/acq_cage.log) · [Corrected](../../logs/acq_cage_spans.log). I checked merged overlap counts against direct position queries, GENCODE gene starts against the original core, and sampled covered widths by Bioframe. [Annotation checks](results/annotation_qc.tsv) · [Summit coordinates and distances](results/summit_context.parquet).

In the distal sets, I use distance >2 kb from all four start annotations and both UCSC island sets, measured at the central base. The center of a 500 bp tile is the first base of its second half. An intron can be distal by this definition. The nearest independently identified atlas element is selected by distance between centers. Both the lab's 501 bp summit neighborhood and the atlas's 501 bp element must overlap, so the maximum center distance is 500 bp. The assay is normalized within each reference library by counts in candidate elements. A missing element is not a measurement of zero. [Cell-state definitions](../lineage/methods.md) · [All summit observations](results/ring_early_only.parquet).

## Chromatin signal

[The cohort table](results/counts_base.tsv) records physical libraries, collection labels, sequencing depth by filter, source and output digests. The first 61 profiles include adult and early H3K27ac and H3K27me3, adult ATAC and H3K4me3, and the RING1B 3+3 main panel and 1+1 additional pair. The primary H3K4me3 comparison includes one P50 pair and two P60 libraries of each genotype. The P68 control lacks a comparable mutant in the public series and is included only for sensitivity. [Methods at the RING1B summits](../valleys/chromatin.md) · [Primary read workflows](../fragments/README.md).

I count the left middle base for an even-length fragment. The primary rule retains proper pairs with both MAPQ ≥30 and one observation per chromosome and pair of outer endpoints. The code retains all proper, all passing quality and three nonoverlapping length classes. Counts on a 250 bp grid allow exact sums over the 500 bp tile, the central kilobase and the remaining 3 kb of the surrounding 4 kb. For whole-sample normalization the denominator is all eligible autosomal fragments for that filter. The alternative TMM factors use a fixed 456,016 nonblacklisted, gap-free, 5 kb reference set and the original post-filter library sizes. [edgeR 4.4.0 factors](results/scales_base.tsv) · [Independent position checks](midpoints.py).

Primary selection uses a log₂ ratio of the mean central-kilobase counts per million in mutants and controls, with an offset of 0.25 in each genotype. The denominator for each mark's increase or decrease is the full group, subject to the stated coverage eligibility on DNA and the wider artifact mask. A positive screen requires >0.5 log₂ and ≥10 fragments across the included libraries. A negative H3K27ac screen requires <−0.5 and the same depth rule. [All alternatives](reach.py) include assay-specific collections, the fourth K4 control, duplicates, larger and smaller cutoffs, focal enrichment, and an earlier independent RING1B pair. I recompute the entire screening rule at each sensitivity. Small chromatin differences and low coverage both contribute to “neither.” Raw gains selected for the analysis cannot be treated as independent evidence for the strength of that change.

### Window-level file guide

[windows.parquet](results/windows.parquet) contains the 131,550 distinct windows meeting either ±20-point screen under at least one assignment and the clean 4 kb rule. `gain11` marks the normal gain set selected using P12 suffix 1 and adult batch 1. `total_adult11` is the resulting **held-out** adult contrast in batch 2. The four suffixes distinguish all assignments. The `flag_` fields use chromatin estimates and are the same for each assignment. `flag_k4_alone` and `flag_ring_alone` exclude joint increases. `*_votes` is a count of overlapping assignments that meet a criterion. Do not select on all votes to assess held-out control DNA. The larger matrix under work also includes every library and sensitivity. [Checksums](results/panel_files.tsv) · [Reconstruction of every selected group](results/panel_check.tsv). `independent_elements` in that table counts distinct **external atlas identifiers**. It is not a statistical independence count.

## External data

The He et al. comparison uses [GSE140125](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE140125). I checked the paper's methods and the sample titles, ages, numbers of mice and library types. I use Bismark coverage files with one-based cytosine positions. I add strand counts to form one mm9 dyad only for rows at a reference C or complementary G. I then require a [reciprocal two-base liftOver and preserved CpG](../ring_dna/methods.md) to mm10. I compared the observed match frequency to one-base displacements in both directions. I report off-reference positions in the source counts rather than assigning them to a nearby CpG. Most have depth one. The two technical TAB replicates of each mouse have their counts summed before any coverage rule. [Metadata](results/TAB_files.tsv) · [Number of calls retained and omitted](results/TAB_by_chr.tsv) · [Compiled grids](results/TAB_grid.tsv).

Both primary external age groups must have ≥5 calls for each dyad in every biological library in each assay for the stricter check. The alternative uses ≥3. A separate analysis selects one mouse per external age and evaluates the change on the remaining mouse at each age. I use bands of ±10 percentage points, absolute change ≤3, and cutoffs of 5, 20, and 30 points, requiring ≥5 matched dyads per window. [Assignment results](results/public_age_splits.tsv.gz) and [all uncertainty estimates](results/public_age.tsv.gz). The `T` columns are TAB and `W` are WGBS. `nonH` is the laboratory total minus 5hmCG and includes uncertain-type calls. I use this label to avoid conflation with typed 5mCG.

The [pilot](../spatial/README.md) uses the same CpG positions under each genotype and the new evoC measurement. In each fold only the two pilot donors from the evaluation batch and the male evoC pools are used. WGBS does not distinguish 5mCG from 5hmCG. The [support table](results/independent_grid.tsv) includes the coverage at sites, window counts and file hashes. `outside_splits` keeps n, dyads, retained weight, effective size and sample labels by mode. In these coverage subsets I renormalize the preexisting matching weights on the remaining windows, without refitting or promising the same degree of balance. The genomic intervals condition on those weights. Direct comparisons between groups use the same chromosome deletions for both.

[Reproduction instructions](reproduce.md) · [Interpretive limits](../../reviews/acquisition/assessment.md).
