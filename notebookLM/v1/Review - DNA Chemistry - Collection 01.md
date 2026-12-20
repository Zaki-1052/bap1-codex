# Review - Dyads - Overview

<!-- reviews/dyads/README.md -->
# Direct calculation of the co-change estimates

[Reproduction script](direct.py) independently queried all 32 original BigWig tracks rather than the compressed site arrays. It used the [existing locus selection](../../investigations/spatial/README.md) for ATAC gain and loss centers, H2AK119ub and RING1B gains, and chose the 17,635 clean coding gene intervals from GENCODE and the actual coverage rule. It checked equal support and computed differences directly, retaining one weight per interval. At regions with at least two CpGs, for each position the comparison with all other positions excludes that position before multiplication. No library-product matrix entered this check.

Across [189 comparisons](product_check.tsv), including shared pools, independent batches and separate sexes, the largest discrepancy was below 0.000000005 squared percentage points. [Run log](../../logs/direct_dyad_tracks.log). To repeat from the workspace after the [main inputs](../../code/core/README.md), the paired peak selections and the [new site calculations](../../investigations/dyads/contrasts.py), use `source research/code/activate.sh` and `"$PY" -u research/reviews/dyads/direct.py`. For an interrupted run using unchanged inputs, `--resume` verifies completed chromosome checksums before reusing them.

This verifies arithmetic, interval integration and sample correspondence in a second calculation. It cannot validate the biological attribution of a signal. [Independent scientific review](response.md) · [Prompt](prompt.txt) · [Model use](answer.json) · [Invocation](../../logs/consult_dyads.log).

The [nearby CpG check](check_neighbors.py) reads individual positions directly from Zara's Tabix-indexed adult export. I recovered all pairs at 228 selected element and test-batch combinations, six examples per chromosome and panel (lower ATAC and Frank later-active). I restricted the positions using all 16 original 5mCG BigWigs, the mm10 sequence and the new count support, enumerated pairs using `itertools.combinations`, and assigned control and evaluation samples by name and batch independently. All 733 eligible pairs and the aggregate high-minus-low changes in total, 5mCG and 5hmCG in those 228 comparisons agreed to within 10⁻¹³ percentage point. This tests implementation in a sample of the selected cases. It cannot validate the biological attribution or rule out all omitted cases.

[Recomputed values](neighbors.tsv) · [Log](../../logs/neighbor_source_check.log). After the [neighbor calculations](../../investigations/dyads/neighbors.py), run `"$PY" research/reviews/dyads/check_neighbors.py` with [the workspace environment](../../code/activate.sh) sourced.


---

# Review - GST - Overview

<!-- research/reviews/gst/README.md -->
# Independent check of the recombinant MeCP2-GST result

The new pooled EM-seq data are informative about **where** CAC modification changes. They support a revision to the interpretation of adult Biomodal section 86. A regression using CG and chromatin alone could not address information from non-CG measurements.

I reselected the original autosomal DiffBind regions, converted the coordinates, masked the three Cre regions and verified that all 8,712 directions at FDR < 0.05 agreed with the mutant and control concentrations. I checked the input tables used by the delegate. I also performed direct, independent queries of the two transferred BigWigs in every significant window and 1,200 randomly chosen below threshold. I used overlapping forward CAC and reverse GTG words in the actual mm10 reference, included modification at a cytosine within the window even when the rest of the word extended outside, and counted any CpG touching either edge. All 9,912 paired sets of site counts and mean CAC differences agree with the initial measurements. [Individual windows](sites.tsv.gz) · [Recount](counts.tsv)

* Of 7,518 gains, 7,395 have a positive CAC estimate. Of 1,194 losses, 1,099 have a negative one. The 634 gains with no reference CpG touching the 401 bp window include 623 CAC increases and 585 increases exceeding 5 percentage points. Positions nearby could still contribute to CUT&RUN recovery.
* In the 189,986 comparison windows with observations, the exact numerical comparison (>5 and <−5 points on the stored means) differs by one and two windows from the [initial tolerance-based count](../../investigations/noncg/results/combined_prevalence.tsv) (8,667 and 6,824 vs 8,666 and 6,822). The counts near the cutoff depend on rounding. The 0.000001-point tolerance in the original analysis is sensible for rounded tracks.
* I refit ordinary least squares on the published feature set with scikit-learn, holding out the same five groups of chromosomes. The [six scores](scores.tsv) agree within 10⁻⁹. The large increase in the out-of-sample coefficient of determination from 0.281 to 0.521 is sensitive to the largest GST effects, as detailed in [the full analysis](../../investigations/noncg/README.md). This reproduction uses the same data and some shared input matrices. It is a computational check.

I accept the regional affinity association. It does not demonstrate recognition of a single chemical species in situ. The pilot experiments use overlapping mice. The pooled BigWigs cannot establish sex or batch robustness at individual windows. Their genomic CA contrasts track the eight-library analysis closely ([identity check](../../investigations/noncg/results/combined_identity.tsv)), but how each individual site was pooled is incompletely documented. Structural context and access to the recombinant reagent remain plausible contributors. Per Zara, no additional large EM-seq extraction is needed here.

To reproduce from /data2/codex after constructing the [non-CG features](../../investigations/noncg/METHODS.md), source `research/code/activate.sh` and run `"$PY" research/reviews/gst/verify.py`. See [implementation](verify.py), [log and hashes](../../logs/verify_gst.log).


---

# Review - TET Legacy - Overview

<!-- reviews/tet_legacy/README.md -->
# Set aside the 3–9% TET comparison

Section 26 of the laboratory analysis describes Bap1 deletion as reproducing about 3% of the absolute or 9% of the relative 5hmCG-share shift of a published Tet triple knockout. It classifies the knockout response as largely binary. **Both conclusions depend on a threshold that zeroed most of the knockout estimates.** This issue affects interpretation of the cross-experiment comparison. It does not change the primary Bap1 measurements.

[Independent arithmetic check](denominator.py) · [Result](diagnostic.tsv) · [Source hashes and log](../../logs/tet_denominator_review.log) · [Follow-up in the original Purkinje tracks](../../investigations/tet_reference/)

I inspected the original `mariner_hi-c/biomodal/downstream/` sources, including the [study being compared](https://doi.org/10.7554/eLife.66973). The specific claims are in `docs/results/section_22_26_tet_dnmt3a_mechanism.md`, lines 108–119. In `scripts/preprocess_tet_ko_bigwig.R`, lines 155–176, the gene measure is based on coverage with the BigWig score as weight divided by the width of the region. Bases without coverage have zero weight. The result therefore depends on how many positions are reported per base. Lines 201–214 divide the 5hmCG quantity by the summed signal, then replace the entire ratio when the sum is below 0.01. Section 26 further divides the change by the WT ratio bounded below by 0.01. The cited GSE166423 is from Stoyanova and colleagues, 2021.

The [TET delegate](../../investigations/tet_reference/) identified the issue. I reproduced the 20,851-symbol intersection and calculation from the archived tables separately. The rounded sum is below 0.01 in 19,916 knockout and 5,630 control rows. A few are very close to the cutoff. Of 14,292 exact relative losses of −1, **14,077 have positive knockout 5hmCG signal**. The saved median difference is −0.259673. Simply dividing the saved numerators by the saved denominators with no floor gives a median of +0.002090 in 20,623 finite rows. This is a diagnostic of sensitivity. It should not replace the previous biological estimate. Site coverage, chemistry and the different cerebellar lineage still matter.

To reproduce the calculation, use `source research/code/activate.sh` and `"$PY" research/reviews/tet_legacy/denominator.py` from the workspace.


---

# Review - Acquisition - Assessment

<!-- reviews/acquisition/assessment.md -->
# What the acquisition evidence survives

**The main calculation reproduces from all 16 original count exports. The biological interpretation narrows when we include independent developmental signals.** This review concerns the [age comparison](../../investigations/acquisition/README.md), [chromatin groups](../../investigations/acquisition/activation.md) and [illustrative kinetic paths](../../investigations/kinetics/README.md).

## Independent implementation

I built a second route that reads all 16 source files directly with htslib through their Tabix indices. [C++ reader](recount.cpp) · [Checks on individual positions](direct.py) · [Build and run instructions](../../investigations/acquisition/reproduce.md#independent-source-check). A streaming intersection retains rows with a positive cytosine denominator in every source file. Each observation enters its 500 bp interval by integer division of the zero-based coordinate. I checked endpoints and twelve pseudorandom windows plus the densest window on every chromosome by a separate pysam query. [Source products](sources.tsv) · [Run status](../../logs/acq_direct_reader_status.tsv)

The first implementation instead started with the grid in the original fraction tracks and required positive denominator in the later count export. This difference adds 29 measurable dyads to the new count-only route, across 23 original windows and two additional windows. The inclusion mask was independently rebuilt with Bioframe and the BSgenome reference. For every window with identical support, **all three per-library fractions match exactly after float32 storage**. The direct route gives 1,486,017 rather than 1,486,012 eligible windows, without changing any of the eight primary gain/loss group sizes.

I recomputed the four selections and contrasts using the cohort columns and suffixes, and applied the saved nonzero calibrated match weights to newly reconstructed DNA values. Maximum deviation was below 5 × 10⁻⁹ point among the main unweighted summaries and below 5 × 10⁻¹⁰ among matched summaries. This checks the effect calculation under those weights. It does not independently select variables, normalization assumptions or the statistical model. The [second check of the matching weights](../../logs/acq_age_weights.log) and [comparison to an established generalized linear model](../../logs/acq_balance_check.log) address different questions. [Direct calculations](compare.py) · [Window coverage](windows_checked.tsv) · [Age effects](age_checks.tsv) · [Matched effects](matched_checks.tsv) · [Execution](../../logs/acq_direct_effects.log)

## Independent criticism

[Prompt](prompt.txt) · [Full response](response.md) · [Model usage metadata](answer.json) · [Log](../../logs/consult_acquisition.log). I requested a restricted Opus 5.5 consultation. The router attributed all 10,641 output tokens to claude-opus-4-8. Zara had approved the available model. I intentionally provided the promising result, the sensitivity to initial matching and the main objections. The broader matching, kinetic counterexample and external DNA results were not in the prompt.

I described adult ages too narrowly in the prompt. **P60 is an analysis label.** [Batch 2 may include mice of 129–163 days](../../investigations/cohorts/README.md). The description of differing cohorts and ages remains essential. I also use the word “independent” for different reference cohorts or assays, without implying additional Bap1 animals. The 3+3 RING1B measurements are not established as six DNA pools. The joint 0.5 log₂ screen uses >0.5 as recorded in the code.

### What changed

1. The reviewer highlighted the matched comparison as the strongest finding. It is strong evidence of a difference among sites with similar adult DNA levels. But the calibrated model matches **magnitude** of change and adult levels. The P12 levels must differ. The critic's wording about matching on P12 levels could be read incorrectly. The new [extended match](../../investigations/acquisition/broader_match.md) reduces a 6.45-point gap to 1.45, with some subsets unclear. This shifts emphasis to the broader normal maturation program.
2. The reviewer favored a cell-state explanation. This is important. In [reference maturation](../../investigations/acquisition/results/summit_groups.tsv), even elements assigned to mature granule cells differ between P14 and P63. A greater prevalence of early profiles in mutant tissue could act in the expected direction. The reviewer suggested estimating DNA fractions directly from accessibility. These are different preparations, with different cellular yields, unknown assay weights and no immature cell-specific DNA measurement in that reference. An accessibility decomposition can test predictions about accessibility. A [separate mature DNA reference](../../investigations/composition/exact.md) can test some actual DNA mixture models. Neither can rule out every possible change within the granule lineage.
3. The reviewer described roughly 144 “intergenic” and “bivalent” elements. The data support neither label for that set. Of 144 in split 11, only 100 lie over 2 kb from any measured start or island, and some of those are intragenic. They were selected for RING1B gain and normal low methylation only at P12. The co-changes of the other marks are neither universal nor necessarily in a common cell. The same-cell state and its onset remain unresolved.
4. I agree that predicting a TET level from 5hmCG is untenable. But uncertainty of typed calls is a hypothesis to test, and a small label-exchange p-value does not by itself settle it. [Unclassified calls and control molecule checks](../../investigations/kinetics/README.md) have little impact on the main mean residual. Both WGBS pairs support the total contrast. A two-step counterexample can explain much of the apparent 5hmCG overshoot at fixed total. Both models struggle with a common trajectory across chromatin classes.
5. The [threshold checks](../../investigations/acquisition/results/shortfall.tsv) show a larger absolute difference at more extreme control shifts, but a smaller relative shortfall in losses at the highest cutoff. Neither trend uniquely implies mixture. The restricted 256 exchanges test a sharp null. The 23/256 result for the gain effect limits strength at the measured sample size. It neither demonstrates an absent effect nor converts the other exploratory tests into confirmatory ones.
6. An absence from the tested peak list is not proof of absence of the protein. In the [broader comparison](../../investigations/acquisition/results/history_adjustments.tsv.gz) I matched continuous H2AK119ub, RING1B, H3K27me3 and other changes. The [earlier summit analysis](../../investigations/ring_dna/continuous.md) also found opposing conditional associations for the writer and its product. That qualifies a single PRC1-driven model excluding DNMT3A. It does not identify which change came first.
7. Reference masking could bias both peak membership and quantitative position. Restricting to visible windows and counting high-quality fragments with alternative filters retain important signals. The [remapping comparison](../../investigations/masking/README.md) is a more direct test. It cannot independently reconstruct a mutation effect in new animals.


---

# Review - Dyads - Assessment

<!-- reviews/dyads/assessment.md -->
# Response to scientific criticism of the dyad interpretation

[Prompt](prompt.txt) · [Review](response.md) · [Model record](answer.json) · [Run](../../logs/consult_dyads.log). The launcher requested Claude Opus 5.5. It reports output contributions for claude-opus-5-5 and claude-opus-4-8. This was a restricted consultation without tools, independent of the second [direct computation](README.md).

The review sharpened the main question. The observed profile is real at the preselected genomic positions. A separate biochemical process at the center would require evidence beyond that shape. Effects may differ with available unmodified substrate, maturation, the mixture of nuclei, other features of chromatin or chemistry. The review favors testing saturation. I used [independent controls and common distribution weights](../../investigations/dyads/conditional.py) to do this. At ATAC-loss centers, the original +7.49 point core-minus-flank 5hmCG difference falls to +0.57 with overlap weighting by 1-point bins of initial classified modification. In the same reweighting the cross-product goes from +77 and −19 in center and flank to +58 and +69. In the two groups standardized to the flanking distribution it is negative in both. A parallel comparison on the centers of late-active sites in the independent Frank reference shows similar attenuation, whereas the opposite ATAC class retains more of the original difference. These comparisons change the mix of sites. Matching is imperfect when checked in new control pools. The results make the initial state a plausible major contributor and weaken a claim for two spatially specific oxidation mechanisms. The assays do not identify saturation as the unique cause.

I disagree with some details of the review. The +77.4 squared points at ATAC losses and −12.37 at H2AK119ub gains concern different populations. At ATAC losses the shared estimate is also positive (+66.29). The contrast for H2AK119ub gains is −12.37 versus +8.28. The P12 samples can be divided into nonoverlapping, sex-balanced sets. They lack independent batches. The two adult batches have different recorded dates, but do not have a demonstrated difference in upstream software version in this comparison. Joint coverage can select on genomic context. Enrichment for modified sites is an empirical question. Uniform multiplier models can fail because of heterogeneity in response, measurement error or mixtures even under one molecular mechanism. Two-dimensional estimates of steady-state occupancy do not identify individual enzyme fluxes.

A read-level test with neighboring CGs is interesting, but bimodality does not distinguish a mixture of cell types from subpopulations of molecules in the same cells. Genomic evoC reads were not in the [synchronized directories examined](../../logs/evoc_read_inventory.log). The adult per-site export supplied after this review request does not retain molecule identity. A maturation reference with separate cell states is valuable. The [earlier test with the early bulk profile](../../investigations/composition/README.md) addresses only one such mixture. I would retain the tissue caveat.

The review identified rounding and coverage as additional checks. The [adult count comparison](../../investigations/counts/plan.md) now tests both, including a second issue with the version of the inputs.


---

# Review - EM Strands - Assessment

<!-- reviews/em_strands/assessment.md -->
# Assessment of the independent EM-seq review

**The confirmed prediction is a difference between the two observed strands of a CpG associated with an independently measured DNA sequence preference.** The review persuaded me to pursue a new test on the original evoC data, and to give non-sequence explanations additional weight. It also makes several claims that go beyond what the lab can measure.

This was a [restricted written review](prompt.txt) without tools or access to genomic data. The [response](response.md) came from **claude-opus-5-5**, the only model with positive recorded output (26,954 tokens in [the receipt](answer.json) and [execution log](../../logs/consult_em_strands.log)). Earlier reviews often came through another model, as recorded. The prompt covered the preselected EM analysis and the exploratory summaries of strand direction, which were available at 03:11 UTC. I had already specified testing the independent and additive sequence components and independent-pool products. These were in progress when this review arrived.

## What I accept and what I reject

* The four differences of paired slopes have little spread. Four independent library differences would still be few and assignments overlap, particularly for the reference labels. The narrow approximate t intervals describe measured-library variation. I do not endorse a population claim that this is at least 20 standard errors from zero. The [restricted assignment check](../../investigations/em_strands/results/exchanges.tsv) uses the general random sample and switches the EM **and** the corresponding adult evoC screen labels. Only the observed assignment out of 16 is as extreme for gain and for gain versus stable. Even the smallest attainable tail proportion is 0.0625. These exchanges test a different assumption than an interval over locations.
* Comparing changes on both strands is illuminating. [Disjoint marker screens](../../investigations/em_strands/results/sides.tsv.gz) show contexts in which both sides gain, both lose or one side changes much more. A decomposition of the observed gap into discordance frequency and orientation is exact. Aggregation can change the orientation fraction through reweighting. The same-position cross-product adds a test of a specific constant-odds model per CpG. Its expectation assumes unbiased independent sampling, and using library-level proportions does not guarantee that. The frequency of hemimodified molecules is unobserved. Under ideal equal detection of a common molecular population the difference in strand frequencies would be a lower bound. A smaller lower bound in mutants does not establish that the true fraction decreases.
* The affine compression check is useful if a common error process applies across sites and biological states. The [pUC19 results](../../investigations/em_strands/results/plasmid.tsv) give no evidence for enough common compression. The 10 bp window was chosen after examining the earlier data and the original control was contaminated. There are only 163 dyads after the exclusion. I reject the claim that the control interval gives a numerical bound like −0.07 for the contribution of a complex, sequence-dependent assay error to this genome-wide effect. Chemistries for protecting 5mC and 5hmC differ, and the plasmid has virtually no hydroxymethylation. Agreement with ordinary WGBS in different and overlapping samples matters.
* Both examples of a decisive check on the current evoC data in the review assume a strand-specific measurement in the export. The [actual 16 exported tables](../../investigations/counts/methods.md) combine these positions. They cannot be used directly for a plus-minus slope. I went back to the [vendor's documentation](https://software-docs.biomodal.com/projects/modality/en/latest/cli_tools.html) and tested two existing source stores. Their arrays contain separate positions. This distinction motivates the [small extraction and predictions](../../investigations/evoc_strands/predictions.md). Until these observations are available, loss of a strand-specific contribution of 5hmCG alone remains possible. The P12 mixture inference has the same issue. We have an external P7 and P21 comparison, not interchangeable with the lab's preparations.
* The claim that an A slope in an unrelated, eight-week nanopore H measurement limits the contribution in Bap1 is not identified. On the very same normal windows the [seven-week TAB slope](../../investigations/direction/results/flank_basis.tsv.gz) is about 2.17 versus the nanopore value 1.37. H could redistribute rather than decrease by a single common factor. Likewise the two-point hazard model is an illustrative nonlinearity. A transform of means is not a mean of transforms, and finite coverage will yield many apparent fractions of one. It is better to check such an assumption by using independent depths and measured distributions.
* The chromatin groups were defined using mutant histone measurements. That makes them markers of the adult state. The data do not require H3K4me3 and modified CpGs to be mutually exclusive within a window. Unequal measurement variances of the two strands make even sums and differences from the same DNA samples dependent. The [matched study](../../investigations/regulatory_dna/predictions.md) uses other controls and will check alternate nominations. Higher-order effects may remain difficult to separate. Math1-Cre plus mutant alleles are confounded. Coordinate exclusions alone cannot remove possible biological effects of Cre or all segregating variants.
* A proportional decrease in an existing pattern would be an important result even if the projecting in vitro score is just one way to see it. The first [split-pool calculation](../../investigations/em_strands/results/shared.tsv.gz) suggests a broad contraction of orientation differences beyond the tested 8-mers. I will test the proportional model directly, compare residuals, and examine the agreement and disagreement with independent age and knockout responses. A score vector inside an empirical span does not prove a common mechanism. Opposing effects on amounts are as important as similar effects on gap measures.

[Chronology and additional tests](../../investigations/em_strands/plan.md).


---

# Review - Sequence - Assessment

<!-- reviews/sequence/assessment.md -->
# What the substrate review changes

The stronger claim is about a modest preference among nearby CpGs with lower H3K27ac. A sign difference between two normal trajectories evaporates under several restrictions. Neither the biochemical sequence measurements nor a perturbation in cortex identifies deposition versus retention in cerebellum.

[Question and numerical evidence](prompt.txt) · [Full response](response.md) · [Model record](answer.json) · [Call](../../logs/consult_sequence.log) · [Study](../../investigations/sequence/README.md).

The written consultation had no tools or data access. I requested claude-opus-5-5. Usage records show 326 output tokens for claude-opus-5-5 and 9,563 for claude-opus-4-8. The record does not attribute specific statements to a model. This is criticism of my summary, without independent verification of any calculation.

## What I accept

* The contrast that prompted these analyses came out of a search. Chromosome omission addresses neither that search nor biological replication. The +1.24 gap in raw DNMT3A slopes is a poor basis for claiming distinct mechanisms. The adjusted and common-support results need equal prominence.
* The odds diagnostic excludes one restricted model. Even with homogeneous nuclear enzyme preferences, an activity change can affect different positions in the same window differently. The DNA and sequence responses might therefore involve occupancy of other proteins or a shift in cell states. Acetylation-loss, low-accessibility and H2AK119ub sites can overlap. None of the comparisons yet isolates a direct effect of one mark.
* Underlying abundance and relative composition should be shown together. A favorable substrate can have little 5hmCG because the combined level of modified DNA is low. Isolating the size of this contribution is more informative than inferring whether a reaction is fast or slow. A chemical pool measured in two age groups cannot identify turnover, even when observed at the same sites in other studies.
* Neither an improved fit after adding substrate scores nor a study in a different cell type can reveal how much of the Bap1 phenotype is caused by a particular enzyme. Residual reference-sequence effects remain possible in assays using different chemistries. I will evaluate a more restrictive sequence comparison, the alignment with the cortical loss perturbation on common sites, the role of composition and the joint chromatin backgrounds.

## What I would change in the critique

1. The −0.09 contrast is **quadratic**, not linear. The linear estimate is +0.26. Terms with both H and T at degree two are unstable in some populations. [The implementation](../../investigations/sequence/moment_summary.py) rejects a specification for the whole group if any required assignment or chromosome omission fails. It does not keep selected folds of a failed fit. All assignments of the two primary quadratic estimates passed, including the prediction calculations. Worst standardized condition numbers at depth ≥3 were 173 and 206, at ≥8 they were 188 and 210. [Diagnostics at 3](../../investigations/sequence/results/cross_fit_3.tsv) · [at 8](../../investigations/sequence/results/cross_fit_8.tsv). A genuine sex or shared library effect can still violate the estimator's assumptions.
2. The gap between the two slopes closes, yet both slopes are positive. The review sometimes conflates these two results. The 0.6–1.4% incremental prediction concerns six features together in one model and one definition of variation. It is neither an upper bound nor a causal fraction. Site selection contributes substantially to the adjusted result. [Sequential restrictions](../../investigations/sequence/results/selection_effects.tsv.gz).
3. A positive sequence contrast in Bap1 loss and a negative one in a writer knockout do **not** favor retention over addition. Increased deposition at normally sensitive sites could give exactly those signs. The same logic applies to projection on an experimental signature. We need to explain what class of models any direction would challenge. Transfer from P39 cortex also requires assumptions about which sites are susceptible and their developmental trajectories.
4. The reference data measure [M-substrate and H-substrate oxidation](../../investigations/sequence/methods.md). A separate experiment measures EC50 for formation and further oxidation. The within-window correlations are .981 for the two substrate scores and .974 for the two EC50 scores, but only .806 between the M-substrate score and EC50 formation. No response in these neuronal samples enters the score. The sign of a 5hmCG association is empirical, even if the score represents oxidation beyond 5hmC. The same score has the opposite sign in stable windows. The mathematical part is that H is one component of T. Changes in H can be dominated by T. A small share difference in one comparison does not imply a small difference under all weightings.
5. Silent regression to the mean from ordinary zero-mean counting error in an outcome does not generate a sequence slope by itself. The predictor here was measured outside the lab. Selection, assay-specific recovery, cell heterogeneity, shared molecules and nonlinear estimands can still matter. A shift of 21 bp gives limited evidence against a broad base-composition explanation, and cannot isolate biochemical from local sequence effects. The account of complete recapitulation in the review is a rival hypothesis. It needs a quantitative test.

[Follow-up predictions](../../investigations/sequence/predictions.md#after-the-written-review) will be linked to observed results when complete.


---

# Review - evoC Chemistry - Assessment

<!-- reviews/evoc_chemistry/assessment.md -->
# What the chemistry review changed

The [restricted consultation](prompt.txt) addressed the P12 and adult measurements, the chemical decomposition, the evidence for a linear delay and the earlier global weakening result. It used no tools or access to original records. [Response](response.md) · [Model receipt](answer.json) · [Execution](../../logs/consult_evoc.log). The route requested claude-opus-5-5. Both claude-opus-5-5 (8,856) and claude-opus-4-8 (9,733) reported positive output tokens, so I cannot attribute the reply solely to Opus 5.5. Zara was previously informed of and accepted mixed routing.

**Most useful challenge.** The reviewer asked if a general drop in strand differences predicts the observed change at normal gains. The [original random sample](../../investigations/evoc_strands/results/line.tsv.gz) already gave a product difference of −11.30, compared with −98.84 points² for strong-score gains. The suggestion that this test is equivalent to asking if a residual remains after scaling is incorrect. The two sets differ both in their starting gaps and in the normal movement used to form the product. I therefore asked the stronger question. The [new calculation](../../investigations/evoc_strands/timing.md) estimates the proportional change outside the selected gains and tested chromosome. It leaves a −0.16 point slope difference [−0.38, +0.06] at all normal gains. A different prediction using the full profile across sexes leaves −0.42 [−0.80, −0.04]. Both leave a stronger discrepancy at higher H3K4me3 and RING1B. This weakens the case for excess fractional contraction throughout gains. It does not weaken the absolute observation. I added a test allowing **even the scaling factor to vary at each site** while requiring it to act equally on the T and H gaps. This still fails for these profiles.

**Where I disagree.**

* The two strand estimates use separate collections of DNA reads. They need not sample the same cells or have equal depth. The within-CpG difference removes a common additive shift. Composition and recovery can still affect it. Agreement on the same mice across two technologies is a valuable orthogonal check with shared dependencies. It cannot rule out all measurement effects or supply independent biological replication.
* The review asserts a known-sign bias from a shared control in the determinant. That would be a genuine concern for ordinary correlations. In the product difference, the two terms with both coordinates from the shared pool cancel exactly for every CpG. I checked this by separately expanding the expression in the [original code](../../investigations/evoc_strands/line.py). The result also persists using *different* sexes in the two factors, −99.57 versus −98.84 points². The extended model involving three measurements does use a within-sample product. I used a count correction and independent EM-seq substitution. Both persisted in a [separate R implementation](../../investigations/evoc_strands/results/timing_check.tsv).
* A ratio of steady-state H to T is not an oxidation rate. The reviewer overstates what we know about TET. A reduction in the total state cannot result solely from exchanging classified M and H. A change in oxidation followed by subsequent loss of modification, differences in incorporation, or both remain possible. A small average differential change of share on a particular scale can coexist with marked differences in H/T by region and genotype.
* The association with the **measured chromatin response** is real in this collection. Matching the mutant responses at other marks can remove biological response signal, and changes the comparison population. A specific upstream role for K4 methylation or RING1B is unestablished. This differs from saying the groups have no demonstrated association with DNA. The [independent matching review](../match_audit/README.md) is particularly informative on that point.
* In reading the [prompt](prompt.txt), interpret enrichment narrowly. These are bulk preparations with residual cellular heterogeneity. P12 and adult DNA age labels belong to these cohorts. Two male and two female **pools** per condition and age are sex resolved, with three same-sex donors each. The example in vitro reference is not a measurement of a complete neuronal enzyme complex.

I retain the primary numerical observation and the limits on a common shift. The mechanisms and generalizability remain uncertain.
