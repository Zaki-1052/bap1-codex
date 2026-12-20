<!-- investigations/discordance/regional.md -->
# Where the ubiquitin map and the DNA measurements agree

**Some of the strongest common information lies in the change in total modified CG and the change in protected CAC.** Both track relative H2AK119ub redistribution, across megabases and within them. The share of modified CG present as 5hmCG follows a different pattern linked more closely to nuclear RNA and compartments. The separation is incomplete. It is evidence for distinguishing readouts. It cannot tell us which enzymes moved.

[Question before analysis](regional_plan.md) · [First 25 kb study](../contacts/cg_response.md) · [Opus’s megabase map](../ub_composition/README.md) · [Reproduction](reproduce.md)

## One regional pattern, with variation within it

[Opus](../ub_composition/code/map_pc1.py) measured relative change in H2AK119ub fragments in genomic territory outside the marked classes of a control-based annotation. “Quiet” is shorthand for those residual bins. It does not require transcriptional silence. I compared the original map with 25 kb DNA measurements averaged within each megabase. The map requires 200 kb of residual territory. I also required at least 20 eligible DNA bins per megabase, yielding 2,270 megabases with 84,410 contributing bins. The map and DNA comparison are over the same **territory**, with different underlying positions. The mean of 25 kb changes gives equal weight to each bin.

| Measurement in the lowest and highest fifths of the quiet H2AK119ub map | Lowest 454 | Highest 454 | Rank correlation across all 2,270 |
|---|---:|---:|---:|
| Adult Δtotal modified CG, points | −0.385 | +0.625 | .570 |
| Adult Δ5hmCG share, points | −0.30 | −0.66 | −.102 |
| Adult Δprotected CAC, points | −0.27 | +0.82 | .460 |
| Adult ΔMeCP2-GST rank, percentile points | −1.19 | +3.54 | .554 |
| Adult control H3K36me2 rank | 30.6 | 61.8 | .541 |
| Adult nuclear RNA spatial change, log₂ | +0.023 | −0.079 | −.267 |

[All 2,270 rows](results/maps.tsv.gz) · [Fifths and counts](results/map_fifths.tsv) · [Rank associations](results/map_rho.tsv) · [Code](code/map_test.py). At the low end, 393/454 megabases have a negative point estimate for total CG and 361/454 for protected CAC. At the high end, 386/454 and 380/454 have positive estimates. The CAC decrease averages −0.21 and −0.22 points in the corresponding shallow EM and WGBS measurements, respectively. The next fifth is more negative than the lowest. The [conversion uncertainty](../noncg/technical.md) matters at magnitudes of a few tenths of a point. I place more weight on the high-to-low contrast, about one point, than on the exact zero point or a precisely balanced redistribution.

Control H3K36me2 is higher in these high-response megabases. I would **revise the idea that H2AK119ub and H3K36me2 must act in different genomic territories**. They coincide in part. Baseline H3K36me2, its response to Bap1 loss and physical co-occurrence on a nucleosome are different tests. The [first matched analyses](../contacts/k36.md) already showed how the large raw CAC interaction falls from +2.55 points in thirds to +0.02 after extensive adjustment and loss of overlap. An obligatory biochemical gate remains untested.

## At 25 kb

The main analysis uses 86,553 fixed autosomal bins with common CG support, EM CAC coverage and the expanded Cre mask. I recalculated each library's CG fractions from the new integer export. The [release comparison](results/release_check.tsv) recovers r = .999 for the adult genotype contrast in total modified CG versus the earlier classified sum. A comparison over the original bins lost 19 positions on the integer grid. The numbers below are Spearman correlations. Δ means mutant minus control. H2AK119ub and MeCP2-GST are within-library rank differences unless otherwise stated.

| Adult outcome | ΔH2AK119ub | ΔPC1 | P13 ΔPC1 | Δprotected CAC |
|---|---:|---:|---:|---:|
| Total modified CG | .423 | .083 | .107 | .541 |
| 5hmCG share | −.055 | .438 | .529 | .201 |
| Protected CAC | .454 | .071 | .163 | — |

The change in total and in share correlate at .033. The two chemical quantities do not vary independently in every location. A change in total alters the substrate from which a hydroxymethylated fraction can be observed. The **spatial** distinction is reproducible. Even after subtracting the mean of each megabase, the H2AK119ub rank associations with total and CAC are .410 and .433, compared with −.020 for share. The total-to-CAC association is .548. A larger coefficient with P13 than adult PC1 does not place early PC1 first in a causal chain. Phase 1 already measured that ordering in the [age table](../contacts/results/axis_stage.tsv).

## What each measurement adds

I trained on other chromosomes and asked how much each predictor set reduced squared error on the held chromosome. An increase of 0.01 in the table corresponds to one percent of observed bin-to-bin outcome variance. It is conditional on other variables and model choice. Removing one of two redundant measures can cost very little even when both are biologically relevant. “Activity” here combines H3K27ac, accessibility and several present and earlier nuclear RNA measurements. RNA is a subset of that group. H2AK119ub and acetylation groups include early and adult contrasts. PC1 includes P13 and adult. Dropping a histone or compartment change retains its average level. Removing the RNA group removes abundances along with changes. The activity comparison removes those same RNA variables and the acetylation and accessibility changes.

| Set added last | Total CG | 5hmCG share | Protected CAC |
|---|---:|---:|---:|
| H2AK119ub | .0299 | .0020 | .0725 |
| H3K27ac | .0277 | .0103 | .0144 |
| Nuclear RNA | .0206 | .0799 | .0104 |
| Activity together | .0736 | .1215 | .0356 |
| PC1 | .0134 | .0100 | .0133 |
| H3K36me2 change | .0099 | .0003 | .0017 |
| **Full model score** | **.4566** | **.7036** | **.5301** |

[Linear models](results/linear_results.tsv), `mode=raw`, `cohort=all` · [Nested definitions](results/model_terms.tsv) · [By chromosome](results/linear_blocks.parquet) · [Code](code/regional_model.py). Raw refers to the log ratio from deduplicated fragments where available, not to all measurements. H3K36 and H2A.Z use ranks. Residual variance varies considerably between outcomes. The entries must not be added.

* With within-library ranked signals in place of most fragment measurements, the H2AK119ub increments for total and CAC are .0328 and .0437. The corresponding H3K27ac numbers are .0031 and .0025. **The relative ranking of acetylation and ubiquitin for total depends on scale and model.** In [nonlinear fits](results/tree_results.tsv) using the fragment specification, the H2AK119ub group gives .0177 for total, .0033 for share and .0646 for CAC. The combined activity block gives .0397, .0623 and .0084.
* With all measures centered separately within each 100 kb block of at least three usable 25 kb bins, adding H2AK119ub improves linear prediction for total by .0214 and for CAC by .0700. With 1 Mb centering the corresponding results are .0274 and .0766. A single shift common to all bins of a large domain cannot supply the full result. This is a prediction of *deviations within a block*, not a forecast for a completely unmeasured region.
* A sensitivity outside the [archived ATAC footprint plus 2 kb](../contacts/code/atac_mask.py) reuses the older classified sum. It removes this territory from the DNA and from the adult H2AK119ub measurement and keeps 82,525 bins with at least half of their span left. Added H2AK119ub information is .0314 for that sum and .0532 for CAC. Restricting separately to 14,062 bins with neither annotated genes nor observed local adult nuclear RNA gives .0173 and .0435 on the main scale. This cannot rule out earlier expression, low expression, distant activity, other cell types or uncalled elements.
* A counterexample comes from 1,362 bins with H3K27me3 at both stages and a normal A-to-B switch. For total, H3K36me2 change adds .0324 and H2AK119ub .0086 in the fragment specification. On ranks the increments are .0442 and .0040. These were selected from the [prior switch analysis](../contacts/development.md). The data do not support a single universal ordering of the histone terms.

### Why CAC changes the interpretation of a ubiquitin gain

When measured CAC change enters the model, the extra information from the two H2AK119ub changes for total CG falls from **.0299 to .0024**. The chromosome omission ranges are [.0256, .0342] and [.0015, .0033]. The analogous nonlinear comparison is .0177 versus .0030. This happens both between and within megabases. Adding CAC last improves linear prediction for total by .0956 and for share by .0023. The [local four-group test](README.md#how-specific-is-the-flanking-association) shows a related attenuation when CAC changes are balanced. One possible explanation is an increased opportunity to methylate DNA in both contexts. Another is altered retention or representation of cells with different regional methylomes.

A serious objection is that the two adult DNA assays share their sources. I used CAC in the four **male** pilots to predict total CG in **female** pools. The EM and WGBS pilots share the same four mice. Together their CAC estimates add .0246 [.0209, .0283] to total after all marks, .0008 [.0002, .0013] to share in 85,645 usable bins. The H2AK119ub increment for total falls from .0266 to .0154. The analogous pilot CC variables hardly change it (.0266). The less complete attenuation with pilot CAC could reflect its lower precision. The 5hmCG vs total distinction holds in the [same genes using sex and batch splits](chemistry.md#do-separate-dna-donors-give-a-similar-distinction). The four males and twelve females here are distinct animals. The female endpoint has two pools per genotype. H3K36 covariates include animals from both sexes in the second DNA batch. Reversing a comparison can reuse the same cohorts. [All estimates](results/disjoint_predictions.tsv) · [Chromosome values](results/disjoint_blocks.tsv.gz)

The result argues against an explanation solely in terms of exchanging 5mC with 5hmC at fixed total. It neither establishes a causal role for non-CG methylation nor licenses replacing total CG with a recombinant affinity measurement. The [GST and non-CG study](../noncg/README.md) supports a contribution of protected CAC to GST binding, with important limits on specificity.

## When is the association strongest?

The P12 ubiquitin signal is informative on its own (ρ .306 and .258 with adult total and CAC using relative fragment changes). Adding the adult response to a model with earlier measurements and other covariates improves linear prediction by .0221 and .0595. Adding only the P12 response after the adult and other covariates improves it by .0020 and .0020. I did not use a difference in discovery counts to draw this inference.

**Could this just be unequal precision?** I projected the date-specific relative H2AK119ub changes on a common set of competing measurements. In a simple model of independent date errors, the estimated repeatable fraction of the residual signal is .40 for the early average and .74 for the adult average. Replacing each predictor variance with the between-date covariance in a two-age residual regression still favors the adult signal. For total CG the additional fractions of residual variance are .039 for adult and .003 for P12. The difference remains positive when omitting one adult date. [Coefficients](results/date_precision.tsv.gz) · [Model](code/date_precision.py) · [Caveats](regional_plan.md#precision-check-after-inspecting-predictions). These in-sample error corrections use strong assumptions, only two early dates and a different denominator from the prediction results.

The data leave open an effect in the intervening weeks. The adult profile could resemble the unmeasured period of DNA acquisition more closely than P12 does. Other possibilities include feedback from DNA to chromatin or an adult activity state that contributes to both measurements. A detectable juvenile chromatin difference and a greater adult DNA effect do not by themselves distinguish these possibilities.

## What about the sites that lose long-range contacts?

I queried the DNA at the [independently chosen strongest H3K27me3 windows](../../reviews/synthesis_contacts/README.md). Of the 430 windows, 427 enter the multimodal population. They show a mean adult 5mCG shift of −0.83 points and a 5hmCG shift of +0.91. Their total shifts by +0.09 [−0.35, +0.54] points, and their 5hmCG share rises by +1.48 [1.16, 1.80]. CAC protection changes by −0.41 [−0.76, −0.05]. [Other classes, marker profiles and both ages](results/contact_dna.tsv). Intervals here omit whole chromosomes and can be sensitive to a few developmental gene clusters.

Distant preference can therefore weaken in a chromatin class where the two DNA forms move in opposite directions and average total CG changes little. The change in *which* regions contact one another is more specific than a broadly weakened heterochromatin state. The DNA quantities are per-bin means. The Hi-C preference result aggregates counts at pairs. It would be wrong to interpret this comparison as a dose response between those two measurements at individual loci.
