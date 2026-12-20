# Review - Audit Primary - Overview

<!-- reviews/audit_primary/README.md -->
# The two assays agree closely on average. Individual CpGs remain noisy.

**Keep both principal numerical findings. Qualify the scale of agreement.** The mean change in the sequence-oriented strand gap is −3.11 points in evoC and −3.06 in EM-seq on identical strong-preference CpGs. At individual CpGs, the two measured changes correlate only 0.072. The mean difference between the chromatin groups also survives a direct comparison on the same strand-resolved positions. The two groups have opposite **mean** responses and a weaker sequence association in both. The evidence for the size of the narrowing differs by comparison.

This final audit was requested by primary Astra. I read the results before these checks. [Questions and order](plan.md) · [Methods, input identities and reproduction](methods.md) · [Verification and digests](verify.log). Codex thread `01a28ce1-e5b6-7241-9bfc-3014ffbc8b31`. I used the current measured samples, marker definitions and frozen weights. There is no additional Bap1 cohort.

## What does assay agreement mean?

Take the side with the higher score in the biochemical DNMT3A reference and subtract the other. Require a score difference ≥2 single-orientation standard deviations. At each CpG compare the two adult genotype effects on that gap. I averaged the two held-out sex comparisons per control screen before comparing sites. Each control choice contributes equally. The eight adult evoC pools and eight EM pools contain the same 24 donors. T is total modified CG in evoC or protected CG in EM. All changes are mutant minus control.

| Common minimum calls per strand in all 24 libraries | Sites per selection | evoC gap change | EM gap change | Correlation across positions | Same sign among nonties |
|---|---:|---:|---:|---:|---:|
| 1 | 18,355–19,320 | −3.111 | −3.063 | 0.072 [0.062, 0.082] | 53.08% |
| 3 | 9,560–10,098 | −2.555 | −2.632 | 0.086 [0.069, 0.102] | 53.11% |

In screen 11 at minimum one, both assays gave negative changes at 6,324/19,118 CpGs and positive changes at 3,399/19,118. They had opposite signs at 8,681 and a tie in one or both assays at 714. Across the four screens independent signs with the same marginal frequencies would agree 51.04% of the time after excluding ties. The observed excess was 2.04 [1.53, 2.54] percentage points.

The low observed correlation does **not** show that the technologies captured different biology. The changes have substantial dispersion across sites, with SDs of 21.37 and 14.21 points. Comparing one sex measured by evoC with the other sex measured by EM gives a positive covariance of 19.66 [13.59, 25.73] squared points. In contrast, the covariance of the **differences between assays** across sexes is −3.39 [−16.66, 9.88]. Some variation recurs across separate pools and assays. There is little evidence here of a recurring assay discrepancy. Finite depth and differences among pools can obscure agreement. These measurements cannot tell how many positions have a true change of either sign.

[Agreement estimates](agreement.tsv) · [All counts and denominators](agreement_sites.tsv) · [Original gap table](../../investigations/evoc_strands/results/rates.tsv.gz). Unless otherwise specified, brackets are 95% intervals from omitting whole autosomes with the measured pools fixed. Neither biological sampling nor selection among many analyses is accounted for by these intervals.

## Do the two observations hold on the same positions?

I transferred the [original calibrated window weights](../../investigations/regulatory_dna/results/gain_quadratic_main_weights.parquet) to sampled CpGs with ≥1 call per strand in every library. The KR arm gained H3K4me3 and RING1B. Ac lost H3K27ac. I excluded the intersection and used only the age-gain selections (at least 20 points in separate control pools). I divided the window's weight equally among retained CpGs. Both assays and all terms in the following table use the same positions in each assignment. Slopes use all these CpGs and the [original multiple regression](../../investigations/em_strands/methods.md). Units are percentage points per single-orientation score SD. The model describes resemblance to a reference sequence preference. It cannot measure an enzyme flux.

| Calibrated window match | KR | Ac | KR minus Ac |
|---|---:|---:|---:|
| Sampled CpGs | 3,395–3,611 | 6,074–6,378 | |
| Windows | 1,921–2,047 | 3,779–3,999 | |
| Original weight retained | 63.0–65.4% | 63.4–65.6% | |
| Held P12 control T (%) | 30.91 | 31.38 | −0.47 |
| Held adult control T (%) | 65.14 | 64.96 | +0.19 |
| Adult T effect, evoC | −9.29 | +4.11 | −13.40 [−14.47, −12.33] |
| Adult T effect, EM | −9.20 | +4.03 | −13.23 [−14.10, −12.36] |
| Adult control slope, evoC | 3.297 | 3.417 | −0.120 [−0.534, +0.293] |
| Adult control slope, EM | 3.367 | 3.441 | −0.074 [−0.748, +0.600] |
| Change in slope, evoC | −1.666 | −0.942 | **−0.724 [−1.275, −0.173]** |
| Change in slope, EM | −1.955 | −1.194 | **−0.761 [−1.381, −0.141]** |

Both groups have negative slope changes in each of four adult pool comparisons in each assay. The mean T difference between the groups comes predominantly from 5mCG (−12.87 points). The difference in fitted **strand slopes** has a larger point contribution from 5hmCG (−0.861) than 5mCG (+0.139). These distinct estimates cannot be used interchangeably.

Two limitations matter.

* Restriction to strong preference leaves 21.0–22.3% of the KR and 20.2–21.7% of the Ac matched weight. In Ac the mean evoC changes on the favored and other sides are +4.13 and +5.19. Their gap change is −1.06 [−2.22, +0.10] versus −1.82 [−2.48, −1.15] in EM. The two Ac genotype effects on the individual strand means are clearer than the difference between them in evoC. The transferred Ac and KR groups now differ by 1.11 points in adult control T.
* Transferring the weights that additionally match external profiles and other chromatin responses gives −5.96 and −0.96 for the two mean evoC effects. Both fitted slopes still weaken in both assays, but KR minus Ac is uncertain at −0.444 [−1.391, +0.502] in evoC and −0.066 [−1.066, +0.935] in EM. Conditioning on concomitant responses changes the population and can remove genuine effects. These estimates cannot establish mediation.

[Estimates with all four adult pairs](transfer.tsv) · [Every assignment and retained weight](assignments.tsv) · [Original window study](../../investigations/regulatory_dna/README.md). The full study and the [earlier mean-only audit](../match_audit/README.md) have different depth and weighting rules.

## How similar are the control distributions?

The full calibrated match reconstructs to −8.757 and +4.464 points. All 1,296 audited entries across this match and the broader adjustment agree with the [archived assignments](../../investigations/regulatory_dna/results/gain_quadratic_main_assignments.tsv.gz) to within 5 × 10⁻¹⁰ points. The two arms' mean absolute distance between held-out adult control T quantiles is 0.53 points. The maximum difference of their cumulative frequencies averages 2.08 percentage points. The corresponding maxima for P12 T and for change over age average 1.90 and 2.45 points.

Thus even a common monotone prediction of adult mutant T from measured adult control T alone, bounded within 0–100, can produce at most a 2.08-point fitted mean separation averaged over the eight assignments. The observed mutant means differ by 13.30 points. This descriptive bound allows a different monotone curve in each assignment. Residual fluctuations, latent true states, joint profiles, measurement error and nonmonotone relationships are outside this calculation. [Full distributions summarized by assignment](balance.tsv) · [Exact recalculation](recount.tsv).

## How much could unknown calls change the attribution to 5mCG?

The main adult fitted slope change is −1.506 points per reference SD. Let D be the change in the 5mCG slope minus half the change in the T slope. D is negative when the measured 5mCG reduction exceeds half the reduction in T. For all eligible adult observations with nonzero leverage the archives contain 21,298 untyped modified calls among 14,598,550 callable observations, plus 22,451 additional observations in `num_total`. I assigned the unknowns in the directions that maximize and minimize D while holding the selection fixed.

| Quantity | Observed | Untyped modified calls reassigned | Also include every extra observation | Both types reassigned by 8-mer alone |
|---|---:|---:|---:|---:|
| T slope change | −1.506 | −1.506 | −1.709 to −1.303 | −1.563 to −1.449 |
| D, slope | −0.244 | −0.431 to −0.065 | −0.634 to +0.137 | −0.363 to −0.134 |
| D, strong raw gap | −0.728 | −1.040 to −0.404 | −1.342 to −0.115 | −0.929 to −0.527 |

These are mathematical ranges on fixed data. The maximal perturbation treats all extra observations as genuine cytosines of unknown state and can assign them differently by sample, position and strand. The data do not establish such an error. The strong raw gap uses common evoC coverage. I would retain “most of the measured adult reduction in this selection comes from 5mCG” and avoid a general fraction for all positions. The smaller [0.5% selection](../integrated/assessment.md) already illustrates sampling uncertainty. [All depth rules and extrema](unknown.tsv).

## Suggested changes and central index entry

In the [synthesis](../../FINDINGS.md), clarify that the adult assays agree closely **on average** about the change on each side, with weak agreement of individual measured gap changes at available depth. Distinguish the original unmatched, strong-sequence comparison from the weighted results above. No sign, coordinate, denominator or sample-assignment error affecting the primary estimates was identified in the audited paths.

Suggested index entry for primary Astra. The [final audit](README.md) checked the largest strand and region claims against both count archives, overlap weights and per-assignment DNA profiles. Opposite mean T effects and decreasing strand slopes coexist on the same calibrated windows. Individual measured gap changes correlate weakly (r = 0.072) despite a shared cross-sex signal. The measured majority 5mCG contribution survives all reallocations of untyped modification alone. Including every extra observation adversarially permits a smaller contribution. Secondary checks are exploratory and reuse the original pools.


---

# Review - Audit Primary - Methods

<!-- reviews/audit_primary/methods.md -->
# Scope, assumptions and reproduction

[Audit conclusions](README.md) · [Questions and chronology](plan.md). I reviewed primary Astra's code and existing independent checks before constructing these tests. No external searches, new data or model selection were needed. The comparison concerns two completed studies and their intersection. All analyses are conditional on the developmental screen, common study coverage requirements and available sample identities.

## Code and experimental units reviewed

* The [DNA selection](../../investigations/acquisition/trajectory.py) screens on two control pools per age. The [panel sampler](../../investigations/direction/select_targets.py) independently draws a 15% sample from the union of tails and a 0.5% random sample. Their realized sets overlap. Within a screen, taking the 15% indicator and that screen's gain flag preserves equal inclusion probability among eligible CpGs in that screen. The 0.5% panel does not enter my tests. The original common dyad mask already depends on coverage in all libraries. Holding the assay value out of a screen does not hold its coverage out.
* I inspected the [evoC extractor](../../investigations/evoc_strands/extract/evoc_panel.py), [evoC release checks](../../investigations/evoc_strands/verify.py), [EM release checks](../../investigations/em_strands/release.py) and [donor bridge](../../investigations/cohorts/results/deep_EM_evoC.tsv). A dyad uses forward C and the complementary cytosine at the following reference G. The evoC archive uses counts in the order M, H, total modified, unmodified, all observed. EM stores coverage and a percentage in hundredths. Rounding reconstructs a unique integer at these depths. [My readers](inputs.py) load both [evoC](../../investigations/evoc_strands/input/evoc_strands.zip) and [EM](../../investigations/em_strands/input/cg_strands.zip) from their binary members and enforce count, coordinate, pairing, motif order and dimension checks. I did not access the Expanse originals or re-establish animal identity from raw tissue. The 16 evoC and 8 EM samples include four measured pools per genotype and age in evoC and the same adult contributors in EM. Each contains three mice. Control screens overlap, pooling precludes per-animal effects, and the age groups differ in preparation and subjects. [Cohort caveats](../../investigations/cohorts/README.md).
* The forward standardized [profile table](../../investigations/sequence/preferences.py) is reused. I rebuilt reverse-complement indices, subtracted reverse scores from forward scores and kept A, B, TM, D1, A shifted +21 and TM shifted +21 plus an intercept as in [the EM model](../../investigations/em_strands/primary.py). The scale is the SD for one orientation on all 4,096 possible contexts. I used the encoded motifs and the existing sequence audit. I did not regenerate the full genomic index or re-interpret the enzyme workbooks. [Original biochemical limitations](../../investigations/sequence/methods.md).
* The [evoC regressions](../../investigations/evoc_strands/chemistry.py), [direct averages](../../investigations/evoc_strands/observed.py) and [orientation rules](../../investigations/em_strands/sides.py) agree on the signs and order of the comparisons I checked. The adult batch opposite the selection supplies the test pools. The P12 suffix is a within-age assignment only. I also inspected the [timing product](../../investigations/evoc_strands/line.py), [corrections for repeated counts](../../investigations/evoc_strands/scale_test.py) and [chemical partition](../../investigations/evoc_strands/weighted.py). The same-control terms in the simple determinant cancel. The repeated mutant product of a mean T and an H gap in the extension requires the indicated within-strand correction under nested multinomial sampling. I did not retest the sampling assumptions or independently reproduce all secondary models. The published-in-workspace [independent R check](../../investigations/evoc_strands/results/timing_check.tsv) addresses the computation.
* I inspected [chromatin count construction](../../investigations/acquisition/readouts.py), [the screen](../../investigations/regulatory_dna/screen.py), [control prediction](../../investigations/acquisition/calibrate.py), [weight fitting](../../investigations/acquisition/stratified.py), [contrasts](../../investigations/regulatory_dna/match.py) and [collections](../../investigations/regulatory_dna/split_markers.py). Marker nomination uses a 1 kb central measurement on 500 bp windows, which can overlap neighboring measurements. The pooled thresholds require ≥10 fragments and log₂ ratios beyond ±0.5 using mean per million plus 0.25. Marker labels use mutant chromatin, also as predictors of normal DNA in the calibration. Calibration and evaluation use opposite sexes at the remaining batches. I saw no evaluation DNA fraction used to train its own prediction. The fitted screens and all previous explorations share material. Some additional adjustment uses chromatin measured on overlapping donors, particularly H3K36me2 in adult batch 2. Separating library collections does not make the resulting DNA validation a separate biological cohort. The [earlier match audit](../match_audit/methods.md) independently checked integer counts and individual pairs. I used the frozen weights and archived signal summaries without repeating mapping or fitting the logistic model.

## Calculations

**Observed agreement.** [agreement.py](agreement.py) reconstructs the directional gap for every selected CpG by multiplying plus minus reverse by the sign of A. For each assay it averages the genotype difference over the two evaluated sexes. The reported correlation is the mean of the four within-screen Pearson correlations. For sign comparisons a magnitude below 10⁻⁹ percentage points is a tie. Both nonzero signs agree by chance under independent marginal frequencies with probability pq + (1−p)(1−q), for observed positive fractions p and q among pairs with no tie. Report the difference of observed and expected in the same chromosome omissions. To assess reproducibility of positional variation, center each sex's measured genotype change over the CpGs within screen and assay. Compute mean products for every pairing of assays in opposite sexes and for the assay discrepancy in the two sexes. The cross-assay estimate averages the two assignments of sex. Common technical, developmental and sequence factors can recur across sexes. These covariances concern measured profiles with no reliability correction. [Final log](agreement.log) · [Initial sign comparison](agreement_initial.log) · [Direct contrast added](agreement_contrast.log).

**Transferred matching.** [transfer.py](transfer.py) maps CpGs by autosome and start of the 500 bp window. It recomputes both disjoint groups from the [archived chromatin measures](../../investigations/acquisition/results/windows.parquet), checks all gain and marker flags against the [strand panel](../../investigations/direction/results/em_panel.parquet), and verifies that the calibrated and evaluated controls have the intended identities. At retained windows the window mass is divided by the number of eligible CpGs. Original masses renormalize over represented windows separately within each arm. For each arm, sex and screen, fit the change in the plus-minus percentage on the weighted design by least squares, multiplying each row and response by the square root of its weight. The A coefficient is the slope estimate. For the raw strong comparison orient each CpG by A. Magnitude ≥2 selects strong preference. Equal weight per strand differs from pooling read counts. The unweighted check uses equal CpG weights and reproduces 32 original joint comparisons with their genomic intervals and pair values. The columns `mass` and `retained_window_ess` on raw rows describe equal-window availability only. They do not enter the raw estimate. `core` refers to the calibrated control match and `common` to the more extensive full model from [the original study](../../investigations/regulatory_dna/methods.md). `M1` through `F2` average repeated appearances of each measured adult pair. P12 control diagnostics in these rows are indexed by the adult assignment, not specific P12 libraries. [Final log](transfer.log) · [Initial calculation](transfer_initial.log). I simplified control-only handling of P12 in the final fit. The reported estimates in the two logs agree at displayed precision.

**Balance.** [balance.py](balance.py) reads the large window summary and eight calibration tables, recovers strata of predicted control T and H at each age and checks the equality of arm masses. At each assignment it reconstructs 27 endpoints in both arms and their difference, for two models. It evaluates the maximum absolute difference of two weighted empirical cumulative distributions, D, and the integral of that difference in absolute value. The latter equals the mean distance between quantiles, which I verified against SciPy's Wasserstein distance. If g is monotone and valued in [0,100], it is a constant plus a sum of signed steps of the same sign and total magnitude at most 100 on the finite measured support. The mean contrast for each unit step has magnitude at most D. Thus the maximum separation under g is bounded by 100D, even if the curve is chosen after observing the data. Comparing predicted and observed group averages is descriptive. The bound does not address factors absent from that scalar model. [Log](balance.log).

**Unknown calls.** [unknown.py](unknown.py) residualizes A on the other columns by direct least squares. Dividing the residual by its squared norm gives the vector taking a strand response to its A coefficient. The strong gap instead uses sign(A) divided by the selected count. Subtract control from mutant, reverse the influence of the minus strand and combine repeated uses of the same library **before** assigning unknown observations. A linear contrast has fixed coefficients for each possible call. For D these are +0.5 for M, −0.5 for H, and zero for unmodified. Each untyped modified observation can take either modified value. The extended test additionally allows every extra observation (num_total minus callable) to take any of the three values, with num_total as the new denominator. I compute the midpoint and half range for each unknown and sum absolute weighted half ranges. The constrained version pools signed half ranges within oriented sequence and unknown type before taking absolute values. Each estimate is optimized separately. I do not claim a joint allocation attains every endpoint's extreme simultaneously. The measured counts do not bound misclassification, selective loss before counting, or informative missingness at excluded positions. [Log](unknown.log) · [Validation](verify.py) including exact enumeration of a small constructed example.

For the chromosome intervals remove all entries on one of 19 autosomes, repeat the calculation, and average screens and relevant sex assignments. The half width is the 97.5th percentile of a t distribution with 18 degrees of freedom times √18 times the population SD of the 19 omitted estimates. Direct differences share the same chromosome omission in both groups. The original matching weights are fixed except for renormalization. These exploratory checks have no multiplicity adjustment.

## Reproduction

Starting inputs include the two distributed archives, archived weights, [screen metadata](../../investigations/regulatory_dna/results/calibration_gain_quadratic.tsv), and retained products under work. Recreate `retained/sequence/profiles.npz` via [sequence preparation](../../investigations/sequence/reproduce.md), `retained/acquisition/full_panel.parquet` via [integration](../../investigations/acquisition/reproduce.md), and `retained/regulatory_dna/gain_quadratic_*.parquet` via [screen calibration](../../investigations/regulatory_dna/methods.md). The logs give SHA-256 values and versions. These fixed-data calculations require no random seeds.

~~~bash
set -e
source research/code/activate.sh
export POLARS_MAX_THREADS=2 TMPDIR="$WORK/scratch/audit_primary"
export XDG_CACHE_HOME="$TMPDIR/cache" MPLCONFIGDIR="$TMPDIR/mpl"
mkdir -p "$TMPDIR"
cd "$RESEARCH/reviews/audit_primary"
for stage in unknown transfer balance agreement verify
do
    "$PY" -u "$stage.py" >"$stage.log" 2>&1
done
~~~

All five final commands completed with exit status 0. [Final verification](verify.log) includes script and table hashes, checks of the signs, denominators, exact bounds and named pool averages. The [initial verification](verify_initial.log) emitted a pandas performance warning, resolved by sorting the multi-index. The recorded individual runs used the commands above separately. The optional private scratch directory contains no required intermediate.
