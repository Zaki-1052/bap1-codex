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
