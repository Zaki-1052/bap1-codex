# Review - Integrated - Assessment

<!-- reviews/integrated/assessment.md -->
# What survives removing an adult batch and changing the cell references?

**The adult strand difference and the separation of the chromatin groups survive leaving an adult batch out of both selection and evaluation.** The ability to reject restricted mixtures is less general. On common sites in seven well-covered mature cell classes plus three young profiles, the measured separation after control-DNA matching exceeds the maximum by 3.28 points. With further matching on external measurements or on other chromatin responses, that excess is uncertain or absent. The much smaller sample shared by all twelve mature references also fails this test.

[Questions and quantitative summary supplied](prompt.txt) · [Independent assessment](response.md) · [Raw response](answer.json) · [Command log](../../logs/consult_integrated.log) · [Follow-up design](plan.md). This was a restricted, no-tool review. The launcher requested claude-opus-5-5 but reported 7,891 positive output tokens from claude-opus-4-8 only. Both versions were used in earlier reviews and the routing issue was previously [reported and accepted](../../memory/communications.md).

## Four pairs of pooled measurements

Each adult pair is one mutant and one control pool in the same sex and batch, with three animals in each. The main contrasts are measured after selecting on other controls. Each stated effect averages the two early control selections. For comparison with the chromosome intervals elsewhere, I show the descriptive t interval across the four values. The four evaluated pairs are distinct. Their control and calibration roles overlap when the sample assignment is rotated. None of these intervals captures every source of uncertainty.

| Adult contrast | F1 | F2 | M1 | M2 | Mean [four-pair interval] |
|---|---:|---:|---:|---:|---:|
| Higher H3K4me3 and RING1B (KR), matched DNA | −9.31 | −8.57 | −9.13 | −8.02 | −8.76 [−9.68, −7.83] |
| Lower H3K27ac (Ac), matched DNA | +4.60 | +4.69 | +3.60 | +4.96 | +4.46 [+3.51,+5.41] |
| KR minus Ac | −13.91 | −13.26 | −12.73 | −12.98 | −13.22 [−14.03,−12.41] |
| KR minus Ac, further matching other responses | −5.43 | −4.69 | −4.24 | −4.58 | −4.73 [−5.53,−3.93] |
| KR minus Ac, within comparable positive H2AK119ub | −15.83 | −14.30 | −14.61 | −14.85 | −14.90 [−15.95,−13.85] |
| evoC fitted T strand slope change | −1.425 | −1.545 | −1.478 | −1.575 | −1.506 [−1.613,−1.399] |
| EM fitted T strand slope change | −1.430 | −1.506 | −1.524 | −1.475 | −1.484 [−1.549,−1.418] |

The first five rows are percentage points of total modified CG. The last two are percentage points per SD of the single-orientation DNMT3A reference score. F and M are female and male. Numerals indicate adult batch. [Full table, including omissions from the final average](observed_pairs.tsv). Dropping one comparison from the average leaves a KR minus Ac gap of −13.39 to −12.99, an evoC slope change of −1.533 to −1.483 and an EM change of −1.502 to −1.470.

### A stricter omission

Omission from the average leaves DNA contributed to earlier steps. I therefore removed adult observations from the screening and estimation together and **recreated** the definitions with fewer controls. A pair omission leaves two adult controls to screen and a third pair to evaluate, rotating the latter. A batch omission leaves a single control of one sex to screen and a pair of the opposite sex to evaluate. I exchanged the sexes and repeated both early selections. Coverage eligibility and panel coordinates remain fixed. For the DNA amounts, I returned to the 1,478,795 eligible 500 bp windows. I balanced the measured screening levels of T and 5hmCG at both ages in 10 and 5 point bins respectively. This is the [four-bin comparison](../../investigations/regulatory_dna/replication.md) with pooled marker labels. It lacks the additional control needed for the main calibrated match.

For the strand test, the set of normal gains can now differ from the original screen. I used only the separately drawn **0.5% sample** of CpGs. Requiring common coverage for both strands of both individuals' pools in both EM and evoC in an evaluated pair leaves 3,052–3,429 sites per assignment. I fitted the same reference-score linear model to the resulting differences of strand gaps. The tests use no effect measurements from excluded adult pools, but the common availability mask from the study design remains. [All 40 assignments](rescreen_assignments.tsv) · [Averages](rescreen.tsv).

| Removed from both steps | KR | Ac | KR − Ac | Held control T difference | evoC strand effect | EM strand effect |
|---|---:|---:|---:|---:|---:|---:|
| None, two other controls for the screen | −9.59 | +5.43 | −15.02 | −0.06 | −1.604 | −1.501 |
| Any one pair, range over four deletions | −9.85 to −9.44 | +5.37 to +5.59 | −15.22 to −14.92 | −0.09 to +0.00 | −1.686 to −1.545 | −1.588 to −1.452 |
| Batch 1 | −9.12 | +6.09 | −15.21 | −0.32 | −1.719 | −1.482 |
| Batch 2 | −9.96 | +5.57 | −15.53 | +0.01 | −1.711 | −1.613 |

The held control 5hmCG imbalance is −1.23 to −1.92 points across these models. These repeated estimates support the sign under stringent sample deletion. They do not improve on the control balance in the primary match.

**One counterexample concerning the chemical split.** With no adult deletion on this small random panel, the T effect of −1.604 comprises −0.778 in 5mCG and −0.823 in 5hmCG. The latter two have difference +0.044 [−0.789,+0.878 across chromosomes]. On the larger 15% target sample with identical coverage rules the difference is −0.497 [−0.646,−0.348]. I tested the two selections after excluding all shared positions. The direct difference of these contrasts is +0.574 [−0.282,+1.429]. Of 30 random partitions of the larger sample with about the same number of sites as the smaller sample, three also give an H decrease as large as or larger than M. The smaller selection is imprecise. I retain the approximately two-thirds M estimate for the main sample. I would not treat that fraction as a general rule for other positions. [All comparisons](sampling.tsv) · [Counts, assignments and subdivisions](sampling_support.tsv).

## A quantitative test of the mixture concern

For reference profile j, let dⱼ be the difference in average modified CG across KR and Ac. With one set of weights per DNA pool, common across loci, any mixture has a difference between the smallest and largest dⱼ. Changing from any such mixture to any other can move it by at most their range. Comparing the *two sets of sites* within a sample eliminates an additive sample shift common to both. This argument does not require knowing the weights. I allow the mixture to change arbitrarily across assignments. The bound is the average of their ranges, potentially more permissive than the range after averaging.

I reapplied the [earlier reference measurements](../mixture_critique/README.md) on the [frozen overlap weights](../../investigations/regulatory_dna/methods.md). Coverage must exist at the **same CpGs** for all laboratory and listed reference profiles. I used the seven better-covered mature classes plus P7 and P21 (≥5 calls each) and the corresponding held P12 control. Each remaining window retains its original weight relative to the others in its arm. Removing windows without coverage changes the balance. Values below are positive magnitudes in points, Ac minus KR for the difference in effects.

| Match | Minimum KR / Ac windows | Observed separation | Maximum from measured profiles | Excess [95% genome interval] |
|---|---:|---:|---:|---:|
| Normal DNA and sequence | 2,758 / 5,710 | 13.20 | 9.93 | **3.28 [0.68, 5.59]** |
| Additional independent normal profiles | 2,709 / 5,619 | 11.13 | 10.82 | 0.32 [−2.41,+2.57] |
| Other measured chromatin responses as well | 2,709 / 5,619 | 4.35 | 8.53 | −4.18 [−9.09,−1.16] |
| Separate comparison with a local H2AK119ub increase | 619 / 1,108 | 15.03 | 7.27 | **7.76 [2.37,9.99]** |

These summaries preserve ≥94% of each arm's original weight before renormalization to displayed precision. The early profiles are enriched precursor, granule and bulk control measurements. They need not represent all such cells. Requiring every one of twelve mature classes instead of seven retains just 341–364 and 605–638 windows in the first row. On those CpGs the separation is 11.87 points and the range **13.78**, even if the calculation of the range still uses only the seven better-covered classes and the three earlier profiles. Loss of genomic support alone can change the inference. This model no longer fails the simple range test. The result does not demonstrate that particular proportions can fit all windows or that composition is the explanation. [Bounds](matched_reference.tsv) · [Each assignment](matched_reference_screens.tsv) · [Levels and weights](matched_reference_levels.tsv) · [Same-coverage sensitivity](coverage_sensitivity.tsv).

The chromosome intervals resample the 19 autosomes 5,000 times with replacement, recomputing the extremal reference classes and renormalizing both arm weights. They condition on the input profiles. Sparse reference data can exaggerate the range of class means. Technical differences between studies, variable preparation, cell recovery or novel cell states can change it in either direction. The original [unmatched calculation](../../investigations/direction/mixture.md) and [unknown-state tests](../mixture_critique/technical.md) have their own denominators and assumptions.

## Where I disagree with the review

* The consultation supports prioritizing the sequence result. The prediction was recorded before the new extraction, after inspecting other measurements from the same mice. It was **not** formally preregistered. Same-site comparisons can still reflect changes in the frequency of cells with different strand profiles.
* Exceeding the measured range runs counter to the particular fixed-profile mixture model. The reviewer inferred the opposite. The new table identifies settings where this exclusion fails. A deconvolution of DNA pools using contact scores in an unrelated study would not give measured DNA contributions. Cell fractions are unknown. No claim of cell autonomy follows.
* No estimate pools EM and evoC as separate cohorts. A random effect for one donor within a three-mouse DNA pool is unidentifiable here. There are no separate measurements for that donor in the main design. I added the direct library contrasts and re-screened omissions instead. The direct difference by age addresses the observed contrast across cohorts. The confounded preparation series limits its biological interpretation. The P12 point estimate is smaller and does not prove absence.
* The reviewer properly limits a general TET, DNMT3A or RNA-elongation claim. I disagree that matching on the magnitude of a mark disproves a causal role, or that a small positive transcript estimate excludes impaired activity. These tests address sufficiency of a simple rule. They leave local substrate context, recruitment and removal open. Adjustment for additional adult responses changes support and could remove part of a shared effect. I retain the opposite-sign means in the explicitly defined comparisons and show the [more restrictive comparison](../../investigations/regulatory_dna/README.md) alongside.
* The determinant test does cancel the two within-control products, as confirmed in [the chemistry audit](../evoc_chemistry/assessment.md). The limited linear model supplies a negative result. I agree with the critic about the need to keep alternative nonlinear explanations. The [relative RNA comparison](../../investigations/long_genes/relative.md) also distinguishes a difference in correlation from the slope of a log ratio. The latter remains modestly positive. It does not directly measure rates.

## Reproduction

Start with the [frozen DNA profiles and calibration](../../investigations/regulatory_dna/methods.md), including [collection markers](../../investigations/regulatory_dna/replication.md), [quantitative H2AK119ub](../../investigations/regulatory_dna/geography.md), [mapped reference data](../mixture_critique/reproduce.md) and [two strand panels](../../investigations/evoc_strands/methods.md). The last script uses the previous two outputs. Run from the workspace root.

~~~bash
source research/code/activate.sh
export JOBLIB_MULTIPROCESSING=0
d="$RESEARCH/reviews/integrated"
"$PY" -u "$d/matched_mixtures.py"
"$PY" -u "$d/pool_checks.py"
"$PY" -u "$d/sampling.py"
~~~

[Reference calculation](../../logs/integrated_matched_refs.log) confirms the archived control and response values before restricting to common support. Its independent screen reconstruction found one boundary rounding discrepancy at 20 points, and retains the original membership. [Omission analysis](../../logs/integrated_pool_deletion.log) reproduced the full-grid four-bin comparison before re-screening. Its joblib import switched to serial mode. All calculations were single-threaded by design. The [first sampling run](../../logs/integrated_sensitivity.log) stopped on a missing import. [Completed sensitivity](../../logs/integrated_sampling.log) uses the correct import and explicitly checks the direct least-squares estimates and the previous small-sample coefficients. Seeds are 273817 for chromosome draws and 3147592 for partitioning.
