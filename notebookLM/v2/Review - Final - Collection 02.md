# Review - Final - DNA

<!-- reviews/final/dna.md -->
# What can four comparisons of DNA pools establish?

**The difference between the two chromatin groups is large and consistent across the measured adult pools. Biological uncertainty is much greater than the narrow chromosome intervals suggest.** Rebuilding the assignment and statistical model with the actual labels recovered the 13.22-point separation. The original labels give the most negative result among all 16 combinations of adult pool labels. Fully reversing the labels gives a larger magnitude in the opposite direction. I would report all four observed estimates and keep this as a supported exploratory association.

[Original comparison](../../investigations/regulatory_dna/README.md) · [Control omissions](../integrated/assessment.md) · [Independent primary review](../audit_primary/README.md) · [Audit plan](audit_scope.md) · [Recalculation](pool_relabel.py) · [Log](../../logs/audit_pool_switch_part1.log).

## Changing the labels changes the comparison population

Each adult observation is one three-mouse library. Within each sex and batch there is one mutant and one control. For each of the four such comparisons I retained the labels or exchanged them. When I change an adult label **that pool's contribution to the normal reference changes too**. I therefore returned to all 1,478,795 eligible 500 bp windows, selected sites of normal gain anew and repeated the control prediction, weighting and evaluation. The original sample-specific chromatin labels and shared genomic coverage are fixed. KR requires higher H3K4me3 and RING1B. Ac requires lower H3K27ac. Their intersection is excluded. The ranking here is KR minus Ac for the mutant-minus-control difference in total modified CG.

| Assigned adult labels | Separation, percentage points | Number of assignments |
|---|---:|---:|
| As recorded | −13.22 | 1 |
| One pair reversed | −7.56 to −7.03 | 4 |
| Two reversed | −0.29 to +0.63 | 6 |
| Three reversed | +6.18 to +7.06 | 4 |
| All four reversed | +14.45 | 1 |

Only 1/16 combinations reaches the observed separation in the stated direction and 2/16 in absolute value. The exchange design alone cannot support a two-sided P below .05. It addresses a sharp null of exchangeable DNA profiles within these strata. The cohorts are observational, linked backgrounds and preparation effects can matter and the chromatin groups emerged from prior exploration. It is not a randomization test of causal attribution to a single locus, genotype component or chromatin mark. The complete [sixteen outcomes](calibrated_assignments.tsv), [screens](calibrated_swaps.tsv.gz) and [diagnostics](calibrated_extremes.tsv) retain control balance and effects of individual chemical forms.

The physical effects for F1, F2, M1 and M2 are −13.91, −13.26, −12.73 and −12.98. The simple four-pair t interval of −14.03 to −12.41 treats the four measured comparisons as draws from a common population. This assumption and the shared training design can understate uncertainty. The interval over autosomes asks how much the estimate depends on location. Neither is an external validation. Rebuilding the [simpler bin comparison](../integrated/assessment.md#a-stricter-omission) with either adult batch omitted even from screening gives −15.21 and −15.53.

I also tested the original [four-bin comparison](../../investigations/regulatory_dna/replication.md) at both ages, making all 256 choices of the eight within-sex, within-batch or within-suffix label exchanges. A P12 suffix is a grouping convention. It does not establish paired animals. The effects on this scale are −2.46 at P12 and −15.02 in adults, with an interaction of −12.55. Under joint exchange **32/256** have an interaction at least this large in absolute value. This calculation is a test of a sharp null at both ages. It cannot test equality of nonzero effects between ages. The same-sign early difference partly offsets the adult one, so reversing just the early labels can *increase* the interaction. The 16 adult-only choices again give 2/16 at least as large in absolute value for the adult contrast. [All assignments](binned_assignments.tsv) · [Individual screens](binned_swaps.tsv.gz) · [Ranks](binned_extremes.tsv).

## Independent checks of calculation and interpretation

* The control screen uses two control pools at each age. Of the two remaining controls at each age, one supplies calibration values, the other supplies the comparison with its corresponding mutant. I independently reconstructed column order from the sample names, both genotype labels, age, sex and adult batch. I checked disjoint roles for each assignment and the 24 adult contributors. I read the 57 source panels back from their chromosome files and checked their original hashes. The calculation reconstructs the 230-term polynomial ridge prediction from centered cross-products, with a new fit outside each chromosome fold. The maximum absolute discrepancy against the archived predictions at **any** original held-out region was below 1.6 × 10⁻¹⁰ points. The weighting step reuses the [validated overlap implementation](../../investigations/acquisition/stratified.py). The screen, stratum construction, averaging and genotype comparisons were recoded. All 16 original group-by-screen summaries agreed for seven endpoints each. The binned check reconstructs both selection and weights separately.
* [Original donor evidence](../../investigations/cohorts/README.md) and [RNA ages](../../investigations/rna/REPORT.md) matter. Adult evoC and deep EM-seq use the same 24 named animals. The pilot uses four of them. Twelve have K36 measurements. The [seven submitted H3K4me3 preparations, ten adult H3K27ac and twelve adult H2AK119ub preparations](../../investigations/fragments/results/public_metadata.tsv) were collected by May 14 2025. The earliest recorded [adult DNA donor birth](../../investigations/cohorts/results/deep_EM_evoC.tsv) is June 4 2025. Those public chromatin libraries cannot have used the same adult mice under these dates. This observation cannot identify reuse across the other assays. For the principal K4 comparison I retained the sex- and collection-balanced six as specified in [the marker definitions](../../investigations/regulatory_dna/replication.md). The seventh is an unpaired control.
* [Independent reconstruction of the original DNA match](../audit_primary/README.md) recovered all 1,296 estimates over two weighting specifications. The maximum difference between the empirical distributions of held adult control total modified CG is 2.08 points, averaged over assignments. This bounds the difference that a common monotone function of this one measured baseline can generate in group means on a 0–100 scale. It is below the 13.30-point difference in mutant means. This argument cannot exclude unmeasured underlying state, interactions among baselines, measurement error or mixtures. A [direct test against external cell references](../integrated/assessment.md#a-quantitative-test-of-the-mixture-concern) is sensitive to coverage and weighting.
* On the same strand-resolved positions in both assays, 63–66% of the matched weight is represented. The [transferred contrasts](../audit_primary/transfer.tsv) are −13.40 in evoC and −13.23 in EM. Both groups have a smaller fitted strand slope in both assays. With more extensive control for other concomitant responses the two groups have uncertain **differences in slope change**, and both average total effects can become negative. This is a conditional comparison on less common support. Opposite effects are characteristic of the specified normal-DNA match and do not hold for every selection.
* The [prediction about strand difference](../../investigations/evoc_strands/predictions.md) was made after seeing other measurements from these donors. The [same-site audit](../audit_primary/agreement.tsv) shows the assays agree on mean reduction in the strong-sequence group (−3.11 and −3.06) but have r = .072 across measured CpG changes. Of 19,118 sites in the first selection, 6,324 have negative changes in both, 3,399 positive in both, 8,681 differ and 714 have a tie. Cross-sex covariance is positive. Limited depth, pool variability and measurement noise constrain individual classification.
* [Independent worst-case calculations](../audit_primary/unknown.tsv) show that allowing any distribution of the 21,298 untyped modified observations among 14,598,550 callable measurements cannot reduce the fitted 5mCG contribution below half on this screen. Allowing all 22,451 extra observations outside the callable denominator to be arbitrary true calls can. Selection on a smaller random sample and at different sequence thresholds supplies other limitations. The two-thirds figure describes the measured coefficient, not a general enzyme contribution.

## Reproduction

After [the genome-wide study](../../investigations/acquisition/reproduce.md), [control calibration and weights](../../investigations/regulatory_dna/methods.md) and [split-marker study](../../investigations/regulatory_dna/replication.md), use the validated input panels in `work/retained/acquisition/tiles` and `work/retained/regulatory_dna` in the documented layout. The previously analyzed chromosomes are inputs. Both new calculations are deterministic. Use `simple` or `calibrated` in place of `both` to repeat one.

~~~bash
source research/code/activate.sh
nice -n 2 "$PY" -u research/reviews/final/pool_relabel.py both
~~~

Bit order in the output is F1, F2, M1, M2. Zero keeps the pool labels and one exchanges them. The `n` field in the calibrated screen table counts locations used to fit the reference. In the binned table it counts locations with either selected chromatin response before common-support filtering. `retained` and `ess` describe the measured arm after weighting. The columns M and H are the adult 5mCG and 5hmCG effects. The [other repeated numerical and raw reference checks](README.md) are separate from these swaps.


---

# Review - Final - Histone - Placements

<!-- reviews/final/histone/placements.md -->
# What changes when intervals stay inside their specified background?

**The archived permutation means are systematically too low in many cells.** I reproduced these means from the sampler's actual behavior and calculated a corrected expectation at every recorded width. The clearest biological solution to missing adult measurements is to [count directly at fixed developmental peaks](README.md). The calculations below separately show what was wrong with the spatial test.

## Scope and versions

The October `261023_H2Aub_fullpeak_rerun` is the closest source match to the S1G Methods in the supplied manuscript. The November `261101_HM_crosswise` is the closest match to 4M. The [September request for a preliminary comparison](https://ferguson-lab-hq.slack.com/archives/C0A96NS8EKY/p1790222377777459) refers to 400 bp windows. The same developmental file names as the full-peak run appeared in [a November lab exchange](https://ferguson-lab-hq.slack.com/archives/D09GZND8V47/p1793835285839599). The exchanges do not identify the submitted artwork.

I found Cole's [November 12 Cell Reports file in lab Slack](https://ferguson-lab-hq.slack.com/files/U09HUJEN1L1/F0CHCUQHFUJ/cell-reports-s-26-09042.pdf). The connector reports 11.5 MB and returned `execution_failed: file_too_large` against its 10 MB limit. I could read the supplied Markdown and the archived figure runs. I could not view the actual PDF panels. For the figure owner, the [plot and table fingerprints](../../histone_overlap/versions.md) give a way to tell them apart. Affected analyses can be identified now. Attribution to the actual submission remains open.

I found the same usage of `randomizeRegions` in the older H2A.Z study (`260818_H2Az_crosswise`). I included all 800 cells across the two versions, as well as all 36 for the S1G candidate. The [companion review](../../audit_contacts/panels.md) covers 320 cells with one hit allowed per query, including the 4M candidate, 2E and the separate November H2AK119ub comparisons restricted to H3K27ac and H3K27me3. The 64 cells of the primary 4M candidate also appear in the [other histone review](../../histone_overlap/sources/sampler.tsv). They should not be counted as another experiment. Other past scripts named `run_loops_only.R`, `run_loops_updown.R`, `run_loops_fast.R` and the October `run_261026.R` pass `HM_SPACE` as the genome. Check for the same issue before reviving those older versions. The current lab panels and replacement analyses are described separately in [the main audit](../README.md).

## Two different sampling spaces

In the [installed implementation](../../histone_overlap/archive.log), a row ending at E contributes a whole prefix [0,E). Supplying many allowed intervals on the same chromosome therefore introduces many copies of the same positions, including positions outside any allowed region. The analytical expectation for this erroneous model agrees with the archived means to within 3.06 Monte Carlo standard errors over all 836 entries. The standard deviations of the discrepancies were 0.95 and 0.96 for the two H2A.Z sets and 0.96 for the S1G candidate. This is a diagnostic of the original error. Multiple targets share the same random placements.

For the stated alternative, merge the allowed regions. A contiguous segment of length L contributes max(0,L−w+1) possible integer starts of a query of width w. For every target that touches the segment, subtract the starts that fit entirely on either side of that target. Sum over targets to count **overlapping pairs**, allowing several hits per query. Divide by the total number of starts for the width and sum over queries. Each query samples its own mark or contrast's allowed space, with replacement across the autosomes. A query must lie entirely in that space to enter the corrected comparison. I used the original staged BEDs to isolate this error. The fixed-location studies also correct their origin from the underlying DiffBind table.

| Full peak query → target | Eligible queries | Queries with a hit | Observed pairs | Archived expectation | Corrected expectation | Central 95% of placement simulations |
|---|---:|---:|---:|---:|---:|---:|
| Developmental Ub gain → adult Ub gain | 12,224 | 4,550 | 4,559 | 431 | 2,737 | 2,649–2,833 |
| Adult Ub gain → developmental Ub gain | 16,412 | 4,257 | 4,559 | 375 | 6,434 | 6,316–6,570 |
| Developmental Ub loss → adult Ub loss | 12,969 | 968 | 1,003 | 118 | 3,279 | 3,181–3,376 |
| Adult Ub loss → developmental Ub loss | 5,002 | 948 | 1,003 | 147 | 844 | 794–899 |
| Adult H2A.Z gain → adult Ub gain | 3,551 | 962 | 965 | 112 | 1,761 | 1,703–1,820 |
| Adult H2A.Z loss → adult Ub gain | 1,172 | 912 | 916 | 35 | 558 | 526–591 |
| Adult H2A.Zub gain → adult Ub gain | 8,237 | 2,823 | 2,825 | 196 | 3,394 | 3,296–3,485 |

Ub denotes H2AK119ub. The last line concerns the separate modified H2A.Z reagent. The simulation intervals quantify variation under random placement. They do not measure biological uncertainty. Some designations permit near-total selection of an assay's peaks or reuse the same controls. The table asks about geometry within a selected space. It does not imply increased or decreased chemical coupling. The two orientations of one overlap have the same observed number of pairs but different backgrounds. The corrected answers can point in opposite directions. This is one reason to prefer explicit counts on common measured intervals.

For completeness, comparing the two expected pair counts on identical supported queries reverses the sign of observed minus expected in 13/24 cross-contrast S1G candidate cells and 149/360 full and 76/360 summit H2A.Z cells comparing different mark or contrast groups. The count excludes same-group cells. It is sensitive to sparse cells. Requiring that the observed and both expected counts all reach 10 gives 9/17, 80/113 and 4/22. This descriptive restriction was chosen to illustrate sparsity. Several summit rows have very few supported queries. I would retire the previously reported permutation z-scores, P values and derived stars. I supply diagnostic means and a tested sampler. I have not attached new P values to the historical base-pair odds because the statistics and hypotheses differ.

## Reproduction and verification

[Original files, versions and hashes](pair_sources.tsv) · [Every tested definition and outcome](pair_expectations.tsv) · [Analytical calculation](placement.py) · [Diagnostic of earlier implementation](../../histone_overlap/source_check.py) · [Calculation log](../../../logs/histone_placements.log).

The original, supported-only and corrected expectations appear under `archived_mean`, `prefix_expected` and `legal_expected`. `duplicate_prefix_mean` includes the entire original query set. `informative` is the descriptive count ≥10 sensitivity. I tested 180 synthetic cases by directly enumerating legal placements, with duplicate, overlapping and disjoint targets. In an independent [sampler](verify_placement.py) each legal start receives a unique integer rank. I verified all ranks on a small genome. On the actual data I drew 512 placements per query in each of eight query sets, seed 11472. All 16 target means agree with the exact calculation within 1.81 simulation standard errors. [Means and bounds](simulated.tsv) · [Every draw](draws.tsv.gz) · [Log](../../../logs/histone_location_trials.log).

~~~bash
source research/code/activate.sh
export LAB_RS="${LAB_RS:-/data2/rs_256}"
h="$RESEARCH/reviews/final/histone"
"$PY" -u "$h/placement.py"
"$PY" -u "$h/verify_placement.py"
~~~

Keep the archived folder structure under `$LAB_RS/workdir/overlap/runs`. The [related C++ check](../scan_starts.cpp) uses a different statistic, one hit per query, for the Hi-C panel. The present corrections do not alter [the H2A.Z arm measurements](../../../investigations/variant/README.md), which never use these permutations.
