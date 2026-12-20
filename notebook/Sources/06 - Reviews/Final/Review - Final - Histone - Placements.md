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
