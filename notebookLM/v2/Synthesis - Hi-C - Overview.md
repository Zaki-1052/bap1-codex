# Synthesis - Hi-C - Overview

<!-- synthesis/hic/README.md -->
# The newer Figure 2E also uses summit windows

**One star depends on peak width.** In the December 20 03:28 UTC [2E export](F2E.csv), H2AK119ub losses are weakly depleted at strengthened loop anchors at the lab’s q < .05 cutoff. I recovered the call using the annotation intervals. I would omit the star on a full-peak panel.

[All 24 cells at both widths](compare.tsv) · [Independent R replay](replay.tsv) · [Input hashes and timestamps](sources.tsv) · [Original Phase 2 version check](../../reviews/synthesis_contacts/versions.md)

| Adult H2AK119ub at strengthened anchors | Selected peaks with overlap | Other tested peaks with overlap | log₂ odds ratio [chromosome interval] | q, same simulation |
|---|---:|---:|---:|---:|
| Loss, annotation | 520 / 5,003 | 4,059 / 35,639 | −.147 [−.415, +.121] | .04569 |
| Loss, full | 592 / 5,002 | 4,375 / 35,630 | −.059 [−.324, +.205] | .45916 |
| Gain, annotation | 1,882 / 16,412 | 2,697 / 24,230 | +.049 [−.072, +.169] | .30084 |
| Gain, full | 2,001 / 16,411 | 2,966 / 24,221 | −.007 [−.117, +.103] | .88646 |

This is the only call change and the only sign change among the 24 histone and ATAC comparisons. The altered sign is near zero and unresolved on both geometries. The updated 1C/S1F [72 comparisons](../../reviews/synthesis_contacts/checks/geometry.tsv) use different targets. All 72 retain their direction at full width. These counts supersede neither the earlier paper note's distinct comparison family nor the lab's historical runs.

## What changed

At 04:21 UTC I [compared 86 source identities](../data/hic_identity.tsv) from the 02:05 review with the lab tree. Four differed. The [earlier generator and table](../../reviews/synthesis_contacts/data/lab/) for the spatial-null 2E comparison were no longer at their recorded paths. The [new generator](generator.py.txt) uses [this table](marks.csv) from [a label shuffle](run.R.txt). The general label-shuffle implementation was also updated. I froze the available copies at 04:23 UTC. The [engine](engine.R.txt) matches the current general script and the copy attached to 1C by hash. The earlier spatial test answers a different question.

The label-shuffle comparison uses the tested regions for each mark as its universe. That fixes an important problem from the earlier work. But “fullpeak” in the folder name still leads to the annotation fields in the [shared staging code](../../reviews/synthesis_contacts/data/lab/F1_stage.source.py.txt). For full intervals use `Peak_Chr`, `Peak_Start − 1` and `Peak_End` in BED. The tested universe and both query directions need the same geometry and mask. If the intent is a summit assay, retain the staged numbers and state the window size. [Widths and field matches](../../reviews/synthesis_contacts/checks/lab_widths.tsv).

## Verification

I recomputed the unique merged anchors from the frozen 38,055-loop list. Each peak counts once when it overlaps any anchor of the indicated class, and a peak can overlap multiple classes. I used the lab's whole-interval exclusion mask, applied separately to each width and to the merged anchors. Query hits are compared to the remaining tested peaks of the same mark. The odds ratio adds 0.5 to all four cells. The genomic interval is a nominal 95% t interval from 19 chromosome omissions. The separate label shuffle instead treats the peak labels as exchangeable within each tested universe and does not preserve spatial or width dependence. Hence a close label-shuffle call can coexist with a genomic interval spanning zero.

The [Python reconstruction](../code/refresh.py) uses bioframe overlaps and the doubled smaller exact hypergeometric tail. It recovers every query, universe and overlap count, the rounded odds and enrichment, and confirms the other 18 cells are unchanged. The [R implementation](../code/label_replay.R) instead uses GenomicRanges and one million null draws per cell, resetting the seed to 42 for each mark in the recorded order. The lab corrects six tests within each mark. All 24 staged adjusted probabilities agree within 2 × 10⁻¹⁶. The two programs agree on all 48 counts and exact probabilities. Full-width exact q is .45917 for H2AK119ub losses. The [comparison table](compare.tsv) includes an alternative adjustment across all 24 tests. No correction here covers the full exploratory search.

From a separate copy of `research/synthesis/` with its dependencies in place, run `bash code/run.sh second_read code/refresh.py` and `bash code/replay.sh second_simulation`. The latter writes the R table, with the [private R library setup](../../code/activate.sh). Reproduction uses frozen data, including [the seven original full-width inputs](../../paper/fullpeaks/inputs.parquet) and [earlier lab sources](../../reviews/synthesis_contacts/data/lab/). The past live comparison is a record of a changing tree. Its [audit script](../code/live_sources.py) intentionally failed on the four changes. [Failure and hashes](../logs/versions.log) · [Replacement analysis](../logs/refresh.log) · [Simulation](../logs/labels.log). The files do not establish which artwork has been laid out or submitted.

A [further identity check](../data/paper_last_check.tsv) on December 20 at 05:04 UTC recovered the recorded hashes or expected absences at all 94 unique paths in the two source manifests. [Read-only comparison](../code/closure_versions.py) · [Log](../logs/paper_versions.log). No change to the interpretation of the audited exports.
