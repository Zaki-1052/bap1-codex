<!-- reviews/audit_contacts/README.md -->
# Audit of Hi-C, chromatin and RNA comparisons

**The largest problems concern the background populations and the choice of loop coordinates.** The lab's active Figure 1C and Figure 2E combine estimates and tests that fail different checks. I rebuilt the 110 cells with tested peaks, gene bodies, whole TADs and distinct anchor intervals. I also traced a hidden ranking by prior differential FDR in the raw-count loop pipeline. The reported 3 × 3 results reproduce, but their input selection requires separate evaluation. The [loop review](loops/README.md) covers all 120,475 candidates. Choosing the finest available coordinate gives 7,055/38,066 adult calls. The cluster test gives 8,204/38,069. The lab rules give 8,354/38,053. The main chromatin and RNA associations persist.

The H3K27me3 gain and loss labeling in the **live Figure 4G has already been fixed**. The previously archived figure was reversed. The update agrees with all 10,233 assignments in the Astra reconstruction. I did not change any lab originals.

| Decision | Evidence |
|---|---|
| Select coordinates independently of differential outcome or account for all tested candidates. Report 2C arm occurrences and 2F class overlap explicitly. | [Figure](loops/comparison.pdf) · [Review](loops/README.md) · [Source trace](loops/lineage.md) · [Resolution diagnostic](loops/ranking_diagnostic.tsv) |
| Replace the displayed enrichment comparisons. Retain the associations of RNA and active chromatin with changing loop anchors as descriptive observations. | [Figure 1C](replacement/panel_1C.pdf) · [Figure 2E on existing loop calls](replacement/panel_2E.pdf) · [All 110 corrected estimates](replacement/estimates.tsv) · [Methods and comparisons](panels.md) |
| Retire the previous footprint permutation P values for three analyses in the November batch. Interpret a placement comparison separately from comparison to other tested peaks. | [Evidence from the installed sampler](test_space.log) · [Analytic checks of all 320 entries](prefixes.log) · [Figure 2E spatial effects](checks/spatial.tsv) |
| Retain the direction of Figure 2D. Report occurrences and distinct loci, and specify the actual peak coordinates. | [Correlations](anchor_checks/correlations.tsv) · [Reconstruction](anchors.log) |
| Update ABC Steps 7 and 10. The sign of the broad RNA and H2AK119ub associations persists. | [ABC review](abc.md) · [Corrected strongest links](abc_checks/genes.tsv.gz) · [Corrected element summaries](abc_checks/elements.tsv.gz) |
| Keep the reviewed Astra PC1, nuclear RNA and trans contact calculations. State that the RNA dependence is observational. | [Direct checks](verify_astra.log) · [Methods and limits](verification.md) |
| Use current shared-tree paths on replay. Keep original input hashes separate. | [Moved and changed files](live/verified.tsv) · [Current plot](live/panel.png) · [Replay patch](replay.patch) · [Test log](test_replay.log) |

**Scope.** Focused audit for primary Astra, Dec 19 2026 UTC. Reviewer thread `01a28cd4-96d7-7121-8848-c46d8c7206e1`. All archive statements concern the files recorded in this review. A local figure layout or later manuscript revision could differ. [Reproduction](reproduce.md).

### Proposed central index entries

* **Hi-C pipeline audit.** The prior FDR ranking reproduces every input location, favors stronger adult results at fixed resolution frequencies, and affects the exact list of calls. Independent extraction reproduces all 461,442 saved raw counts. Fixed selection and multiplicity-aware alternatives preserve broad associations. The realized false discovery rate remains unknown.
* **Overlap audit.** The claimed footprint sampler is rejected. Repeated chromosome prefixes explain 320 archived means. Correcting both the tested population and the masking order reverses the Figure 1C H2AK119ub gain association with A. Some Figure 2E signs depend on the comparison population. Distinct questions require distinct denominators.
* **ABC audit.** First-row activity is unsafe before repairing condition-specific omission. Product and normalized ABC ranking do not select the same links for all genes. The broad RNA and H2AK119ub associations remain descriptive.

[Final check log](delivery.log) · [Validation code](check_delivery.py)
