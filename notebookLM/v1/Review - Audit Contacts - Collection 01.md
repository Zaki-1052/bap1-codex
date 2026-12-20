# Review - Audit Contacts - Loops - Overview

<!-- reviews/audit_contacts/loops/README.md -->
# Raw counts reproduce, but a prior differential test selected the coordinates

**Use the all-candidate cluster test to assess whether a candidate group changes at any available native resolution. Use the fixed finest-coordinate analysis to locate a signal without choosing its position by genotype effect.** Retain the old results as a traceable comparison. These two approaches agree on the broad chromatin and RNA associations. The list of individual differential calls depends on the rule.

[Comparison figure](comparison.pdf) · [Detailed evidence for selection](lineage.md) · [Calls](calls.tsv) · [Reproduction](reproduction.md) · [Pre-analysis decisions](plan.md)

![Chromatin and RNA associations under alternative loop selections](comparison.png)

## What changed?

The historical coordinate selection takes the best former differential FDR among connected pairs of anchors. The old edgeR inputs were VC-normalized 5 × 5 sums. I recovered all 78,468 selected coordinates from the 120,475 candidate records at the two ages. The later paper code re-extracts **raw** 3 × 3 counts at those locations. It retains the earlier outcome-dependent choice of coordinates.

I returned to all formerly tested candidates and counted the native 3 × 3 windows in the original 12 Juicer maps. All 461,442 sums previously available for the paper's retained windows matched exactly. With the source edgeR version 4.8.2, all 76,907 estimates, P values and within-resolution BH adjustments reproduce to numerical precision. See [adult](../native_adult.log), [P13](../native_P13.log) and [refit](../refit.log) logs.

| Selection and test | Adult increased | Adult decreased | Adult tested | P13 increased | P13 decreased | P13 tested |
|---|---:|---:|---:|---:|---:|---:|
| Historical coordinates | 4,835 | 3,519 | 38,053 | 283 | 222 | 38,854 |
| Finest available per component | 4,132 | 2,923 | 38,066 | 255 | 211 | 38,866 |
| Components containing one candidate only | 2,723 | 1,951 | 22,387 | 190 | 159 | 24,263 |
| All candidates, one test per component | 4,654 | 3,550 | 38,069 | 203 | 166 | 38,867 |

The first three rows fit separate native-resolution robust edgeR quasi-likelihood models with TMM and BH within each age and resolution. The second selects before filtering by the smallest bin size, breaking ties by the two anchor starts. The third refits only the one-candidate components. For the fourth, all candidates at each resolution enter their respective model. The minimum P value times the number of eligible candidates, capped at one, is a conservative test of the global null within a component given valid individual tests. I apply BH across these component P values within age. The direction and location in this row refer to the leading candidate, with no simultaneous confidence statement about its direction or position. All screens use adjusted P < 0.05. BED conversion changes 16 candidate mask flags in adults and 11 at P13. Candidate choices and the count filter can also change eligibility. [Per-resolution flow](refit_summary.tsv) · [R code](../refit.R)

In 38,051 shared adult components, the finest rule changes 10,738 coordinates. It retains 6,767 differential calls, leaves 1,587 source calls below cutoff and adds 287 calls. In 38,053 adult components tested by both the cluster and historical analyses, the cluster test retains 7,654 differential calls, leaves 700 below cutoff and adds 549. None of the calls passing both thresholds reverse direction in either comparison. Earlier and later samples have different candidate sets. A difference in discovery counts does not test a developmental interaction. [All category transitions](transitions.tsv)

## Is this simply a change in resolution?

**Prior ranking selected unusually strong current results even with resolution frequencies held fixed.** I restricted the all-candidate raw reanalysis to complete components with one candidate at each represented resolution, at least two resolutions, and a retained historical representative. All candidate windows had to pass the mask and count filters. This left 14,712 of the 15,675 multi-candidate adult tests and 13,400 of 14,597 P13 tests. I held the new statistics fixed and reassigned which resolution won in the historical analysis across components with the same candidate resolutions. The most restrictive comparison also preserves chromosome and the twofold span interval of the finest candidate. Each group keeps the exact count of assignments to each resolution. I report exact expected values and the central 95% of 10,000 reassignments with seed 8323.

| Age | Components that can change assignment | Hits at the old choice | Expected [reassigned range] | Mean −log₁₀ P, selected vs expected | Mean absolute log₂FC, selected vs expected |
|---|---:|---:|---:|---:|---:|
| Adult | 14,575/14,712 | 3,358 | 3,143.94 [3,104,3,184] | 1.430 vs 1.358 | 0.176 vs 0.169 |
| P13 | 13,281/13,400 | 139 | 127.59 [116,139] | 0.669 vs 0.641 | 0.115 vs 0.111 |

Each **hit** is an all-candidate test with within-resolution BH < 0.05. These rows do not use the historical refit or the component correction. No adult reassignment out of 10,000 reached 3,358 hits. At P13, 363 reached 139. None reached the observed continuous mean test strength at either age. Without span matching, the adult expectation is 3,123.57 within chromosome and 3,120.20 without the chromosome constraint. The excess is modest relative to all adult calls. The 214 excess hits in the fully stratified comparison cannot be called 214 false positives. Genuine effects can make a specific resolution most informative. The ranking also reuses the same library signals, so it cannot establish a fresh test of the selected coordinates. The full candidate cohort remains conditioned on earlier HiCCUPS detection and abundance filtering. The reanalysis cannot independently certify a realized false-discovery rate.

[Resolution diagnostic](ranking_diagnostic.tsv) · [Strata and counts](ranking_strata.tsv) · [Reassignments](ranking_draws.tsv.gz) · [Code](../match_ranking.py) · [Log](../match_ranking.log)

## What can we retain from Figure 2?

The associations below use the tested-region and mask corrections described in the [panel review](../panels.md). They survive all four selection rules. The [complete table](associations.tsv) includes every query and comparison count, the unadjusted odds ratio, a chromosome-and-length comparison and uncertainty. The intervals below describe variability across genomic regions, resampling 19 chromosomes 10,000 times. No animal or assay is held out by changing resolution rules.

| Finest-coordinate rule in adults | Query | Comparison | log₂ odds ratio [chromosome range] |
|---|---:|---:|---:|
| Increased RNA at gained anchors | 244/729 | 1,861/13,847 | +1.70 [1.49,1.91] |
| Decreased RNA at lost anchors | 472/1,169 | 1,670/13,407 | +2.25 [2.04,2.44] |
| Increased H3K27ac at gained anchors | 486/4,995 | 1,015/20,045 | +1.02 [0.82,1.22] |
| Increased H2AK119ub at lost anchors | 2,306/16,415 | 1,425/24,233 | +1.39 [1.19,1.61] |
| Polycomb pairs that gain | 247/497 | 3,885/37,569 | +3.10 [2.70,3.50] |
| Active enhancer pairs that lose | 545/2,653 | 2,378/35,413 | +1.85 [1.64,2.05] |

Changes at the same H3K27ac-positive anchor remain associated with loop changes using full-peak assignments and one mean per exact anchor. Spearman ρ is +0.340 across 16,986 coordinates under the finest rule, +0.342 across 17,483 under the cluster rule and +0.299 across 11,693 singletons. In contrast, there is little consistent excess of **gained** anchors at H2AK119ub gains. The effect under the finest rule is near zero. The CTCF class overlaps several other classes. [Definitions and overlap](lineage.md) · [Class counts](classes.tsv) · [Correlations](correlations.tsv)

## Which outputs to use

* For a position fixed independently of the earlier differential **ranking**, take `rule == finest` in [adult](adult_refits.tsv.gz) or [P13](P13_refits.tsv.gz) and use `FDR` for the per-resolution screen. `bh_age` is provided separately for a family across resolutions. These files contain several alternative fits. Do not pool rows from different rules. Pair records via age and cluster for comparisons within an age.
* For a cluster-wide question use [adult](adult_cluster.tsv.gz) or [P13](P13_cluster.tsv.gz), specifically **cluster_q** and **cluster_direction**. Other FDR and direction fields on these rows describe the uncombined leading test. Cluster boundaries and identifiers are age-specific.
* The complete underlying observations are the six `*_observed.tsv.gz` tables. The [candidate graph](inputs.tsv), [old matrices](old_input.tsv), [class verification](panelF.tsv) and [methods](reproduction.md) explain how they were assembled. This audit changes no shared inputs or published figure files.


---

# Review - Audit Contacts - Overview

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


---

# Review - Audit Contacts - ABC

<!-- reviews/audit_contacts/abc.md -->
# ABC summaries after restoring missing values

**Two summaries need relabeling or recomputation.** The negative relation of activity to H2AK119ub and positive relationship of summed activity × contact to RNA survive. The changes matter especially for locus selection. [Executable analysis](abc.py) · [Source hashes, versions and checks](abc.log)

### Which link is strongest?

In `repos/mariner_hi-c/abc/scripts/step7_rnaseq_integration.py` lines 81–94, the script chooses each gene's link with the largest absolute change in **normalized** ABC. It reports the change in the unnormalized product from that same link as `max_delta_unnorm`. Lines 322–348 call this the strongest unnormalized signal. Each quantity has a different ranking. If the intended comparison uses the very same link, rename the product column to `product_at_max_abs_delta_abc`. To ask about the largest absolute product change, choose the index separately.

I reconstructed the 13,749 original rows from `delta_abc_with_rnaseq.tsv`, checking the two estimates, the top start and the joint selection flag. A strictly larger absolute product change is available for **3,291/13,749** genes, including 598/1,895 with adjusted RNA P < 0.05. After applying the [validated historical pair repair](../../investigations/contacts/abc.md), 212/13,749 genes change their top normalized ABC coordinate. The joint screen remains 957 genes using |ΔABC| > 0.01, RNA adjusted P < 0.05 and |RNA log₂ fold change| > 0.5. ABC cutoffs here concern effect size.

| Predictor and adult RNA log₂ change | Original 13,749 genes | Restored 13,749 genes |
|---|---:|---:|
| ΔABC at largest absolute ΔABC | 0.086 | 0.096 |
| Product change at that same link | 0.190 | 0.199 |
| Product change at largest absolute product change | 0.290 | 0.301 |
| Sum of product changes | 0.343 | 0.360 |

Values are descriptive Spearman correlations on a fixed candidate cohort. These differences do not by themselves distinguish the role of contact from activity or distance. [All gene sets and agreement counts](abc_checks/rna.tsv) · [Recomputed summaries](abc_checks/genes.tsv.gz). The column `delta_unnorm` is still the product at the top normalized link, while `product_max` gives the separately chosen value. Printed-score ties retain the first source row.

### Does a given element have one measured activity in each genotype?

`step10_k119ub_abc_correlation.R` lines 165–182 takes the first target's activity for a whole element, assuming the value is shared. But lines 106–119 of `step6_delta_abc.py` fill zero after joining above-threshold target tables. This makes activity vary by target for **8,195/37,431** elements. Applying the saved correction to the 179,709 links restores both activities in every case. I verified all restored values against both original ABC Neighborhoods tables. The number of elements with target-dependent activity becomes zero.

The Step 10 table is the version joined by greatest interval overlap to `abc/K119ub_allATAC_diffbind_results_summit_appended_ap.txt`. It is distinct from the older bigWig example in `abc/docs/step10-k119ub-abc-correlation.md` and from the primary H2AK119ub peak universe used in the manuscript checks. I reproduced all original activity and product summaries and selected Fold values. Correcting the ABC element starts for the one-based IRanges operation did not alter the 35,777 selected elements or their matched peaks. These represent 35,255 different H2AK119ub regions.

| Step 10 metric against H2AK119ub Fold | Original | Restored |
|---|---:|---:|
| Activity change | −0.208 | −0.233 |
| Mean ABC score change | −0.155 | −0.184 |
| Mean product change | −0.248 | −0.266 |

Of the 35,777 matched elements, 7,894 have conflicting activities across targets in the original rows. Restoring the activity changes the first-row estimate at 3,184 using the numerical tolerance in the [script](abc.py) and **reverses its sign at 1,265**. Restricting to 25,636 non-promoter elements gives −0.277 after repair. [Full table](abc_checks/activity.tsv) · [Recomputed elements](abc_checks/elements.tsv.gz). The latter contains original BED coordinates and the selected zero-based source row index `peak` after reading the header. Recalculate downstream stratifications using restored values before selecting examples. The analysis preserves the historical inclusion set. It does not recover never-selected pairs or identify causal enhancer targets.
