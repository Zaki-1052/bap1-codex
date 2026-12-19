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
