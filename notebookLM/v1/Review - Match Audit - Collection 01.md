# Review - Match Audit - Overview

<!-- reviews/match_audit/README.md -->
# The two groups separate in the mean. Individual windows often depart from the expected pattern.

**The adult DNA contrast survives a change of assay, a match on individual CpGs, and an independent choice of window pairs.** I would describe the groups as having similar mean control chemistry at two ages. The data leave room for different developmental histories, distributions of cell states and local regulation. Several chromatin changes distinguish the groups. I see no basis for attributing the contrast to RING1B or another individual marker.

I reviewed the [regulatory DNA comparison](../../investigations/regulatory_dna/README.md). KR denotes windows gaining both H3K4me3 and RING1B. Ac denotes windows losing H3K27ac. The intersection is excluded from both. All pass a ≥20-point normal gain screen on separate controls. Effects are mutant minus control in percentage points of total modified CG. Contrasts subtract Ac from KR. Brackets are 95% chromosome jackknife intervals conditional on these samples and fitted weights. The four pools per age and genotype recur in multiple assignments. [Plan and timing](plan.md) · [Methods and reproduction](methods.md).

## What a second assay shows

Using the original window weights on sampled CpGs covered in all eight [deep EM libraries](../../investigations/em_strands/methods.md), the two control means in EM are 64.64% and 64.59%. There are 2,054–2,205 KR and 3,951–4,179 Ac windows across assignments.

| Assay and match on the same covered sites | KR | Ac | Contrast |
|---|---:|---:|---:|
| evoC, core | −9.22 | +4.23 | −13.45 [−14.40, −12.50] |
| EM, core | −9.25 | +4.08 | −13.33 [−14.11, −12.55] |
| evoC, full chromatin adjustment | −6.02 | −0.71 | −5.31 [−7.54, −3.07] |
| EM, full chromatin adjustment | −5.99 | −0.66 | −5.32 [−7.50, −3.14] |

The core EM minus evoC contrast is +0.12 [−0.50, +0.74]. Both assays use the [same adult animals](../../investigations/cohorts/README.md). This agreement supports the total measurement. EM cannot confirm the 5mCG versus 5hmCG attribution. The full adjustment includes other mutant responses and changes the population receiving substantial weight. Here the Ac effect in EM is uncertain [−1.76, +0.43]. Only the relative ordering persists clearly. [Estimates](effects.tsv) · [Assignments](assignments.tsv) · [Support](support.tsv).

## Are different kinds of CpGs driving the contrast?

After equalizing the distribution of reference **NCGN** sequence and ten-point bins of control total and 5hmCG at both ages, the contrast is −14.23 [−14.92, −13.55]. The held-out control total differs by −0.23 points and 5hmCG by −0.57 in adults. Matching the full eight bases gives −15.91, but retains as little as 4.5% of the initial weight and leaves 0.87 points of adult 5hmCG imbalance. These tests reduce concern about measured local chemistry and sequence. The reweighted subsets differ, so I would not interpret a stronger contrast as evidence of amplification.

I ranked CpGs **within each window** by control developmental gain using three reference pools per age. In held-out pools, the bottom third gains about 19 points and the top third gains 48 in both groups. The adult contrast is −11.02 in the bottom third and −14.64 in the top. The high minus low difference is −3.62 [−4.10, −3.14]. The corresponding differences are −3.90 for 5mCG and +0.31 [−0.23, +0.85] for 5hmCG. EM gives −3.73 [−5.20, −2.26] in windows with both thirds sampled. Thus larger gains distinguish a stronger response within the same window, yet slower-gaining CpGs still contribute substantially. This ranking also changes absolute control levels. It cannot separate a developmental effect from saturation. [Ranks](effects.tsv) · [EM check](depth_results.tsv).

## How often do individual windows agree?

A separate one-to-one match on the same chromosome uses only two screening controls per age. Of 3,138 KR and 7,037 Ac windows in the first screen, 2,433 pairs met the match. I asked whether the prediction held separately in **both** remaining sex pools.

| Observed adult effects | First screen | Reverse pattern | Mean frequency across four screens |
|---|---:|---:|---:|
| KR lower than Ac | 1,779/2,433 | 214/2,433 | 73.2% [71.7, 74.8] |
| KR negative and Ac positive | 978/2,433 | 48/2,433 | 40.0% [38.4, 41.6] |
| KR below −5 and Ac above +5 | 497/2,433 | 5/2,433 | 20.0% [18.6, 21.3] |

The mean contrast is −15.80 [−16.49, −15.12]. Adult 5hmCG remains 1.98 points lower in KR. Matching additional seven-week external WGBS and TAB brings that gap to 1.26 points and leaves 73.1% in the expected order. The rates describe observed pool differences, including noise, in selected genomic pairs. They do not establish the prevalence of true responses or coordinated changes between paired loci. [Every denominator](pair_assignments.tsv) · [All estimates](pair_results.tsv) · [Pair identities](pairs.tsv.gz).


---

# Review - Match Audit - Methods

<!-- reviews/match_audit/methods.md -->
# How I checked the matched comparison

[Findings](README.md) · [Order of questions and prior knowledge](plan.md)

**Reproduction.** Prepare the [original main assignment and weight files](../../investigations/regulatory_dna/methods.md), [common CpG word grid through grid.py](../../investigations/sequence/reproduce.md), and [deep EM release](../../investigations/em_strands/reproduce.md). From the workspace root run the deterministic stages below with the [wrapper](run.sh). In the original execution each stage ran separately. Logs append, tables regenerate. Python and package versions, code hashes and main input identities appear in the run logs. The only additional working product is the regenerable 27 MiB `work/scratch/match_audit/dyads.npz` from the first stage.

~~~bash
bash research/reviews/match_audit/run.sh extract audit pairs depth coverage verify
~~~

## What I could reproduce

[Extraction](extract.py) uses mm10 plus-strand C positions, SHA-256 checked against the original [grid](../../investigations/sequence/results/grid.tsv) and [count records](../../investigations/acquisition/results/tiles.tsv). I used the prior common coverage grid and chromatin summaries. I did not remap reads or independently nominate markers. I reapplied the central kb depth and log₂ thresholds and the ≥20-point developmental cut to the 131,550-window tail panel. All 16 integer exports gave the stored window depth and, after float32 rounding, the exact T (any modification), M (5mCG) and H (5hmCG) averages on the union of 12,633 disjoint-group windows and 104,483 CpGs. These use equal weights per CpG within 500 bp and `num_modC + num_C` as denominator. [Chromosome counts](extraction.tsv) · [Log](extract.log). The final print in the log sums all columns. Only the window and dyad sums have a useful interpretation.

[Audit](audit.py) recovers sample roles from [library names, sex and batch](../../investigations/acquisition/results/libraries.tsv), verifies arm membership, mass within each stratum and effective sample sizes, and applies saved weights to the individual CpGs. Across 5 weight sets × 8 assignments × 3 arm summaries × 21 measurements, the maximum deviation was 4.77 × 10⁻⁷ points. The implementation reproduces the calculation conditional on the original fits. [Checks](reproduction.tsv) · [Audit log](audit.log).

I found no use of evaluated DNA percentages in the within-assignment [screen or fit](../../investigations/regulatory_dna/screen.py). The shared coverage requirement can still select on recovery. The calibration uses chromatin indicators from mutant comparisons along with measured control DNA and sequence. Its predictions are allowed to exceed 0–100. In the two arms against held-out controls, it worsens mean squared error relative to the measured screen in 6/16 P12 T and 4/16 adult T comparisons, and improves all 16 comparisons at each age for H. [Input diagnostic](../../investigations/regulatory_dna/results/prediction_gain_quadratic.tsv) · [Recalculation](verify.log). The differences in mean T and H on held-out controls are all within 0.09 points in the core match averaged over assignments. Reproducible within-window heterogeneity is less well balanced at P12. Cross-pool covariance of T around each window mean is 379 vs 351 squared points. For normal gain it is 255 vs 255. Products use a three-control reference and the held-out control. Pool-specific effects can affect these estimates.

Marker interpretation matters. At screen 11, female evaluation, 388/6,066 Ac windows also meet the H3K4me3 criterion and 813/6,066 meet the RING1B criterion. The ATAC gain screen is met by 692/3,042 KR versus 63/6,066 Ac. [All assignments and weighted fractions](marker_overlap.tsv). This is a comparison of responses defined in part by mutant chromatin. Matching further responses can remove genuine biology, change overlap or introduce associations through selection. A stricter test of marker-specificity requires independent nominations and direct contrasts among markers on common support.

## Additional matches

In [audit.py](audit.py) three controls per age, including the spare calibration pool, define each CpG reference. Rank its adult minus P12 T within each window. Split mass equally between thirds by fractionally allocating ties and boundary CpGs. Compare upper minus lower thirds with exactly the same windows and weights. Separately, match the joint four T and H terms in 10- or 20-point bins and the written reference sequence. Each eligible dyad receives its window mass divided by the number of dyads. For each stratum retain the smaller sum of dyad weights in both arms by scaling within arm, then renormalize. Start either from the core weights or equal mass per eligible window (`plain`). The plain comparisons range from −16.64 to −19.20 points, with 2.07–2.90 points residual imbalance in adult H. [Effects](effects.tsv) · [Assignments](assignments.tsv) · [Retained mass](support.tsv).

[One-to-one pairs](pairs.py) use no model. Within each chromosome and assignment, each pair must have centers ≥1 kb apart and differ ≤5 points in each T and H mean at both ages in the screening controls. Maximize the number of pairs without replacement, then minimize total squared differences scaled by each caliper. I checked maximum size separately by graph matching. Additional criteria are either ≤5 points GC and a CpG count ratio within a factor 1.5, or ≤5 points each in [He seven-week WGBS and TAB](../../investigations/acquisition/methods.md) with ≥3 eligible CpGs. Recalculate effects separately for female and male pools of the remaining suffix or batch. A strict direction must clear the threshold by more than 10⁻⁶ point. A pair missing either requirement contributes to the denominator. [Verification](verify.py) checks criteria, mean adult differences and eight ordering/sign counts per assignment from the archived means. [Pairing log](pairs.log) · [Checks](verify.log).

## Assay and coverage checks

I used only the 15% tail sample, with ≥3 calls on both strands in every library and sensitivity thresholds of 1 and 5. Average EM strand percentages for each CpG, average covered CpGs within window, then renormalize frozen weights over represented windows. Use the same evaluated animals and positions for evoC. [Depth script](depth.py) independently reads the binary files, links samples by tissue IDs, and checks the EM estimates using rounded percentages against [integer recovery](../../investigations/em_strands/release.py). Rank contrasts require both thirds represented, leaving 477–521 KR and 792–853 Ac windows. [Assignments](depth_assignments.tsv) · [Log](depth.log).

KR minus Ac differences in the mean log₂ mutant/control depth ratio are −0.079 (evoC) and −0.068 (EM). For the log₂ ratio of weighted mean counts the differences are −0.36 for modified counts and +0.46 to +0.47 for unmodified counts in both assays. Total depth shifts alone cannot account for these opposite movements under uniform recovery. Selective recovery linked to modification remains possible. [Coverage script](coverage.py) also restricts each dyad's depth ratio in both assays to within a factor 1.2 of its assay-specific geometric mean across the eligible matched CpGs. At least 468 KR and 884 Ac windows remain. Mean log₂ depth differences shrink to −0.004 and −0.016, with adult T contrasts −12.98 and −13.01 points. Adult control T now differs by −1.34 and −1.24 points. These are sensitivities conditioned on measured outcomes. [Results](coverage_results.tsv) · [Per assignment](coverage_assignments.tsv) · [Log](coverage.log).

I averaged assignment estimates, including their chromosome deletions. Intervals use the 18-df t quantile times the delete-one-chromosome jackknife standard error. Weights remain fixed except for within-arm normalization. A chromosome deletion can break balance in exact strata shared across chromosomes. Intervals describe variation across genomic regions, conditional on the selection, assays and pools. They exclude independent uncertainty from estimating the weights or sampling animals. All tests are exploratory.

**Execution notes.** A pandas check initially returned a vector and failed. I made the check scalar. The external extension stopped on a name collision between T at index 7 and the seven-week TAB reference. I prefixed the external labels and reran all pairs. One invocation of the wrapper from the review subdirectory exited 1 before logging (`research/code/activate.sh: No such file or directory`). I reran from the workspace root. All final stages exited 0.
