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
