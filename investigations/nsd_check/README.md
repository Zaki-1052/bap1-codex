<!-- investigations/nsd_check/README.md -->
# Can the cortical NSD1 study identify the same sensitive regions?

**The two merged CG tracks cannot establish which cerebellar regions depend on NSD1.** They preserve a coarse signal at individual cytosines. They omit the per-animal read counts needed for [Hamagami et al.'s published regional method](https://pmc.ncbi.nlm.nih.gov/articles/PMC10230755/). The original design compares three control with three Nestin-Cre Nsd1 cKO mice in bulk eight-week cortex. These data come from a different tissue and perturbation. A strong score association could motivate a count-based test. It could not by itself explain Bap1 loss.

[Question](../inside_genes/predictions.md#next-site-level-comparisons) · [Plan before overlays](plan.md) · [Methods and rerun](methods.md) · [Original track manifest](../inside_genes/results/nsd_cg_download.tsv)

## What is stored?

Across all chromosomes, the 41,680,393 control and 41,583,921 cKO entries have **exactly 17 distinct values per track**. Every interval covers one base. Every autosomal entry lies on the C or G of an mm9 CpG. Of 20,364,700 reference autosomal dyads, 19,617,458 controls and 19,535,242 cKO have both strands encoded. The two strand scores differ at 14,571,278 and 14,567,050 of these, respectively. Even small differences in sample composition can change the score. Unequal scores do not identify biological asymmetry.

A simple model reproduces all 17 values to within 0.00000006. Suppose one to three samples contribute. Each gives either zero or a sample-specific value near 0.988, consistent with subtracting a nonconversion fraction from one. Average the contributors. For instance a positive sample and a zero give a score near 0.494. With a second zero that falls to 0.329. This explains distinct half and third modes and contradicts always dividing binary samples by three. On chrY, where each group contains one male, a single positive component alone accounts for 12,003 of 16,204 positive control entries and 12,006 of 16,094 positive cKO entries. Other codes also occur there. This check supports a sample interpretation without identifying contributors from the final file.

| Inferred contributors to an autosomal score | Control bases | cKO bases |
|---|---:|---:|
| One, positive score | 1,197,433 | 1,358,476 |
| Two, positive score | 6,002,790 | 6,329,179 |
| Three, positive score | 24,251,066 | 23,492,956 |
| Unknown, explicit zero | 8,391,214 | 8,571,519 |
| All stored | 39,842,503 | 39,752,130 |

The data do not identify the underlying rule for binary values. The group with more one- and two-contributor positives also has more explicit zero entries. Keeping dyads present on both strands in both tracks cannot ensure comparable sample coverage. This limitation applies to using the public BigWigs for a new analysis. It does not show that the paper's reported regional comparisons used these scores.

[Observed levels and fitted model](results/encoding.tsv) · [Every chromosome](results/distribution.tsv) · [Coordinate audit](results/audit.tsv) · [Support counts](results/support_codes.tsv)

## What do the deposited scores do at the nominated regions?

I used the [previous 500 bp windows](../acquisition/activation.md) and the [disjoint chromatin groups](../regulatory_dna/README.md). Of 1,019,291 dyads across the full panel, 1,018,876 had reciprocal coordinates and identical 8-base context. Both tracks covered both strands at 987,219. Below, every original lab dyad in a window must pass both tests. Numbers use the first control assignment. The units are **100 × mean deposited score**, with equal weight per strand, dyad and then window. Brackets give 95% chromosome jackknife intervals conditional on the two tracks. These scores cannot be interpreted as methylation percentages or tested as replicate-level data.

| Selection | Complete / nominated windows | Control | cKO | Change [spatial interval] | Lower / equal / higher |
|---|---:|---:|---:|---:|---:|
| Normal gain | 74,104 / 83,834 | 40.92 | 39.29 | −1.62 [−1.73, −1.52] | 39,453 / 186 / 34,465 |
| Normal loss | 14,953 / 16,318 | 45.93 | 47.85 | +1.91 [+1.80, +2.03] | 6,336 / 21 / 8,596 |
| Gain, joint H3K4me3 and RING1B increase only (KR) | 2,649 / 3,138 | 29.06 | 26.42 | −2.64 [−3.13, −2.14] | 1,512 / 23 / 1,114 |
| Gain, H3K27ac loss only (Ac) | 6,341 / 7,037 | 40.64 | 39.36 | −1.28 [−1.74, −0.82] | 3,336 / 21 / 2,984 |
| Gain, neither increase and no H3K27ac loss | 49,494 / 55,818 | 42.55 | 40.99 | −1.56 [−1.70, −1.43] | 26,191 / 85 / 23,218 |

Normal gain and loss refer to cerebellar maturation. We lack an independent cortical age comparison in these tracks. “Only” separates the two predictions by excluding the 121 windows meeting both rules. Individual marks can change outside either screen. The gain-minus-loss contrast of changes is −3.54 [−3.68, −3.40]. It ranges from −3.66 to −3.54 across four overlapping control assignments. This supports investigating a relationship with normal maturation. The more specific comparison is weaker.

| KR minus Ac, first assignment | KR / Ac windows retained | Difference of changes [spatial interval] |
|---|---:|---:|
| Original complete windows | 2,649 / 6,341 | −1.36 [−2.08, −0.63] |
| Match P12 and adult control total modified CG | 2,648 / 6,337 | −1.33 [−2.10, −0.56] |
| Also match GC and number of measured CpGs | 2,213 / 4,934 | −1.00 [−1.93, −0.07] |
| Existing calibrated weights, F assignment | 2,563 / 5,440 | −0.64 [−1.70, +0.42] |
| Existing calibrated weights, M assignment | 2,540 / 5,477 | −0.69 [−1.71, +0.34] |

The calibrated analysis originally matched both normal total and 5hmCG. After restriction, about 86% of KR and 88% of Ac weight remain in the first assignment. The cortical control scores still differ by 4.5–4.6 units. All eight calibrated comparisons range from −0.81 to −0.54 and all their spatial intervals include zero. Allowing three or more shared dyads instead retains over 99% of both weights in the first assignment, giving −0.85 and −0.84. The repeated assignments do not supply independent cortical animals. Differences across adjustments can reflect changes in which sites remain.

### Why leave the biological question open?

* On the two strands separately the original KR-minus-Ac differences are −0.98 and −1.74. Replacing all three positive constants by one gives −1.37 for the combined comparison. The precise offset near 0.012 matters little here.
* The inferred number of contributors does matter. Among KR windows the fraction of strand scores that are positive with only one or two inferred contributors falls from 11.52% to 11.31%. In Ac it rises from 13.53% to 14.54%. This measure also depends on the observed signal itself. It cannot separate changes in depth from changes in protection.
* As a stress test, define a complete binary average over three samples at every strand entry. Fill unidentified sample calls with zero throughout. Then the KR-minus-Ac contrast becomes −1.17. At the opposite extreme, take each explicit zero to represent just one contributing zero and fill every missing call with one throughout. The contrast becomes +0.36. These are extreme common rules for completing an unknown binary score, with no claim that either describes the experiment.

**Decision.** Do not select NSD1-sensitive CpGs or assign a preferential NSD1 requirement to KR from these files. Recovery of C and T counts per animal at the matched sites, or verified region-level data on these exact windows, would permit a direct comparison. Even that would still measure bulk cortex. The earlier within-gene prediction conditional on true cortical NSD1 sensitivity remains unresolved. [Supplement access attempts and next inputs](methods.md#source-and-interpretation).

[Coverage](results/support.tsv) · [All windows](results/windows.parquet) · [Group distributions](results/groups.tsv) · [Direct contrasts](results/contrasts.tsv) · [Effective sizes and group means](results/arms.tsv) · [Independent calculations](logs/verify.log). Direct queries of both original tracks agreed in 274 windows. Independent stratum means recovered the three uncalibrated contrasts above.
