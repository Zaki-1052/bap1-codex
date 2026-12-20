# Study - Regulatory DNA - Overview

<!-- investigations/regulatory_dna/README.md -->
# Two groups with similar normal DNA levels diverge in Bap1 mutants

**In controls the two groups start near 31% modified CG and reach 64%. In adult mutants one ends near 55% and the other near 69%.** Almost the entire 13.22-point separation of their genotype effects is in 5mCG. Both groups have *less* 5hmCG than the corresponding controls. Loss of 5hmCG need not imply the same change in the overall amount of DNA modification.

I started with two groups of disjoint 500 bp windows where total modified CG normally rises by at least 20 points. The earlier [unmatched contrast](../direction/mixture.md) was almost 17 points but the starting amounts differed appreciably. Now I weight the groups to similar **normal DNA profiles at both ages** and check how similar they are in new control pools. The regions are defined by differing responses of chromatin in adult mutants. The groups are markers of the response, without established causal order.

![Matched control and mutant measurements, pairs and sensitivity](figures/matched.png)

[Compare both assays and the strand effect on identical CpGs](../../verification/README.md) · [Test using raw H2AK119ub counts](../masking/ubiquitin.md) · [Refit with pool exchanges](../../reviews/final/dna.md).

[PDF](figures/matched.pdf) · [Groups and controls](results/figure_groups.tsv) · [Individual pairs](results/figure_individual_pairs.tsv.gz) · [Plot code](figure.py) · [Two collections and absolute frequencies](replication.md) · [Matching H2AK119ub and genomic position](geography.md) · [Independent audit](../../reviews/match_audit/README.md) · [New batch omissions and cell-mixture limits](../../reviews/integrated/assessment.md).

Panel D shows the mean of two adult sex-specific effects for each of 2,433 matched pairs. The color requires the indicated directions separately in **both** sexes. Only 978 pairs met the strict joint direction and 48 met its reverse. In 1,779 pairs the first effect was lower than the second in both sexes. The pairs come from a separate one-to-one match with a remaining H imbalance. The better-matched means in panels A–C use overlap weights.

## What was matched?

One group has increased H3K4me3 and RING1B. The other has decreased H3K27ac. I exclude windows meeting both rules. These are the [read-based screens](../acquisition/activation.md) on the central kilobase, with an absolute log₂ difference over 0.5 in the specified direction and at least ten pooled fragments. A window need not have significant DNA or chromatin differences to enter. There are 3,032–3,173 regions in the first group and 6,988–7,126 in the second, depending on which controls contribute to the normal screen. The first assignment starts with 83,834 normal-gain regions and excludes 121 meeting both rules, with 3,138 and 7,037 meeting just one. The remainder includes many regions with weak evidence of change. This contrast is informative about a minority of normally gaining windows.

| Equalized normal states | Higher H3K4me3 and RING1B | Lower H3K27ac | First minus second |
|---|---:|---:|---:|
| P12 control total (%) | 30.75 | 30.70 | +0.05 |
| Adult control total (%) | 64.16 | 64.24 | −0.08 |
| P12 control 5hmCG (%) | 7.33 | 7.32 | +0.01 |
| Adult control 5hmCG (%) | 23.10 | 23.17 | −0.07 |
| P12 genotype difference, total | −0.70 | +1.65 | −2.35 [−2.75, −1.94] |
| Adult genotype difference, total | −8.76 | +4.46 | **−13.22** [−13.83, −12.61] |
| Age by genotype, total | −8.06 | +2.81 | **−10.88** [−11.49, −10.26] |
| Adult genotype difference, 5mCG | −5.97 | +6.29 | **−12.27** [−12.79, −11.75] |
| Adult genotype difference, 5hmCG | −2.77 | −1.84 | **−0.93** [−1.25, −0.61] |

All differences are in percentage points. Genotype effects are mutant minus control and age interactions subtract P12 from adult genotype effects. Values are independently rounded. Total modified includes a small untyped fraction. Independent controls were **not** forced to the tabulated means. All eight reference and evaluation assignments give adult effects of −9.33 to −8.00 in the first group, +3.52 to +4.97 in the other. The direct difference in interactions ranges from −12.01 to −10.38. Genomic intervals omit each chromosome with fitted weights fixed. The assignments reuse four pools per age and genotype. They are not eight biological replicates.

The adult separation is 13.91, 13.26, 12.73 and 12.98 points in the female batch 1, female batch 2, male batch 1 and male batch 2 comparisons respectively. A t interval over the four differences gives [12.41,14.03] conditional on this repeated assignment design. On identical positions in the laboratory and ten external or younger reference profiles, this specific control-DNA-matched separation exceeds their range by 3.28 points. Further balancing on normal activity or on the other chromatin responses removes clear evidence of such an excess. Far fewer loci are covered by all twelve mature cell profiles. On those positions alone the original matched comparison does not exceed the range either. [Controls and scope](../../reviews/integrated/assessment.md).

[Main estimates, including every observed matched pool for adult effects](results/gain_quadratic_main_effects.tsv.gz) · [All assignments and control terms](results/gain_quadratic_main_assignments.tsv.gz) · [Support](results/gain_quadratic_main_support.tsv.gz) · [Weights](results/gain_quadratic_main_weights.parquet).

## How much of the separation persists?

Two controls of different sexes screen on age. The two unused controls at each age alternate between calibration and evaluation, and the mutant pool corresponding to the evaluated control supplies the outcome. In the main comparison, calibration predicts control T and H at both ages on chromosomes excluded from fitting. I use fixed bins of these predictions and balance additional quantitative measures by overlap weighting. This retains effective sample sizes of at least 2,039 and 2,878 regions in the two groups. Finer bins give −13.39 for the adult contrast. Matching on uncalibrated screening measurements instead gives −13.71, with a one-point residual control H imbalance. [Methods and reproduction](methods.md).

Several other measurements can identify the kinds of loci where the two responses occur. The following comparisons keep a common eligible panel with coverage in independent mouse studies, then reweight it after each addition. Every specification uses the same genotype sign. Each label describes additional adjustment beyond the previous row.

| Balance or restriction | Adult difference in total | Smaller effective size at minimum |
|---|---:|---:|
| Common coverage, unweighted | −17.16 | 2,974 |
| Normal DNA at both ages and genomic features | −13.22 | 1,992 |
| WGBS, TAB at 7 and 79 weeks plus normal H3K27ac over five ages | −11.26 [−11.94, −10.58] | 1,693 |
| Early and adult control chromatin | −9.76 [−10.39, −9.12] | 1,201 |
| Relative H2AK119ub responses at both ages | −9.80 [−10.41, −9.19] | 1,155 |
| Adult ATAC change | −8.24 [−9.02, −7.46] | 848 |
| Other chromatin changes, excluding the three defining the groups | −4.73 [−6.10, −3.37] | 480 |

The initial row and the first numerical comparison differ slightly from the full population. Even after matching these levels, **the assigned chromatin groups still differ in the outcome**. Similar mean H2AK119ub shifts alone do little to close it. H2AK119ub is a relative signal in the central kb. The [new test within H2AK119ub gains](geography.md) requires a local increase in each region and balances the two groups on the size of that increase. See the separate [reference audit](../masking/README.md) for raw-count checks.

The final adjustment includes early chromatin genotype contrasts, H3K36me2, adult H3K27me3, H3K27me1 and H2A.Z responses. The final group means for the total genotype effect are −5.15 and −0.41. The opposite signs seen at equal normal DNA levels do not extend to every conditional comparison. These differences in estimates can reflect overlap, selection or adjusting for the response itself. They do not estimate how much of the phenotype is mediated by a specific event. Adding six Hi-C PC1 and regional RNA measurements on an additional coverage subset changes the residual difference from −4.84 to −4.81. This is an adjustment for coarse genomic context. It cannot establish what happens at a particular contacting element or transcript.

### Is this just H3K4me3, or does RING1B give additional information?

Within increases of RING1B, increasing H3K4me3 as well identifies **6.32 points less** total modified CG after accounting for the normal DNA states. Conversely within increases of H3K4me3, an increase of RING1B identifies **2.60 points less**. After balancing normal references and the other measured changes except the indicator under study, the differences are −1.76 [−2.35, −1.17] for H3K4me3 and −1.23 [−1.95, −0.51] for RING1B. These are different reference groups. Their difference is not a factorial interaction or a ranking of mechanisms. [All estimates](results/gain_quadratic_pairs_effects.tsv.gz) · [Assignments](results/gain_quadratic_pairs_assignments.tsv.gz) · [Support](results/gain_quadratic_pairs_support.tsv.gz).

## Why this matters

A change in total modification and a change in its composition can have distinct relationships with local chromatin. The [deep EM assay](../em_strands/README.md) shows a reduced difference between DNA strands at both kinds of locations, despite opposite shifts in total modified CG. [External mature and immature references](../../reviews/mixture_critique/README.md) constrain cell mixture explanations for the *unmatched* comparison. That argument and the matching here address separate alternatives. The [second measurement](../../reviews/match_audit/README.md) on the same mice gives −13.33 points in EM-seq versus −13.45 in evoC on identical sampled CpGs. [Nominations in independent chromatin collections](replication.md) retain group separation. The new [geographic and signal checks](geography.md) further constrain a purely regional explanation. None isolates causal order.


---

# Study - Regulatory DNA - Geography

<!-- investigations/regulatory_dna/geography.md -->
# Regions with a similar H2AK119ub increase can respond in opposite directions

**The H2AK119ub increase is a poor guide to the sign of the DNA change at these two kinds of regions.** In one comparison, both groups have a mean adult relative H2AK119ub increase of 0.406 on the same log scale. Their average adult changes in total modified CG are **−8.62 versus +6.28 points**. This narrows the explanation for the earlier result. A rule that always predicts more methylation from more ubiquitination misses sites with large departures in the opposite direction.

[Matched study](README.md) · [Choice of the additional local criterion](predictions.md#conditioning-within-increased-h2ak119ub-and-shared-genomic-neighborhoods) · [Separate chromatin collections](replication.md).

## From peak overlap to similar signal

I took the disjoint sets where control modification normally increases by ≥20 points, and required overlap with an adult full H2AK119ub gain peak and no loss peak. In the first selection the remaining windows were 971 of 3,138 with increased H3K4me3 and RING1B (KR) and 2,200 of 7,037 with lower H3K27ac (Ac). In these regions the median central-kilobase H2AK119ub increase was +0.275 vs +0.438. Some windows had negative changes. Peak overlap alone does not match local exposure.

I therefore required a local increase ≥0.1 and balanced on the mean of log₂(1 + relative signal) of control H2AK119ub and on its mutant minus control change, at both P12 and adult. The criterion is on the adult **difference**. A mean of log-transformed normalized signals is not an absolute fold change in nucleosome abundance. There are [six numbered adult and four P12 tracks per genotype](../acquisition/results/covariate_sources.tsv). Their labels are those of the original laboratory inputs. The smaller subset uses a higher increase cutoff ≥0.25. Terms for matching the DNA at both ages and sequence are as in the [primary comparison](methods.md). Chromatin variables are measured in both genotypes. They can reflect changes downstream of the same process.

| Outcome or balance check | KR | Ac | KR minus Ac |
|---|---:|---:|---:|
| Relative adult control H2AK119ub on log₂ scale | 2.290 | 2.290 | <0.001 |
| Adult H2AK119ub change | +0.406 | +0.406 | <0.001 |
| T in held-out controls at P12 (%) | 28.95 | 28.84 | +0.10 |
| T in held-out adult controls (%) | 64.06 | 64.28 | −0.22 |
| T genotype effect at P12 | −0.24 | +2.82 | −3.06 [−4.06,−2.07] |
| T genotype effect in adults | −8.62 | +6.28 | **−14.90 [−16.21,−13.58]** |
| Difference in T genotype effects by age | −8.38 | +3.46 | −11.83 [−13.39,−10.28] |
| Adult 5mCG genotype effect | −5.71 | +7.85 | −13.57 [−14.64,−12.49] |
| Adult 5hmCG genotype effect | −2.87 | −1.57 | −1.31 [−2.11,−0.50] |
| Adult ATAC change, log₂ ratio¹ | +0.345 | −0.156 | +0.501 |

¹ Mean fragments per million plus 0.25 per group in the central kb. T is total modified CG. DNA differences are percentage points. Intervals omit whole autosomes with fixed weights. The held-out adult H imbalance is −0.64 points. The two groups differ in accessibility and other marks, and each matched feature can still vary across individual windows.

**How common?** In assignment 11 with the female pools evaluated, 822 KR and 2,020 Ac sites met the local criterion. After common support, 682 and 1,181 retained positive weights. In those sets, 431/682 vs 103/1,181 had an observed T decrease over five points, and 62/682 vs 715/1,181 had an increase over five points. The remaining 189 and 363 were between the cutoffs. For 5mCG the corresponding counts were 397/682 vs 66/1,181 down and 64/682 vs 827/1,181 up. These counts are unweighted. Reweighting to the common profiles and averaging the eight assignments gives T decreases of 58.8% vs 14.8%, and increases of 11.7% vs 50.7%. A single sex and batch difference over a threshold is an observation, not a significant individual-site result. [All counts](results/geography_screens.tsv.gz) · [Per-window weights and estimates](results/upward_ub_weights.tsv.gz).

The contrast remains −15.77 [−17.12,−14.41] at the higher cutoff. Under the primary cutoff, adjusting further for control chromatin gives −12.41 and adding adult ATAC change gives −10.37. The minimum effective sizes fall from 359 and 439 in the principal comparison to 102 and 131 with ATAC. Adding all other local responses gives −6.53 with minimum effective sizes **34 and 45**. I regard this final estimate as poorly supported. It cannot settle whether a broader change of state accounts for the association. [Every balance and support check](results/geography_support.tsv.gz) · [All estimates](results/geography.tsv.gz).

### Does this require accepting the plotting-track scale?

The [same comparison using raw H2AK119ub fragment counts](../masking/ubiquitin.md) is now complete. At the original sites and with the frozen weights, mean raw log changes agree to within .001. A new test using **no H2AK119ub peak or plotting-track threshold** directly selects on a raw H2AK119ub increase of >0.5 log₂ and adequate coverage. After matching on control DNA, sequence features, raw control signal and raw genotype change, both groups gain 0.754 log₂ on average. The DNA effects are −7.46 versus +7.36 percentage points. [Figure and all 12 chromatin libraries](../masking/figures/matched_reads.pdf). The original and read-based analyses reuse the same biological material. Separate selections in disjoint sets of three library pairs also give large differences in DNA effects. One of the two held-out assays shows a residual difference of −0.130 log₂ in H2AK119ub between the groups. Keep the qualification “similar measured increases” at group level.

## Can genomic location account for the different effects?

I returned to the broad two groups irrespective of H2AK119ub peak overlap. I matched control chemistry, sequence and both control level and change in the H2AK119ub tracks but used a genomic stratum instead of a fixed DNA bin. Within each gene or each 200 kb interval the weights are required to sum to the same amount for both groups. A fixed average shift for each matched region cancels. Distinct local behavior in heterogeneous cells, errors and other unmeasured differences can remain.

* **Same annotated gene.** Require a complete 500 bp interval inside one protein-coding vM25 gene without overlap with another coding gene. The resulting T contrast is −11.99 [−13.00,−10.98], with minimum effective sizes 360 and 477. The first assignment supports 297 matched genes. This is an average across windows within genes, and does not imply that one gene has two opposing RNA outcomes.
* **Same non-overlapping 200 kb genomic bin.** The contrast is −11.17 [−12.23,−10.10], with minimum effective sizes 634 and 817. The first assignment supports 704 common bins. These fixed bins provide a physical neighborhood comparison and need not be regulatory domains.
* **Measured spatial context.** [Takei et al.](https://doi.org/10.1038/s41586-025-08838-x) provide normal cerebellar imaging profiles. I used the separate [replicate reconstructions](../polycomb/takei.md) and the combined granule-cell profiles. I mapped the 500 bp windows to complete bins and restricted to common coverage in the separate early and adult Hi-C and regional RNA data. The contrast after DNA and H2AK119ub balancing is −11.90. Including the normal spatial profiles and control Hi-C PC1 at both ages gives −11.76 [−12.36,−11.15]. At this resolution there is little change in the result. The difference in normal distance to the nuclear edge before the spatial adjustment is −0.007 μm in the first reference and −0.005 in the second. Reference RING1B intensity is slightly lower on average in KR in both, by 0.013 and 0.015 standardized units. These observations say nothing about spatial movement in the mutant. The two mouse imaging references are separate from the laboratory samples. [Reference file hashes and support](results/imaging_inputs.tsv).

## Implementation

Use [the original inputs](methods.md), the [Takei analysis](../polycomb/takei.md) through the common and separate medians, and the [gene intervals](../../results/core/genes.tsv.gz). Recomputed H2AK119ub terms include both ages' control and change, their squares and their product within age. The imaging comparison adds radial score, edge distance, Lamin B1, H2AK119u1, RING1B, H3K27me3, H3K4me3 and the two control PC1 measurements. The regional version also includes changes in PC1 and local RNA summaries. Neither conditions on a contact partner. See [the code](geography.py) and [contacts](../contacts/README.md) for the distinction.

~~~bash
source research/code/activate.sh
"$PY" -u "$RESEARCH/investigations/regulatory_dna/geography.py"
~~~

The [initial invocation](../../logs/regulatory_ub_part1.log) stopped because the existing panel reader selected the gain but omitted the loss column. The corrected run reads both from the full table, verifies gene and window identifiers and enforces the intended exclusion. [Completed](../../logs/regulatory_ub_paired_part1.log) · [Unsuccessful fits](results/geography_problems.tsv).
