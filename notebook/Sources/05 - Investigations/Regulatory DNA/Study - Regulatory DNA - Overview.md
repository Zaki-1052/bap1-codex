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
