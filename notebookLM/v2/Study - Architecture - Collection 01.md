# Study - Architecture - Overview

<!-- investigations/architecture/README.md -->
# Compartment shifts continue as DNA modification diverges after Bap1 loss

**The broad compartment transition largely proceeds in both genotypes. At the same regions, the developmental separation of 5hmCG and 5mCG is smaller in mutants.** The distinction is visible when normal mouse granule neurons from an independent study identify which regions to compare. It also appears within Hi-C. Partner CpG density and compartment PC1 separate substantially with age, while long versus shorter cis contacts differentiate less between the same matched groups. Across the genome, normal changes in these two measurements together predict 22% of regional adult 5hmCG genotype variation on held-out chromosomes.

This argues against describing the bulk phenotype as a single, uniform developmental delay or acceleration. The early compartment offset can coexist with a later deficit in DNA modification. The data do not establish an intracellular sequence of events or a direct effect of 3D architecture on DNA chemistry.

![Independent normal reference and matched genotype contrasts](figures/matched.png)

[PDF](figures/matched.pdf) · [SVG](figures/matched.svg) · [Sample values](results/matched_samples.tsv) · [External series](results/matched_reference.tsv) · [Plot code](code/plots.py) · [Contact matrices and alternative explanations](contacts.md) · [Boundary table correction](boundary.md)

## The same genomic comparison across ages and assays

In [Tan, Shi et al., Science (2023)](https://doi.org/10.1126/science.adh3253), normal granule cells reorganize their contacts across the lifespan. For each 1 Mb region I asked how CpG-rich its **contact partners' sequences** became from P14 to P56. This scA/B measurement uses no methylation data. I compared 287 P14 to 334 P56 C57BL/6J granule nuclei, one male and one female mouse per age. Age-defined groups reduce circularity because the published structural stages used scA/B itself.

Across **1,691** usable autosomal regions, the reference change correlates with the lab control change in PC1 at r = 0.760 and the mutant change at r = 0.714. Higher PC1 denotes greater A affinity. The mutant-minus-control difference opposes the reference at both P13 and adult (r = −0.347 and −0.262). The slopes are −0.0423 and −0.0363 PC1 units per SD of normal change. The direct interaction is +0.0059 [95% library interval −0.009, +0.021]. An adult difference alone would miss the early offset. Results are similar in broader and narrower masks, with ranks and across the two P14/P56 sex proxies. [Continuous tests](results/projections.tsv) · [Mask sensitivity](results/masks.tsv) · [Reference ages, nuclei and strains](results/cohorts.tsv)

I then matched normal gains to normal losses within chromosome on CpG density, surrounding sequence and mean compartment score. This is an exploratory follow-up to the continuous result. There were 403 candidate gains, 395 losses and **213 unique pairs** across all 19 autosomes. Only the genomic eligibility mask depends on laboratory assay coverage. The pairing uses no lab genotype effects. The regions need not contact one another. The contrast in every sample is the mean measurement at gains minus the mean at losses. [Balance](results/match_balance.tsv) · [Pairs with per-group results](results/matched.tsv.gz) · [Details](methods.md)

| Difference between region groups | Control age change | Mutant age change | Mutant minus control age change [95% library interval] |
|---|---:|---:|---:|
| Compartment PC1 | +0.748 | +0.800 | +0.052 [+0.001, +0.102] |
| Mean partner CpGs per Mb | +568 | +574 | +5 [−76, +87] |
| Trans log₂ A/B preference | +1.066 | +1.037 | −0.029 [−0.164, +0.105] |
| Cis log₂ (≥10 Mb / 1–9 Mb) | −0.351 | −0.272 | +0.079 [+0.055, +0.103] |
| 5hmCG, percentage points | +2.464 | +1.761 | −0.703 [−0.782, −0.624] |
| 5mCG, percentage points | −2.866 | −1.825 | +1.041 [+0.913, +1.169] |
| Classified sum, percentage points | −0.403 | −0.064 | +0.339 [+0.266, +0.412] |
| 5hmCG share of classified sum, percentage points | +3.235 | +2.288 | −0.946 [−1.049, −0.844] |

[Full estimates](results/matched_effects.tsv) · [Each region group](results/arms.tsv) · [Assignment tests](results/label_permutations.tsv)

**How different are those trajectories?** The mutant/control ratios of the developmental contrasts are 1.069 for PC1 [97.5% library interval 0.944, 1.199] and 0.715 for 5hmCG [0.680, 0.753]. These two conservative intervals do not overlap. The difference between ratios is +0.354, with chromosome resampling range [+0.313, +0.402]. Matching on P14 or P56 alone gives PC1 ratios 1.055 and 1.036, versus 5hmCG ratios 0.728 and 0.666. The 5mCG ratio is 0.637 and the long/near cis preference ratio is 0.774 in the primary pairs. These describe the separation of the groups on each scale. They are not fractions of a cell's maturation or estimates of age. The classified sum has a small, unstable denominator. I would not compare its ratio. [Ratios](results/development_ratios.tsv) · [Chromosome sensitivity](results/development_gaps.tsv)

Across these pairs, mutants start with **less** PC1 contrast at P13 (−0.134 versus controls) and still have less contrast in adulthood (−0.082). The slightly larger age change therefore need not mean accelerated maturation. Reading the adult deficit as an arrest in the intervening transition would be misleading too. In DNA, the early differences are small (5hmCG −0.073, 5mCG −0.027 points), and adult deficits in separation are substantially larger (5hmCG −0.776, 5mCG +1.014 points).

## Where the DNA difference occurs

The largest contribution comes from regions that normally gain contact with CpG-rich partners. There, 5hmCG rises by **6.43 points** during control development and **5.57** in mutants. At regions losing those contacts the gains are **3.97** and **3.81**. In the same order, adult mutant 5hmCG differs from control by −0.694 [−0.928, −0.459] and +0.082 [−0.080, +0.244] points. Adult 5mCG differs by +0.879 and −0.135 points. Thus opposite CG components largely cancel in the sum. This does not trace conversion of one modification into another at individual molecules.

The 5hmCG interaction has the predicted negative direction in **176/213** pairs and is positive in 37. The 5mCG interaction is positive in **177/213**, negative in 36. These are directions of estimates without locus-level significance thresholds. The 5hmCG interaction remains negative with within-library ranks (−3.06 percentile points, chromosome range −3.77 to −2.19) and log₂ values (−0.096, range −0.114 to −0.075). This weakens simple additive or proportional assay explanations. [Per-pair values](results/matched.tsv.gz) · [Scale checks](results/matched_effects.tsv)

![Context comparisons](figures/contexts.png)

[PDF](figures/contexts.pdf) · [Regional measurements](results/sites.tsv.gz) · [All contrasts and denominators](results/within_regions.tsv) · [Analysis](code/regions.py)

All 213 pairs together contain **3,353,555** complete CpG dyads in eligible sub-bins. Omitting adult ATAC and H3K27ac peaks and CpG islands with 2 kb margins retains 2,601,978 sites and a 5hmCG interaction of −0.703 points. Among the 149 pairs with ≥100 eligible sites on each side after also excluding all annotated gene bodies with 50 kb margins, it is −0.347 [−0.390, −0.304], chromosome range [−0.431, −0.237]. The long coding gene comparison gives −1.101 points in 139 pairs. The comparisons use overlapping sets with different support. They are descriptive measures of where the effect extends.

In 204 pairs with enough sub-bins whose PC1 changes in the expected developmental direction in both genotypes, the 5hmCG interaction is −1.089. Requiring small absolute genotype shifts in local PC1 at both ages reduces this to −0.320 in 145 pairs. Restricting only to small shifts gives −0.089 in 169 pairs and a chromosome range spanning zero. A regional mismatch in timing can coexist with close local correspondence between compartment and CG changes.

## Normal contact range predicts where 5hmCG will diverge

**Two measurements from healthy mice alone predict 22.0% of the variation in adult mutant-minus-control 5hmCG across held-out chromosomes.** I used the P56−P14 change in contact-partner CpG density together with the change in the log₂ ratio of contacts ≥10 Mb away to those 1–9 Mb away. The first describes the sequence neighborhoods of interaction partners. The second describes their genomic separation. They have only r = −0.105 with one another.

![Contact range in healthy granule cells and DNA divergence](figures/range.png)

[PDF](figures/range.pdf) · [Locus values](results/range_plot_values.tsv.gz) · [Deciles](results/range_deciles.tsv) · [Extreme-group contrasts](results/decile_effects.tsv) · [Plot code](code/range_plot.py)

Control and mutant range changes track the external range trajectory closely (r = 0.940 and 0.904). Their difference tracks it only weakly (−0.072). Yet the same normal trajectory predicts both how much 5hmCG normally accumulates (r = −0.489) and where this process is attenuated in mutants (genotype × age r = +0.450, Spearman ρ = +0.524). Where range normally increases least, 5hmCG rises most in controls and falls furthest short in mutants.

- In the lowest decile of normal range change (169 windows), control 5hmCG rises **7.76 points** and mutant 5hmCG rises **6.67**. In the highest decile (also 169), the increases are **2.69 and 2.71**. The difference between genotype × age effects is −1.11 [95% library interval −1.31, −0.90], chromosome range [−1.26, −0.99]. Removing chromosome 10, which contains the most extreme point, gives −1.06. Requiring ≥5,000 common dyads gives −1.06.
- In leave-chromosome-out ridge models of the adult 5hmCG genotype difference, partner CpG change alone gives Q² = 0.051, range change 0.185 and both 0.220. Replacing both predictors with the hybrid mouse trajectories gives 0.206. The models were trained on these lab cohorts and evaluated on other chromosomes. These are independent normal predictors, not new mutant animals.
- Sequence and mean architecture alone give Q² = 0.128. Both normal changes together add 0.156 [chromosome range 0.126, 0.186]. Also accounting for non-granule profiles reduces the increment to 0.054 [0.035, 0.071]. After including early lab changes and levels, the increment is 0.016 [0.007, 0.025]. Once adult genotype changes in chromatin, RNA and contacts are known, the added information is negligible. This is a way to identify susceptible loci from normal development. It does not establish a causal route.

[All predictive comparisons](results/reference_models.tsv) · [Held-out predictions](results/reference_predictions.tsv.gz) · [Models](code/reference_prediction.py) · [Sensitivity](results/joint_sensitivity.tsv)

The full-genome and matched analyses ask different questions. The main **range trajectory** is remarkably well preserved, while the component of range change associated with the **partner-CpG trajectory** is attenuated. In the matched pairs, normal pooled range differences decrease by 0.360 log₂ in C57BL/6J and 0.332 in hybrids, comparable to the lab control decrease of 0.351. Holding the two normal trajectories in the same regression, the corresponding lab range interaction is +0.029 per SD of partner-CpG change [0.009, 0.048] and −0.005 [−0.048, +0.038] per SD of range change. See [the matched raw contacts](results/public_contrasts.tsv), [joint fit](results/joint.tsv) and [single measures](results/public_effects.tsv).

**Both ends of the ratio matter.** With sequence, average architecture and partner-CpG change held constant, the partial association of range change with 5hmCG interaction falls from 0.251 to 0.031 when the reference denominator excludes the two nearest Mb offsets. Relative to 3–9 Mb, adjacent contacts alone have a stronger molecular association than contacts ≥10 Mb alone. Jointly, both short and ultra-long distances contribute. Attributing the signal to ultra-long contact formation alone would go beyond the data. [Comparison by separation](results/separation_effects.tsv) · [Calculation](code/separations.py)

## Is it specific to normal granule cell architecture?

The original C57BL/6J groups were chosen for temporal contrast. An independent F1 hybrid cohort in Tan (75 early and 87 later granule nuclei) shows +463 partner CpGs per Mb of developmental separation at the same pairs, versus +651 in the choosing cohort. The largest visible changes occur around P14–28. In ordinary C57BL/6J granule cells the contrast continues from +340 at P56 to +481 at P637. The lab adult genotype difference correlates much less strongly with the **post-P56** axis (PC1 r = −0.069) than the P14–56 axis. These sparse age series support a postnatal-maturation component, with little evidence for interpreting the phenotype as premature aging.

Two external molecular comparisons add context.

- In the [sorted granule reference](results/sorted_granule_contrasts.tsv) of [Mellén et al.](https://doi.org/10.1073/pnas.1708044114), 188 pairs have analyzed coding transcripts in both regions. The gain group has 1.21 points more gene-body 5hmCG [chromosome range +0.60, +1.88], 3.34 points less 5mCG and +0.376 mean log₂(1 + nuclear RNA RPKM). Only 103/188 pairs show the positive 5hmCG ordering. These are merged transcript measurements with a different chemistry.
- With both Purkinje strands and the lab data observed at the same sites, [wild-type Purkinje nuclei](https://doi.org/10.7554/eLife.66973) show only +0.263 points [chromosome range +0.067, +0.450] of 5hmCG separation from P7 to P56. The bulk lab control shows +2.495 from P12 to adult, the mutant +1.787. The adult contrast is −0.471 in Purkinje and +2.386 in lab controls. There is partial overlap in development, but a universal cerebellar trajectory fits poorly. Different stages, cell sorting and measurement chemistry preclude inferring mixture fractions. [Purkinje and laboratory estimates](results/purkinje_contrasts.tsv)

The partial PC1 and 5hmCG differences persist under [several adjustments for non-granule profiles](results/identity.tsv). The adult RNA, H2AK119ub and classified sum associations are more sensitive, sometimes disappearing or changing sign. Loss of granule representation or altered state mixtures could contribute. The [contact comparison](contacts.md) considers the alternatives directly. These controls do not demonstrate that any particular mutant nucleus has a shifted developmental trajectory.

## What else predicts these changes?

Adult mutant PC1 and 5hmCG shifts correlate across the genome at r = +0.61. Ultra-long versus near cis shifts correlate with 5hmCG at r = −0.49 and with the classified sum at r = −0.02. These data indicate a strong relationship to the composition of modified CGs. The range measurement provides little extra prediction once other assays are considered. In leave-chromosome-out ridge models for adult 5hmCG, sequence, reference profiles, genotype-averaged Hi-C and adult chromatin and RNA predictors yield Q² = 0.744. Adding log cis range changes raises it by 0.0007. Adding PC1 instead raises it by 0.033. Adding all three Hi-C changes gives a similar Q² of 0.777. The share result is directionally similar in nonlinear models. [Correlations](results/correlations.tsv) · [Prediction models](results/predict.tsv)

The early PC1 difference correlates with the adult 5hmCG difference at r = 0.512. In a model including both ages of molecular predictors, adding early PC1 after adult PC1 increases Q² by only 0.0011 [chromosome interval −0.0003, +0.0025]. I see little evidence here for a distinct predictive contribution from early compartment shifts once later molecular state is known. Conditioning on later measurements can also remove real downstream effects, so the model does not settle mechanism. [Timing predictions](results/timing.tsv) · [Cross-age associations](results/cross_time.tsv)

## Interpretation and limits

- The laboratory comparisons use **three Hi-C and four evoC biological replicate libraries per genotype and age**. Animal or pool identities across assays are not assumed to be paired. The tables distinguish sample variation from chromosome resampling. A high genomic correlation does not ensure a precise estimate across mice.
- The intervals condition on the chosen regions. The matched analysis and contact-range decomposition were developed during exploration. Reference cohort size, age-specific batches, differing evoC versions and changes in cell state or composition limit inference. Exact assignments under no genotype effect are coarse. For example all four adult DNA genotype contrasts in matched sex/batch strata have the same 5hmCG direction, so two of sixteen sign assignments are at least as extreme. An interval for the mean based on measured variance and an exact randomization fraction answer different questions.
- This favors a **selective deficit in molecular differentiation with a largely preserved change in compartment preference**. Distal contact allocation also changes, but its association with modification does not identify a regulatory route. The strongest follow-up would compare matched granule lineage states at intermediate ages, particularly around P14–28, using sorted or single-nucleus contacts plus separate measurements of 5mCG and 5hmCG. Retain the same region pairs and assay-specific changes, blinded to new genotypes. Separation already present within one mature state would distinguish a cell-intrinsic difference from changes confined to the distribution of states.

[Methods](methods.md) · [Reproduction](reproduce.md) · [Complete hypothesis history](checkpoint.md) · [Sources](literature.md)


---

# Study - Architecture - Boundary

<!-- investigations/architecture/boundary.md -->
# The boundary table needs a row check

**The per-type boundary counts in the deposited mouse Table S6 of [Tan et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC11059189/) generally disagree with the test statistic printed on the same row.** The values match almost perfectly as an unordered set. This matters for analysis at the stated coordinates. It does not affect our primary 1 Mb calculations, which use Table S4 and the contact data.

![Statistics check and contact comparison](figures/boundary_check.png)

[Vector figure](figures/boundary_check.pdf) · [Plot code](code/audit_plot.py) · [Audit](results/boundary_audit.tsv.gz) · [Original source and hash](../nuclear/results/supplements_files.tsv)

In A, brighter hexagons contain more rows. In A and B, the dashed line indicates equality. Panel C uses 29,031, 30,611 and 31,678 eligible 25 kb bins for the printed rows, and 29,030, 30,610 and 31,676 for the reassignment. The window sizes and outcomes are method checks. Agreement in C played no role in matching individual counts to statistics.

## How I checked the assignment

The supplement reports 41,028 selected mouse loci, all with FDR below 0.001 for a multi-type difference. For each structural type, I checked that probability equals boundary count divided by total cells. The fractions agree in all 15 columns. I then reconstructed the 2 × 15 table of cells with and without a boundary by structural type. I calculated the Pearson χ² statistic and checked it with a second formula and scipy.stats.chi2_contingency on a systematic sample.

- Only 17 of 41,028 agree in row order at relative tolerance 10⁻⁸. In the first row at chr5:131,875,000–131,900,000 (within Auts2), the counts imply 58.036, versus 1,183.781 printed. The Spearman correlation across rows is −0.066.
- Sorting yields a maximum absolute discrepancy of 9.78 × 10⁻¹². The sorted match is strong evidence for misalignment of columns. It does not by itself show which coordinates belong to each statistic.
- I inspected supplementary Fig. S23B. It centers four examples on prominent peaks in a genomic χ² track. Within each 8 Mb image interval the largest deposited statistic is at the depicted center on chromosomes 16, 4 and 15. On chr5 the peak lies 100 kb from the displayed center, within the central elevated stretch. This supports preserving the coordinates together with their printed statistics.
- I inferred the count row for each genomic row by matching the statistic to absolute tolerance 10⁻⁹. I retained 41,014 unique matches. I excluded one group of 12 and one pair with tied candidates. For Auts2 the match is Excel row 32,812. In that row the late Purkinje boundary probability is 0.364, against 0.011 in S4 granule cells.
- The inferred mapping restores spatial continuity without using genomic proximity in the match. Across 36,480 consecutive same-chromosome pairs of 25 kb positions, correlation of S4−S2 probability changes is 0.942 after reassignment and 0.135 in printed order. Correlations of individual stages S1–5 are 0.971–0.977 after reassignment and 0.106–0.188 originally. Smoothing is expected from the imputed maps. This also shows why these positions cannot be treated as independent observations.

[Recomputation](code/audit_s6.py) · [First log](logs/audit_s6.log) · [Unique reassignment](code/recover_s6.py) · [Excel row mapping and probabilities](results/recovered_boundaries.tsv.gz) · [Reassignment log](logs/recover_s6.log) · [Neighbor checks](results/boundary_continuity.tsv) · [Code](code/boundary_checks.py)

This is an inferred reconstruction. The authors have not confirmed it. I cannot identify the original cause. I did not test the human sheet. The script does not modify the deposited table.

## Does independent bulk Hi-C support the reconstruction?

I measured insulation in the lab samples as minus log₂ mean observed/expected of cis pixels bridging the candidate, skipping the central 25 kb bin. Each side spans 100, 200 or 400 kb. This uses [the shared 25 kb contact bands](../contacts/code/band25.py) from the same lab 5 kb data, original sample labels and the [same chromosome-specific ICE and distance normalization](../contacts/hic_methods.md). Coverage must include ≥80% of crossing pixels across all libraries. The alternative subtracts the mean score at the two flanking positions one window plus one bin away. It tests for a local peak above neighboring insulation.

I regressed each sample's insulation score on the probability change from S2 to S4, then compared the slopes across samples. The original [as-printed analysis](results/boundary_effects.tsv) and [local version](results/boundary_local.tsv) are invalid for interpreting signs. The reassigned data yield the following.

- At 400 kb the correlation between probability change and control age difference rises from −0.044 to +0.296. Slope per SD is +0.090 [95% library interval +0.066, +0.115] in controls, +0.087 [+0.064, +0.110] in mutants. The interaction is −0.003 [−0.027, +0.021]. The 200 kb correlation is +0.199. The 100 kb value is +0.072 and approaches zero after adjustment for the S2/S4 midpoint and chromosome. S5 versus S1 shows broadly similar size dependence, but S1 includes 1,390 cells, versus 1,359 in the cerebellum-only S4 metadata subset. The original designation also occurs outside the cerebellum.
- The local comparison gives a control maturation correlation of +0.262 at 400 kb. Its interaction is −0.009 [−0.025, +0.008]. At 100 kb the adjusted-for-flanks interaction is −0.0048 [−0.0079, −0.0016], opposite to the unadjusted +0.0048. The direction of modest genotype effects depends on the window and scoring rule. The stronger observation is that both genotypes exhibit age-related separation.
- Among 36,324 matched bins with ≥100 common cytosines and an external megabase score, rising boundary prevalence accompanies a smaller age increase of 5hmCG in control cerebellum. Adjusted for mean S2/S4 boundary prevalence, chromosome and regional partner CpG change, the control age slope is −0.816 percentage points per SD of prevalence change. Its mutant-minus-control difference is +0.162 [+0.132, +0.192], chromosome interval [+0.125, +0.202]. The corresponding differences for 5mCG and classified sum are −0.220 and −0.058. These are weak associations across loci (interaction r = +0.085, −0.076 and −0.027). The independent references share cells, structure labels and measurement chemistry. These data cannot isolate a molecular effect of insulation.

[Bulk calculation](code/boundary.py) · [Local background](code/local_boundary.py) · [Reassigned estimates](results/recovered_effects.tsv) · [Local estimates](results/boundary_local_reassigned.tsv) · [Molecular comparisons](results/boundary_molecular.tsv) · [Per-bin ICE](results/boundary_ice.tsv.gz) · [Per-bin unbalanced](results/boundary_raw.tsv.gz). The raw signal tables preserve the original S labels for auditing. Use the separate mapping above for subsequent analysis.

**Caution at Auts2.** A separate [coverage check](results/low_coverage.tsv) found zero common CpG dyads across chr5:131.5–132.5 Mb in the 16 evoC libraries. Only 0–14 of 9,716 reference CpGs were represented per library in the supplied tracks in this window. This is missing information. No claim about the DNA modification or genomic integrity of this interval follows. It does not affect the Hi-C result.


---

# Study - Architecture - Literature

<!-- investigations/architecture/literature.md -->
# Evidence and rationale

## Granule cell maturation in vivo

Tan, Shi et al., [Science 381, 1112–1119 (2023)](https://doi.org/10.1126/science.adh3253), [PMID 37676945](https://pubmed.ncbi.nlm.nih.gov/37676945/), [public manuscript and supplements](https://pmc.ncbi.nlm.nih.gov/articles/PMC11059189/), [GSE246785](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE246785). I inspected the deposited manuscript, Supplementary Materials and Tables S2 and S4, contact and per-cell files, and reference implementation. The structural atlas includes human and mouse cerebellum and multiple cell types. This analysis only uses mouse cerebellum.

- Fig. 3 and Figs. S14–17 distinguish five structural stages of granule cells across the lifespan. These stages were defined from the cellular distribution of scA/B scores, with postnatal peaks near days 3, 14, 21, 56 and 365 in mice. I use chronological age to define the primary contrast to reduce reuse of a score in identifying its own progression. Defining granule versus other cells still depends on that structure-based annotation.
- Fig. 4 and Figs. S18–21 describe an increasing frequency of ≥10 Mb interactions among autosomal cis contacts ≥10 kb apart, and a specific set of trans contacts involving mouse chromosome 7. The authors describe prominent B stretches with small interspersed A regions and different contacts in non-neuronal populations despite abundant ultra-long contacts in some glia. Fig. S21 checks inter-donor patterns in two **human** batches. Technical and cellular influences on bulk mouse contact range remain relevant. I test both interaction range and the specific genomic partners.
- Fig. 5 reports rising scA/B at mature marker genes including Gabra6 well after initial expression. The main text and supplement disagree on how many dynamic regions were selected (20% and 10%). My continuous tests use the usable genome. No percentile choice from that paper is needed. The paper's discussion suggests transcription may stabilize architecture. DNA sequence is used to calculate scA/B, which measures no DNA modification directly. No ordering of Bap1, RNA and genome folding follows from this comparison.
- Fig. S26 asks whether mutations in Arid1b, Chd8 or Chd4 perturb maturation. The authors describe little overlap using aggregated contact plots and note replicate limitations. A quantitative perturbation comparison is possible for Chd4 using its source study below.

[Dip-C README](https://github.com/tanlongzhi/dip-c/blob/289c1a4bc0f2fe845b524716d74ff058fa4676e6/README.md), [color2.py](https://github.com/tanlongzhi/dip-c/blob/289c1a4bc0f2fe845b524716d74ff058fa4676e6/color2.py), [mm10 CpG values](https://github.com/tanlongzhi/dip-c/blob/289c1a4bc0f2fe845b524716d74ff058fa4676e6/color/mm10.cpg.1m.txt), [hickit conversion](https://github.com/tanlongzhi/dip-c/blob/289c1a4bc0f2fe845b524716d74ff058fa4676e6/scripts/hickit_pairs_to_con.sh). The current code is newer than the paper. The available command using merged haplotypes rounds positions to the nearest integer megabase, omits intra-bin pairs, and averages the reference CpG frequency of opposite endpoints over the contacts. This is a partner-weighted neighborhood score. High values suggest association with CpG-rich active chromatin and have no units of expression or PC1. I test implementation agreement against deposited scores separately.

## A second chromatin perturbation

Goodman et al., [Nature Communications 11 (2020)](https://doi.org/10.1038/s41467-020-17065-z), [full article](https://pmc.ncbi.nlm.nih.gov/articles/PMC7347877/), [GSE138822](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE138822). Fig. 5 reports increased contacts in some domains normally losing enhancer-associated acetylation. Methods describe granule-specific Chd4 deletion with GABRA6-Cre and Hi-C in three sex-matched male biological replicates per group. GEO metadata for GSM4120009–14 specify P22 cerebellum. Changes of contact density within domains can coexist with different behavior at megabase scales. Directly comparing both perturbations against the same independent structural references tests whether broad alignment is exceptional to Bap1 loss in these datasets. Different ages, Cre drivers, purification and assay protocols limit mechanistic inference. Chd4 is an active perturbation comparator.

## Scope

These sources were selected for explicit normal architectural predictions or a direct perturbation comparator. The laboratory interpretation of delayed A-to-B transitions is reconstructed by the [contact study](../contacts/development.md). Other delegates address the chromatin and RNA literature, and primary Astra is examining the enhancer-dense subcompartment. This analysis does not claim priority or provide an exhaustive review.

## Sorted neuronal DNA modification

Mellén, Ayata and Heintz, [PNAS (2017)](https://doi.org/10.1073/pnas.1708044114), [PMID 28847947](https://pubmed.ncbi.nlm.nih.gov/28847947/). The study connects 5hmCG accumulation in expressed neuronal genes to their function. I used the authors’ [GSE95599 merged bisulfite and oxidative bisulfite](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE95599) and [GSE95583 granule nuclear RNA](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE95583) tables. The deposited sample descriptions specify mm10, granule nuclei sorted by GFP, pooling of four cerebella, merged replicates and removal of negative difference estimates for derived 5hmC. I used the deposited transcript summaries for relative differences inside this external reference only. I did not treat the methylation and RNA measurements as independent cohorts.

Stoyanova et al., [eLife (2021)](https://doi.org/10.7554/eLife.66973), [PMID 34919053](https://pubmed.ncbi.nlm.nih.gov/34919053/), [GSE166423](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE166423). The [article](https://pmc.ncbi.nlm.nih.gov/articles/PMC8683082/) describes dynamic loss and gain of modifications, including loss of both marks in some active Purkinje genes. The wild-type P7 and P56 cerebellar Purkinje nuclei are an informative cell-type comparator. The associated samples describe sorting, mm10 alignment and maximum-likelihood estimates from BS and oxBS with methpipe mlml. The authors' merged tracks permit a descriptive comparison of genomic contrasts, not a test of animal variability. Age, sequence coverage, enrichment and chemistry differ from the lab samples and from Mellén et al.

I searched for normal mouse cerebellar granule maturation, 5hmC, oxidative bisulfite data and architectural perturbation. [GSE32050](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE32050) captures total 5hmC in multiple ages, without the processed CG-specific fractions needed here. [GSE236784](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE236784) supplied cortical measurements, outside the present target.
