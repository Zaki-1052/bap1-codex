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
