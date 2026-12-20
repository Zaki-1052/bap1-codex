# Study - Progression - Overview

<!-- investigations/progression/README.md -->
# Which genes reverse their early DNA response?

**H3K27ac in a separate study of maturing granule neurons identifies genes likely to reverse direction in the Bap1 experiment.** The lab had already found predominantly lower 5mCG and higher 5hmCG at P12 and the opposite pattern in adults, each within a set of significant genes. When I followed the same genes, I found both persistent and reversing responses. Their normal chromatin profiles distinguish them.

Among 1,221 P12 responder genes, 125/244 in the highest fifth of normal P20 H3K27ac pass both adult thresholds in the opposite directions. At the lowest fifth it is 0/245. Without any adult significance cutoff and with exactly the same CpGs in every library, the adult estimate goes in those two directions in 152/244 and 1/245 genes. A second external ranking, a different analysis of the DNA pools and selection using only half the early libraries also separate the outcomes. **Acetylation is a predictor here.** The measurements cannot establish that changing acetylation would change DNA modification.

![Adult DNA outcomes, contrasts in four sex and batch groups and a second reference](figures/acetylation_outcomes.png)

[PDF](figures/acetylation_outcomes.pdf) · [All 17,561 genes with shared records](results/switch_genes.tsv.gz) · [Sample means behind the plot](results/quintile_libraries.tsv) · [Code](activation_figure.py) · [Verification against the original files](../../reviews/stage/README.md) · [Controls and quantitative methods](methods.md)

## What the original results establish

The [archived analysis](../spatial/legacy/legacy_genes.tsv) counts one entry per symbol, taking the smallest q-value within each modification. At P12, 1,404/1,586 called for both forms have lower 5mCG and higher 5hmCG. In adults, 6,589/8,371 have higher 5mCG and lower 5hmCG. This is the lab's existing observation.

Matching the chromosome, start, end and symbol instead gives **20,971 records in both releases**. Of 1,019 that pass all four tests, 509 have the young combination at both ages and 278 change from the young to the adult combination. Another 85 already have the adult combination at P12 and retain it. These are the actual signs of the mean differences. The remaining 147 have some other profile. Restricting to joint calls enriches for large, precise changes and can change the apparent pattern. The original comparison also uses different sites and coverage within a region at different ages.

| Genotype directions in the lab's own interval data | Matching records | Both marks called at P12 | Both called in adults | Both at each age |
|---|---:|---:|---:|---:|
| Number assessed | 20,971 | 1,586 | 8,382 | 1,019 |
| Lower 5mCG and higher 5hmCG early | 11,404 | 1,404 | 4,740 | 873 |
| Higher 5mCG and lower 5hmCG late | 10,892 | 522 | 6,597 | 403 |
| Both of those directions in sequence | 5,444 | 390 | 3,287 | 278 |

The last row requires both signs at each age. It does not require significance beyond the rule for its column. Only 278 of 6,597 adult joint calls in the predominant direction have the full opposite pattern **and both calls at P12**. The remaining genes could include subtler earlier responses. A claim that most adult hits are established reversals is unsupported. [Full transition tables](results/cross_age_directions.tsv.gz) · [Matched inputs and q-values](results/release_comparison.tsv.gz).

## How the comparison was defined

I wanted to know which adult outcomes are foreseeable without using any adult Bap1 measurements to rank genes. I took the young opposite-sign joint calls above. The shared records contain 1,222 autosomal coding gene bodies outside the two artifact masks with this pattern. One lacks the required 20 CpGs observed across all 16 libraries. The resulting 1,221 were then ordered by mean gene-body H3K27ac in **control granule cells at day 14 after labeling at P6**, approximately P20, in [Zhao et al. 2026](https://doi.org/10.1038/s41556-026-02043-2). These are separate control samples in a developmental perturbation study. An initial analysis of long genes and other early/adult comparisons suggested the predictor. I [recorded the prediction](predictions.md) before testing separation within these 1,221. It remains an exploratory follow-up using the same Bap1 study.

| P20 H3K27ac fifth | Genes | Adult joint call, both signs reversed | Adult joint call, both signs retained | Opposite adult point estimates on common CpGs | Retained adult point estimates on common CpGs |
|---|---:|---:|---:|---:|---:|
| Lowest | 245 | 0 | 185 | 1 | 224 |
| 2 | 244 | 1 | 138 | 5 | 187 |
| 3 | 244 | 19 | 79 | 40 | 124 |
| 4 | 244 | 93 | 27 | 120 | 54 |
| Highest | 244 | 125 | 10 | 152 | 18 |

The balance of the genes in each comparison has other combinations, ties or imprecise estimates. The difference in the joint reversal frequency between highest and lowest fifths is 51.2 percentage points [43.5, 59.0] by chromosome omission. No chromosome omission gives less than 49.6 points. With zero such events observed in the lowest fifth the relative risk is not finitely estimable, and a true population rate of zero cannot be inferred. The extreme fifths account for 125/238 reversals at the high end and 185/439 retained responses at the low end in this filtered set. [Quintiles](results/switch_quintiles.tsv.gz) · [Membership](results/switch_quintile_ids.tsv.gz) · [Fixed-group comparisons](results/switch_extremes.tsv).

## The DNA measurements behind those counts

The following are equally weighted averages of each gene body's per-library fraction across common CpGs. The effects are mutant minus control, in percentage points. Each library contained a pool of three mice. There are four libraries per genotype and stage. The experiments at each stage used different mice. Age and assay series differ together. The [cohort map](../cohorts/README.md) explains why nominal age labels need care.

| Measurement | Lowest fifth P12 | Highest fifth P12 | Lowest fifth adult | Highest fifth adult | Difference of adult effects [95% library interval] |
|---|---:|---:|---:|---:|---:|
| 5mCG | −1.21 | −1.55 | −1.48 | +1.02 | +2.51 [1.99, 3.02] |
| 5hmCG | +0.62 | +0.52 | +1.04 | −1.18 | −2.21 [−2.46, −1.97] |
| Classified sum | −0.59 | −1.04 | −0.45 | −0.15 | +0.29 [−0.08, +0.66] |

A measurement combining the two forms would largely miss the separation between the adult groups. The sum excludes modified cytosines whose type could not be assigned. Neither the separate calls nor the sum directly measures flux between states.

The groups start at different levels. The higher-acetylation genes have control 5hmCG of 7.04% at P12 and 19.97% in adults, compared with 5.68% and 8.72% in the lower group. In the high group mutant 5hmCG also rises with age, from 7.56% to 18.80%. Its lower adult level is compatible with a smaller rise. In the low group the 5hmCG rise is slightly larger in mutants. These are averages of age cohorts selected for an early response. At the individual gene level, an adult increase or decrease relative to control need not entail a decrease in 5hmCG during maturation.

[All four adult sex-by-batch contrasts](results/adult_quintile_pairs.tsv) show larger increases in 5mCG (range +2.10 to +2.89) and greater decreases in 5hmCG (−2.48 to −2.01) at the high end. The model intervals in the table condition on the selected genes. They use independent adult pools, not 489 biological replicates. [Full results](results/second_study_effects.tsv) · [Per-pool levels](results/second_study_libraries.tsv.gz).

## Would another measurement support the distinction?

**Yes for the normal chromatin ranking.** We recovered [GSE329815](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE329815) from [Laas et al., 2026 preprint](https://doi.org/10.64898/2026.05.05.722847). One sample record supplies each track, so this study contributes an alternative ranking, without a replicate uncertainty estimate for that ranking. At P21, ranking the same 1,221 genes by H3K27ac relative to input identifies 103/244 reversals in its highest fifth and 6/245 in its lowest. Unthresholded common-CpG signs give 133/244 and 17/245. The difference in adult 5mCG changes is +2.11 points [1.81, 2.42], with 5hmCG −1.66 [−1.78, −1.53]. Ranking by P21 input alone yields much smaller changes of +0.32 and −0.19. The input is not a perfect negative control. It may also reflect genomic differences. P7 precursors give +0.73 and −1.15 points using the ChIP-to-input ratio. These contrasts do not cleanly isolate age, cell state or preparation.

**It also extends to the gene interior.** The P20 signal over the middle 60% recovers 117/244 reversals versus 0/245. The spatial assignment is an interval overlap, not evidence of a specific regulatory element targeting the named gene. The effect persists excluding overlapping coding bodies. In that sensitivity, 104/196 reverse in the highest P20 fifth, compared with 0/196 in the lowest. [Complete matrix of definitions](results/second_study_counts.tsv) · [Input checks](results/independent_qc.tsv).

**This adds independent biological context to the original study.** The two chromatin studies and the age-related RNA atlas are external. Every comparison of DNA responses uses the same Bap1 cohorts. The 5mCG and 5hmCG values within one library come from related calls. A comparison of their separate signs therefore cannot serve as independent biological replication.

## Is the result a consequence of statistical selection?

The [analysis of uncertainty](../assay_model/README.md) changes the interpretation of gene counts, particularly at P12. I would treat the original calls as a definition of a set to follow, not as a validated list of individual early effects. Several controls address this distinction.

* A more conservative early screen using transformed pool fractions finds 18/45 opposite adult joint calls versus 0/46 in the extreme P20 fifths. If both stages use the transformed pool test, this becomes 13/45 versus 0/46.
* Without either threshold, among the genes with the early point estimates on common CpGs in the same two directions, 1,477/1,907 in the highest P20 fifth have opposite adult signs versus 201/1,908 in the lowest. The lowest group often retains the original combination (1,074/1,908).
* Selecting in two libraries per genotype at P12 and evaluating the remaining two gives an independent early check. I used all 16 sex-balanced ways of splitting the early pools. For initial changes beyond half a percentage point in each form, the high and low groups still have lower mean 5mCG (−0.90 and −0.91) and higher 5hmCG (+0.21 and +0.40) in the held-out early libraries. The high-minus-low difference in adult changes ranges from +2.89 to +3.24 points for 5mCG and from −1.75 to −1.61 for 5hmCG. The same adult data enter every split. [All partitions and thresholds](results/early_partitions.tsv) · [Direct comparisons](results/early_partition_contrasts.tsv).
* Across 17,635 adequately covered coding intervals, 4,545 have the full sequence of four signs using common CpGs. Only 364 have all four changes above half a point and 32 above one point in magnitude. None passes an intersection-union test of all four directions with gene-wise BH adjustment in this small-sample model. This conservative test is underpowered for small, reproducible average effects. It precludes turning the 278 original joint calls into a list of proven individual switches. [All genes](results/gene_conjunctions.tsv.gz) · [Thresholds and outcomes](results/gene_conjunction_counts.tsv).
* Adding P20 acetylation to length, CpG density, early coverage, both average early DNA levels and their genotype differences improves chromosome-held-out Q² in the 1,221 genes from .108 to .374 for adult 5mCG and .163 to .374 for 5hmCG. Ranking opposite adult joint calls improves from AUC .745 to .895. Even in 16,187 genes outside the P12 dual-call set, adding P20 acetylation improves Q² for both forms. Thus the reference is informative beyond these early profiles. Across RNA-assessed genes that retained both calls, 216/297 show an adult RNA increase. Among the reversing genes 118/231 increase and 113/231 decrease. The high-acetylation group's DNA signature is an unreliable predictor of silencing by itself. [Prediction results](results/switch_forecast.tsv) · [RNA directions](results/switch_rna.tsv).

## What changes in the biological interpretation?

The shift of the whole distribution with age and a positive relationship between the early and late genotype effects can coexist. Two developmental histories diverge even among genes chosen for the same early signs. Normal activation and the control age contrast help separate them. This constrains the idea of a generalized switch in TET expression or a uniform delay. It does not identify the neuronal subtype that changes, which modifications occurred on the same dyads, or whether BAP1 acts here through acetylation, transcription, another regulator or more than one mechanism.

For a broader check on maturation and the large residual difference between the sum and the individual forms, see [the developmental projection](age.md). For a different question, whether normal region-specific activity still matters at similar adult DNA baselines, see [the long genes](../long_genes/checkpoint.md).

### What explains the apparent predictive strength of P20 acetylation?

**Knowing the control DNA levels at both ages leaves little extra 5hmCG information for P20 H3K27ac in this set.** In a further [test with separate adult controls](results/conditional_scores.tsv.gz), using the two early DNA levels and genotype changes plus length, CpG density and coverage gave held-out Q² of .105 and .119 for the adult 5hmCG difference in the two batches. Adding P20 acetylation raised these to .296 and .325. With adult control 5mCG and 5hmCG supplied from the opposite batch, the scores before adding P20 were already .435 and .485. Adding acetylation then brought them to .438 and .488. Its average increment for 5mCG in this last test was .037. [All increments](results/conditional_increments.tsv.gz) · [Predictions at each of the 1,221 genes](results/conditional_predictions.tsv.gz).

This qualifies the strongest interpretation. Normal acetylation predicts much of the difference that becomes evident during DNA maturation. If the two control-age levels are known, the model needs little additional information from that mark to predict 5hmCG. These comparisons cannot identify whether normal chromatin trajectories influence 5hmCG or both reflect a shared neuronal state. The control-level test also differs from conditioning on only the adult DNA baseline, or predicting changes among a different population of long genes.

### Update with full counts

The new [adult release check](../counts/versions.md) reproduces the results with full modified counts and with gene-level biological variation estimated by edgeR. For the original early screen, the reverse counts with the new edgeR analysis are 100/244 and 0/245 for high and low P20 activity. When the early screen changes to edgeR too, they are 15/49 and 0/50. [Full quantities and intervals](../counts/README.md) · [Every group and pool](../counts/results/early_screen_pools.tsv). All Bap1 DNA samples are reused.
