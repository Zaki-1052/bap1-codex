# Study - Long Genes - Overview

<!-- investigations/long_genes/README.md -->
# RNA and DNA diverge in long genes with similar H2AK119ub changes

**A set of long genes that loses RNA after Brd4 depletion also loses RNA and H3K27ac in Bap1 mutant cerebellum.** Relative to a set sensitive to Etv1 depletion, the gene bodies have more 5mCG and less 5hmCG. The sum differs little. The preference for contacts with enhancer-rich regions also falls, but evidence that the change is specific to this partner class depends on resolution, gene selection and baseline adjustment.

[RNA position and DNA composition](relative.md) · [Figure](figures/relative.pdf) · [Initial predictions](predictions.md) · [Original checkpoint](checkpoint.md) · [Reproduction](reproduce.md) · [External RNA reanalysis](../perturbation_rna/CORE_BRD4.md) · [Independent criticism](../../reviews/long_genes/assessment.md).

## Comparing the same genes in each assay

The [initial study](../nuclear/trans.md) counted contacts across all genomic bases spanned by the published long-transcript lists of [Zhao et al.](https://doi.org/10.1038/s41556-026-02043-2). Long spans contributed more. The present study instead gives each gene one estimate and compares the same genes across assays. I had seen the aggregate contact and published RNA patterns before the gene-level study.

The P14 Brd4 perturbation experiment measured ribosome-associated RNA, while the Etv1 experiment measured RNA from sorted nuclei. These gene sets come from different perturbations and RNA compartments. They use the publication's fold-change membership for the contact study, including some transcripts absent from its significant RNA table. A gene's presence in one list and absence from another does not establish a selective requirement for one protein.

* The three lists give 92 genes with lower RNA after Brd4 depletion, 53 lower after Etv1 depletion and 146 higher after Etv1 depletion. Eight occur in both loss sets. Four others in the Brd4 set are in the Etv1 increase set. I separated these overlaps and removed genes with reassigned parents under GENCODE M10 versus M11 from the primary comparison. [Crosswalk](results/gene_identity.tsv.gz) · [Specific annotation problems](../perturbation_rna/results/published_transcript_discrepancies.tsv).
* The 100 kb maps support 1,745 expressed, autosomal protein-coding genes ≥100 kb that meet the RNA, DNA, contact and mark coverage criteria. Among these, **65 and 33** are exclusive to the Brd4 and Etv1 loss lists. The 25 kb maps include these same 98 genes plus 11 more in those two sets. I used the intersection to compare resolutions. The principal comparison removes whole genes overlapping the Cre intervals, masks flagged 1 kb bins in the body and requires at least half the length covered and 100 common CpGs. A stricter version excludes any gene touching the other laboratory blacklist.
* To balance the starting state I required equal weighted means of 14 features comprising length, CpG density, normal granule-cell expression and specificity, external H3K27ac, Brd4 and contact measurements and overlap with enhancer-dense regions. No Bap1 genotype response entered the weights. The effective counts are 47.7 and 26.1. Matching means still allows differences in the distributions. Additional tests use [separate laboratory controls](results/lab100_rotation_samples.tsv.gz) to measure eight starting features and evaluate effects in the other preparations.

| Adult measurement | Brd4 list minus Etv1 list, genotype effects | 95% interval across samples | 95% interval across chromosomes |
|---|---:|---:|---:|
| Nuclear RNA, log₂ | −0.264 | −0.373 to −0.154 | −0.493 to −0.034 |
| H3K27ac, log₂ | −0.238 | −0.292 to −0.183 | −0.457 to −0.019 |
| H2AK119ub, log₂ | +0.002 | −0.034 to +0.037 | −0.129 to +0.132 |
| 5mCG, points | +1.69 | +1.47 to +1.90 | +0.31 to +3.06 |
| 5hmCG, points | −1.60 | −1.77 to −1.42 | −2.47 to −0.72 |
| Classified sum, points | +0.09 | −0.11 to +0.29 | −0.98 to +1.16 |
| Compartment PC1 | −0.104 | −0.130 to −0.077 | −0.197 to −0.010 |
| Trans preference for enhancer-rich regions, log₂ | −0.098 | −0.152 to −0.044 | −0.215 to +0.020 |
| Trans preference for gene-rich regions, log₂ | −0.011 | −0.064 to +0.042 | −0.097 to +0.075 |

Each entry is the difference between **mutant minus control** effects in the two groups. The 100 kb contacts preserve chromosome-pair-specific marginal coverage in the denominator. The sample interval conditions on the genes and weights. The chromosome interval omits each chromosome of the source genes, holding the observed libraries, partner maps and weights fixed. They do not cover all sources of uncertainty together. The DNA here is the classified sum from the common fraction tracks. The separate exact-count analysis includes some untyped calls. [Sources by assay](results/lab100_assays.tsv) · [Effects and intervals](results/lab100_contrasts.tsv.gz) · [Library scores](results/lab100_libraries.tsv.gz) · [Weights](results/lab100_weights.tsv.gz) · [Balance](results/lab100_balance.tsv.gz).

### How many genes show the whole pattern?

Of those 98, 57 and 24 also have sufficient [intronic and splice-junction coverage](relative.md) for all four RNA comparisons. On these genes, 34/57 and 10/24 have lower intronic, splice-junction and Salmon signals together. Adding higher 5mCG, lower 5hmCG and lower 5hmCG share leaves 33/57 and 9/24. Also requiring lower H3K27ac leaves 29/57 and 7/24. Requiring losses of preference for both enhancer- and gene-rich trans partners leaves **24/57 and 7/24**. Among 1,219 other long genes meeting the same read criteria, 144 meet the final combination. These point-estimate directions are correlated and exploratory. They are not independent tests or estimates of a causal fraction. [All counts and intermediate definitions](results/component_calls.tsv) · [All measured genes](results/component_genes.tsv.gz).

Mef2c and Wwox illustrate the first group. Mef2c has −1.72 log₂ intronic RNA, −0.83 junction RNA and −1.09 Salmon RNA. Its 5mCG increases by 2.67 points and 5hmCG decreases by 3.27. H3K27ac and both trans preferences decrease. Slc16a7, on the same external list, instead has slightly higher junction and transcript estimates and higher H3K27ac despite a lower 5hmCG share. Rbfox1 on the Etv1 list gains RNA and H3K27ac but loses both trans preferences. These were chosen after viewing the results to illustrate the heterogeneity.

The [external raw RNA work](../perturbation_rna/CORE_BRD4.md) goes beyond selected lists. With independent controls for normal RNA and specificity, in 7,750 adult genes the partial correlations of Bap1 exon-compatible RNA effects with Brd4 and Etv1 responses are .139 and .018. The direct difference is .122 [.073,.171] over 5 Mb blocks. The Brd4 change adds .018 in held-out prediction R². On 1,387 long genes the corresponding difference in partial correlations with 5hmCG share is .250 [.176,.324], closely matching the release-based .272. Effects are substantially weaker when all selected genes are removed. This is evidence of a shared expression pattern, with limited genome-wide predictive power.

## Is the contact change specific to one partner class?

After adding separate laboratory baselines, the average difference in RNA is −0.233 log₂, in acetylation −0.205 and in H2AK119ub +0.030. 5mCG and 5hmCG still differ by +1.52 and −1.29 points. At 100 kb the differences in enhancer and gene partner preference are now **−0.053 and −0.051**. The direct partner contrast falls from −0.087 after external matching alone to −0.001 [−0.032 to +0.019 across 24 overlapping assignments]. At 25 kb, with matching and evaluation both at that resolution, it is −0.044 [−0.053 to −0.038]. The same 100 kb weights evaluated at 25 kb give −0.039. Excluding every gene touching the general blacklist reduces the sets to 53 and 30 and gives −0.054 and −0.090 at the respective resolutions. Across these tests all 24 assignments reuse the same six adult Hi-C libraries. Their range measures sensitivity, not independent replication. [Controls](results/lab100_rotation_summary.tsv) · [Both resolutions](results/resolution_summary.tsv) · [Per-gene influence](results/resolution_influence.tsv.gz) · [Gene coverage](results/resolution_support.tsv.gz).

**Where is the contact effect?** I compared gene bodies to the pooled intervals 100–400 kb away on each side. The 100 kb gap prevents sharing of a physical bin between the gene and its flanks. Among 60 and 32 genes with common coverage, the between-group difference for enhancer partner preference is more negative in the body by 0.035 log₂ at 100 kb and 0.061 at 25 kb, using the same 100 kb control weights and held-out samples at both resolutions. The changes for gene-rich partners are −0.013 and +0.005. At 500–1,000 kb, 62 and 32 eligible genes give body-minus-flank contrasts of −0.056 and −0.075 for enhancer partners, and −0.036 and −0.021 for gene partners. The 25 kb result is consistent with greater localization of the enhancer-partner effect. The flanks themselves have different partner profiles, and the changed source population, target balance, distance and resolution all matter. With external adjustment alone the 100 kb nearer body-minus-flank estimate for enhancer partners is −0.072 [−0.165,+0.022 across samples]. No specific loop or mechanism follows from these summaries. [Ranges and effective support](results/neighbor_summary.tsv.gz) · [Fixed external fits](results/neighbor_effects.tsv.gz) · [Individual scores](results/neighbor_libraries.tsv.gz).

## Can normal activation and early RNA identify the later DNA change?

In 1,511 other eligible genes with complete predictors, normal references and genomic features predict about half the variance in the later 5hmCG share change on held-out chromosomes (Q² .503 ridge, .510 Extra Trees). The strongest single association inspected was gene-body acetylation in normal labeled granule cells at P20 (Spearman −.698). Adding the early RNA change to normal and early average features gives a Q² gain of .082 or .084. After also including other early changes it gives .011 or .028, and adding adult RNA reduces this further. [Ridge estimates](results/lab100_forecast_mean_ridge_gain.tsv.gz) · [Tree estimates](results/lab100_forecast_mean_trees_gain.tsv.gz).

Using one adult batch to supply baseline DNA and the other to evaluate genotype effects, the additional linear predictive value of P20 acetylation for 5hmCG share beyond baseline DNA and sequence is .022 and .026. A [disjoint matching test](results/lab100_baseline_pairs.tsv) uses pairs from opposite halves of normal marks with both baseline DNA fractions within 0.75 point, at most twofold length difference and CpG density within 2.5/kb. The initial extreme-quartile comparison lacked support. In the halves, 141 and 137 pairs leave positive differences of +1.66 and +1.78 in 5mCG and negative ones of −0.90 and −0.98 in 5hmCG. A closely related result for genes selected on the **P12 phenotype** gives little predictive gain beyond baseline in that different population. [Direct age comparison](../progression/README.md) · [Control tests](results/lab100_complete_baseline_gain.tsv) · [Reference crosswalk](results/mellen_compare.tsv).

These comparisons favor a change of the transcriptional and chromatin state of a subset of loci. A simple account in which only long-range enhancer contacts fail, or every long gene loses transcription preferentially near its end, misses other observations. Which RNA component best reflects this state depends partly on precision. The [RNA figure and interpretation](relative.md) include a test of the relative intronic signal after accounting for that issue. The [cell reference constraints](../direction/mixture.md) apply to other loci and the combined DNA measurement. They cannot exclude shifts in the composition of cells affecting the separate chemical signals in these genes.


---

# Study - Long Genes - Relative

<!-- investigations/long_genes/relative.md -->
# Which nuclear RNA measurement tracks the change in DNA composition?

**Genes with a larger fall in the 5hmCG share tend to lose more intronic RNA relative to splice-junction signal.** A one-SD lower share change goes with 0.057 log₂ units less intronic signal relative to junctions, about 3.9% less. The difference falls to 0.032 log₂ after accounting for independent measures of normal cell state and gene features. This is a modest cross-gene relationship, separate from a larger association common to both RNA measurements. It does not establish a change in splicing rate.

I asked about introns because two explanations for reduced expression of long genes make different predictions. Losing more transcripts the farther a polymerase travels might preferentially deplete RNA near gene ends. A change in productive initiation can reduce signal throughout a gene. Both are simplified accounts of the nuclear RNA measured here. The results offer little evidence of a general excess loss near the end. They led to a second question about how much of the DNA association is shared by intronic and locally spliced RNA.

![Position, association with DNA composition and biological replicates](figures/relative.png)

[PDF](figures/relative.pdf) · [A](results/plotted_gradient.tsv) · [B](results/plotted_correlations.tsv) · [C](results/plotted_libraries.tsv) · [D](results/plotted_slopes.tsv) · [Code](figure.py) · [Methods, verification and reproduction](reproduce.md#introns-and-splice-junctions) · [Order of tests](predictions.md).

## Little evidence for preferential depletion at the end of long genes

I re-counted strand-compatible, unspliced nuclear RNA inside unambiguous intronic sequence in the 14 original adult STAR alignments. The positional comparison requires ≥5 kb of eligible intronic sequence and a mean of ≥10 counted fragments in **each** of the first and last 30% of genomic span. Orient each gene according to transcription. Of [1,745 long genes](README.md), 1,716 have an eligible intron segment and 1,508 meet these criteria. The comparison within each gene cancels a common library scale. A longer distal interval by itself also cancels in the genotype comparison. Effective transcript use or effective mappability may still change.

| Gene set | Genes | Genotype effect on total intronic RNA | Distal minus proximal genotype effect |
|---|---:|---:|---:|
| Eligible long genes | 1,508 | −0.091 [−0.303, +0.121] | −0.005 [−0.038, +0.028] |
| Lower after Brd4 depletion only | 61 | −0.602 [−0.851, −0.352] | +0.031 [−0.010, +0.071] |
| Lower after Etv1 depletion only | 29 | −0.081 [−0.308, +0.145] | −0.033 [−0.127, +0.060] |

Values are mutant minus control in log₂ units, with 95% sample intervals from one score per RNA library and an intercept for each of five age strata. Within each stratum, collection, birth date and sex coincide. The difference in distal effects between the two external gene groups is +0.064 [−0.042,+0.170]. At genes in the Brd4 group the first and last segments both lose substantial intronic signal (−0.612 and −0.581). The overall ratio remains close to zero using halves, interior segments, outer fifths and higher coverage minima.

The mean can hide subgroups. Among 117 other long genes selected for at least 0.5 log₂ lower exon-compatible RNA, the positional difference is −0.083 [−0.138, −0.028]. The estimate changes to −0.042 with a ≥25 coverage rule, and genes with at least 0.5 log₂ higher RNA give −0.056 [−0.125,+0.012] under the original rule. The direct down-minus-up contrast is −0.027 [−0.111,+0.056]. Selection uses a second readout from the same RNA libraries. I would not infer a selective processivity defect from this. [All models](results/gradient_effects.tsv.gz) · [Gene-level observations](results/gradient_genes.tsv.gz) · [Deciles](results/gradient_deciles.tsv.gz) · [Individual scores](results/gradient_libraries.tsv.gz).

## Introns and spliced RNA in the same genes

Among 1,316 eligible genes outside the three long-transcript lists from the Zhao study, [the initial rank correlation](results/gradient_ranks.tsv) with the adult change in gene-body 5hmCG share was .488 for intronic signal and .365 for the transcript estimate. Introns can contribute many more reads at long genes. The comparison also mixes a mean log change with a fitted differential estimate.

I compared four RNA measurements using one common set of **1,219** genes from these 1,316. Each required an average of at least ten per library on all four measures. For the transcript estimate this is a normalized count. For the other three it is an input count. I used one relative effect on a log₂ scale per gene for each method. The DNA outcome is the difference in 100 × H/(M+H), averaging the fractions of 5hmCG and 5mCG over common CpGs in the matched gene interior before division. Both RNA and DNA differences use mutant minus control. The analysis compares loci across assays and uses no animal pairing across assays.

| RNA measure | Pearson r | Spearman ρ | Log₂ RNA change per SD of share change |
|---|---:|---:|---:|
| Intronic, both mates contained | .529 | .501 | +.219 |
| Uniquely aligned reads at annotated splice junctions | .425 | .345 | +.162 |
| Gene counts from TE analysis | .472 | .401 | +.172 |
| Salmon transcript estimates aggregated to genes | .449 | .377 | +.171 |

The intron minus junction difference is **+.105 [.078,.132]** in r, **+.156 [.113,.200]** in ρ, across chromosome omissions. Removing one matched RNA pair at a time leaves a rank difference of .136 to .180. Removing any of the four DNA comparisons gives .154 to .159. A gene can have both its introns and its splice junctions higher, or both lower. Ratios distinguish proportional changes in each readout.

### Does sampling precision explain the difference?

Introns have more total counts in **1,176/1,219** genes. After sampling the same total number per gene across both measurements, the median rank difference is .137 over 100 draws (range .116 to .156), and the Pearson difference is .093 (.073 to .106). The units sampled differ. Several junction observations can come from one RNA molecule. These technical draws do not equalize all measurement error.

I also estimated how much of the variation in the average gene response recurs in independent pairs of libraries. Between-pair covariance as a fraction of variance in the mean change is .967 for intronic counts, .817 for junctions and .989 for DNA share. Dividing by the corresponding reproducible standard deviations gives .541 versus .472, a difference of .069 [.041,.097]. This calculation assumes unbiased, independent errors across biological pairs. Any genotype effect specific to an age stratum, shared artifacts, the coverage rule or covariates estimated from the same libraries can violate that assumption.

After adjustment for size, CpG density, RNA levels, normal granule-cell expression and acetylation, the Pearson difference is only .053 [.023,.083]. The difference after scaling for repeatability is **−.003 [−.032,+.027]**. Under those assumptions, both measurements have very similar correlation with the remaining composition change. A large unique association of the underlying intronic response with DNA chemistry is not established. [Correlations and variance estimates](results/component_effects.tsv.gz) · [Coverage](results/component_support.tsv) · [Sampling](results/component_thinning.tsv) · [Omissions](results/component_omissions.tsv) · [Gene data](results/component_genes.tsv.gz).

### Do introns change in proportion to junctions?

An equal correlation need not mean equal changes on a common scale. I compared the log₂ ratio of intronic to junction signal **in each library** to the standardized DNA change across genes. Then I tested the difference in these slopes between genotypes. This directly tests a shift in relative RNA, with a common 0.5 count added before library scaling. A uniform change of RNA library composition cancels from this analysis if it multiplies the ratio by the same amount at every gene. This test was prompted by the correlation results.

| Model for the DNA predictor | Genes | SD of share difference (points) | Change in relative RNA slope, log₂ [95% RNA interval] |
|---|---:|---:|---:|
| Unadjusted | 1,219 | 2.28 | +.057 [.026,.088] |
| Add length, CpG density, intron span, junction count and independent expression and acetylation | 1,218 | 1.69 | +.032 [.019,.046] |
| Also include mean nuclear RNA measures | 1,218 | 1.69 | +.033 [.019,.047] |
| Use batch 1 DNA, adjust for the opposite batch's controls and independent profiles | 1,218 | 1.69 | +.030 [.017,.043] |
| Reverse DNA batches | 1,218 | 1.66 | +.033 [.022,.045] |
| Restrict to junctions in every annotated isoform, including RNA levels | 333 | 1.76 | +.015 [−.004,.033] |

Every numbered adult RNA comparison gives a positive raw slope change, from +.023 to +.095. Numbering aligns age and sex but need not imply pairs of littermates. The two RNA ages with two pairs have nonunique possible assignments. The sample interval accounts for the shared age strata. The 95% genomic interval for the first row is [.043,.072], for the second [.017,.048]. They address different sources of uncertainty. With no added count and positive observations in all libraries, the first estimate is +.054 (1,217 genes). At ≥50 observations on average, it is +.044 (921 genes). Restricting introns to unclipped pairs without insertions gives +.054 (1,164). Using TE gene counts or Salmon instead of junctions gives +.048 in both cases in 1,219 genes. [Effects and intervals](results/relative_effects.tsv.gz) · [All 14 library values](results/relative_libraries.tsv.gz) · [Independent R reconstruction](results/component_check.tsv).

Several features share this relationship. For example, after controlling for normal expression, activity and sequence, the relative RNA slope changes +.035 per residual SD of H3K27ac change, +.035 for PC1, +.026 for trans preference for enhancer-dense regions and −.008 for the classified sum. These are separate regressions on correlated measurements. They do not identify a DNA-specific pathway. The smaller common-junction group changes both gene membership and the RNA being measured. A change in isoform use remains plausible.

**What this adds.** Spliced and intronic signals show a shared association with DNA composition. The intronic signal changes somewhat more per unit DNA change. This is compatible with a change in RNA processing or lifetime, different proportions of nuclei with different maturation states, or differing measures of a shared transcriptional response. Relative loss of short-lived RNA near both gene ends does not identify a specific transition in transcription. No test here follows polymerase movement, RNA decay or synthesis in an individual cell. [Experimental precedents](../../literature/README.md#nuclear-rna-over-long-genes).
