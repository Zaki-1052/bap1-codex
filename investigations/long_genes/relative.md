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
