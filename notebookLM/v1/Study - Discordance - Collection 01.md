# Study - Discordance - Chemistry

<!-- investigations/discordance/chemistry.md -->
# What a rise in 5mCG means depends on where you measure it

**In long genes, 5mCG can rise with almost no average change in total modified CG. At H2AK119ub gain peaks, total modification often rises with it.** These statements can apply to different parts of the same gene. Even the 5hmCG direction can change between the peak and the rest of the gene.

[Decision record](chemistry_plan.md) · [Release and endpoint audit](../../reviews/final/coordinates/README.md) · [Reproduction](reproduce.md). The contrasts below are adult mutant minus control in percentage points. This is one experiment with eight evoC DNA pools, balanced by sex and batch.

## Separating two contributions

Write M and H for the fractions measured as 5mCG and 5hmCG. Let S = M + H and f = H/S. The change in 5mCG can be written exactly as

```
ΔM = (1 − average f) × ΔS − average S × Δf
```

Each average is the midpoint of a mutant and a control estimate. I calculated the two terms separately for each genomic interval in each of four sex-by-batch comparisons before averaging. The **amount term** is the change in the combined classified fraction scaled by the mean 5mCG share. The **composition term** is what a change in the share contributes at that mean classified fraction. Total modified CG, T, also counts the small number of untyped modified calls.

This is accounting. A larger composition term can follow a change in oxidation, later removal, deposition of new substrate, the mixture of cells or differential measurement. The same formula would apply in a nonbiological mixture of standards. It cannot show direct conversion from 5hmC back to 5mC.

| Interval population | n | Δ5mCG | Amount term | Composition term | Δ5hmCG | Δtotal |
|---|---:|---:|---:|---:|---:|---:|
| Gene bodies | 18,306 | +0.90 | −0.17 | +1.06 | −1.01 | −0.11 |
| Nonoverlapping genes ≥50 kb | 3,171 | +1.16 | −0.05 | +1.21 | −1.15 | +0.01 |
| Genes <10 kb | 6,275 | +0.43 | −0.31 | +0.74 | −0.71 | −0.27 |
| Full H2AK119ub gain peaks | 16,127 | +2.52 | +1.82 | +0.70 | +0.60 | +3.13 |
| Peaks below the H2AK119ub cutoff | 18,717 | −0.15 | −0.22 | +0.07 | +0.08 | −0.08 |
| Full H2AK119ub loss peaks | 4,893 | −1.17 | −1.00 | −0.17 | −0.13 | −1.30 |

[Means, pools and genome intervals](results/composition.tsv) · [Gene measurements](results/genes_chemistry.parquet) · [Peak measurements](results/peaks_chemistry.parquet) · [Code](code/composition.py). Rounding is separate for each quantity. The source uses counts summed over covered sites in each interval. I retained clean autosomal intervals after expanding the chr8 exclusion. A fraction f requires positive classified counts in every contributing library. This leaves 18,306/18,365 clean genes and 39,737/39,990 clean peaks, including 16,127/16,158 gains. Without the expanded quality mask, 20,031/20,109 genes and 40,239/40,497 peaks have this denominator. The [unrestricted gene](../../reviews/final/coordinates/adult_genes_calls.tsv) and [peak](../../reviews/final/coordinates/adult_peaks_calls.tsv) results give the same overall signs. Among all 16,471 measured gains, 9,346 have a positive point change in H, 7,122 negative. At q < .05 these counts fall to 2,374 and 1,397.

### Does a small mean simply hide opposite responses?

Sometimes. I multiplied each term in one batch by the same term in the other, then averaged over intervals, so measurement noise in one library does not mechanically supply a positive square. In squared percentage points, the amount and composition products are 1.03 and 5.03 in the 3,171 long genes. The corresponding figures are 3.87 and 3.05 in short genes, and 15.57 and 10.64 at H2AK119ub gain peaks. The two components can covary, so the products alone do not add to the squared 5mCG response. The [complete table](results/composition.tsv) includes their cross-term, sex splits and centered products. Quantitative attribution depends on the interval, the loss function and the reproducibility of the genotype effect across batches.

The [original 5,559-gene group](../../reviews/final/coordinates/equivalence.tsv), called separately for higher 5mCG and lower 5hmCG, has a mean rise of 3.60 points in 5mCG. Of that mean 0.59 comes from the amount term and 3.02 from composition. This set is selected directly on both changes. Retaining **only directions in the other batch** gives a similar conclusion. The two screens yield 9,962 and 9,196 of 18,306 genes. In the held batch the mean changes of +2.02 and +2.53 include +1.84 and +2.32 from composition. Their totals increase on average by +0.33 and +0.37. Only 179/5,559 were separately resolved within the narrow ±1 point total margin in the earlier [equivalence test](../../reviews/final/coordinates/README.md). A small average cannot identify the proportion of individual genes with little total change.

Selection on the same two directions at **H2AK119ub gain peaks** gives a different answer again. On held measurements the two mean 5mCG changes are +4.87 and +5.02. The composition terms are +2.66 and +2.95. The amount terms are +2.21 and +2.07. This is a different comparison from selecting only on the histone response. [All selection, thresholds and denominators](results/composition_splits.tsv).

## Inside and outside the gain peaks of the very same gene

I counted each shared CG once within nonoverlapping protein-coding genes. I compared positions in the union of full H2AK119ub gain intervals to all other CGs of that gene. Both parts had at least ten CGs measured in all 16 libraries. Every gene has equal weight. The result covers 2,351 genes. It excludes many genes whose CGs fall entirely in one of the categories.

| Adult genotype effect | In gain peaks | Other CGs of the same gene | Inside − elsewhere [genomic interval] |
|---|---:|---:|---:|
| **Total modified CG** | +1.72 | +0.41 | **+1.31 [1.12, 1.50]** |
| 5mCG | +1.36 | +1.77 | −0.41 [−0.57, −0.25] |
| 5hmCG | +0.36 | −1.36 | +1.72 [1.61, 1.82] |

The larger 5mCG rise is **outside** the gain peaks, even though those same regions have a much smaller total change. That first comparison is sensitive to location. Removing the 2 kb around coding starts leaves +2.49 inside and +1.81 elsewhere. The 5hmCG difference remains positive (+0.57 versus −1.19). In 942 genes where I could instead compare gained with below-cutoff H2AK119ub peaks, total differences are +1.97 vs +0.40, and 5hmCG +0.65 vs −0.38. The below-cutoff peaks can themselves have a response. [All tests](results/same_gene_effects.tsv) · [Definitions](code/same_gene.py) · [Counts and intervals](code/paired_chemistry.py)

The opposite 5hmCG signs occur in individual genes. In 819/2,351, 5hmCG is higher at gains and lower elsewhere, compared with 149/2,351 in reverse. Of the 819, 618 have higher 5mCG in **both** places, versus 26 of the 149. These are directions of point estimates. The remaining genes have other patterns or ties. [Counts](results/same_gene_counts.tsv) · [Per-gene data](results/paired_genes.parquet)

**A falling share can coexist with a rising 5hmCG fraction.** In 2,237 genes with both shares measurable throughout, the 5hmCG share of typed modifications changes by −2.39 points inside and −1.89 outside. Inside, the components of the 5mCG increase are +0.96 from amount and +0.46 from composition. Elsewhere, the same terms are +0.24 and +1.51. This identifies a real difference between summaries, without requiring a different enzyme at each location.

**The two sets start far apart.** In all 2,351 genes, controls average 37.1% modified CG at the peaks and 81.6% elsewhere. Matching sites in the same gene on adult control total and 5hmCG and early control total in a separate set of pools leaves 1,446 and 1,452 genes in the two rotations. The held control total is now within 0.01 point. The contrast in total changes is +0.70 and +0.74, with +0.68 and +0.74 in 5hmCG. The 5mCG contrast is close to zero (+0.03 and +0.01). The 5hmCG effect inside the peak is −0.06 in one held comparison and +0.21 in the other, versus −0.73 and −0.53 elsewhere. The residual difference is more consistent than the opposite signs. A residual held difference in control 5hmCG of +1.54 to +1.58 remains, and which CGs enter has changed. This evidence supports a contribution of starting state. The remaining difference cannot be assigned to a particular reaction. [Complete results](results/same_gene_effects.tsv), `THearly / all / gap`.

## Do separate DNA donors give a similar distinction?

Fable pointed to a low correlation of measured changes in gene-body 5mCG and non-CG methylation. It depends on which chemical measure, sequence context, library model, scale and genes are used. A correlation between estimates of **absolute changes** can differ from a correlation between ranks or fitted log fold changes. I combined the [restored intervals](../../reviews/final/coordinates/README.md), [deep EM gene counts](../noncg/METHODS.md) and [sample correspondence](../cohorts/README.md) by gene ID and genomic coordinates. No peak or DNA significance screen is required.

| Adult measurements across 3,171 nonoverlapping coding genes ≥50 kb | ρ with Δtotal CG | ρ with Δ5hmCG share |
|---|---:|---:|
| Female CA and male CG | .596 | −.002 |
| Male CA and female CG | .471 | .027 |
| Batch 1 CA and batch 2 CG | .510 | .035 |
| Batch 2 CA and batch 1 CG | .565 | −.008 |
| CA with all donors | .561 | .021 |
| CA with λ-adjusted linear coefficient | .558 | .032 |
| Archived CA edgeR log fold change | .518 | .185 |
| Protected CAC in the merged EM tracks | .543 | .067 |

The first four rows compare **distinct DNA donors** between predictor and outcome. Each of those comparisons uses two observed pools per genotype on each side. The reversed assignments reuse the data. These are Spearman correlations of changes within each indicated stratum. CA includes CAC. The group tracks and individual EM counts differ in weighting. Across all 17,732 measured gene spans, merged CAC gives ρ .392 with total, .219 with 5mCG, and −.045 with share. For the 3,171 long genes, the corresponding merged CAC association with 5mCG is only .148. The weak 5mCG comparison misses the stronger total association. Heterogeneity in CG dynamics across a gene can dilute the observed effects.

[All cases, including shorter genes](results/gene_associations.tsv) · [Source rows](results/chemistry_link.parquet) · [Independent-donor code](code/disjoint.py) · [Pilot and gene verification](logs/disjoint.log). Differences in sequence, gene length, conversion uncertainty, overlapping genomic environments and changes in cellular composition remain possible. Region-specific CA differences appear more reliable than the global direction. [Conversion checks](../noncg/technical.md). The association can motivate a hypothesis about a process shared across the two contexts. It cannot by itself identify a particular enzyme or a flux.


---

# Study - Discordance - Precision

<!-- investigations/discordance/precision.md -->
# Does H2AK119ub add information because activity is measured imprecisely?

**H2AK119ub changes carry information about the DNA well outside the accessible center, even when measured changes in acetylation and accessibility enter the comparison.** How much is specific to H2AK119ub depends on which other positions are measured. An early version of the interpretation gave too much weight to the 1–2 kb band where H2AK119ub rises most. On unseen chromosomes, the distinction between ubiquitin and the two local activity measurements is clearer farther out. An independent effect of ubiquitin on DNA remains unproven.

[Predictions and follow-up decisions](precision_plan.md) · [Original four groups](README.md) · [Regional models](regional.md) · [Code and reproduction](reproduce.md#joint-precision-and-spatial-tests)

## The same peaks without the large-change cutoffs

I retained all 13,221 eligible full control H3K27ac peaks with an ATAC center, regardless of their mutant responses. At each I used the changes in relative H2AK119ub, H3K27ac and ATAC across the full peak as predictors. I adjusted for the midpoint between genotypes for each mark, peak size, promoter and island status, nearby peaks, sequence and coverage. The question is how strongly one mark tracks the DNA after accounting for the others. Small changes in one predictor do not imply that the biological process it indicates is absent.

An imperfect activity measurement can leave a spurious role for ubiquitin as a proxy for activity. I estimated the repeatable part of each predictor from its covariance between distinct collections. Two ATAC dates, three H3K27ac dates and four H2AK119ub dates are available. I also excluded products of measurements made on the same date across marks. This is an explicit sensitivity analysis for independent collection errors. It cannot correct systematic bias or measure an unobserved age.

| Adult DNA outcome | H2AK119ub | H3K27ac | ATAC |
|---|---:|---:|---:|
| Center, ±250 bp | −0.26 [−0.84, 0.31] | −2.69 [−3.36, −2.01] | −5.17 [−6.32, −4.01] |
| 1–2 kb | +2.02 [1.62, 2.41] | −3.57 [−4.04, −3.10] | +0.06 [−0.54, 0.65] |
| 3–12.5 kb | +0.99 [0.67, 1.31] | −1.51 [−1.77, −1.24] | −0.04 [−0.52, 0.45] |
| Center minus 3–12.5 kb | −1.25 [−1.81, −0.70] | −1.18 [−1.91, −0.44] | −5.13 [−6.23, −4.03] |

These are **partial slopes**, in percentage points of total modified CG change per one log₂ unit greater relative change in a full-peak signal, with the other measurements held fixed in the model. Thus *less* acetylation predicts *more* modified CG. They differ from effects of an intervention. Each assay has its own scale and depth. Intervals reflect omission of whole chromosomes. [Source](results/activity_summary.tsv), `peak / repeat` · [All inputs and fits](results/activity_error.tsv.gz).

* Omitting one eligible collection date at a time gives center slopes from −0.38 to −0.20 for ubiquitin, and +1.86 to +2.16 at 1–2 kb. With separate control DNA at both ages for adjustment, the two adult batches give +0.12 and +0.25 at the core and +2.80 and +2.85 at 1–2 kb. This supports a small or poorly resolved contribution at the core on this scale.
* **The additional activity measurement matters.** Measuring acetylation and accessibility in each of the three bands *as well* changes the whole-peak ubiquitin slope for the center-minus-outer difference from −1.25 to +0.32 [−0.24, +0.89]. That model includes overlapping intervals and strongly correlated predictors. When using the three disjoint bands in place of the full peak for all marks, the partial correlations of each band's own ubiquitin response with its local total CG response are +.077, +.079 and +.254. On the uncorrected observations they are +.043, +.062 and +.164. **A near-zero coefficient for a full peak does not show that the center is insensitive to a local change.** [All band comparisons](results/activity_bands_summary.tsv), `local` and `separate`.

## Does the position of the chromatin measurement matter on other chromosomes?

At each of these sites, I predicted total CG change from chromatin across three disjoint bands. The DNA outcome in each adult batch used baseline control DNA in the other batch. A model trained on one set of autosomes predicted the other autosomes. I compared predictors within the band containing the DNA measurement to the **same assays in both other bands together**. This more demanding comparison asks how much knowing the location helps. A peak that is wide enough can cover more than one band, so the location test excludes the full-peak predictors. Each comparison retains mean mark levels. The table uses the model with early and adult companion marks.

| Change in fraction of variance predicted on held chromosomes | Core | 1–2 kb | 3–12.5 kb |
|---|---:|---:|---:|
| H3K27ac and ATAC, same band over other two, batch 1 | .0274 | .0201 | .0195 |
| H3K27ac and ATAC, same band over other two, batch 2 | .0273 | .0204 | .0177 |
| H2AK119ub, same band over other two, batch 1 | −.0010 | −.0001 | .0084 |
| H2AK119ub, same band over other two, batch 2 | −.0006 | −.0001 | .0087 |
| H2AK119ub in all three bands vs none, batch 1 | .0025 | .0055 | .0148 |
| H2AK119ub in all three bands vs none, batch 2 | .0024 | .0042 | .0142 |

[Prediction scores and intervals](results/transfer_scores.tsv), `ridge / other_marks` · [All chromosome losses](results/transfer_errors.tsv.gz) · [Per-site predictions](results/transfer_predictions.parquet) · [Code](code/activity_transfer.py). These differences use the same denominator within each outcome. The comparisons overlap and must not be summed.

* The two activity measurements at the DNA band do better than the same measurements in both other bands in at least 17 of 19 chromosomes for every row of this comparison, with either ridge regression or boosted trees. The effect survives after allowing local measurements of H3K4me3, RING1B, H3K27me3, H2A.Z, H3K36me2 and the two early histone responses.
* For H2AK119ub, the same-band advantage in the outer band is +.0084 [.0064, .0104] and +.0087 [.0071, .0102] in the two batches. In the nonlinear analysis it is +.0092 and +.0062. A model with *just* the whole-peak histone and accessibility measurements, DNA baselines and sequence/annotation already benefits from ubiquitin at 1–2 kb. Measuring the other positions directly changes how much can be specifically assigned to the nearest location. I would avoid labeling the site of maximum H2AK119ub change as the site of maximal evidence for direct targeting.
* Including concurrent protected CAC reduces the extra information of all three ubiquitin changes for outer DNA from .0148 and .0142 to .0026 in both batches. The corresponding extras from H3K27ac and ATAC remain at .0171 and .0164. The same DNA donors enter. This is a comparison of overlapping readouts. The [opposite-sex analysis](regional.md#why-cac-changes-the-interpretation-of-a-ubiquitin-gain) separates donor sets at 25 kb.
* The whole outer interval has 19 kb of DNA, versus 2 kb in the two 1–2 kb arms and 500 bp at the center. Broader measurements are generally more precise. CpGs, starting levels and changes in recovery also differ. These comparisons distinguish information at the sampled widths and distances. They cannot yield a physical radius of enzyme action.

## A limit on the regional error model

At 25 kb, the estimated repeatable fractions of the variance left after sequence and annotation adjustment are .93 for the adult ubiquitin response, .56 for acetylation, .28 for accessibility and .68 for local nuclear RNA. **Those estimates together with their cross-correlations cannot all be true variances and covariances of a single set of latent signals.** The smallest eigenvalue of the standardized predictor matrix is −.094. A particular weighted sum would have negative variance. This happens before adding a DNA outcome. Omitting either the adult acetylation or the ATAC change gives a positive minimum of .020. The sensitivity that estimates ATAC noise within each date leaves the same problem. The two dates contain different ages and no equivalent assay identifies the error-free response. Negative estimated variance could reflect sampling error, date-dependent biology, shared technical effects or correlation between error and signal. I did not force a fit. [Variance terms](results/activity_variances.tsv) · [Failure diagnostics](results/activity_failure.tsv) · [Within-date estimates](results/activity_atac.tsv) · [Interpolation](results/activity_path.tsv).

A more extensive adjustment, including PC1, other marks and early RNA, **is** compatible with the error model. It changes the question. Adult H2AK119ub partial correlation with total CG falls from .200 to .114 [.057, .170], with protected CAC from .340 to .252 [.202, .301] and with 5hmCG share from .067 to −.004 [−.062, .054]. The corresponding corrected partial correlations of adult acetylation are −.291, −.260 and +.116. Adding the CAC change leaves .017 [−.030, .065] for adult ubiquitin versus total. The highly transcribed subset has a nearly singular fit whose large coefficients are unreliable. Seven of twelve regional specifications do not permit the full correction at all. All six primary element specifications do. [All 18 specifications](results/activity_summary.tsv) · [Computations](logs/joint_error.log).

This narrows my conclusion. At the measured resolution, separate positions matter for activity-associated changes and a more regional ubiquitin association persists. I would not infer that every plausible activity-only model fails. The measurements do not include the full history of transcription, occupancy or accessibility during methylation acquisition.
