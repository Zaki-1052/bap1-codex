<!-- investigations/em_strands/age.md -->
# The two strands show a resemblance to aging that the CpG mean does not

**At the same CpGs, Bap1 loss and normal aging have effects that tend to agree on the strand difference and disagree on the mean.** This is a follow-up to [the external age comparison](../direction/README.md#what-changes-with-age) and the [new EM phenotype](README.md). I would not describe the mice as younger or older on the basis of these measurements.

## A test without a biochemical score

The [He et al. study](https://doi.org/10.1126/sciadv.aba0521) profiled normal whole cerebellum in two seven-week and two 79-week males. I used one mouse of each age to choose a strand at each CpG. The other two mice test the choice. The [lab's EM pools](../cohorts/README.md) then supply an independent mutant comparison. None of the Bap1 samples contributes to He et al.

I took the strand whose modified fraction rose more, or fell less, with age. I required a difference in the changes of at least 20 percentage points in the two animals used to choose. All measurements require ≥3 observations on every strand of every sample in the relevant assay. These are sites in normal-gain regions, defined separately from P12 and adult control pools. The comparison averages four choices of age pair and four choices of the original DNA screen. There are still only two animals of each age in the external study, and four pools per Bap1 condition.

| Different samples evaluated at the same 15,940–18,423 CpGs per assignment | Strand with larger age change | Other strand | First minus other |
|---|---:|---:|---:|
| Age effect, 79 weeks minus seven, other mice | +10.19 | +7.04 | **+3.14** [2.67, 3.61] |
| Adult Bap1 mutant minus control | −1.59 | −2.74 | **+1.15** [1.00, 1.30] |
| Male pool comparisons | −1.49 | −2.74 | +1.26 [1.07, 1.44] |
| Female pool comparisons | −1.69 | −2.74 | +1.05 [0.86, 1.24] |

The two contrasts of both-strand means are +8.62 points for age and −2.16 for Bap1. The strand difference changes in the same direction in all 16 assignments, with Bap1 estimates between +0.91 and +1.38. The observed difference in the discovery mice is **41.69 points**. Its collapse to +3.14 in the other two is a reminder of how unreliable a strand change at an individual CpG can be. Independently orienting the sites nearly eliminates the apparent extremity.

The favored strand in [the biochemical analysis](README.md) is often the one that starts higher in early adulthood. The strand ranked first in this table **starts lower** on average. In the other two normal mice it starts 4.22 points below its partner and ends 1.08 below. In lab controls it starts 2.86 points below and in mutants it is 1.71 below. These changes describe the gap between groups. There is no within-mouse aging measurement.

* Using every non-tie in the age screen gives +2.15 points in the other mice and +0.74 in Bap1. Requiring a 40-point difference gives +4.31 and +1.65. Requiring a gain of ≥20 on one side and a change of at most ten points on the other gives +3.28 and +1.28 in evaluation. Requiring five calls per strand throughout gives +3.92 and +1.38 with the 20-point screen. 
* In apparently stable regions the 20-point selection gives **−0.17** in the held-out external comparison and +0.11 in Bap1. This approach does not reliably rank a change in that comparison. At normal losses both age estimates on the two strands are negative and both Bap1 estimates positive.
* This ranking test followed inspection of the correlations below, which use the same measurements. It makes the direction interpretable and exposes sensitivity to selection. It is not a new biological sample or a second independent discovery.

[All 16 assignments and per-strand estimates](results/empirical_screens.tsv.gz) · [All summaries, uncertainty and sensitivity](results/empirical.tsv.gz) · [Code](empirical.py) · [Sequence of decisions](plan.md).

## How closely do the changes correspond across individual sites?

For both studies I calculated the genotype or age difference at one CpG in each of two quantities, the strand difference (forward minus reverse) and their arithmetic mean. Within each screen, center each profile across sites before taking cross-products. Average those quantities across screens, then standardize to get a correlation. Both signs are meaningful because the plus strand in one assay is the plus strand in the other.

This first analysis contains 76,586–80,799 CpGs per screen, with ≥3 calls on each strand in all eight EM libraries, ≥1 in all four He WGBS and all four P39 cortical libraries, and validated [mm9 to mm10 correspondence](../sequence/methods.md). I compared the age study with the [Li et al. Dnmt3a deletion](https://doi.org/10.7554/eLife.66909) in cortical excitatory neurons. Their P39 data are two pools per group, each from two animals. They have different ages, tissue and allele from the lab series. The cortical deletion reduces the overall T level by 32.09 points on these positions, versus −2.21 in the adult Bap1 pools and +7.69 in aging.

| External profile compared with adult Bap1 | Observed correlation, strand difference | Observed correlation, mean | Independent-pool estimate, strand difference | Independent-pool estimate, mean |
|---|---:|---:|---:|---:|
| Older minus younger cerebellum | +.078 [.072, .083] | −.119 [−.129, −.109] | +.698 [.618, .779] | −.364 [−.397, −.331] |
| Cortical Dnmt3a cKO minus control | +.030 [.024, .037] | −.022 [−.035, −.009] | +.212 [.171, .252] | −.029 [−.045, −.012] |

**Read the observed correlations first.** They are small. The final two columns address reproducible variation by estimating the size of a change with cross-products between different pools or animals. For example the estimated mean squared change in EM strand signal multiplies the male genotype difference by the female genotype difference in each batch and averages. For the external study I use the two younger animals for the two factors in the younger second moment, likewise the two older, and all cross-age combinations in the cross-term. The between-study numerator averages measurements from different mice. This attenuates the effect of independent sampling noise on the variances in the denominator. It requires comparable effects across measurements and is sensitive to systematic error and small estimated variances. The ratios can even leave the ordinary correlation range. I retain those diagnostics and report no ratio for nonpositive denominators. The intervals above omit chromosomes, holding all of the individual mice and libraries fixed.

On ≥3 observations in all samples the age correlations in the first two columns are +.091 and −.134. Fitting a separate mean per exact 8-mer leaves an estimate of +.532 for independently measured changes of strand difference and −.378 for change in strand mean in the age comparison. Also removing each change's linear relationship to its own baseline gives +.375 and −.367. This retains information beyond a common proportional contraction. A model with other nonlinear functions of baseline and technical effects is still possible.

A sensitivity analysis on common support with independent TAB and nanopore data found little observed correspondence between the EM strand response and the age change in TAB 5hmCG strand difference (+.003 [−.002, .008]), compared with +.070 [.064, .077] using signed WGBS minus TAB. H and the subtraction are less precisely measured than the combined WGBS signal. This does not identify the chemical component in Bap1 mutants. That requires [another measurement](../evoc_strands/README.md).

[All estimates](results/partners.tsv.gz) · [Sampled levels and support](results/partners_means.tsv.gz) · [Unstable calculations](results/partners_flags.tsv.gz) · [Projection matrices](results/partners.npz) and [index](results/partners_index.tsv.gz) · [Code and arithmetic tests](partners.py).
