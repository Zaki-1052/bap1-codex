# Study - EM Strands - Age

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


---

# Study - EM Strands - Local Scale

<!-- investigations/em_strands/local_scale.md -->
# The difference between strands shrinks more than differences between neighboring CpGs

Consider two sampled CpGs in a 500 bp normal-gain window. Denote the difference between strands at one site by D, and the difference between the means of the two CpGs by B. The [independent assessment](../../reviews/em_alternatives/README.md) asked if every observed strand fraction changes by a common scale and offset *within this short region*. Even if the scale is different for every site pair this predicts D_mut × B_ctrl = D_ctrl × B_mut at that pair. Averages over independently oriented differences give a direct test. Reads in one fragment can measure both sites, but no product here uses both factors from the same library.

I repeated each calculation from the returned counts and found the same directional counts and products for all 16 comparisons (eight assignments for each normal direction) at three observations per strand across all eight libraries. In the reviewer's original gain comparison the mutant retained 68.0% of the strand gap and 96.0% of the neighboring difference. The ratio of the product sums was 0.696 [0.674, 0.718]. Product equality predicts one. This result uses 33,317–35,477 consecutive pairs of sampled CpGs per assignment. They need not be adjacent CpGs in the genome. The selectors exclude ties.

**Does choosing the positive direction using the other control create the finding?** I used a different observation to choose which strand is initially higher at site i and which CpG has the higher mean. I evaluated all orientations on the same EM pools as before. External selectors require common coverage in the corresponding assays. These are correlated checks of one genotype effect.

| Who sets the two directions? | Product ratio at gains | With higher H3K4me3 and RING1B | With lower H3K27ac |
|---|---:|---:|---:|
| Other sex, control | .696 | .534 [.421,.647] | 1.176 [.880,1.472] |
| Other sex, mutant | .707 | .512 | 1.074 |
| Other sex, both genotypes | .679 | .473 | 1.084 |
| Unrelated seven-week WGBS | .670 | .301 | 1.118 |
| Unrelated 79-week WGBS | .726 | .530 | 1.196 |
| Unrelated eight-week nanopore | .643 | .413 [.343,.482] | .900 [.724,1.076] |

For each direction, retain CpG i and its neighboring selected CpG j if both pass coverage. Each of the two sites can be selected as i. Under the nanopore selector, average strand gap and neighbor contrast in adult mutant DNA are 64% and 98% of control. This is a statement about sums of products. It cannot estimate how many individual positions respond. The lower-acetylation subset is less decisive. The [separate evoC analysis](../evoc_strands/timing.md) shows that a proportional contraction predicts the T gap especially well for that subset. Here the ratios in the two columns describe separate deviations from one. I also compared the scaling of the larger and smaller of two *strand gaps* within the same pair after ordering them by another profile. The corresponding product differences across normal gains were all compatible with zero over chromosome omissions. These distinct null models should not be conflated.

[Rescaling summaries and all intervals](results/rescaling.tsv.gz) · [Screen-level counts](results/rescaling_screens.tsv.gz) · [Implementation](rescale.py) · [Verification](../../logs/em_rescale.log). Source [the EM preparations](reproduce.md) through the reference join and the [independent local check](../../reviews/em_alternatives/methods.md), then run the following.

~~~bash
source research/code/activate.sh
"$PY" -u "$RESEARCH/investigations/em_strands/rescale.py"
~~~

A study of allele or cell-state variation would need more than this aggregate comparison. The [alternative model assessment](../../reviews/em_alternatives/methods.md) also shows why a change in the mixture of unmeasured conditional probabilities can alter marginal odds without altering conditional odds. Its inferred lower requirement for heterogeneity is a bound for a particular model, conditional on coverage and sampling assumptions.


---

# Study - EM Strands - Methods

<!-- investigations/em_strands/methods.md -->
# Measuring the strand difference in deep adult EM-seq

[Study result](README.md) · [Controls and alternatives](models.md) · [Cross-study analysis](age.md) · [Prediction before receipt](../direction/predictions.md#a-small-check-using-existing-material-on-expanse-if-available) · [Follow-ups](plan.md)

## Start from eight identified count files

Zara ran [the original portable script](../direction/external_check/extract.py) in the Expanse mariner environment and synced [cg_strands.zip](input/cg_strands.zip). This is the input needed for reproduction. [Communications](../../memory/communications.md) · [Exclusion and sampling logic](../direction/select_targets.py) · [Coverage export checks](results/export.tsv). The original full methylKit files remain on Expanse. The archive contains a binary array per library and a [manifest](results/export_manifest.json). At each of the two positions the actual raw binary slot consists of a four-byte unsigned depth and a two-byte unsigned value in hundredths of a percent C. Both values are little endian. Coordinates are from the fixed [target list](../direction/external_check/sites.tsv.gz). For a reference C at position j in the one-based list, the forward row has base j and strand F, the reverse base j+1 and strand R. Coverage 0 means missing.

* [Release audit](release.py) checked the archive SHA-256 printed on Expanse, ZIP CRCs, contents and lengths, all eight file sizes, individual binary checksums, panel and extractor identities, the control position counts against the [earlier pUC19 measurements](../assay_qc/em_control_calls.tsv.gz), sex/genotype/sample labels, and [animal assignments](../cohorts/results/deep_EM_evoC.tsv). Integer C count is recovered by rounding coverage × proportion. At every measured position the implied percentage differs by at most 0.005 points from the recorded value. No depth exceeds 740, so no other integer fits. Fitting with reported percentages gives effectively the same estimates.
* All 211,420 targets were also checked against the actual autosomal mm10 sequence, including the plus C and the score shifted 21 bp forward. The [panel of labels](../direction/results/em_panel.parquet) is byte-identical to that in local Git revision fedff38a6fed3aa57d4706bd4976d36dc2827652 before receipt. There are 152,788 randomly selected tail CpGs and 59,385 in the uniform sample, 753 in both. Label assignments and panel subsampling do not use EM strand measurements. This is a substantial sample for class-level comparisons and a poor substitute for a full strand map when assigning individual genes or a prevalence of site-wise changes.
* [Coverage from a second reader](coverage.R) gives 208,320 sites with both strands in all eight samples at one call per strand, 193,317 at three, 160,937 at five and 54,610 at ten. [Depth by library and omission](results/R_depth.tsv). These counts describe the full panel before selecting a trajectory.
* I made a separate [R implementation](reproduce.R) of binary decoding, 8-mer extraction from the genome, reverse complementation and scoring from the three source workbooks. It reconstructs the direction from [original 500 bp control measurements](results/reference_labels.tsv.gz) supplied by [labels.py](labels.py), using the two columns recording random sampling. It then fits a direct QR regression. The 96 individual-sample fits cover the three main classes, two assignments, two depth cutoffs and eight pools. All six nonconstant coefficients in all fits agreed with the original values to within 5 × 10⁻¹². [All R fits](results/R_fits.tsv). An initial import left the title-case strings True/False as text. The script now checks and converts explicitly. The warning on the installed version of Rsamtools is recorded. Neither the R check nor the original Python code is independent biological evidence.

## Genomic and experimental units

Use the [500 bp normal history study](../acquisition/methods.md) for the experimental definitions. The unit in this analysis is a sampled CpG. I kept the full primary eligibility for the uniform sample. Age classes additionally require the 4 kb neighborhood check. Normal gain uses ≥20 points and loss ≤−20 in the age difference, stable ≤5 in absolute value. Both normal age tails use the 15% random selection on the union of all such windows. The 0.5% selection is used for background and stable. For an EM pool in adult DNA batch 1, only batch 2 evoC controls screen the adult endpoint. The reverse applies to EM batch 2. Each screen uses one male and one female control pool from one P12 suffix, then I repeat with the other suffix.

The [chromatin groups](../acquisition/activation.md) were defined before EM testing but use other mutant measurements. In the reporting code, KR means both H3K4me3 and RING1B increase criteria (log₂ relative signal >0.5 in the central kb with ≥10 pooled fragments) and Aclow means the H3K27ac decrease criterion (<−0.5, same count rule). The disjoint forms `gain_KR` and `gain_Aclow` each exclude their intersection. The form `gain_neither_noac` excludes any of those three criteria. This includes weak measurements. Comparisons of these post-treatment groups are descriptive.

The primary linear model on site i in library j is

    T_plus − T_minus = intercept + A + B + TM + D1 + A(shift) + TM(shift) + residual

T is the percentage of protected C on one strand. Each included term on the right has a fitted coefficient. A is the difference in normalized sequence score between the written and reverse-complemented 8-mer, B similarly for DNMT3B, TM for a TET 5mCG-substrate score, and D1 for a maintenance score in ordered classes. The displaced terms substitute six bases flanking a center 21 bases to the right, regardless of whether it is a CpG. [Biochemical sources, scaling and limitations](../sequence/methods.md). Each included CpG gets equal weight. Two other responses check depth asymmetry and mean T. The term discordance describes the implied frequency of independently drawing a modified and an unmodified call. [Primary implementation](primary.py) · [Every sample](results/pools.tsv.gz) · [Unfiltered support](results/support.tsv.gz) · [Results](results/effects.tsv.gz).

The [signed comparison](sides.py) orients the two positions by which has larger A, or by TM in the explicitly indicated sensitivity. Strong A requires ≥2 single-sequence SD difference. Aligned and opposed preferences require ≥1 A SD and ≥0.5 TM SD with signs matching or opposing. The all-sites rows keep the plus orientation and are used for unthresholded regressions and means. The routine verifies the regression of mutant minus control on identical support against the difference of the separate fits and checks the primary summary. [Numerators](results/sides_numerators.tsv.gz) · [All screen values](results/sides_observed.tsv.gz) · [Insufficient cells](results/sides_omitted.tsv). The all-site comparisons on common support require at least 100 sites after every chromosome omission. The values of `cross_F` and `cross_R` are cross-products of the two genotype-specific discordance probabilities, as defined in [the model comparison](models.md). Finite depth can make a sign or a zero unstable.

### Intervals

I take the direct contrast within each male or female control–mutant pair in each batch. For each such difference I average over its two alternative early screens. Across the resulting four differences I show their mean and the interval mean ± t₃(.975) × SD/2. This is an approximate small-sample reference. The screens use overlapping groups, the pairs identify experimental strata, and neither the DNA pools nor the animals were observed longitudinally. The [label exchange](exchange.py) independently recalculates all four original selections from the stored control series, then considers all 16 matched adult exchanges on the uniform sample. The resulting tail areas require exchangeability under a sharp null.

[Genomic intervals](results/omissions.npz) instead omit each chromosome in turn. Their radius is t₁₈(.975) times √(18/19 × Σ(θ₋ᵢ−average omission)²). I recompute slopes and ratios for the same omissions on both sides of the comparison and keep pool and selection assignments together. Fixed fitted matching weights are renormalized after omission. An interval with these 19 genomic contributions does not measure between-mouse variation. Reusing assigned regions for several checks does not create new cohorts.

## Secondary analyses

* [Plasmid](plasmid.py) checks all 173 pUC19 dyads at both strands from [the earlier reconstructed measurements](../assay_qc/em_control_calls.tsv.gz), using the circular sequence to score sites near its ends. The anomalous interval is [237,309) in zero-based coordinates. The whole-dyad removal excludes the cytosine pair touching each edge. The padded comparison extends by 10 bp, with further margins tabulated.
* [Shared variation](shared.py) estimates squared plus-minus differences and changes by multiplying male and female values in each batch. It fits direct linear models, fits on the [additive basis](../direction/flank_basis.py) with a fixed projection of the DNMT3A predictor on nine nucleotide contrasts and three other scores, and projects on a distinct mean per 8-mer. `raw` and `centered` differ by subtraction of the product of the sample means. Components subtract the fitted intercept. Subtracting the cross-product of projections from that of the original data gives the residual cross-product, by linear orthogonality on the same observations. [Proportional comparison](proportions.py) uses the uncentered products. Denote by C the control second moment, by M the mutant and by K the symmetrized mutant–control cross-sex product. The best single linear scale is K/C. The residual cross-product for any factor a is M−2aK+a²C, and the fraction of the genotype covariance accounted for is one minus that residual divided by M−2K+C. The general prediction fits a on other chromosomes of the 0.5% sample. Covariances can be negative under heterogeneous underlying signals or measurement error. Missing or unreliable ratios are recorded in [the support table](results/shared_unavailable.tsv). [All scales](results/scales.tsv).
* [Covariate balance](balance.py) uses [the original overlap-weight procedure](../acquisition/stratified.py) with exact written 8-mer strata. Independent estimates of initial amount, difference in T between genotypes and strand gap use the unevaluated adult DNA batch. We use its EM strand means and differences and its evoC T and H. Terms include interactions of the estimates with each other and the sequence scores and centered squares. The external group adds normal seven-week WGBS and eight-week nanopore, further restricting to a minimum of three and five observations per strand in every underlying library, respectively. The full term lists are in the script. Matching on another pool's estimate does not fix the true level or the difference in the evaluated pools.
* [Partner comparison](partners.py) and [empirical age orientation](empirical.py) use [joined positions](join.py). The original Bap1 DNA counts are in the order of [this library table](../acquisition/results/libraries.tsv). Verify mm9 8-mer correspondence and reverse the orientation of inverted intervals in [the earlier preparation](../direction/strands.py). The four He TAB mouse measurements sum the two technical runs separately by strand. In `partners` the standard and deep settings require ≥1 or ≥3 observations per strand of each He WGBS and Li P39 library on top of ≥3 in every EM. The separate chemistry comparison also requires each He TAB mouse to have ≥1 per strand and each of the four nanopore runs ≥5. Responses are compared by centered, uncentered and fitted cross-product matrices. All baseline components are evaluated on the same sites. Use `partners_index` for the ordering and check [the numerical flags](results/partners_flags.tsv.gz). In particular, the two nanopore mice have only one age and no mutant. They contribute a baseline comparison only.
* In the ranking test, each of the four external discovery pairs ranks the two strands by their difference of 79-week and seven-week proportions. The two unused animals assess that choice. `age20` requires an absolute difference of at least 20 in the two changes. `one_side` means at least a 20-point gain on the higher-change side and within ±10 points on the other. `standard` in this test requires ≥3 on each strand in all eight EM pools and all four He WGBS samples. Neither Li nor the external chemistry assays enter that support rule. `other` adds deeper common coverage across assays. See [empirical estimates](age.md).

[How to rerun, input paths, commands and checks](reproduce.md)
