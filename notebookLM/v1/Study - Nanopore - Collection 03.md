# Study - Nanopore - Overview

<!-- investigations/nanopore/README.md -->
# Normal developmental direction predicts which strand of a CpG carries more modification

**When sequence preferences for DNMT3A and TET point to the same strand, that strand carries 4.21 percentage points more modified CG in regions of normal gain and 2.94 points less in regions of normal loss.** The separation is 7.15 [6.76, 7.54] points in the 15 chromosomes reserved after the initial pilot. The two mice separately give 7.151 and 7.154. Chromosome intervals hold the mice fixed.

These measurements come from *unperturbed* eight-week whole cerebella sequenced by nanopore. The 500 bp developmental labels come from different P12 and adult controls in the Bap1 experiment. At each CpG I compared strand frequencies. Between gain and loss I matched exact 8-base sequences and the other mouse's total modification and 5hmCG. The measured mouse still shows some imbalance.

![DNA strand preference by developmental direction](figures/orientation.png)

[Figure PDF](figures/orientation.pdf) · [Underlying values](results/orientation_figure.tsv) · [Full comparison, alternative explanations and counts](strand.md)

These data constrain the interpretation of DNA changes after Bap1 loss in three ways.

1. **A 5hmCG decrease is ambiguous.** In normal-loss regions a stronger TET substrate score predicts less 5hmCG per DNA call, alongside a higher 5hmCG share of the remaining modified CG. Depletion of total modified DNA accounts for the sign switch in the fitted amounts. The pattern holds on average even though only a minority of individual sites show both signs in both mice. [Amounts, shares and individual sites](amount.md) · [Figure](figures/composition.pdf)
2. **The tissue matters.** Where the cortex loses modified CG but cerebellum is stable, the H slope across neighboring CpGs is −1.57 in cortical ACE-seq and +1.13 in cerebellar nanopore. Reversing the tissue labels gives +2.00 and −2.45. The strand comparison in cortex remains positive across all cortical losses together. It becomes negative in the subset ending below 40% total. Much of the cortical contrast follows the endpoint. [Independent tissues, technology and disagreement](tissues.md) · [Figure](figures/tissues.pdf)
3. **The large Bap1 effects remain regional.** Restricting the laboratory data to the same well-covered CpGs leaves an adult deficit of 10.20 points at normal gains with higher H3K4me3 and RING1B and an excess of 17.99 points at normal losses with lower H3K27ac. Within the first group, stronger normal modification on the DNMT3A-favored strand predicts a slightly *smaller* genotype deficit. I had expected the opposite. Adding two directional predictors improves chromosome-held-out variance explained by only 0.27 percentage point, falling to 0.02 with additional controls. [Genotype estimates and held-out predictions](bap1.md)

The nanopore caller rejects different fractions of observations on opposite strands. Arbitrary allocation of the missing calls could remove the measured reversal. The [primary investigator's independent WGBS check](../direction/results/strand_WGBS.tsv.gz) finds the same total-modification direction in two seven-week cerebella, which weighs against a nanopore-only explanation. [Measurement tests](measurement.md) · [Direct counts, calibration and raw-read availability](inputs.md)

A mixture of cells with equal modification frequencies on the two strands of each dyad would preserve that equality under equal sampling and faithful detection. The observed asymmetry could involve a subset of cells, alleles or genomic contexts, or unequal sampling or calling. The pileups do not identify the joint state of the two cytosines on one molecule. Neither sequence preference nor these associations locate a reaction by a particular enzyme.

[Study chronology](history.md) · [Methods](methods.md) · [Reproduction and inventory](reproduce.md) · [Literature](literature.md) · [Handoff](handoff.md)


---

# Study - Nanopore - Decomposition

<!-- investigations/nanopore/decomposition.md -->
# Splitting the 5hmCG slope without dropping zero-modification sites

At 00:43 UTC on December 19 I have inspected small portions of three chunks of CBM2 replicate 1 to check format and stranded coverage. I have not inspected any outcome by group or score. This extends [the initial predictions](predictions.md). The bedMethyl contains raw valid depths below five. Use ≥5 on each strand per library as proposed. I will examine the full eligible set before narrowing to sites with explicitly defined H shares.

For dyad i, write Hᵢ for 5hmCG calls per valid call, Mᵢ for 5mCG and Tᵢ = Mᵢ + Hᵢ. Use the mean of the two strand rates. Within a 500 bp tile g with equal dyad weights, write s_g = ΣHᵢ/ΣTᵢ. If there are no modified calls both components below are zero.

    Hᵢ = s_g Tᵢ + (Hᵢ − s_g Tᵢ).

Regress both components on the same design that estimates the within-tile H slope. The first gives the contribution associated with the amount of modification at the tile's average H share. The second measures how modified composition varies within the tile. The fitted slopes sum to the H slope. The second term sums to zero within the tile. Its cross-product with any predictor x equals the cross-product between x and the H/T share centered inside each tile and weighted by T. Zero-T dyads contribute no mass to this cross-product, even when x is strongly predictive of T. Solving the normal equations with T weights instead gives the slope of share within tiles per unit of preference. Contrast this with estimates that condition on T > 0 for each dyad. It is an accounting identity for the called DNA, with no assumption about enzyme flux, order or causation.

Repeat on individual strands in each dyad. Let s_d = (H₊ + H₋)/(T₊ + T₋) and D denote a plus-minus difference. Then

    D(H − s_d T) = 2 T₊ T₋ / (T₊ + T₋) × D(H/T).

The left side is zero if either T is zero. Use this formula directly, avoiding the undefined rate on the right. For the same-dyad slope the composition-weighted regression weights each difference by twice the product of T values divided by their sum, then uses the original within-tile weights. A global strand offset should be small and will be checked. Estimate fixed-effect differences without a global intercept for the exact cross-product decomposition. Conditional on fitted predictors there can be attribution between channels through errors or confounding. Both components here are descriptions of the fitted data.


---

# Study - Nanopore - Followup

<!-- investigations/nanopore/followup.md -->
# Follow-up to the unexpected local association in the genotype comparison

01:28 UTC. In the [first laboratory prediction model](logs/inspect_response.log), stronger alignment of the DNMT3A-preferred strand with higher T predicted slightly *higher* adult mutant minus control T in normal gains. I had predicted a larger deficit in the group with both H3K4me3 and RING1B increases. The observed coefficient was +0.496 [0.389, 0.604] points per 10-point aligned difference there. The marker group has an average deficit, so the sign suggests less deficit at more aligned sites conditional on this model and window. Alignment added only a small amount to chromosome-held-out predictability in normal gains and little in normal losses. I have not inspected the model with exact motif intercepts.

Could the signed preference be acting as a proxy for the *magnitude* of asymmetry? In normal gains one strand is more frequently called modified than its partner in the predicted direction. At a given mean T, a larger difference also moves one strand closer to saturation. Strong alignment with the DNMT3A score could reflect alignment with a different correlated biochemical preference. These possibilities would alter the interpretation. 

* Adjust for absolute measured strand differences, products of these differences from separate reference mice and the alignment magnitudes, then compare with models allowing alignment with DNMT3B, DNMT1 and the human TET2 first-step profile. Test the incremental predictive value of the two signed scores. Retain an adjusted coefficient and chromosome-held-out measurement. Report robustness to control chemistry and marker subgroup.
* For a direct, different comparison, classify sites with strong DNMT3A score contrast (≥1 oriented SD) according to the sign of the T gap in the external mice. Compare aligned (>10 points) to opposite (<−10 points) dyads inside the same tile. Check the other mouse's agreement in turn. Also compare pairs with similar external mean T and report what remained unequal at P12 and in adults. The smaller matched subset could leave the marker-specific estimates imprecise.
* Do not infer a strand of action in Bap1. Each laboratory dyad is unstranded. A real association might arise entirely from baseline state, local regulatory properties, methylation history or differential detectability. No conclusion depends on the direction of the initial prediction.


---

# Study - Nanopore - Holdout

<!-- investigations/nanopore/holdout.md -->
# A test suggested by chromosomes 1–4

01:06 UTC on December 19. Only the [pilot for chromosomes 1–4](logs/pilot_external.log) and its [underlying values](results/pilot.tsv.gz) have been inspected for laboratory or sequencing associations in this study. The full prespecified analysis and the ACE-seq extraction are in progress. The original laboratory age groups, biochemical scores and prior papers all draw on larger datasets, so the remaining chromosomes hold out locations from this new nanopore analysis only.

On the four initial chromosomes I saw a strand effect despite the differing viability of calls by sequence. Within a CpG, the association of total modification with DNMT3A preference was much higher at normal gains than losses (4.74 versus 0.55 percentage points per strand-score standard deviation in the adjusted model). The analogous marginal association with TET 5mC-substrate preference was much more negative in losses than gains (−4.03 versus −0.37). After adjustment the latter difference weakened to −4.07 versus −2.98. Biochemical preferences co-vary. At normal losses, 5hmCG amounts were lower on TET-favored strands even as those strands had a higher T-weighted share of 5hmCG. The relationship depended on denominator and weighting.

## Predictions for chromosomes 5–19

1. A fixed bias that differed only between 8-mers and by typical DNA state should not create a large difference of strand associations between age groups after balancing both. Match normal gain and loss with the same complete oriented 8-mer, then also on the 8-week dyad's mean total and mean H in the *other* mouse, using 10-point bins. I expect a larger DNMT3A-oriented T difference in normal gains. I expect a more negative TET-oriented T difference in losses on the marginal scale, with a smaller or possibly absent adjusted difference. Assess H, M, failed calls, no calls, depth and residual test-mouse chemistry as diagnostics. Show equal-site estimates and matching on sequence alone. Test 5-point bins, the response animal's measured levels and all available sites as sensitivities. Matching on the response animal may remove genuine biology. Use the lesser count in each stratum for its shared weight and track lost support. Keep observed mice separate. Nearby genome features and chemistry can remain unbalanced.
2. Orient each dyad toward the strand with greater DNMT3A preference. Require at least 1 oriented reference standard deviation of DNMT3A difference and at least 0.5 for TET. When both substrate scores favor this strand, the expected effect of preferential methylation on T opposes the expected effect of preferential removal. I predict higher T on this strand in normal gains and lower T on this strand in normal losses. When the two scores favor opposite strands, I predict higher T on this strand in *both* trajectories. The thresholds reflect the [reference distributions](../sequence/results/scales.tsv) and the smaller interstrand differences of TET scores. Show the result separately at twice the thresholds if there is support. At sites with a ≥2-SD DNMT3A difference, test whether extreme allocations of all failed calls could remove the association in normal gains. A zero-crossing interval means that this diagnostic by itself cannot exclude filtering. Passing calls can still be wrong.
3. Both tests refer to normal whole cerebellum. Neither assignment nor observed asymmetry proves that a true DNA duplex contains an asymmetric modification or that a specific enzyme is acting in a given cell. No equivalence to developmental events in the same locus is assumed.


---

# Study - Nanopore - Literature

<!-- investigations/nanopore/literature.md -->
# Which evidence supports the score and assay interpretations?

These are the primary studies I used. The published motif effects, enzymology and strand asymmetries are established precedents. I didn't conduct a systematic review and make no priority claim about the combination of enzyme orientation and developmental trajectory.

## Biochemical and cellular precedents

* [Lin et al., 2002, PMID 11784849](https://pmc.ncbi.nlm.nih.gov/articles/PMC133553/) found unequal methylation of the two strands by murine Dnmt3a in vitro. The enzyme can methylate the strands of a CpG differently, with local sequence preferences. In vivo, maintenance and other DNA-binding proteins complicate the inference.
* [Yu et al., 2012, PMID 22608086](https://doi.org/10.1016/j.cell.2012.04.027) reported 5hmC sequence bias and strand asymmetry by TAB-seq in embryonic stem cells. Their discussion of G content is relevant because GC content is invariant under reverse complementation while the numbers of Gs and Cs can differ. The [nested comparisons](results/nested.tsv) hold the identities of the immediate 4-mer or 6-mer fixed and additionally allow arbitrary effects of the outer base pairs.
* [Gao et al., 2020, PMID 32620778](https://doi.org/10.1038/s41467-020-17109-4) measured mouse DNMT3A and DNMT3B catalytic-domain preferences in randomized flanks. The 4,096 contexts in Supplementary Data 1 supply the primary DNMT3A and DNMT3B predictors. The work also included human enzymes and reintroduction into mouse stem cells. Their eRRBS method collapses strand information, so I excluded that table from directional prediction. I use the biochemical data, with the [study-specific caveats](../sequence/predictions.md#important-refinements-from-the-measurement-papers) about detection floors and reported ratios.
* [Adam et al., 2020, PMID 32709850](https://doi.org/10.1038/s41467-020-17531-8) measured murine DNMT1 on hemimethylated DNA. The shared five-level ordinal preference derived from the supplement controls part of the association with sequence. It doesn't quantify maintenance in neurons.
* [Adam et al., 2022, PMID 35075236](https://doi.org/10.1038/s42003-022-03033-4) measured oxidation in 256 NNCGNN contexts using murine TET1 and TET2 constructs. Their 5mC-substrate readout requires oxidation through 5hmC. They compared strand-specific genomic signals in human tissues and methylation changes after Tet loss in mouse ESCs. These are precedents for a sequence association. The opposite strand's state and recruitment to chromatin can modify the relationship in vivo.
* [Erlitzki et al., 2026, PMID 42866948](https://doi.org/10.1093/nar/gkag956) estimated separate formation and further-oxidation EC50s with a truncated human TET2 construct. Their Fig. 6 already documents 5hmCG enrichment at ACG in neuronal and ESC data, including reanalysis of Schutsky's ACE reads. An in vivo enrichment can coexist with favorable kinetics for both formation and subsequent consumption. The human protein, purified substrate, alternative enzyme forms in mouse brain and averaging to 16 short flanks all limit transfer. The [simultaneous regressions](results/preference_comparison.tsv) are especially sensitive to collinearity.

## Independent tissues and technologies

* [Halliwell et al., 2025, PMID 39955446](https://doi.org/10.1038/s42003-025-07681-0), [GSE279860](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE279860). Their WGS benchmark used two eight-week female cerebella and human commercial methylation standards. I also checked [the authors' code and binned WGA tallies](https://github.com/DominicOH/Analysis-of-nanopore-epigenetic-sequencing/tree/e839c8e9f58eb5de98775be7a8f58937332db0aa). See [input details](inputs.md), [files and hashes](results/source_files.tsv) and [sample hierarchy](results/samples.tsv).
* [Schutsky et al., 2018, PMID 30295673](https://doi.org/10.1038/nbt.4204), [GSE116016](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE116016). The ACE nonconversion maps add a different measurement of hydroxymethylation and a Tet triple knockout assay background. Their published cortical and ESC comparisons merge inputs of different DNA amounts. See [the three processed files](results/ace_sources.tsv).
* [Li et al., 2022, PMID 35604009](https://doi.org/10.7554/eLife.66909), [GSE141587](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE141587). Their control MethylC-seq series defines normal frontal cortical directions independent of ACE and nanopore detection. I used the eight [published control libraries](results/li_inputs.tsv) identified in the [laboratory cross-study analysis](../valleys/methods.md#cortical-data).
* [He et al., 2020, PMID 32937429](https://doi.org/10.1126/sciadv.aba0521), [GSE140125](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE140125). The [primary investigator's WGBS analysis](../direction/results/strand_WGBS.tsv.gz) supplies a different molecular readout for the total-modification reversal. My contribution here is the nanopore study and the comparison with ACE and Li's normal control trajectory.

## Methods documentation

[Legacy modkit output](https://github.com/nanoporetech/modkit/blob/v0.2.4/README.md#description-of-bedmethyl-output) explains the two modification rows and the excluded observations. The [SRA Data Locator documentation](https://www.ncbi.nlm.nih.gov/Traces/sdl/2/) distinguishes locality metadata from accessible files. The [UCSC sequence format](https://genome.ucsc.edu/FAQ/FAQformat.html) and [chain specification](https://genome.ucsc.edu/goldenPath/help/chain.html) define mask geometry and oriented coordinates. These documents informed the checks, which also used the files themselves and independent mappings.


---

# Study - Nanopore - Measurement

<!-- investigations/nanopore/measurement.md -->
# Which calling errors could reproduce the result?

There are two separate observations. The [first](amount.md) is a difference between the signs of H per DNA and H per modified CG. The [second](strand.md) is a difference between normal gains and losses in the orientation of total modification. Neither calculation alone rules out assay artifacts.

The tests below follow the observations and examine restricted error models. They use the deposited data. I have no true site-by-site mouse calibration. The [separate bisulfite evidence](../direction/predictions.md) matters more for the direction of total modification than any single restricted model.

## Could uniform misclassification reverse the ordering of H and H share?

Suppose the observed T and H rates are a fixed affine function of the two true rates. This includes a constant three-state misclassification matrix on unmodified C, M and H. Assume a positive determinant for the transformation and positive discrimination of M from C. Those assumptions describe a detector that retains the ordering of the two measurement axes jointly. They do not specify its accuracy.

Let a and b be the percentages of unmodified bases falsely called T and H. Let h and l label the high and low TET-preference groups. The sign of the true H-share difference, when both denominators are positive, is the sign of

    (Hh − b)(Tl − a) − (Hl − b)(Th − a).

The remaining factor is the positive determinant. In particular, if a and b are zero, uniform M–H interconversion alone preserves this sign. At normal loss both dH and dT are negative, where d denotes high minus low. The smallest share contrast for a given a would have b = a. Solving for a zero gives 1.88% false T between dyads and 11.39% across strands, averaged over mice and screens. The pooled [WGA negative standard](results/wga_controls.tsv) rate was 0.56%. The bins over 70% GC gave 1.14%.

For H per DNA, define λ as the difference in probabilities of an H call on M versus C, divided by the difference in probabilities of any modified call on the same two states. The sign of the true H difference equals the sign of dH − λ dT. Bringing the direct H gap to zero would require λ of 0.460 [0.450, 0.469] for different dyads and 0.280 [0.237, 0.322] for opposite strands. For illustration, treating the published methylated standard as 97% called M and 1.1% called H, together with the negative WGA totals, gives λ ≈ 0.009.

These quantities are conditional thresholds, not estimated mouse parameters. I left all mouse rates unchanged. A detector can have low global error and much larger errors at particular sequences or on one strand. [Plan](calibration_plan.md) · [Calculation](calibration_bounds.py) · [Thresholds by animal and screen](results/calibration_splits.tsv) · [Uncertainty](results/calibration_bounds.tsv) · [Synthetic checks](logs/calibration_bounds.log)

## Could each strand have a different error matrix at each sequence?

This [follow-up](rank_plan.md) specifically concerns the difference in total modification between strands. It allows every exact forward 8-mer to have its own reporting behavior, different for the two strands. It also allows true H asymmetry. The restriction is that the true total modified fraction be the same on the two strands of a CpG, and the expected reported rates be affine functions of its underlying base-state probabilities at fixed sequence.

If the two true totals are equal, three numbers describe a dyad for this purpose. They are T and the two strand-specific H fractions. For any one word, the four observed quantities

    (mean T, mean H, H₊ − H₋, T₊ − T₋)

then have expectations in an affine space of dimension at most three. The same holds if the true T difference is constant within that word. Take four differences between sets of sites with that word. The 4 × 4 matrix of population differences must have determinant zero, irrespective of the unknown coefficients. A sum of signed determinants would also have expectation zero under independent, unbiased sampling of the input group means.

### How I estimated the restriction

For one mouse at a time I defined four reference groups with the other mouse's rates, outside every selected age tail. They have (i) T ≤20%, (ii) T ≥80% and H ≤5%, (iii) H ≥15% and at least ten points more H on the minus strand, or (iv) H ≥15% and at least ten points more H on the plus strand. The last two groups exclude the first two. These yield three reference contrasts relative to (i). For the fourth row I used the normal gain minus loss difference in the target mouse.

The five inputs (four reference groups and the age comparison) each use a different chromosome fold. I assigned the 19 autosomes cyclically to five folds and used ten rotations, forward and reversed. I required at least five reference dyads per input group in each exact motif, and at least one gain and one loss. The common eligibility rules require both strands and at least two retained sites per tile. I used the smaller number of gain and loss sites in the comparison fold as the weight of that word and assignment. A reference group is shared in the first three differences. The determinant is multilinear in each group mean because all terms using the same row twice cancel.

I oriented each 4 × 4 determinant toward the higher DNMT3A score and took the weighted mean over contributing words and fold rotations. **The zero prediction applies to this numerator.** The weighted mean of the 3 × 3 reference determinants using the first three columns provides a scale for interpretation. Dividing the former by the latter and multiplying by 100 gives a residual on a percentage-point scale. It need not equal a true amount of asymmetry. I report per-mouse estimates averaged over the four laboratory screens and then the two-mouse mean. Each chromosome omission recalculates the statistic. This follow-up uses all 19 chromosomes.

### Results and limits

In the same-preference class, counting T and H per *all tabulated outcomes* gave a mean numerator of 0.000597 [0.000555, 0.000639], in fraction units to the fourth power. Its denominator was 0.00743 [0.00716, 0.00770]. Positive reference determinants account for 89.9% of the matched weight. The ratio of signed to absolute reference determinant sums averaged 0.922. A near-zero denominator doesn't explain the result.

| Denominator | Minimum valid per strand per library | Scaled residual, same preferences | Opposite preferences | Reference plus without preference labels |
|---|---:|---:|---:|---:|
| All reported outcomes | 5 | +8.02 | +7.56 | +0.12 |
| All reported outcomes | 1 | +8.35 | +7.59 | +0.12 |
| Valid calls | 5 | +6.11 | +6.89 | +0.03 |
| Valid calls | 1 | +4.88 | +6.67 | +0.01 |

For the first comparison the two mice give +8.19 and +7.86, average +8.02 [7.60, 8.45]. The reference-plus residual is +0.12 [−0.03, +0.28]. An independent determinant calculation gave +8.00 using all 120 role permutations, +8.02 and +8.04 under two other chromosome partitions. A minimum of 20 reference sites through all 120 assignments retained about 217 contexts on average and gave +8.78. [Estimates](results/rank_check.tsv) · [Omissions](results/rank_omissions.tsv.gz) · [Direct checks](results/validate_rank.tsv)

A fixed 8-mer-specific affine reporting process with equal true T on both sides doesn't describe these data well under the stated sampling assumptions. More complex technical explanations remain. For example, filtering can depend on chemistry. The all-outcome denominator counts reported deletions, other bases, missing calls and confidence failures, but cannot recover missing molecules or exclude sequence-dependent selection into the usable sites. The valid-only denominator can introduce nonlinear response when confidence depends on true state. Read neighborhoods extend beyond 8 bp. The analysis combines two preparations per mouse, with potentially varying depth fractions and calibration. The mean of either strand can also depend on which cell types or alleles were sampled.

The [first implementation](rank_check.py) checks 2,500 simulated affine transformations with and without an injected deviation. The [second implementation](validate_rank.py) reconstructs one chromosome's aggregates independently, checks direct 4 × 4 determinants against cofactor expansions, changes chromosome partitions and increases reference-support requirements. [Verification log](logs/validate_rank.log)


---

# Study - Nanopore - Tissues

<!-- investigations/nanopore/tissues.md -->
# Cortex and cerebellum disagree at the same CpGs

**Across neighboring CpGs, the 5hmCG association with TET preference often reverses in whichever tissue loses modified CG.** I first used the cerebellar developmental labels in both tissues. A disagreement in the strand result prompted a separate test with cortical labels. Much of the difference in cortex depends on how much modification remains at P39.

![Different tissue labels and the association of H with TET preference](figures/tissues.png)

[PDF](figures/tissues.pdf) · [Plot data](results/tissue_figure.tsv) · [Full estimates](results/cortex.tsv.gz) · [Counts across assignments](results/cortex_support.tsv) · [Tissue contrasts](results/cortex_contrasts.tsv)

## Why compare the two tissues?

[Schutsky et al.](https://doi.org/10.1038/nbt.4204) used ACE-seq to estimate 5hmCG in purified NeuroD6-positive cortical excitatory neurons at about six weeks. Their [Fig. 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC6453757/) identifies two input amounts merged into each map. I use one aggregate observation for each of neurons, WT embryonic stem cells and Tet triple knockout stem cells. These are distinct from the two whole-cerebellum mice sequenced by nanopore. [Input audit](inputs.md#ace-seq-gse116016)

On 4,915,196 common dyads in 992,971 tiles, the preferred TET strand has higher H overall. Adjusting for the methyltransferase scores gives +1.28 [1.25, 1.31] points per oriented SD in cerebellar nanopore and +4.84 [4.80, 4.89] in cortical ACE. The same calculation gives +0.73 [0.71, 0.74] in WT ESCs and +0.019 [0.012, 0.026] in TKO ESCs. Even holding the immediate 4-mer fixed, slopes are +1.13, +4.46, +0.69 and −0.085, respectively. The residual TKO signal is small but detectable. The 21-base shifted score gives +0.007 and +0.052 in cerebellum and cortical neurons in the marginal model. [Same-position estimates](results/ace_comparison.tsv.gz) · [Methods](ace.py)

These are average associations. At an individual CpG, strand preference accounts for only part of the measured difference. After removing the chromosome-specific mean at each oriented 8-mer, the two nanopore mice have a correlation of 0.202 [0.197, 0.208] in plus-minus H differences. The correlation of their mean with cortical ACE is 0.027 [0.026, 0.029], with TKO ACE 0.0067 [0.0055, 0.0079]. Shared assay effects can contribute to the correlation between nanopore mice. Coverage and biological differences can reduce agreement between assays. [Covariance and correlation](results/ace_correlation.tsv)

Under the cerebellar loss labels, the **same-CpG H slope is −1.12 in cerebellum and +2.28 in cortex** on this common support. That disagreement remains in the record. The tissues, cell compositions, assays and ages differ together.

## What changes when cortical DNA defines the trajectory?

I [specified a follow-up](cortex_plan.md) using the control MethylC-seq samples from [Li et al.](https://doi.org/10.7554/eLife.66909), male frontal cortical excitatory pyramidal nuclei. The six P0 measurements represent one animal each. At P39 there are two controls, each pooled from two animals. These external age labels come from bisulfite resistance. I didn't construct a joint molecular fraction by dividing one cohort's ACE signal by another cohort's bisulfite signal. [Sample identities](results/li_inputs.tsv) · [Control coverage and selection](methods.md#comparison-with-cortical-neurons)

The following comparisons use sites shared by nanopore, neuronal ACE and the Li control libraries. ESC coverage is no longer required. Within a row the two measurements use identical CpGs. Between rows the genomic populations differ.

| Window selection | Eligible dyads | ACE H slope in a tile | Cerebellar H slope in a tile | ACE H slope across strands | Cerebellar H slope across strands |
|---|---:|---:|---:|---:|---:|
| Cerebellar loss | 79,965–83,537 | −0.84 | −2.68 | +2.35 | −1.12 |
| Cerebellar stable | 3,512,414–3,644,102 | +2.42 | +0.85 | +5.17 | +1.17 |
| Cortical loss | 595,820 | −2.00 | +0.51 | +1.02 | +1.60 |
| Cortical stable | 2,485,738 | +2.98 | +0.72 | +5.71 | +1.11 |
| Cortical loss, cerebellar stable | 305,483–317,724 | −1.57 | +1.13 | +1.49 | +1.82 |
| Cortical stable, cerebellar loss | 15,257–16,148 | +2.00 | −2.45 | +5.40 | −0.98 |
| Loss in both tissues | 33,257–34,913 | −3.18 | −2.95 | −0.22 | −1.29 |

For each assay, I calculated the loss-minus-stable slope difference under each tissue's labels and subtracted the cerebellar comparison from the cortical one. This gives −1.72 in ACE and +3.32 in nanopore for the within-tile slopes. Their difference is −5.04 [−5.23, −4.84]. The corresponding strand contrast is −4.65 [−5.07, −4.24]. The [signed contrasts](results/cortex_contrasts.tsv) use chromosome omissions across all groups jointly.

Across all 110,338 qualifying cortical loss tiles, the cortical ACE strand slope remains positive at +1.02 [0.93, 1.12]. It reaches −0.35 [−0.49, −0.21] in the preselected group ending below 40% modified CG at P39, with 234,767 dyads across 40,972 tiles. It is +0.82 [0.67, 0.97] at 40% to below 60%, and +3.03 [2.86, 3.19] at ≥60%. Requiring coverage in the two ESC maps too leaves −0.36 in that low group in neuronal ACE and +0.019 in TKO ESCs. In the overlap of both tissues' losses, the cortical ACE estimate of −0.22 has a genomic interval of [−0.60, +0.15].

## How much follows the endpoint?

I next [matched on the late control total](endpoint_plan.md). For each tissue I classified trajectories with part of the controls, matched windows on five-point bins of the same controls' late T, and assessed the remaining T difference using separate controls. I estimated each tissue's H slopes with its external assay on the shared CpGs. The cells in the table are differences in H slopes, in points per SD, for normal loss minus the indicated comparison.

| Tissue and comparison | Within tile, before → matched | Across strands, before → matched | Held-out late T difference after matching |
|---|---:|---:|---:|
| Cortical ACE vs stable | −4.90 → −0.43 | −4.59 → −0.36 | +0.57 |
| Cortical ACE vs gain | −2.37 → −0.46 | −2.29 → +0.34 | +0.71 |
| Cerebellar nanopore vs stable | −3.53 → −1.97 | −2.29 → −1.81 | +0.24 |
| Cerebellar nanopore vs gain | −2.45 → −2.09 | −2.19 → −1.15 | +1.17 |

[Matched effects and intervals](results/endpoint_key.tsv) · [All levels and variants](results/endpoint_matches.tsv.gz) · [Support and effective sizes](results/endpoint_support.tsv) · [Ten-point endpoint strata](results/endpoint_bins.tsv.gz)

The cortical result shrinks substantially. For loss versus gain, the sign of the cortical strand contrast changes after matching. In cerebellum, the loss-minus-gain difference in strand slopes remains −1.15 [−1.36, −0.94] even with similar measured late totals. Separate age groups, unequal initial states, residual differences in test T, 5hmCG content and different biological backgrounds all remain possible explanations. The P0-to-P39 comparison spans more of early postnatal development than P12 to adulthood.
