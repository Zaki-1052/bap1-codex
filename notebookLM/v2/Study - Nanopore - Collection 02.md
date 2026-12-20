# Study - Nanopore - BAP1

<!-- investigations/nanopore/bap1.md -->
# The strand signature adds little to prediction of the local Bap1 response

**At sites of normal gain, the DNMT3A-favored strand often carries more modified CG in the external cerebellum. Within a window this predicts a slightly *smaller* deficit of modified CG in Bap1 mutants.** I had expected a larger deficit. The direction recurs in all four adult pool comparisons, but the improvement in held-out prediction is small. At sites of H3K27ac loss the result is weak.

Neither external reference mouse has a Bap1 perturbation. Here the measured orientation is an external predictor of the separate laboratory evoC response. The evoC outcome combines both strands. This analysis can't tell which strand changed in the mutants.

## The large effects are regional

I restricted the [laboratory 500 bp comparison](../acquisition/activation.md) to exactly the dyads meeting the nanopore support rules. Regional effects remain close to those in the original population. The early and adult controls below are measured outside the pools that selected the age direction. The two middle columns show separate animals at eight weeks, so the entries do not form a longitudinal series.

| Laboratory selection | Eligible tiles | P12 control T | 8-week nanopore T | 8-week nanopore H | Adult control T | Adult mutant minus control T | Adult M | Adult H | Adult share |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Stable | 648,654–674,164 | 78.27 | 79.15 | 9.07 | 80.36 | −0.09 | +0.49 | −0.58 | −0.70 |
| Normal gain | 74,416–78,359 | 39.89 | 63.84 | 16.85 | 70.56 | −1.74 | −0.56 | −1.18 | −0.96 |
| Gain, K4 and RING up | 3,062–3,195 | 26.75 | 52.57 | 15.76 | 60.99 | **−10.20** | −7.47 | −2.72 | +1.41 |
| Gain, neither up | 53,560–56,500 | 41.61 | 65.25 | 16.88 | 71.84 | −0.73 | +0.25 | −0.98 | −1.08 |
| Gain, Ac down | 6,749–6,866 | 37.81 | 63.84 | 22.41 | 69.85 | +6.67 | +8.57 | −1.91 | −6.08 |
| Gain, Ac up | 9,680–10,230 | 36.99 | 60.54 | 16.62 | 67.45 | −5.87 | −4.65 | −1.22 | +0.95 |
| Normal loss | 14,272–15,023 | 66.82 | 39.30 | 19.22 | 35.97 | +8.13 | +5.25 | +2.86 | −3.34 |
| Loss, Ac down | 2,778–2,895 | 64.52 | 36.56 | 17.13 | 33.96 | **+17.99** | +10.87 | +7.08 | −4.31 |
| Loss, Ac up | 2,115–2,265 | 71.04 | 46.15 | 22.56 | 42.11 | +1.02 | +1.63 | −0.61 | −2.67 |

Here T is total modification, M is 5mCG, H is 5hmCG and share is the ratio of the group means H/T. The four rightmost columns are all adult mutant minus control in percentage points. The other DNA columns are percentages. EvoC T includes a small untyped fraction. K4, RING and Ac refer to the H3K4me3, RING1B and H3K27ac fragment screens. The marker sets can overlap. They were selected on chromatin differences in the Bap1 program, so they are external to the nanopore data but share the genotype comparison with the evoC analysis. [Cohort details](../cohorts/README.md). [Group estimates with intervals and both external mice](results/levels.tsv) · [Counts, denominators and coverage](results/eligibility.tsv)

The [amount versus share distinction](amount.md) also matters for the laboratory comparisons. With both K4 and RING up in normal gain, H falls by 2.72 [2.42, 3.02] points while the H share rises by 1.41 [1.04, 1.78]. At Ac loss in normal loss, H rises by 7.08 [6.72, 7.43] points while its share falls by 4.31 [3.63, 4.99]. An H increase at the latter sites is compatible with a larger pool of modified DNA in which 5mCG contributes a disproportionate excess.

## What about differences between CpGs inside each window?

At one CpG I multiplied the difference in T between strands of the external cerebellum by the difference in DNMT3A preference between those strands. Positive values mean more modification on the preferred strand. I constructed a second score with TET preference and the opposite sign, so larger values mean less modification on the TET-favored side. One unit is a ten-point directional gap at an interstrand preference difference equal to the root mean square difference in the biochemical table. [Prediction before testing](phenotype_plan.md) · [Model details](methods.md#predicting-the-laboratory-response)

I tested both scores together with a separate intercept per tile. The primary model accounts for the reference scores, the screening controls' T and H at both ages, the external animals' mean T and H, nonlinear baseline terms and quality measures including directional differences in failed calls. The outcome uses independent control pools and their corresponding mutant comparisons within each assignment. I averaged across the two external mice to construct the predictors.

| Normal group | Adult genotype slope on DNMT3A score | Adult genotype slope on TET score | Added percentage of variance predicted by the two scores |
|---|---:|---:|---:|
| Gain | +0.316 [0.297, 0.334] | +0.051 [0.024, 0.077] | +0.160 |
| Gain, K4 and RING up | +0.496 [0.389, 0.604] | +0.048 [−0.065, 0.160] | +0.270 |
| Gain, neither up | +0.273 [0.247, 0.298] | +0.034 [0.007, 0.061] | +0.123 |
| Gain, Ac down | −0.010 [−0.093, 0.073] | +0.028 [−0.051, 0.107] | −0.015 |
| Gain, Ac up | +0.500 [0.396, 0.603] | +0.064 [−0.002, 0.132] | +0.361 |
| Loss | +0.030 [−0.038, 0.097] | +0.078 [0.017, 0.139] | −0.0004 |
| Loss, Ac down | +0.102 [−0.150, 0.353] | +0.053 [−0.104, 0.210] | −0.011 |

Slopes are percentage points of the *within-window* total genotype contrast per unit defined above. All intervals concern chromosomes with the observed pools held fixed. Negative changes in variance explained mean worse performance on held-out chromosomes. [All slope estimates](results/phenotype_effects.tsv.gz) · [Direct group contrasts](results/phenotype_differences.tsv.gz) · [Predictions](results/phenotype_predict.tsv.gz)

* With both K4 and RING up, the DNMT3A coefficient exceeds that with neither up by +0.224 [0.119, 0.329]. The coefficient at Ac loss versus Ac gain within normal gain differs by −0.510 [−0.657, −0.363]. The first group gave +0.409, +0.443, +0.590 and +0.544 in the female batch 1, female batch 2, male batch 1 and male batch 2 comparisons. [Individual pool results](results/response_adult_pools.tsv) · [All held screen assignments](results/phenotype_individual.tsv.gz)
* For normal control age changes, the DNMT3A score at normal gain predicts +1.04 points before controls beyond the tile and the other score. With chemistry and quality included it predicts only +0.11. In normal loss the TET score similarly goes from −0.70 to −0.17. Baseline chemistry already contains much of the information. [Age, genotype and interaction coefficients](results/response_key.tsv)
* The external measurements are reproducible enough to make the weak incremental prediction informative. After the main controls, the correlations of the DNMT3A scores between mice are 0.61 in gain and 0.59 in gain with K4 and RING up. The TET score correlations are 0.47 in loss and 0.45 in loss with Ac down. Both mice share the caller and the sequence inputs. [Residual correlations](results/phenotype_reliability.tsv.gz)

### Could absolute asymmetry, sequence or quality explain this?

The positive DNMT3A association at sites of normal gain persists with an intercept for every exact forward 8-mer as well as every tile. The slope is +0.290 overall and +0.521 where both K4 and RING rise. The full-sample calculation uses the same controls and reports variation across screens. [Exact sequence results](results/exact_words_effects.tsv.gz) · [Independent regression check](logs/validate_phenotype.log)

For the K4 and RING subset, using one external animal at a time gives +0.372 and +0.420. Controlling mean T and H from the other animal gives +0.288 and +0.336. A stricter subset restricted by depth, local CpGs, assay floor and confidence failures gives +0.625. The signed score using a displaced sequence gives +0.072 [−0.015, +0.159]. [Checks](results/phenotype_effects.tsv.gz)

After observing the unexpected sign, I [added controls](followup.md) for absolute asymmetry and for how strongly the two external mice agreed. The K4 and RING coefficient falls to +0.310 [0.166, 0.454]. With further adjustments for strand signals based on other published preferences it is +0.231 [0.049, 0.412]. These scores share the same measured strand gap, so individual coefficients are hard to attribute to a specific preference. [Alternative fits](results/additional_effects.tsv.gz)

### A direct pair comparison

I compared two groups of CpGs in the same tile with a strand difference of at least 1 SD in DNMT3A preference. In one group the favored side carried over 10 points more modification in the two-mouse mean, in the other it carried over 10 points less. The measured genotype deficit at normal gains with K4 and RING increases was 12.58 points in the first and 14.23 points in the second. The difference is +1.65 [0.74, 2.55] in 776–823 of the 3,062–3,195 tiles that remained after the primary filters.

Blocking on the same ten-point bin of mean nanopore T leaves only 287–314 such tiles. Here mean external T is 53.91% versus 53.98%. Laboratory adult control T still differs by 3.07 points, and the external *strand gap in failed-call frequency* differs by 11.62 points. The adult genotype difference of differences is +2.35 [1.02, 3.68]. These unadjusted pairs expose why residual differences and quality deserve attention even when one mean is well balanced. [Counts](results/response_pair_counts.tsv) · [Direct estimates](results/response_pairs.tsv.gz)

## How useful is the added information?

Where both K4 and RING rise, adding the two signed scores increases the proportion of within-tile adult genotype variance explained in chromosome-held-out prediction from 7.67% to 7.94%. The increment is +0.270 [0.141, 0.400] percentage points of variance. When the baseline already includes absolute strand differences, the increment falls to +0.058 [−0.014, +0.129]. With the other preferences included it is +0.020 [−0.042, +0.081]. [Increments](results/predictive_value.tsv) · [Expanded models](results/additional_predict.tsv.gz) · [Direct calculation from held-out residuals](logs/validate_response.log)

I would keep the [strong normal orientation result](strand.md) separate from the modest genotype prediction. The regional genotype effects survive selection of the nanopore-observable sites. The local preference scores explain little of those responses, especially after accounting for other aspects of the strand data. A smaller deficit at more polarized sites does not identify a route by which BAP1 could change methylation. The [separate WGBS investigation](../direction/predictions.md) addresses direct genotype measurements on opposite strands.


---

# Study - Nanopore - Inputs

<!-- investigations/nanopore/inputs.md -->
# What the two external assays measured

## Nanopore data, GSE279860

[Halliwell et al., Communications Biology 2025, 8:243](https://pmc.ncbi.nlm.nih.gov/articles/PMC11830040/) ([DOI](https://doi.org/10.1038/s42003-025-07681-0), PMID 39955446) studied whole cerebellar DNA from two eight-week-old female mice. The paper describes C57BL/6NCrl animals. The [GEO study](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE279860) lists C57/Bl6Cr for the samples and C57BL/6J in the extraction protocol. I retain the female, age, tissue and BioSample labels without assuming complete substrain identity with the reference genome. Whole cerebellum contains multiple neuronal and non-neuronal cell types. No member of this study is a laboratory Bap1 sample.

The [sample records](results/samples.tsv), [authors' dataset guide](https://github.com/DominicOH/Analysis-of-nanopore-epigenetic-sequencing/blob/e839c8e9f58eb5de98775be7a8f58937332db0aa/data/README.md) and supplementary Table S1 agree on the nested design. The two WGS preparations from a single mouse are technical replicates. I weight the two mice equally and retain the separate technical readouts.

| Mouse | BioSample | Technical preparation | GEO | Median valid strand depth | Valid calls | 5mCG % | 5hmCG % |
|---|---|---:|---|---:|---:|---:|---:|
| CBM2 | SAMN43041790 | 1 | GSM8582102 | 15 | 389,659,851 | 62.839 | 9.550 |
| CBM2 | SAMN43041790 | 2 | GSM8582103 | 17 | 442,519,412 | 62.618 | 9.546 |
| CBM3 | SAMN43041791 | 1 | GSM8582104 | 16 | 446,149,544 | 60.339 | 9.984 |
| CBM3 | SAMN43041791 | 2 | GSM8582105 | 16 | 436,343,532 | 60.521 | 10.367 |

These are ratios of count totals over all rows in each file. [Direct and published values including depth ≥5](results/public_totals.tsv) · [Supplementary tables S1–S2](https://pmc-oa-opendata.s3.amazonaws.com/PMC11830040.1/42003_2025_7681_MOESM1_ESM.docx). The unthresholded valid totals exactly reproduce the four published totals. Both CBM2 5hmCG values appear as 9.6% in S2. The underlying estimates are 9.54996 and 9.54615, respectively. The discrepancy with single-step rounding is below 0.06 point. The [review response to comment 10](https://pmc-oa-opendata.s3.amazonaws.com/PMC11830040.1/42003_2025_7681_MOESM5_ESM.pdf) explains that the authors used all raw counts for these summaries. Their depth rule for comparisons is separate. I use ≥5 valid calls on each strand of every preparation for the primary cross-site analysis.

### Strand and count audit

Halliwell et al. report PromethION R10 data called with Dorado 0.5.1, sup version 4.3.0 with 5mCG_5hmCG version 1 and mm39. Their methods cite modkit 0.2.8, while the GEO descriptions cite 0.2.4. The exact pipeline version and the confidence cutoffs per library are not recoverable from the bedMethyl summaries. The column definitions are consistent between [the 0.2.4 documentation](https://github.com/nanoporetech/modkit/blob/v0.2.4/README.md#description-of-bedmethyl-output) and the [0.2.8 release candidate documentation](https://github.com/nanoporetech/modkit/blob/v0.2.8-rc1/README.md#description-of-bedmethyl-output). [Source snapshots](results/source_files.tsv).

I parsed each of 206,337,724 bedMethyl rows. Each positive-depth strand-position has a matched h and m row. In a plus row, zero-based start is a C in a reference CG. In a minus row it is the following G. Count columns match on both rows after swapping the modified and other-modified counts. The shared valid depth equals H + M + canonical C. I counted this denominator once. Every displayed percentage agrees with its corresponding count ratio to within 0.0051 percentage point. The 1,714,672,339 valid calls comprise 169,232,787 H, 1,055,240,330 M and 490,199,222 C. There were also 179,041,553 confidence failures, 9.45% of valid plus failed calls. Deletions, different bases and canonical bases without a modification call occupy three additional columns. I retain all seven count types. [Parser](decode.cpp) · [Full-file audit and chromosome timing](logs/bed.log) · [Download sizes and fingerprints](results/downloads.tsv).

The paper also studied joint strand states using duplex reads. **The four processed files here contain only strand marginals.** The two sides need not come from the same molecules. A difference in frequencies can indicate a preferred orientation across calls but cannot determine the proportion of H/M, H/C or other same-duplex states. Reference sequence, local cell mixture, allele, molecule sampling, alignment and modification calling can all matter.

### Mapping and mask

I downloaded the UCSC [mm39 2bit reference](https://hgdownload.soe.ucsc.edu/goldenPath/mm39/bigZips/), [forward](https://hgdownload.soe.ucsc.edu/goldenPath/mm10/liftOver/) and [reverse](https://hgdownload.soe.ucsc.edu/goldenPath/mm39/liftOver/) chain files. The 2bit and reverse chain passed the published MD5 checks. The forward file was listed in the directory and absent from its checksum text at retrieval. I retained its SHA-256 and validated mappings in both directions. [Download inventory](results/downloads.tsv).

* Across the mm39 reference, 13,162,337 of 21,922,699 CpGs have both letters outside the soft mask. No deposited strand row overlapped a CpG with either letter in lowercase. Even CpGs crossing a mask boundary were absent. Thus loss of data is highly structured. The remaining flanking bases may be masked. [Counts per reference sequence](results/mm39.tsv).
* Of 18,698,728 shared laboratory mm10 dyads, 18,698,518 had the full 8-mer on a single chain block to the same chromosome and 18,696,311 also passed the reverse map. Requiring an unambiguous, identical 8-mer accounting for orientation retained 18,695,200. Of those, 12,007,819 were visible at both bases in mm39 and 11,824,851 throughout the 8-mer. I exchanged the two strand assignments at all 77,362 inversions. The reusable counts follow mm10 orientation. [Mapping table](results/mapping.tsv) · [Code](coordinates.py) · [UCSC chain specification](https://genome.ucsc.edu/goldenPath/help/chain.html) · [2bit specification](https://genome.ucsc.edu/FAQ/FAQformat.html).
* [A second implementation](check_map.R) with rtracklayer independently matched the 8-mer, chromosome, interval, strand and reciprocal transfer for 117,869 locations including all retained inversions and additional chain-edge probes. [Probe set](results/mapping_check.tsv.gz) · [Audit log](logs/check_map.log). A [separate raw extraction](check_counts.py) used gzip, grep and pandas at exact mm39 locations ending in 123. All 1,043,896 integer count entries agreed in the four mapped files, including masked zero rows and observed inverted loci. [Log](logs/check_counts.log).

### What could be recovered from raw reads?

The [NCBI SRA locator](https://www.ncbi.nlm.nih.gov/Traces/sdl/2/) lists the deposited BAMs and original machine archives under [PRJNA1144670](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1144670). The four mouse BAMs total 365,755,805,427 bytes. All four required cloud restoration at retrieval. An archive-normalized sequence product does not establish that the original per-read modification and duplex tags are present. I made no restoration request. The four mouse signal archives total 3,594,492,055,147 bytes. I checked only their first 65,536 bytes by anonymous HTTP range. All four contained FAST5 references within the first 8 KiB of the uncompressed tar. A reanalysis from signal might recover masked positions, probabilities and molecule identities. Reproducing the exact filtering and duplex pairing would require additional checks. [Metadata](results/archive.tsv) · [Header verification](logs/archive.log).

The paper states that raw machine data were unavailable for the commercial WGA standards. SRA also lists a 661,622,628,390-byte source under [SRR31880708](https://www.ncbi.nlm.nih.gov/sra/SRX27239290), labeled as methylated standard 1. The header check indicates FAST5 content. This alone cannot establish sample contents or completeness. All four standards' submitted BAMs required restoration. No human read data were retained or analyzed.

### Calibration

I recalculated call frequencies from the authors' published [unmodified WGA control summaries](https://github.com/DominicOH/Analysis-of-nanopore-epigenetic-sequencing/tree/e839c8e9f58eb5de98775be7a8f58937332db0aa/data/gc/controls), using the [original field definitions](https://github.com/DominicOH/Analysis-of-nanopore-epigenetic-sequencing/blob/e839c8e9f58eb5de98775be7a8f58937332db0aa/AnalysisTools/bin_gc.py). [Counts by GC bin](results/wga_controls.tsv) · [Calculation](calibration.py).

| Deposited GC bins | All calls | False H | False M | H among calls | H among calls classified modified |
|---|---:|---:|---:|---:|---:|
| ≤70% | 981,749,198 | 2,257,698 | 3,069,753 | 0.230% | 42.38% |
| >70% | 25,290,093 | 160,295 | 129,008 | 0.634% | 55.41% |
| Combined | 1,007,039,291 | 2,417,993 | 3,198,761 | 0.240% | 43.05% |

The two controls separately have 0.226% and 0.258% false H. Even a small per-base error can produce a large H share where very little DNA is modified. The paper reports about 1.1% false H in the methylated standard. Using both rates as a correction would require unjustified assumptions about assay sensitivity, context dependence and transfer from human WGA material. Neither standard contains known H-positive bases. The paper's Fig. 1 caption inconsistently mentions mm39 for the human standard, while Methods discuss both human and mouse genomes. I treat these as the deposited bins and cannot audit the original per-base human GC assignments. The 70% split summarizes their upper bins. It does not calibrate the 500 bp mouse windows.

## ACE-seq, GSE116016

[Schutsky et al.](https://doi.org/10.1038/nbt.4204) ([PMID 30295673](https://pmc.ncbi.nlm.nih.gov/articles/PMC6453757/)) provide [three aggregate mm9 tables](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE116016) corresponding to six [GEO samples](results/ace_samples.tsv). The neuronal sample is purified cortical excitatory neurons, approximately six weeks, male. The two ESC conditions are wild type and Tet1/2/3 triple knockout. Their Fig. 4 identifies merged inputs of 2 and 20 ng. I use one unsplit measurement per condition. ACE-seq measures cytosine nonconversion. The authors' spike-ins gave about 98.5% retention for 5hmC and 0.1% and 0.5% for C and 5mC. TKO ESCs provide an assay background. None gives a paired T measurement in the same sample.

[The extractor](ace_counts.py) verifies both rows at each of 20,364,700 autosomal reference CpGs and checks that coverage times frequency rounds uniquely to a nonconverted count. The maximum discrepancy from the nearest integer was 0.000064 calls. It reuses the [reciprocal mm9 transfer](../ring_dna/lift.R) and [exact 8-mer filter](../sequence/cross_assembly.py) with input hashes checked. On the original common lab grid, 18,673,462 dyads pass including 41,691 strand inversions. With ≥5 calls on both strands, 15,370,561 neuronal, 14,427,380 WT ESC and 13,612,860 TKO ESC dyads remain before joint restriction. [Files](results/ace_sources.tsv) · [Neurons](results/ace_WT.Neuron.tsv) · [WT ESC](results/ace_WT.ESC.tsv) · [TKO ESC](results/ace_TetTKO.ESC.tsv).

The tissues, ages, strains, sex and preparation differ from the main investigation and from each other. An ACE and nanopore association in the same orientation could arise through a shared sequence preference. Neither measures Bap1 effects. Shared CpGs and prior findings in some of these data limit novelty and independence. ACE assays add a distinct readout, different biological material and a background without authentic TET-generated 5hmC.
