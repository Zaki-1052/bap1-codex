<!-- investigations/contacts/contacts.md -->
# What do physical contact partners tell us?

The two most informative comparisons address different questions. At a fixed genomic distance, **early Hi-C predicts which neighboring region has a more similar adult DNA response**. Much of the information is shared with regional chromatin and transcription. At individual gene promoters, **measured contact weights add little to the prediction of RNA** once candidate activity and linear distance enter the model. Neither result establishes whether a contact regulates its partner.

![Equidistant partner comparisons and the promoter test](figures/physical_partners.png)

[PDF](figures/physical_partners.pdf) · [SVG](figures/physical_partners.svg) · [Plot code](code/plot_contacts.py) · [Sampling and model details](methods.md)

## Does the contacted side share a molecular response?

Consider a focal 25 kb bin flanked by two equally distant bins, one on each side. I used the three **P13 control** Hi-C maps to identify which partner had more contacts with the focal bin. I then measured how similar the adult mutant-minus-control changes were between the focal bin and each partner. The focal bin's DNA estimate came from one adult evoC batch, both partners from the other. I then reversed the batches. The comparisons cover distances from 100 kb to 2 Mb in steps of 25 kb. A single focal bin can have many such comparisons. Each bin contributes its average over eligible distances.

Of 5,330,372 usable, non-tied comparisons, 2,601,998 at 84,721 distinct focal bins showed at least twofold contact preference. In those comparisons the more contacted side was closer in 5hmC share response **57.2%** of the time [95% chromosome range 56.8–57.7%]. Its mean absolute difference from the focal response was 1.76 percentage points, versus 2.16 for the other side. The same result for 5mCG + 5hmCG, called the classified sum, was **52.9%** [52.7–53.2%], with absolute differences of 1.53 and 1.70 points. Exact ties split equally. The unweighted fractions over all individual comparisons were 57.4% and 52.8%. Chromosome bootstrap intervals describe genomic variability under fixed measurements. Millions of comparisons do not constitute biological replication.

| Restriction or control | Comparisons | Focal bins | Closer in Δ5hmC share | 95% chromosome range |
|---|---:|---:|---:|---:|
| All unequal contacts | 5,330,372 | 85,147 | 54.6% | 54.4–55.0% |
| Preference below twofold | 2,728,374 | 84,658 | 51.9% | 51.8–52.1% |
| At least fourfold preference | 1,082,920 | 76,705 | 59.2% | 58.7–59.8% |
| Twofold and direction agrees in all three libraries | 2,464,287 | 84,702 | 57.4% | 57.0–57.9% |
| Twofold, same compartment sign at both ages | 950,151 | 65,922 | 54.8% | 54.4–55.3% |
| Twofold and partners within 0.15 PC1 of each other at each age | 174,997 | 41,140 | 52.0% | 51.4–52.8% |
| Twofold and none of the three touches a coding gene | 319,559 | 34,011 | 54.3% | 53.8–54.9% |
| Twofold, both partners inside focal early consensus domain | 192,275 | 30,319 | 60.2% | 59.8–60.6% |
| Twofold, both on the far side of a called boundary | 1,715,893 | 76,217 | 56.3% | 55.9–56.8% |
| Use direction shifted by half a chromosome | 1,960,665 | 74,186 | 49.9% | 49.6–50.2% |
| Use actual direction on the same eligible subset | 1,960,665 | 74,186 | 57.1% | 56.7–57.7% |

At 100–200 kb the preference is 58.7% and at 1.025–2 Mb it is 56.2%. Translating contact directions by 250 kb still yields 52.2%. Moving by half a chromosome eliminates this advantage. The result persists with unbalanced counts normalized only by chromosome and distance (55.7%), and is larger for adult controls than P13 controls (60.2%). The direction relative to contacts one or two bins away on the same matrix diagonal also helps (54.0% where one side has ≥1.5-fold greater local contrast). The effect therefore contains spatial information beyond simple distance. It could arise from positions in the same chromatin environment, including compartment preference or domain boundaries that the consensus set misses.

[P13 controls](results/choice_P13_ice_ctrl.tsv) · [Unbalanced controls](results/choice_P13_raw_ctrl.tsv) · [P13 mutants](results/choice_P13_ice_mut.tsv) · [Adult controls](results/choice_adult_ice_ctrl.tsv) · [Adult mutants](results/choice_adult_ice_mut.tsv) · [By chromosome](results/choice_chrom_P13_ice_ctrl.tsv.gz) · [Boundary sources](results/boundary_files.tsv)

## How much is shared with other assays?

The side with more contacts also has less variable DNA measurements. For 5hmC share the between-partner SD ratio is 0.917, preferred versus other. A partner with lower variance can have smaller absolute errors without tracking the focal bin's response. I checked this with a second implementation that reproduces the counts and absolute differences at all four distances. It estimates centered covariances separately by chromosome and batch direction and divides their difference by the product of the center and pooled partner SDs.

The scaled covariance advantage for 5hmC share is +0.215 [0.201, 0.229]. It falls to +0.088 after adjustment for early state, +0.067 after RNA alone, +0.046 after chromatin, +0.033 after chromatin and RNA, and +0.027 [0.020, 0.034] after also including the early CG and chromatin responses. Predictions used to calculate residuals omit the entire chromosome. For the classified sum, the unadjusted and most adjusted estimates are +0.089 and +0.025.

A second comparison reverses the sign of the genotype contrast in males. This measures a sex-by-genotype contrast. A real sex difference or common library effects can produce a nonzero result. The scaled covariance advantage is +0.010 for 5hmC share, but +0.041 for the classified sum, larger than the most adjusted estimate for the main contrast. Absolute covariance is smaller in that test. This weakens claims of a specific residual spatial signal for the classified sum.

A split of the 14 RNA libraries across two non-overlapping age- and sex-balanced genotype contrasts gives a 52.8% preference and +0.055 scaled covariance advantage for change in log CPM at the 25 kb bins. At the more restrictive set of 5,716 comparisons where all three bins contain an eligible gene start, the RNA preference is 52.5% [51.2–53.9%]. These are small effects relative to the share response. The second RNA test uses workbook gene counts, the first direct RNA fragments. Both draw on the same animals.

[Covariance results](results/partner_covariance.tsv) · [By chromosome](results/partner_covariance_chrom.tsv.gz) · [Independent implementation](code/partner_covariance.py) · [Local RNA measurements](results/rna_bin_logcpm.tsv.gz)

### Is the pattern exclusive to modified CpGs?

No. A split into alternating sets of adult chromatin libraries yields scaled covariance advantages of +0.236 for H3K27me3, +0.122 for H2AK119ub and +0.121 for H3K36me2. The transferred EM group tracks paired with the earlier EM or WGBS pilots give +0.053 and +0.023 for protected CAC, +0.027 and +0.011 for CTC and values close to zero for CC. For CAC the gains after adjusting for sequence, RNA and current and early chromatin and early CG estimates are +0.018 and +0.007. Different measurement precision and unknown cohort overlap make a direct biological ranking of these effect sizes unsafe. [All results](results/partner_chromatin.tsv) · [Per chromosome](results/partner_chromatin_by_chr.tsv.gz) · [Assay cautions](../noncg/technical.md)

I tested the H3K27me3 result further in 57,375 bins with complete immediate flanks and adequate partners in every distance range. Using the mark's change at partners measured in one set of adult libraries to predict the focal change in the other, contact preference adds **+0.0470 to +0.0495** to Q² over equal weights. Shifting the contact direction by 250 kb yields gains below +0.0003. A model that already knows the average mark change in the ±25, ±50 and ±75 kb flanks gains only +0.0073 to +0.0088 from the actual contacts. Including local sequence, DNA, RNA, PC1 and other chromatin measures reduces that gain to +0.0010 to +0.0012. This supports local and regional coherence, with a small additional association specific to actual contact direction at these distances. It complements the [separate Polycomb investigation](../polycomb/). The chromatin libraries and some inputs overlap. [Model performance](results/mirror_histone_fit.tsv) · [Improvements](results/mirror_histone_gains.tsv)

### How much predictive information is in partner preferences?

In a similar test at 68,910 bins with adequate partners in every range, predicting the focal adult DNA response in one batch using the other batch's response at partners gives ΔQ² of +0.0136 for 5hmC share and +0.0154 to +0.0156 for classified sum from contact weighting. Adjusting for the adult chromatin state reduces these gains to about +0.004 and +0.005. Even when partner observations come from other animals, shared genomic context can remain. If only early histone levels and genotype effects at the partners are available, contact weighting improves adult 5hmC-share prediction by +0.0029 [0.0017, 0.0041] and gives little extra for the classified sum (+0.0004 [−0.0013, 0.0020]). Predicting molecular variation using contemporaneous partner responses is easier than predicting it from earlier partner measurements.

[Early control predictions](results/mirror_models_P13_ice_ctrl.tsv) · [Increment estimates](results/mirror_gain_P13_ice_ctrl.tsv) · [Direction and distance](results/mirror_corr_P13_ice_ctrl.tsv) · [Comparison code](code/mirror_models.py)

## Does the timing or type of 3D measurement matter?

P13 PC1 change correlates more strongly with the adult 5hmC share response than adult PC1 change does (ρ = 0.527 vs 0.437). When I centered each measurement within joint bins of mean PC1 at both ages, the correlations became 0.302 and 0.389. With early marks and early CGs included, P13 ΔPC1 adds +0.0425 to prediction of adult Δ5hmC share. If current chromatin, independent-batch control DNA and adult PC1 change are also known, P13 ΔPC1 adds only +0.0026 in either evaluation batch. Adult PC1 then contributes +0.0229 to +0.0248 when added last. The marginal age comparison can be misleading. The lab's early genome state is informative, but this test cannot establish that developmental compartment movement sets the adult DNA response.

[Age comparisons](results/axis_stage.tsv) · [PC1 stratification](results/age_pc1_stratified.tsv) · [Early models](results/age_models.tsv) · [Added information](results/age_model_gains.tsv) · [Control split](results/age_independent_baseline.tsv) · [Scale](results/axis_scale.tsv) · [Lag profiles](results/axis_lags.tsv)

I repeated the analysis with 100 kb trans contacts. For each focal bin on one chromosome, I compared its contacts with intervals on other chromosomes carrying a P12 control H3K27ac peak versus those without one. This defines the partners from an early control experiment without PC1, DNA or mutant selection. The same 19,470 bins had at least three of four 25 kb children available and complete contact measurements across ages.

The mutant minus control log₂ contact ratio has Spearman correlation 0.664 at P13 and 0.592 in adults with the adult 5hmC share response. The true adult labels are among eight of 20 assignments at least that extreme in absolute value. Some libraries have a much stronger baseline separation between active and inactive reference bins. After centering within joint strata of both PC1 levels and overall trans preference, the corresponding correlations are 0.508 and 0.545 and only the original and reversed labels are as extreme. With three libraries per group this is a coarse diagnostic.

Both ages' trans preference shifts together add +0.0277 to Q² beyond local chromatin, both ages' PC1, mean trans preference and early DNA. With nuclear RNA included this falls to +0.0076 [0.0055, 0.0097], positive across all 19 chromosomes, or +0.0071 away from ATAC peaks. If the two trans contrasts are already in that model, adding the PC1 changes gives +0.0004 [−0.00003, +0.0009]. This suggests that a direct trans readout of contact with active chromatin captures nearly all of the residual PC1 information at this scale. A coding-TSS reference instead of H3K27ac gives weaker results. These are descriptive comparisons of related measures derived from the same set of Hi-C experiments.

[Reference](results/early_partner_reference.tsv.gz) · [Contact and DNA values](results/trans_axis_bins.tsv.gz) · [Relabeling](results/assay_relabel.tsv) · [Adjusted residuals](results/trans_RNA_residual.tsv) · [Predictions](results/trans_RNA_models.tsv) · [All comparisons](results/trans_RNA_improvement.tsv)

## Do distal promoter contacts add to nuclear RNA prediction?

I started with ABC candidate measurements **before** the score cutoff, excluding self-promoter and other promoter candidates from the regulatory pool. Other promoter activity entered separately. The [ABC audit](abc.md) describes an avoidable missing-value artifact in the previous thresholded comparison. The following analysis uses observed 5 kb contacts from each of the three control and three mutant Hi-C libraries. The prior ABC analysis had used merged contact estimates. Each gene enters once. The primary set contains 10,324 autosomal genes with adult nuclear RNA baseMean ≥20 and at least one qualifying nonpromoter candidate at 20 kb to 1 Mb. I reserved chr2, chr5, chr10, chr14 and chr19 for the first test after a pilot on the other chromosomes. Earlier lab summaries involved all chromosomes. The additional split between intra- and extragenic activity was suggested by the pilot and evaluated after assessing the other models.

| Predictors in ridge model | 19-chromosome Q² | Five reserved chromosomes Q² |
|---|---:|---:|
| Local genomic context and promoter chromatin | 0.4561 | 0.4385 |
| Also nearby activity, weighted by inverse distance | 0.4785 | 0.4694 |
| Also contact preference | 0.4806 | 0.4685 |
| Nearby activity plus both preference and remodeling | 0.4802 | 0.4680 |
| Nearby activity plus inside/outside gene distinction | 0.5068 | 0.4945 |
| Nearby activity plus gene-body chromatin | 0.5482 | 0.5457 |

On the reserved set of 2,841 genes, the gain from adding preference and remodeling together is −0.0014 [chromosome range −0.0052 to +0.0014]. In the full set it is +0.0017 [−0.0005, +0.0036]. Gradient boosting gives −0.0025 across all 19 chromosomes. With the inside/outside distinction in the baseline, the increment in the full set falls to +0.0004 [−0.0012, +0.0019]. Cis ICE normalization, raw counts, center-only pixels and replacing adult preferences with early ones also give small increments. This was a test of genome-wide prediction under these particular models. It does not rule out particular enhancer targets, nonlinear combinations of partners, causal effects already captured by promoter state or contacts that matter without changing.

[Gene filtering](results/gene_flow.tsv) · [Predictors](results/primary_gene_predictors.tsv.gz) · [Full ridge](results/model_main_full_ridge.tsv) · [Reserved ridge](results/model_main_reserved_ridge.tsv) · [Tree](results/improvement_main_full_tree.tsv) · [ICE sensitivity](results/sensitivity_ice_full.tsv) · [Other controls](results/sensitivity_general_reserved.tsv) · [Inside vs outside](results/orientation_split_gain.tsv)

### A contact pattern shared with transcription

I restricted to long genes and compared promoter contacts with windows entirely inside each gene to contacts at the same distance upstream, reversing orientation on the minus strand. Among 3,097 eligible genes, 2,261 show preferential contacts inside the gene (73.0%, chromosome range 71.8–74.4%). After excluding candidate centers and annotated transcript starts within both target windows and requiring at least three qualifying offsets, 817/1,031 prefer their own body (79.2%, 76.8–81.8%). The change in contact frequency correlates with RNA more strongly inside these genes (ρ = 0.304) than at the mirror positions (0.035). The paired difference is +0.269 [0.169, 0.369]. The shift in the log₂ ratio of the two contact measures has ρ = 0.191 [0.123, 0.254] with RNA.

Using the 1,028 genes with a usable DNA profile, the contact ratio adds +0.0581 to Q² beyond annotation, mean RNA, length, coverage and average contact. This falls to −0.0006 after adding local chromatin and nearby element activity and remains close to zero with gene-body features. Other measured features already encode much of the RNA-related pattern. [Boxer et al.](https://pubmed.ncbi.nlm.nih.gov/31784358/) report analogous promoter-to-body contacts in neuronal chromatin. The direction of causation between contact and transcription remains open, especially under the broad Bap1 perturbation. Direct [RAD21 perturbation in cerebellar neurons](https://link.springer.com/article/10.1186/s13072-025-00625-2) offers a counterexample to broad claims of dispensability. [Literature and scope](reading.md)

[Oriented contacts](results/orientation_genes.tsv.gz) · [Activity strata by Hi-C library](results/orientation_by_sample.tsv) · [Normalization and strand](results/orientation_summary.tsv) · [Chromosome intervals](results/orientation_intervals.tsv) · [Covariate adjustment](results/orientation_adjust_gains.tsv)
