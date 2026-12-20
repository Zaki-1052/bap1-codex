# Study - Contacts - Overview

<!-- investigations/contacts/README.md -->
# Contacts, chromatin and the neuronal Bap1 response

**The amount and composition of CpG modification point to different parts of the phenotype.** H2AK119ub redistribution tracks the change in 5mCG + 5hmCG. Compartment movement tracks how much of this classified sum is 5hmCG. Much of the compartment signal is shared with changes in nuclear RNA. The two regional relationships remain after removing accessible sites and their flanks. The sum excludes modified calls whose type evoC could not resolve.

| Question | What I found | Evidence |
|---|---|---|
| Why can 5mCG change so little at a site gaining H2AK119ub? | The classified sum may rise mainly through 5hmCG. Matching RNA changes substantially reduces the composition difference between opposite PC1 shifts. | [Report](cg_response.md) · [CpG figure](figures/cg_axes.pdf) · [RNA controls](figures/rna_axes.pdf) |
| Where do several assays change together? | High H3K36me2 **level** and increased H2AK119ub identify 4,928 bins with strong regional changes. Matching four groups on other measurements weakens the case for a specific H3K36me2 interaction. | [Report](k36.md) · [Figure](figures/k36_context.pdf) |
| Do changes at distant contacts help? | At ≥2-fold early contact preference, the more contacted partner has the closer adult 5hmC-share response 57.2% of the time. Contact weights add little to gene-level RNA prediction after accounting for local activity and distance. | [Report](contacts.md) · [Figure](figures/physical_partners.pdf) |
| Is compartment maturation incomplete? | The mean genotype offset is already present early. A subset shows less decline and the rest shows more. At 93 directly linked gene starts with significant RNA declines during control development, 26 remain in A and seven of those have significantly higher adult mutant RNA. | [Report](development.md) · [Figure](figures/compartment_development.pdf) · [Locus atlas](results/switch_atlas.tsv) |

### Manuscript checks

The [subsequent review of 1C and 2E](../../reviews/audit_contacts/panels.md) supersedes the old overlap tests. [Native raw extraction and candidate selection](../../reviews/audit_contacts/loops/README.md) distinguish recovering the loop results numerically from assessing selection on the same maps. [Updated assessment of ABC](../../reviews/audit_contacts/abc.md).

- [Figure 4G and loop normalization](audit.md). The original staging reversed Figure 4G. The updated lab file corrects all 10,233 labels, and the [reconstruction](figures/panel_G_corrected.pdf) preserves the bin set. The newer 3 × 3 loop estimates reproduce using edgeR TMM.
- [ABC threshold artifact](abc.md). I recovered 14,457 omitted condition measurements on selected links. The effect on classification of individual links is substantial. [Utility](code/restore_pairs.py) · [Recovered values](results/abc_restored_pairs.tsv.gz)
- [Biomodal Section 41](k36.md). The six-mark logistic regression reproduces on 483 complete genes, all selected for a significant H3K36me2 peak. The pathway labels cannot measure enzyme-specific contributions. [Original and reproduced coefficients](results/legacy_6mark.tsv)

The reports separate genomic uncertainty, assay replication and mechanism. These are exploratory observational analyses on shared cohorts. [Predictions and decisions](plan.md) · [Methods](methods.md) · [Hi-C methods](hic_methods.md) · [Literature](reading.md) · [Checkpoint](checkpoint.md) · [Proposed central index entries](handoff.md)

## Updated laboratory files

During this study the lab updated the Hi-C panel staging and moved the 3 × 3 loops. [The source comparison](../../reviews/audit_contacts/live/verified.tsv) preserves both versions' hashes. The included results reflect the initial staging. [The tested patch](../../reviews/audit_contacts/replay.patch) is already applied to this code. New runs report the actual incoming labels and reject partially reversed exports. The revised default path is `hic/cool/diffhic/diffhic_troubleshoot` under LAB_RS. Set DIFFHIC_DATA for a different copy. On fresh workspaces regenerate the audit and map file inventories before calling verify. The original source paths in the retained inventories deliberately record the files at the time. [Frozen file hashes](../../reviews/final/contacts_original.sha256) · [Pilot rerun](../../reviews/audit_contacts/test_replay.log).

## Reproduction on EC2

Begin from a separate working copy of the downloaded research directory and the original input trees. [reproduce.sh](reproduce.sh) is a sequential replay of the successful stages. Each underlying analysis has been executed. The combined shell sequence was syntax-checked and its command list reviewed. It has not been executed as a new end-to-end run. It reuses the fixed result filenames and creates fresh logs. The script never calls the obsolete implementations archived in [code/history](code/history/).

1. Prepare the [shared measurements](../../code/core/README.md) through the WGBS stage. Keep the sample and chromatin catalogs with them. The parent precomputed 1 kb and 50 bp signals, cleaned genes, CpG dyads and counts are required in the named branches.
2. Prepare the [RNA results](../rna/REPORT.md), particularly the released workbooks, TE gene count reanalysis, age/sex adjusted tables, shared-release genotype-by-age model and sample correspondence. The [manifest](results/rna_bin_sources.tsv) identifies 14 original aligned RNA BAMs. The new public RNA re-quantification is not an input here.
3. Prepare the [non-CG study](../noncg/METHODS.md) through the per-chromosome pilot, deep gene counts, `pilot_genes.tsv.gz` and `combined_qc.tsv`. The current group-mean EM tracks are under `repos/new/noncg-combined`. Keep the [source files](results/deep_files.tsv) unchanged.
4. For relocation, set `ASTRA_ROOT`, `RESEARCH`, `REPOS`, `WORK`, `PY` and `MARINER` to the corresponding workspace root, research, synchronized repositories, writable working tree, Python executable and R prefix before sourcing [activate.sh](../../code/activate.sh). Also set `LAB_RS` to the tree corresponding to `/data2/rs_256`. Optional overrides are `RNA_BAM_DIR`, `REFFA`, `DIFFHIC_PREFIX`, `HICTK_PREFIX` and `CLEAVE_PREFIX`. Work outside shared input trees. The private environment is described in the [package inventory](../../environments/astra-initial.txt) and each [execution log](logs/).
5. Run from this directory with a new tag. Allow at least 15 GiB in the working tree for the contact products and temporary map copies, in addition to the original input trees and shared prerequisites. The script reads the original inputs without changing them.

```bash
# Preview the complete command list without executing an analysis.
SHOW_ONLY=1 bash reproduce.sh rerun

# Execute every stage. In a separate working copy, use this or selected sections below.
bash reproduce.sh rerun
```

For individual sections, use `bash reproduce.sh unique_tag section_name`. For single stages, use `bash run.sh stage_name unique_tag [arguments]`. In [run.sh](run.sh) the tag disambiguates the log, and logs contain exact arguments, code hashes, versions where printed and exit status. See [failed and resolved attempts](logs/environment_notes.md). The long ICE stage works only on disposable copies. The nonlinear RNA stage saves per-fold predictions with checksums on features, outcomes, partitions and hyperparameters. Run in an empty `work/retained/contacts` directory to recompute them.

| Section | Needs | Outputs and retained products |
|---|---|---|
| `audit` | Original lab files | Figure and methods checks, ABC restoration, annotations, prior work and source loop windows |
| `promoters` | audit, core genes | 5 kb maps, raw and normalized cis measurements, promoter models, orientation comparisons |
| `development` | audit, raw_maps from promoters, shared core tiles, RNA tables | PC1 tables, trans references and per-library scores, fixed-bin signals, gene trajectories |
| `genome` | development, shared CG and signal arrays, pilot non-CG and WGBS | 25 kb DNA and chromatin measurements, matching, masks, pilot checks, stage comparisons |
| `rna` | genome, RNA tables and BAMs | Assigned fragments, RNA predictors, precision checks and residual models |
| `joint` | rna, orientation stage, shared gene signals and EM group tracks | H3K36me2 interactions, alternate definitions, balancing and uncertainty |
| `partners` | joint and promoter contact stages | 25 kb contact diagonals, matched partner summaries, residual comparisons |
| `figures` | Completed result tables | Five report figures in PDF, SVG and PNG. Figure 4G renders in audit. |

The separate [retained inventory](results/retained.tsv) records locations relative to `work/retained/contacts` and regeneration stages. Original source paths, sizes and SHA256 values are recorded in [the input index](results/input_index.tsv), with links back to individual manifests. The [verification script](code/verify.py) performs scientific and structural checks on the current tables. Run it after a complete replay using `bash run.sh verify rerun`. [Verification log](logs/verify-delivery.log) · [Checksums of delivered files](SHA256SUMS)


---

# Study - Contacts - ABC

<!-- investigations/contacts/abc.md -->
# What changed in the ABC comparison?

The original ABC analysis captures a real association with adult nuclear RNA. A large part of that association can already be recovered by weighting the same elements' activity changes by distance. These elements passed an ABC threshold, so Hi-C has already helped select them. I therefore also built a separate analysis starting before the threshold.

**Some apparently gained or lost predictions came from a promoter filter.** A gene could be included in only one of the two files that Step 6 compared. Its activity, contact and ABC score in the other file were set to zero, even when that file's companion table contained measurements. I recovered both sets of measurements for all 14,457 affected pairs. This changes individual assignments and leaves the overall RNA association intact.

## Where the zero came from

The lab ran the Broad Institute ABC model for the two genotypes using a common ATAC consensus with a promoter inclusion list. Both the WT and KO peak inputs have precisely the coordinates in `mariner_hi-c/peaks/atac_seq/consensus_all.bed`. The lab's consensus-generation script uses ≥2 replicates within genotype from its first batch, then a union across genotypes. The ABC step added TSS windows and merged overlapping elements. I verified that the two Neighborhoods outputs cover the same 84,685 intervals and 28,217 genes, with 27,768 intervals classified as promoters. Each element's activity matches the geometric mean of the average of five H3K27ac RPM values and a single aggregate ATAC RPM value, within rounding. Both configs disable quantile normalization. See [inputs and code hashes](results/gene_element_files.tsv) and [verification](logs/prepare-initial.log).

The ABC model considers elements within 5 Mb of a target gene. It divides each activity × adjusted-contact product by the sum for that target, then sets its own promoter's score to one. The 5 kb Hi-C term comes from a merged map per condition, using SCALE with row scaling in the available upstream code. It includes a power-law adjustment and distance-based pseudocount. Another QC step can replace a low-coverage promoter's contacts entirely with power-law values. Using the exact self-promoter and partner power-law matches to six decimals, I flagged [1,365 possible affected pairs](results/abc_possible_imputations.tsv.gz), 77 with measured RNA. These matches suggest replacement and can include coincidences. A positive `hic_contact` field alone cannot guarantee a physical measurement. The replicate analysis reads actual counts.

In both `GeneList.txt` files, Expression is missing for every row. The model's `determine_expressed_genes` then uses a **promoter activity quantile cutoff of 0.30** independently by genotype. The code in `predict.py` writes separate files for genes above and below it. The lab's `step6_delta_abc.py` starts from the above-cutoff table only, removes self-promoters and takes an outer join on coordinates and target symbol. It fills a missing condition with zero. A pair survives if the score reaches 0.02 in at least one condition. Thus a promoter falling across the quantile threshold makes every retained link to that gene appear to change by at least 0.02.

This mechanism is directly checkable. Every artificially zeroed adjusted-contact row matched a promoter quantile below 0.30 in its missing condition, and vice versa. I located **all** affected pairs in the matching `EnhancerPredictionsAllPutativeNonExpressedGenes.tsv.gz` under `mariner_hi-c/abc/repo/results/{WT,KO}_cerebellum/Predictions`. I checked coordinates, target, distance, expression flag, non-self status and recovered activity against the source neighborhoods. No imputation of my own was needed.

## How much changes?

The following counts condition on the original pairs. Genes excluded in both genotypes and additional pairs passing the cutoff solely on the previously omitted side are outside this calculation. The source's |ΔABC| > 0.01 rule is an effect-size cutoff without an inferential test.

| Original cohort | Pairs / genes | Missing side restored | Sign of ΔABC reverses | Falls to ≤0.01 in magnitude | Reverses and still exceeds 0.01 |
|---|---:|---:|---:|---:|---:|
| All | 179,709 / 20,538 | 14,457 / 1,713 genes | 4,924 | 6,301 | 2,258 |
| With RNA | 113,943 / 13,749 | 3,035 / 339 genes | 1,093 | 1,484 | 470 |

Among the 14,457 restored pairs, **8,559 (59.2%) change category** from loss or gain to the opposite direction or below the cutoff. These account for 9.9% of the 86,626 source entries strictly above 0.01 in absolute printed scores. The lab's separate file contains three additional [rounding ties](results/abc_threshold_rounding.tsv). The activity × contact product itself changes sign for 4,718 restored pairs. At the gene level, 92 of the 13,749 with RNA change direction for the summed product and 70 for summed ΔABC.

This repair applies to the historical selection, including chrX and potential Cre artifacts as in the lab table. It does not turn a low-activity promoter into a validated target. For comparing genotypes, use a common eligibility set, or include a pair of measured values while annotating genes that fail the threshold. Keep the two meanings of “not expressed” separate. The flag is based on chromatin here.

[Denominators](results/abc_denominators.tsv) · [recovery totals](results/abc_recovery.tsv) · [threshold transitions](results/abc_threshold_transition.tsv) · [restored entries with coordinates](results/abc_restored_pairs.tsv.gz) · [source file hashes](results/abc_files.tsv) · [validation hashes](results/abc_validation_files.tsv)

## Do the measured contact changes explain transcription?

The original Step 15 summed activity, contact and product changes separately by gene. Its [six reported correlations](source/abc_step15_original.tsv) reproduce within 0.000001 using a direct join to the workbook. That comparison gives the simple activity sum equal weights at all distances. To isolate the role of changing weights, write average activity and contact over the two genotypes as Ā and C̄. Each link satisfies

```
Δ(A × C) = C̄ × ΔA + Ā × ΔC
```

This is an identity up to rounding and does not by itself attribute a fraction of the RNA change to either term. The table shows Spearman correlations of each gene sum with mutant-minus-control log2 RNA change. The inverse-distance weights use a 5 kb floor.

| Pairs and RNA group | Genes | ΣΔA | Σ(ΔA / distance) | Σ(C̄ ΔA) | Σ(Ā ΔC) | ΣΔ(A × C) |
|---|---:|---:|---:|---:|---:|---:|
| Source, all RNA | 13,749 | .252 | .331 | .338 | .170 | .343 |
| Restored, all RNA | 13,749 | .269 | .350 | .353 | .179 | .360 |
| Both eligible, all RNA | 13,410 | .268 | .350 | .354 | .181 | .362 |
| Restored, RNA adjusted P < .05 | 1,895 | .556 | .661 | .660 | .433 | .679 |
| Restored, nonpromoter ≥20 kb | 12,107 | .210 | .253 | .268 | .152 | .270 |

Only 43,446 of 113,943 RNA-matched predictions concern nonpromoter elements at least 20 kb from the target TSS. Another 56,016 pairs overlap other promoters. The stronger correlations among differentially expressed genes condition on the outcome. Proximity and joint selection of elements from either condition remain in all rows. Genomic regions and repeated promoters share information. These descriptive correlations motivate the held-out chromosome analysis.

[All model choices and cohorts](results/abc_components.tsv) · [scores by gene](results/abc_gene_scores.tsv.gz) · [recovery code](code/abc_recovery.py) · [validation code](code/abc_validation.py) · [recovery log](logs/abc_recovery-initial.log) · [validation log](logs/abc_validation-initial.log)

## Using the restored values

The [restoration utility](code/restore_pairs.py) takes the original Step 6 table or a subset retaining the same columns, and writes a new table with both conditions and a flag. It refuses to overwrite an existing output. With Python, NumPy and pandas available, run from this investigation's directory.

```bash
python code/restore_pairs.py /path/to/delta_abc_all_pairs.tsv /path/to/restored.tsv.gz
```

This [tested command](logs/restore_pairs-test.log) produced 179,709 records. Use the matching source version in [abc_files.tsv](results/abc_files.tsv). The script flags changed rows and retains the lab's convention for positive raw contact flags. Interpret these cautiously given the QC behavior described above. The broader study uses all candidate opportunities and independently calculated replicate contacts.


---

# Study - Contacts - Contacts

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
