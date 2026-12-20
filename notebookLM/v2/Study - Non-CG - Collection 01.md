# Study - Non-CG - Overview

<!-- investigations/noncg/README.md -->
# What MeCP2-GST detects in Bap1-mutant cerebellum

**Nearly every adult peak with more MeCP2-GST signal in the mutant also had more modified CAC.** The relationship survives a second sequencing chemistry and a test that chooses regions without using GST. Within a region, signal shifts toward CAC-rich DNA even when two neighboring segments have the same CpG count. At closing regulatory elements, however, the clearest increase in GST signal lies outside the center where the largest change in total modified CG occurs.

I would revise the chromatin-reader interpretation in the methylation draft. The data support a strong non-CG contribution to this affinity assay. Local chromatin state and assay recovery still matter. These results neither establish endogenous MeCP2 occupancy nor identify how BAP1 changes methylation.

Start with [the peak and developmental evidence](figures/readout.pdf), [the matched sequence comparison](figures/motif.pdf) and [the accessibility test](figures/spatial.pdf). [Methods and commands](METHODS.md), [predictions and analysis history](records/questions.md), [primary literature](records/literature.md) and [archived lab sources](records/legacy/sources.tsv) support the report. A [separate note](technical.md) covers the global EM-seq uncertainty and the spike-in problem.

## 1. The older comparison omitted the strongest methylation signal

The lab measured a recombinant, GST-tagged MeCP2 reagent by CUT&RUN. The prior [section 62 analysis](records/legacy/section_62_multifeature_chromatin_regression.R.source) compared chromatin with CG modifications. The differential model explained 1.3% of variation with 5mCG alone, 17.0% with seven chromatin and accessibility measurements and 17.3% with all those inputs. I [reproduced those values](results/legacy_reproduction.tsv) within 0.000006 R². The earlier [section 86 interpretation](records/legacy/section_86_mecp2_chromatin_reader.R.source) extends this result to a general contrast between methylation and chromatin. The new measurements change that inference.

The table uses the transferred group-average EM-seq tracks and the same CAC coordinates in both conditions. A positive value means mutant greater than control. The peak groups use the original GST DiffBind FDR threshold of 0.05. Every eligible autosomal window outside the three Cre-associated regions enters, regardless of methylation significance.

| GST group | Windows with CAC / eligible | CAC increased | CAC decreased | Mean change per window | Median |
|---|---:|---:|---:|---:|---:|
| Gain | 7,518 / 7,518 | 7,395 (98.4%) | 123 | +12.16 pp | +11.01 pp |
| Loss | 1,194 / 1,194 | 95 | 1,099 (92.0%) | −7.04 pp | −6.70 pp |
| Below threshold | 189,986 / 190,046 | 82,599 | 107,357 | −0.13 pp | −0.26 pp |

Thirty estimates in the last row were effectively tied. Here and below pp means percentage points. **The directions are estimated from group tracks. They are not statistically resolved calls at each window.** For a larger threshold, 6,406 of 7,518 GST gains exceeded +5 pp versus 8,666 of 189,986 comparison windows. For losses, 749 of 1,194 fell below −5 pp versus 6,822 of 189,986 comparison windows. [Full distributions and thresholds](results/combined_prevalence.tsv) include genomic sensitivity checks.

In the original section 56 category with GST gain and no rise in CG 5mC signal, 2,579 of 2,644 retained peaks gained modified CAC. Among 634 gains without a single reference CpG touching the 401 bp window, 623 gained modified CAC. Nearby CpGs and differences in chromatin access remain possible contributors. The two sets overlap.

![GST peak distributions, pilot comparisons, held-out predictions and developmental library ratios](figures/readout.png)

**Separate measurements support the direction.** In the earlier four-mouse pilot, comparing identical CAC positions within each of four mutant–control pairings gave mean changes of +12.49 pp for GST gains and −7.02 pp for losses by EM-seq. WGBS gave +12.24 and −5.93 pp. In the CG-nonincreasing gains, the corresponding numbers were +11.59 and +10.46 pp. Different mice contribute to the four comparisons more than once. The two chemistries share those mice. [Matched coverage and all individual pair effects](results/pilot_pair_summary.tsv.gz) show how many positions and loci contribute to each comparison.

**The relation is predictive, especially for large changes.** In a common set of 198,599 windows with five chromosome holdouts, [adding the combined CAC change](results/combined_heldout.tsv) raised R² from 0.172 to 0.502. CA change alone gave 0.503, CTC 0.323, CC 0.005. The CTC result is a warning about specificity. CTC co-varies with CAC even though it showed little direct affinity in [published MeCP2 competition assays](https://doi.org/10.1371/journal.pgen.1006793).

The [more stringent analysis](results/GST401_sensitivity.tsv) used 196,641 windows, updated CG density and fractions, sequence, coverage and chromatin levels and changes. Adding CAC raised held-out R² from 0.281 to 0.521, and four non-CG changes together gave 0.587. The rank correlation for the last model was only 0.368. The 187,997 windows below the GST significance threshold account for 16.4% of total squared GST deviation. Refitting in this subset yielded R² of 0.098, 0.196 and 0.227 respectively. The high overall R² depends substantially on extreme responses.

### The association also appears without selecting GST peaks

I ordered 213,977 fixed 10 kb intervals by the pilot EM-seq CAC difference and compared the highest and lowest deciles in each GST library. All seven adult mutants had larger high-to-low GST ratios than all seven controls. The batch-adjusted difference was +0.646 log₂ units (model-based 95% interval 0.450 to 0.843). WGBS-based selection gave +0.500. The same EM-selected windows gave +0.064 at P12 and −0.001 at P13. Adult minus early differences were +0.582 and +0.647 respectively. Ages and preparation batches differ. This tests when the GST association appears. There is no matched early EM-seq time course here. [Library observations](results/GST_library_ratios.tsv), [contrasts](results/GST_library_effects.tsv) and [age comparisons](results/GST_age_contrasts.tsv).

The [linear analysis of these tiles](results/heldout_gain_tile.tsv) found additional information in the CA level and change above CG, sequence, histone and accessibility measurements, including after removing the local 100 kb average. Its R² gain fell from 0.079 overall to 0.005 outside both GST peak sets. [Flexible models](results/trees_gain_emseq_tile.tsv) show that most of the incremental predictive information at this scale was in mean CA, with less in the change once levels were known. Thus regional methylation context can explain part of the signal without a local reader mechanism.

## 2. A test that distinguishes sequence preference from a regional shift

I ranked 10 kb windows by the pilot change at **CAA, CAG and CAT only**, withholding both GST and CAC measurements. In each extreme decile I looked for two 200 bp segments in the same window, matched on CpG count, total CAC + CTC count and GC content within two percentage points. One segment contained at least three more CACs and correspondingly fewer CTCs. The median separation was 2.8 kb. [Matching balance](results/motif_matching_balance.tsv) includes the measured CG fractions summed across sites in each segment.

For each library I divided total signal in the CAC-rich segments by total signal in their CTC-rich neighbors. I compared that ratio between the high- and low-change groups. In adults the mutant–control shift in this contrast was **+0.138 log₂ units**, about 10%, with a batch-adjusted 95% interval of 0.109 to 0.168. There were 16,119 matched high-change windows and 15,802 low-change windows. The high-change arm contributed most of the shift (+0.116, versus −0.022 for the low arm). The result held in both adult batches and a separate one-pair preparation. The analogous effects were +0.005 for P12 GST, +0.010 for P13 GST, +0.010 for adult H2AK119ub and +0.017 for adult accessibility.

![Matched sequence response and independent fragment counts](figures/motif.png)

The adult GST result persisted with zero local CpGs (+0.224), after removing repeat-overlapping segments (+0.144), outside both GST peak sets (+0.065) and with WGBS selection (+0.094). The most stringent CpG padding tests have fewer pairs and are inconsistent between selectors. [All comparisons](results/motif_matched_contrasts.tsv), [individual libraries](results/motif_matched_libraries.tsv.gz) and [fragment results](results/fragment_contrasts.tsv) show the scope and sensitivity. The effect is an aggregate preference. In the high-change arm, 7,391 of 16,119 individual pairs had a greater estimated GST fold change on the CAC-rich side, 6,922 had less and 1,806 tied.

This comparison arose after the initial peak and position profiles. It supports sequence-sensitive readout in the adult assay and challenges a uniform regional explanation. It cannot exclude differential accessibility, correlated sequence features or affinity for another molecular feature. EpiCypher [describes validation on symmetric mCG](https://epicypher.com/product/gst-mecp2-for-mecutrun/) and [states that non-CG detection has not been validated](https://support.epicypher.com/docs/what-methylation-does-me-cut-and-run-detect). A direct affinity test of the actual reagent on defined methylated and unmethylated substrates would be valuable.

## 3. At closing regulatory elements, ligand abundance alone is an unreliable guide

I used the [primary spatial analysis](../spatial/matched.py) to examine 3,782 adult peaks that lost accessibility. In the 401 bp center, 5mCG rose 6.94 pp and 5hmCG rose 5.15 pp. In the flanks, 501–2,000 bp on both sides, 5mCG rose 6.96 pp and 5hmCG fell 2.34 pp. The group EM-seq track gave a mean locus-level CAC rise of 1.40 pp at 3,781 observed centers and 4.13 pp at 3,782 flanks. The earlier pilot gave a larger increase on the flanks in both chemistries. [Spatial CH results](results/spatial_CH_contrasts.tsv), [deep comparisons](results/combined_contrasts.tsv) and [CG results](../spatial/results/paired_estimates.tsv).

**GST rose preferentially on the flanks.** The within-library center-to-flank ratio fell by 0.606 log₂ units (95% interval −0.827 to −0.385). Relative to the other 55,364 sites below the ATAC threshold, the fall was 0.439. At 2,783 of 3,782 peaks, estimated GST fold change was greater on the flanks than at the center. The central change alone was uncertain and sensitive to the normalization reference. [Library tests](results/spatial_GST_tests.tsv) and [locus sensitivity](results/spatial_GST_locus.tsv).

![Central versus flanking modification and GST changes, signal calibration and matched comparisons](figures/spatial.png)

The contrast survived direct counts of fragment midpoints, mapping-quality filtering, removal of exact insert duplicates and all three length classes. The decline was −0.538 for fragments under 100 bp, −0.629 for 100–179 bp and −0.557 for 180–500 bp after filtering. This argues against an explanation confined to short fragments. It leaves preparation-dependent cleavage, epitope access and changes in chromatin structure open.

**Can a nonlinear methylation response explain it?** Much of the aggregate contrast can be recovered from DNA measurements. A proportional mixture of average 5mCG and modified CAC densities predicts a shift in the opposite direction. But that calculation ignores differences between loci. Using the other ATAC sites on training chromosomes, [a monotone model of the two densities](results/calibration_other.tsv) predicted −0.171 against an observed −0.615 based on ratios of group-mean signal. A flexible model including DNA fractions, densities, coverage and center/flank identity predicted −0.507. Relative to the other ATAC sites, this model predicted −0.450 against −0.458 observed. Adding ATAC improved the absolute closing-site estimate to −0.618, but overpredicted that relative shift and performed worse for individual closing sites. It also gave the wrong direction at opening sites. [All calibration contrasts](results/calibration_relative.tsv).

A separate [weighting analysis](results/calibration_matched.tsv) reduced the closing-versus-other difference to −0.148 after balancing the two densities and their squared terms. Balancing additional chemical features and control chromatin still left −0.144. Including ATAC change reduced this to −0.027 (95% interval −0.073 to +0.020) while substantially reducing the effective comparison population. ATAC change helped define these groups, so this is a sufficiency diagnostic, not a causal estimate.

The practical implication is to keep measurements of the center and flanks separate. A signal at an accessible center cannot be translated directly into a count of methylated sites. A well-controlled reagent comparison with a background cleavage measure would help distinguish access from ligand recognition. The planned WGBS replacement has a clear test in these data. Revisit the paired GST sequence comparison and the spatial CAC profile with individual-library coverage, common sites, and blinded GST labels.


---

# Study - Non-CG - Records - Literature

<!-- investigations/noncg/records/literature.md -->
# What earlier work can and cannot explain

This investigation uses adult mouse cerebellar tissue. The GST-tagged MeCP2 CUT&RUN assay measures a supplied affinity reagent. Most mechanistic work below examines the endogenous protein, studies another part of the brain or tests a substrate in vitro. This limits inference about mechanism even where the measurements agree.

## Controls and assay chemistry

[Vaisvila et al., Genome Research (2021)](https://doi.org/10.1101/gr.266551.120) compared EM-seq and bisulfite measurements across several DNA inputs. In the NA12878 reference experiment (Figure 4 and Supplementary Figure 7), they used unmethylated λ and CpG-methylated pUC19. They found less than 0.6% residual λ methylation and about 96% pUC19 CpG methylation. The same pUC19 DNA gave less than 1.6% in CHG and CHH. Both chemistries count modified cytosines together, so I call the observed percentage at CAC a modified fraction. It does not directly distinguish 5mC from 5hmC. The lab's λ CH percentages exceed this reference study's values. A single correction for all molecules and contexts assumes transferability that the reference study does not establish.

The supplied laboratory EM pipeline documents the same control polarity in `repos/mariner_hi-c/biomodal/emseq/EM-seq/README.md`, under Reference Genomes. The evoC controls have the opposite polarity. Any extra DNA sequence identical to part of a control can distort a conversion estimate in either system. The effect on the inferred specificity depends on the source, depth and methylation of that extra DNA.

## Identity of the genetic driver

The supplied methylation draft identifies [JAX 011104](https://www.jax.org/strain/011104) at line 74. The [MGI allele record](https://www.informatics.jax.org/allele/MGI%3A3775845) describes Tg(Atoh1-cre)1Bfri. [Matei et al., Developmental Dynamics (2005)](https://doi.org/10.1002/dvdy.20551) describe the origin of the transgene in their experimental methods. Its design includes an Atoh1 regulatory fragment and P1 Cre. These sources do not establish the exact sequence at the pUC19 matches in these mice. Testing reads for matches to the Cre marker [X03453.1](https://www.ncbi.nlm.nih.gov/nuccore/X03453.1), the Atoh1 enhancer or the lab's mapped insertion neighborhood asks a different question from detecting genotype-linked pUC19-like DNA.

## Sequence and locus specificity

[Lagger et al., PLOS Genetics (2017)](https://doi.org/10.1371/journal.pgen.1006793) tested sequence specificity by competition, cell-based binding assays and brain chromatin profiling. Figure 1 tests binding to multiple sequence contexts. The methylated CAC motif competes strongly. The CAA and CAG contexts behave more like unmethylated controls, and the tested methylated CT motifs show little affinity. CAT differs across assays. Figure 2 reports binding to hydroxymethylated CAC in the cell assay. These comparisons motivate testing CAC, CTC, CAT, CAA and CAG separately. If CTC changes alongside CAC, that finding alone cannot show that the reagent recognizes CTC.

[Tillotson et al., Molecular Cell (2021)](https://doi.org/10.1016/j.molcel.2021.01.011) replaced the MeCP2 DNA-binding domain to preserve recognition of mCG while impairing non-CG binding. Mice with the domain swap developed severe neurological abnormalities. The authors also describe altered binding dynamics and a small increase in abundance of the engineered reader. This supports the biological relevance of non-CG recognition in mice, without establishing the affinity profile of the reagent in these data or a causal path to Bap1-mutant physiology.

[Stroud et al., Cell (2017)](https://doi.org/10.1016/j.cell.2017.09.047) mapped DNMT3A in early mouse brain, profiled methylation after deletion and tested effects of neuronal activity and altered transcription. Their data support the possibility that early transcription can shape adult gene-body mCA. A correlation between altered adult transcription and mCA by itself cannot determine which changed first.

[Clemens et al., Molecular Cell (2020)](https://doi.org/10.1016/j.molcel.2019.10.033) associated regional non-CG methylation with domain organization and tested enhancer responses in mouse cortex with altered MeCP2 dosage. This motivates comparing each peak with flanking sequence. Strong methylation changes extending outside peaks could arise in broad regulatory neighborhoods. A local maximum at GST peaks adds information about spatial scale but cannot reveal the order of molecular events.

## Scope

These targeted searches addressed EM-seq controls, the Math1-Cre driver, non-CG sequence specificity and regional methylation in neurons. Original papers and public records are linked where they inform an analysis. These notes do not establish priority for any particular discovery in the wider literature.


---

# Study - Non-CG - Technical

<!-- investigations/noncg/technical.md -->
# What the EM-seq controls establish

The direction of the average all-CH change depends on the treatment of conversion error. There is much stronger support for the locations of CA gains and losses. These are different questions.

## Recovered laboratory findings

The deep EM-seq cohort has eight libraries, four per genotype and two per sex within each group. The prior pipeline aggregated methylated and total calls over protein-coding gene bodies. Each λ covariate comes from the corresponding sequence class. The estimates below use the original edgeR version, sex adjustment and coverage offsets. The signs come from the fitted genotype coefficients.

| Context | Genes tested | Additional covariate | Significant gains | Significant losses |
|---|---:|---|---:|---:|
| CH | 21,097 | λ CH | 642 | 4,915 |
| CH | 21,097 | None | 90 | 9 |
| CA | 20,369 | λ CA | 1,301 | 7,466 |
| CA | 20,369 | None | 828 | 1,150 |

Omitting λ leaves conversion variability in the measurements and can increase uncertainty. Adjustment estimates the genotype contrast conditional on how λ varies in eight libraries. Neither choice independently calibrates biological abundance. See [all sensitivity models](results/original_edge/edge_sensitivity.tsv), [software comparison](results/edge_sensitivity.tsv), [reproduction log](logs/original_edge.log) and [historical lab outputs](records/legacy/sources.tsv). Restoring edgeR 4.0.16 and limma 3.58.1 reproduced every original FDR label. The private environment's edgeR 4.4.0 with limma 3.62.1 gave different labels for 1,550 CH genes and 694 CA genes. A version change explains the numerical discrepancy and does not resolve conversion.

In 19,600 non-Cre autosomal genes passing coverage filters in CA, CH and CC+CT, the sex-adjusted mean CA change was −0.094 pp, with a model-based 95% interval of −0.401 to +0.213 using the eight library means. Adding λ CA changed it to −0.196 (−0.246 to −0.146). For all CH the corresponding estimates were +0.034 and −0.161. For CA minus CC+CT after subtracting context-matched λ rates, the estimate was −0.035 (−0.130 to +0.060). The CC+CT group includes genuine changes, especially CTC. This sensitivity test does not establish a null biological change. [Library-level models](results/global_means.tsv) and [sample measurements](results/deep_sample_summary.tsv).

## Reproducible regional pattern

In 4,775 genes at least 50 kb long, pilot EM-seq CA differences against the deeper CA estimates gave a slope of 0.967 and Spearman correlation of 0.669. WGBS gave 0.970 and 0.639 in 4,774 genes with observations in all four mice. Short genes were less reliable. [Coverage and correlations](results/pilot_gene_correlations.tsv).

All four pilot mice had Y-to-X read ratios of 0.51–0.56. In the deeper experiment those ratios were 0.50–0.57 in males and 0.009–0.011 in females. To minimize animal reuse, I ranked genes using only the four female deep libraries. Across 3,245 long genes with no overlap with another annotated protein-coding gene, the mm10 blacklist, or the Cre-associated regions, the earlier pilot reproduced the ranking with Spearman correlations of 0.658 by EM-seq and 0.619 by WGBS. In the highest 325 and lowest 324 genes, the pilot CAC contrast differed by 4.25 pp in EM-seq and 4.56 pp in WGBS. Each control–mutant pairing gave a separation above 4 pp in each method. The corresponding CC separation was about 0.10 pp. [Split and omission tests](results/pilot_splits.tsv).

The pilot assays use the same four males by inference. The [lab pilot record](records/legacy/lab_pilot.md.source) explicitly links the two methods by mouse ID. The [adult evoC sample sheet](records/legacy/CG_pooling.csv.source) places 3139 and 3391 in the first adult male control and mutant pools. The [batch 2 records](../cohorts/README.md) assign 3200 and 3201 to the other male pools. All four appear in the adult evoC cohort. The [deep EM workbook and pipeline name check](../cohorts/README.md) now place all four pilot males in deep EM pools as well. All 24 adult evoC tags match the animals assigned to the eight deep EM pools. [Coverage and overlap evidence](results/sex_and_overlap.tsv).

The pilot WGBS control 3139 showed strikingly elevated CH in CpG-rich active regions. At the otherwise below-threshold ATAC peak set, CAC was about 12.1% in its WGBS track and 1.6% in its EM-seq track. This is not a stable calibration of absolute CAC at active centers. The paired-position, regional and chemistry checks are essential, particularly the directional agreement on the flanks rather than a precise center estimate. [Source profiles](results/pilot_group_rates.tsv.gz).

## The pUC19 anomaly is tied to short sequence matches

The [primary control analysis](../assay_qc/em_mask_summary.tsv) shows why whole-plasmid CpG protection can be misleading. In an independent read audit, I required 31 exact bases abutting the pUC19 boundary at zero-based position 237 or 309 and an exact match to at least 20 adjacent bases from the [evoC flank consensus](../assay_qc/clip_hashes.tsv). Each mutant library had at least one such pair. No control library did. Both 40-base flank signatures were found across the mutant assays.

| Assay | Mutant libraries | Control libraries | Junction pairs in mutant / control | Distinct pair sequences in mutants, summed within libraries |
|---|---:|---:|---:|---:|
| Adult ATAC | 6 | 6 | 38 / 0 | 29 |
| Early H3K27ac CUT&RUN | 4 | 4 | 108 / 0 | 90 |

This assay comparison supports a genotype-linked source of DNA carrying the matching segment. It does not locate the insertion. There were unrelated pUC19-like fragments in controls. In [the marker comparison](results/puc19_marker_check.tsv) none of the 108 H3K27ac junction-bearing pairs had an exact 21-base match to the Cre marker or the Atoh1 window. One matched the chromosome 8 neighborhood, but the match was nonunique. See [support per library](results/puc19_summary.tsv), [flank hashes](results/puc19_flank_hashes.tsv), [fragment evidence](results/puc19_fragments.tsv) and [earlier work](records/literature.md).

**The pUC19 CH aggregate needs its own audit.** Thirty of 1,014 CH positions lie within the 72-base exact match. Interpolation of per-strand CpG depth predicts recorded total pUC19 CH coverage within 1.1% in all samples. Assuming a smooth background through the affected segment, excess coverage around the junction could constitute 8.0–17.6% of total CH coverage in each mutant and at most 0.21% in controls. A 1 pp difference between extra DNA and spike-in CH signal would then bias the mean mutant control rate by about 0.14 pp. This [scenario](results/puc_ch_scenarios.tsv) does not determine the sign or size of actual CH bias. The required individual plasmid CH calls were unavailable. The unmasked pUC19 sensitivity models should not be used as a corrected estimate.
