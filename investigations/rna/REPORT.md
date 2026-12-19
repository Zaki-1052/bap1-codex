# Nuclear RNA evidence for methylation-related mechanisms in Bap1 mutants

[Complete 24-library comparison](#complete-public-24-library-rna-analyses) · [Age and sample size audit](../../reviews/final/rna/README.md) · [Reproduction](#7-reproducing-the-completed-work). The historical assignments and smaller pilot subsets below document how the two early releases were distinguished. The final conclusions use the full deposited groups.

## Findings

The adult nuclear RNA data challenge the statement in the methylation paper outline that all three TET enzymes are expressed at lower levels following Bap1 loss. The established adult genotype comparison estimates a modest **increase in Tet1**, a smaller increase in Tet2, and a near-zero effect in Tet3. All three have genome-wide adjusted p-values above 0.05. Independent re-quantification already performed by Jai as part of TEtranscripts analysis, and our exact rerun of that count-based DESeq2 analysis, return the same effects. These results support the December 17 discussion's recollection of no statistically significant adult Tet genotype differences. They constrain a generalized loss of Tet RNA abundance. TET protein abundance, localization, cofactor availability and catalytic activity remain unmeasured.

Two additional methyltransferase effects emerge from the TEtranscripts gene counts. Dnmt1 increases by about 27%, and Dnmt3b decreases by about 49%, with low Dnmt3b nuclear transcript counts. Dnmt3a increases by about 11%, with a more uncertain estimate after genome-wide multiple testing. All three Dnmt symbols are absent from both established genotype workbooks. Their absence from an exported sheet cannot be interpreted as absence of expression.

The strongest transporter signal is decreased Slc2a3 (GLUT3) nuclear RNA. It is evident in both age groups, subject to the specific P11/P12 library version, and in the independently quantified adult gene counts. This establishes a metabolic candidate, possibly relevant to glucose transport and dehydroascorbate handling. Substantial Slc23a2 RNA lacks evidence of a decrease. Apparent Slc23a1 abundance in unstranded analyses largely reflects antisense signal, as direct strand-aware adult BAM counting subsequently shows (3 sense fragments across all 14 libraries).

![Candidate gene coefficients](figures/candidate_genotype_forest.png)

The gene-level Bap1 RNA reduction is modest because the experiment targets seven internal exons. Direct analysis of aligned adult RNA verifies the expected floxed-exon phenotype in **all seven mutant libraries**. It also shows a splice junction joining exon 5 to exon 13 in all seven mutant libraries and in none of the seven controls. Limited intact-exon signal persists in mutants, consistent with incomplete deletion in the bulk tissue or RNA contributed by unaffected nuclei.

![Bap1 floxed exons and junction](figures/bap1_deletion_rna.png)

Cell marker analysis suggests reduced relative adult granule-lineage RNA, early trends toward decreased maturation markers and increased cycling markers, and a strong Eomes decrease across ages. See [Cell-identity marker investigation](COMPOSITION.md). These patterns combine possible differences in cellular representation and transcriptional state. A separate cross-fitted developmental alignment analysis over about 9,300 historical autosomal genes finds a very weak negative adult genotype versus normal developmental RNA correlation after eliminating shared adult controls (median Pearson −.045, Spearman −.012). Some upregulated adult genes oppose normal maturation, with limited genome-wide alignment. See [developmental alignment](DEVELOPMENTAL_ALIGNMENT.md). The complete public early P11/P12 quantification is now finished and all ten deposited samples identify the TAD workbook version. It independently confirms an early Dnmt1 increase (+.361 log2 adjusted q=.00380), alongside modest positive Dnmt3a and negative Dnmt3b estimates with broader uncertainty. The complete adult public transcriptome quantification and adjusted joint age/genotype analyses are now also finished and preserve the main directions. DNMT1 increase is supported at both stages. DNMT3A has a consistent modest positive estimate at both stages, including a modest positive annotated long-form estimate, though its precision does not establish a large or isoform-specific transcriptional change. DNMT3B decreases with less precise exon-level estimates. The full cohort comparison is documented below.

## 1. Experimental design, public metadata and correspondence

The BAP1 manuscript in `repos/astra-sources/research/bap1-paper.md` (RNA-seq methods around lines 525–527, Figure 5 around lines 312–314) describes RNA extracted from isolated cerebellar nuclei, rRNA depletion, stranded total RNA library preparation, paired-end sequencing, STAR alignment to mm10 and DESeq2 analysis. Cerebellar nuclei are enriched for granule neurons. The samples contain other cell types and nuclear precursor RNA. They measure relative RNA abundance in the preparation, so they cannot directly establish enzyme concentration or cell-autonomous changes in granule neurons. Quantification to annotated spliced-transcript references enriches for exon-compatible RNA fragments, but a nuclear fragment contained within an annotated exon can originate from an incompletely spliced precursor. A diagnostic exon-exon junction establishes local splice structure only. None of these measures directly establishes an intact mature mRNA molecule, cytoplasmic abundance, or protein abundance.

Public NCBI BioProject [PRJNA1418631](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1418631) links to 24 RNA libraries, each with its own BioSample. The BioSample fields report these as individual animals sampled from cerebellum. They specify age, sex, date and an individual number. The source metadata agree with the repository's adult SRA-to-local-name list. See [public_rnaseq_biology.tsv](tables/public_rnaseq_biology.tsv), the [original BioSample records](tables/public_rnaseq_biosamples.xml) and [run file metadata](tables/public_rnaseq_runs.xml).

| Cohort | Controls | Mutants | Reported age (per genotype) | Sex (female/male) |
|---|---:|---:|---|---|
| Adult | 7 | 7 | P50 ×2, P82 ×2, P113 ×1, P122 ×1, P126 ×1 | control 2/5, mutant 2/5 |
| Early | 5 | 5 | P11 ×2, P12 ×3 | control 1/4, mutant 3/2 |

The adult cohort spans P50–P126. The shorthand “3 months” therefore describes an approximate mature stage, with considerable individual age variation. Adult age, sex, birth and collection dates are matched by genotype: each public RNAseqLateCtrlN and RNAseqLateMutN shares those metadata. This supports sensitivity analyses using a joint age/sex/collection/birth stratum. Individual litter membership is unspecified. Several animals share birth dates but the metadata alone cannot establish litter pairing.

The two early ages correspond to two collection dates. Each genotype contributes equal numbers of P11 and P12 samples. Sex is imbalanced between early genotypes, and sex-adjusted results are scientifically relevant. Three public early BioSamples use strain string `C57BL/6 x C57BL/7`, a designation needing laboratory confirmation before making a strain-specific claim.

The exact genotype allele and Cre status represented by each control label require the original breeding records. The archive descriptions refer to Math1 Bap1 control and mutant cerebella, and the lab's manuscript identifies the targeted granule lineage. Genomic comparison with other modalities should use cohort-level relationships unless animal correspondence is separately established.

### Original adult alignment QC

I recovered actual per-library fastp JSON and STAR Log.final.out/Log.out. For every adult sample, the raw public SRA spot count matches fastp prefiltering paired reads, and the retained fastp pairs match the STAR input count exactly. Fastp retains mean 98.97% of pairs in both groups (ranges 98.70–99.33%), mean raw Q30 .9528 in controls and .9529 in mutants. Adult original STAR uniquely mapped proportions average 55.42% and 55.59%, multi-mapped 1.04% and 1.03%, and unmapped-too-short 43.36% and 43.20% in controls and mutants. The overall genomic alignment rate is therefore moderate despite good read-base qualities; STAR's 'too short' category reflects insufficient aligned sequence under its settings, rather than necessarily short raw reads. No group-level difference in these major processing metrics appears. This provides context for lower exon-transcriptome Salmon mapping rates in nuclear RNA. The original TE BAMs were aligned from trimmed FASTQs, whereas the independent Salmon fit uses the deposited untrimmed pairs. [Per-library metrics and actual STAR final command](tables/adult_original_alignment_qc.tsv), generated by [adult_original_alignment_qc.py](adult_original_alignment_qc.py).

### Adult workbook correspondence

The adult workbook's old labels are `ctrl10,ctrl2,ctrl3,ctrl4,ctrl5,ctrl6,ctrl9` and matched mutant suffixes. The local SRA convention renumbers samples 1–7. I matched within-genotype residual expression profiles between the established workbook and the TE-based gene counts: retain unambiguous common gene symbols with mean normalized expression >50 in both sources, log₂(count+1), subtract each gene's genotype-specific mean within each source, and correlate replicate profiles. All 14 mappings are unique mutual-best matches over about 8,100 genes. Best correlations 0.766–0.882, the highest second-best 0.502, and concordant suffix order support a single cohort quantified twice. See [all mappings](tables/adult_workbook_te_library_matches.tsv) and the [control](tables/adult_workbook_te_ctrl_fingerprint_correlations.tsv)/[mutant](tables/adult_workbook_te_mut_fingerprint_correlations.tsv) correlation matrices.

| Workbook suffix (either genotype) | Public late suffix |
|---|---:|
| 2 | 1 |
| 3 | 2 |
| 4 | 3 |
| 5 | 4 |
| 6 | 5 |
| 9 | 6 |
| 10 | 7 |

These matches are computational evidence plus consistent repository/public records. They establish sample identity strongly without claiming independent biological replication between the workbook and TE result.

## 2. Which RNA workbooks apply?

- Adult established source `repos/mariner_hi-c/tads/adult_timepoint_rna-seq-BAP1_WT_KO_v2_Results.xlsx`. It is byte-identical to the adult inputs in `repos/mariner_hi-c/data/upstream/rna_seq`, `repos/emseq-repo/data/rnaseq`, and `/data2/rs_256/hic/cool/cooltools/mark_saddle/rnaseq_ref/Adult_BAP1_WT_KO_Results.xlsx`.
- Early TAD version `repos/mariner_hi-c/tads/young_timepoint_rna-seq-Bap1Math1paired_ctrl_mut_Results.xlsx`. The young upstream RNA source in the same repository is byte-identical.
- Early methylation version `repos/early-modality/data/BAP1_WT_KO_P12_Results_5ctrl5mut (1).xlsx`. It is byte-identical to `/data2/rs_256/hic/cool/cooltools/mark_saddle/rnaseq_ref/BAP1_WT_KO_P12_Results_5ctrl5mut.xlsx` and is the input to early-modality's section 94 TET/SLC expression analysis.
- Control-only developmental comparison `/data2/rs_256/hic/cool/cooltools/mark_saddle/rnaseq_ref/Bap1Math1paired_adult_young_Results.xlsx`. Positive effect means young over adult control (verified via sample ratios).

The column called `ensembl_gene_id` contains mostly gene symbols plus 236 unversioned Ensembl-like labels in the adult sheet, 193 in the early TAD sheet, 210 in the early methylation sheet and 378 in the control age comparison. The extracted `gene_symbol` column preserves these exact original mixed labels. See [mixed label audit](tables/workbook_mixed_label_audit.tsv) and the [unambiguous vM10 annotation crosswalk](tables/workbook_gene_label_annotation.tsv) for direct stable-ID and symbol mappings. The Dnmt1/3a/3b symbols and their GENCODE vM10 stable IDs are all absent in these sheets. There are no duplicate symbol rows in each sheet named `Output`. The separately exported significant/up/down tabs are subsets. All Output rows have nonmissing adjusted p-values, so the sheets themselves are filtered results rather than complete original gene count matrices. The actual DESeq2 input and historical pre-filter criteria for these workbooks were not located. The paper's volcano threshold is FDR <0.05 and >1.5-fold (absolute effect).

I verified genotype effect direction against the normalized sample values. For all genes with absolute LFC >0.25, the workbook direction agrees with the arithmetic group mean difference (adult 5,633/5,633, early TAD 4,892/4,892, early methylation 5,063/5,063). Correlations between workbook LFC and log₂ ratios of group means exceed 0.998. The workbook sample mean equals baseMean nearly exactly except for two adult genes and one developmental-comparison gene, likely related to outlier replacement. No such discrepancy occurred in the specific methylation machinery genes. See [workbook audit](tables/workbook_audit.tsv).

| Workbook | Reported genes | q <0.05 up | q <0.05 down | q <0.05 and >1.5-fold up | q <0.05 and >1.5-fold down |
|---|---:|---:|---:|---:|---:|
| Adult | 16,572 | 830 | 1,297 | 295 | 671 |
| Early TAD | 15,220 | 410 | 1,032 | 177 | 583 |
| Early methylation | 15,704 | 536 | 1,096 | 223 | 578 |

The early versions use the same five controls (suffixes 1,2,4,5,8) and four same mutants (1,2,5,8). The fifth mutant is suffix 3 in the TAD workbook and suffix 6 in the methylation workbook. All 9 shared normalized count vectors agree exactly after a per-library multiplier of about 1.016–1.020, and all zero patterns agree. The two versions reflect one exchanged mutant sample and resulting changes to normalization and results. Their effects should be treated as sensitivity estimates, not independent biological replication.

A separate depth comparison favors the early TAD workbook as the deposited version. Under the sorted-suffix correspondence, inferred visible integer count totals divided by public read-pair totals are 0.540–0.560 for the five controls and 0.535–0.573 for the five TAD mutants. The same ordering in the early methylation workbook gives one outlying fraction 0.672 for old mutant 6, versus 0.560 for old mutant 5 assigned to that public library in the TAD version. Exhaustive depth-only assignments of five out of six possible mutants to the five public runs minimize deviation from the control median under the ordered TAD assignment (RMSE .0136). The two best assignments both omit mutant 6. The heuristic cannot resolve every sample identity because alignment and assignment fractions vary. I tested this inferred correspondence with the independent expression fingerprints below. [Depth comparison](tables/p12_sorted_depth_correspondence_clue.tsv), [exhaustive depth heuristic](tables/p12_mutant_depth_assignment_heuristic.tsv).

Independent sex-linked RNA evidence strengthens the early correspondence. The pre-defined Y markers Kdm5d, Eif2s3y, Uty and Ddx3y are expressed at high levels in males (median normalized >200, usually >600 in young), and near-zero in females. A threshold median ≥50 cleanly separates classes. All 14 matched adult workbook samples and 14 adult TE samples match public sex. Under sorted early suffix mapping, all 10 TAD samples agree with public sex, while the early methylation version mismatches two. Among exhaustive candidate assignments constrained by RNA-derived sex, the best read-depth match in each genotype is the ordered TAD assignment. Mutant depth RMSE .0136, versus .0388 for the next assignment. Control RMSE .0080, versus .0283 next. This jointly supports the ordered early TAD version as the public cohort. The subsequent analysis checks all ten deposited samples. [Sex-linked RNA QC](tables/workbook_sex_rna_checks.tsv), [sex-constrained depth assignments](tables/p12_sex_constrained_depth_assignments.tsv).

The first three independently quantified public mutants (public mutant 1, 3, 5) provide direct expression-fingerprint support for old mutants 1, 3, 8. Among all 24 eligible same-sex assignments, matching relative profiles across 8,410 high-abundance genes gives mean pair-contrast correlation .8058 for the ordered TAD candidate, compared with .7516 for the next assignment (old 1,2,8, incompatible with public read depths). Individual residual correlations are .760, .767 and .882. This confirms presence of the crucial exchanged TAD mutant 3 in the deposited cohort. The alternate version's mutant 6 is not required to explain these fingerprints. The partial matching [output](tables/p12_partial_fingerprint_3_libraries.tsv) and [code](match_partial_early_libraries.py) preserve the exact exploratory assignments. The next two completed public controls (Ctrl4 and Ctrl5) similarly match old ctrl5 and ctrl8, r=.704 across 8,523 genes versus .401 for the next assignment. [Five-library partial results](tables/p12_partial_fingerprint_5_libraries.tsv). Complete 10-library expression matching has now verified every ordered mapping: public Ctrl 1–5 corresponds to old ctrl1,2,4,5,8, and public Mut 1–5 to old mut1,2,3,5,8. The mean pairwise log-count contrast correlation is .799 for the best control assignment (8,475 genes), .792 for the best mutant assignment (8,991 genes), and the next best mutant assignment (substituting old mutant 6 for 8) is .693. Individual correlations for the ordered true candidate range .759–.870. This fully supports the TAD workbook version as the deposited cohort. See [all 10-library assignments](tables/p12_partial_fingerprint_10_libraries.tsv).

The original workbook labels mostly use newer mouse gene symbols than GENCODE vM10. The improved [stable-ID crosswalk](tables/workbook_gene_label_annotation_updated_symbols.tsv) uses the public NCBI mouse gene_info official symbols, synonyms and Ensembl stable cross-references to map old or updated names to the vM10 assembly annotation. Adult coverage improves by 922 exact updated official symbols (e.g. Scn2a→vM10 Scn2a1, Septin3→Sept3, Afdn→Mllt4), and 10 unique aliases. Twenty-six conflicting exact-symbol cases and one ambiguous synonym are left unresolved. Two mapped rows duplicate a stable ID and should be excluded or disambiguated when joining loci. The [mapping audit](tables/workbook_updated_mapping_audit.tsv) records all classes. The earlier vM10 symbol-only crosswalk remains preserved; use the updated crosswalk for locus-level integration.

Dnmt1/3a/3b, Cbln1, Neurod1, Cdh15 and Kmt2a/2c remain absent across both exact original labels and the updated crosswalk. The separate TE gene analysis contains substantial expression of many omitted genes. In a direct audit, 8025/24047 modeled TE genes (33.4%) have no corresponding adult workbook row, including 359/7009 protein-coding genes with TE baseMean≥100 (5.1%); 29/780 protein coding with TE baseMean≥1000 (3.7%). These percentages combine differences in original gene universe, model selection and annotation correspondence. Because the original unfiltered workbook DESeq2 input/configuration remains unavailable, the specific reason particular highly expressed genes were omitted is unresolved. For candidate genes missing from the workbook, and where complete gene coverage is important, use the independent ID-based count tables. [Coverage audit](tables/adult_workbook_release_coverage.tsv), [high-abundance omitted features](tables/adult_workbook_high_expression_missing_genes.tsv).

### Recovering the visible integer counts

The normalized workbook values lie on an exact positive grid within each library. Dividing each normalized sample value by its own smallest positive value yields integer counts to machine precision (maximum discrepancy <1.4×10⁻⁹). I preserve these as *inferred integer counts for visible rows*, under the ordinary DESeq2 sample-wise size factor assumption. The scale is identified by many values at the smallest step, particularly in adult. Between the two early versions, **all 136,980 integer values across nine common libraries and 15,220 genes agree exactly**. Across the early genotype and control-only age comparisons, every shared inferred control count matches (76,100 values for TAD, 78,520 for methylation). Adult genotype and age-only control grids agree in 115,878/115,885 shared values. Differences in seven adult cells should be preserved.

This establishes the feasibility of refitting these released genes. The complete unfiltered original feature input remains missing. Matrix files named `*_inferred_integer_counts.tsv`, the [grid audit](tables/workbook_inferred_size_factors.tsv), and [cross-source count overlap](tables/workbook_inferred_integer_overlap.tsv) preserve this evidence.

### Control-only developmental expression

The control-only age analysis already fit comparable control libraries jointly across both stages. It estimates positive LFC for young/adult. Tet1 is higher in young controls (LFC +0.943, q≈3.63×10⁻³²); Tet3 is higher in young controls (+0.241, q=.00152); Tet2 is lower in young controls (−0.446, q≈1.55×10⁻⁸). All three decrease with age if one simply plots the independent genotype-workbook baseMeans, as section 94 did. That plot compares mean expression across different stages and normalizations, with both genotypes represented. The control-only contrast is more appropriate for development and gives a substantively different Tet2 direction. Neither of these contrasts establishes a genotype effect within adult.

## 3. Candidate estimates and interpretation

All genotype effects below are log₂(mutant/control). Brackets are unadjusted 95% Wald intervals computed as LFC ±1.95996×SE from the reported DESeq2 statistics. These are per-gene intervals. The q-values are the historical genome-wide BH-adjusted p-values. Missing rows are marked NA.

### Adult tet/methylation candidates

| Gene | Workbook LFC [95% CI], q | TE count LFC [95% CI], q | TE age/sex-adjusted LFC, q |
|---|---|---|---|
| Tet1 | +.146 [.016,.276], .150 | +.143 [−.017,.303], .391 | +.147, .271 |
| Tet2 | +.053 [−.101,.206], .793 | +.059 [−.124,.241], .867 | +.057, .843 |
| Tet3 | +.005 [−.129,.140], .986 | −.004 [−.156,.148], .994 | −.004, .992 |
| Dnmt1 | NA | +.345 [.178,.512], .00135 | +.340, .0003 |
| Dnmt3a | NA | +.153 [.035,.270], .106 | +.156, .0839 |
| Dnmt3b | NA | −.976 [−1.491,−.461], .00445 | −1.009, .0081 |
| Bap1 | −.214 [−.401,−.028], .138 | −.205 [−.386,−.025], .196 | −.204, .2165 |
| Mecp2 | +.095 [−.051,.242], .525 | +.127 [−.039,.294], .513 | +.127, .347 |
| Slc23a1† | +.101 [−.229,.431], .823 | +.246 [−.179,.672], .676 | +.271, .590 |
| Slc23a2 | +.100 [.008,.192], .175 | +.099 [−.059,.257], .639 | +.096, .603 |
| Slc2a1 | −.021 [−.226,.184], .958 | +.168 [−.128,.464], .685 | +.173, .431 |
| Slc2a3 | −.758 [−.920,−.596], 4.18×10⁻¹⁸ | −.586 [−.795,−.377], 2.06×10⁻⁶ | −.587, 2.56×10⁻⁷ |

† Historical Slc23a1 results represent apparent gene counts. Direct strand-aware adult RNA coverage is negligible as shown below.

Use [workbook_candidates.tsv](tables/workbook_candidates.tsv), [adult_te_candidates.tsv](tables/adult_te_candidates.tsv), and [adult_te_age_sex_adjusted_candidates.tsv](tables/adult_te_age_sex_adjusted_candidates.tsv) for exact values, other genes, and replicate counts. Dnmt3b has TE baseMean 19.19 compared with 528.16 for Dnmt1 and 1,133.28 for Dnmt3a. Its fold change is large relative to its low abundance.

The original draft `Methylation-Paper.md` result 6 (line 53) states adult TET expression decreases. The December 17 conversation in `12-17-transcript.md`, lines 317–326, records Jai's recollection of no detectable adult genotype effects for the three genes. The adult estimates from the workbook and the separate count quantification substantively favor the latter. For Tet1, the workbook point estimate and nominal p=.027 favor a modest increase. No adult estimate suggests a large decrease. The intervals allow small decreases for Tet2 and Tet3, and other protein-level or localization effects remain possible.

### Early P11/P12

| Gene | Early TAD LFC [95% CI], q | Early methylation LFC [95% CI], q |
|---|---|---|
| Tet1 | +.348 [.204,.493], 8.06×10⁻⁵ | +.310 [.168,.453], .000497 |
| Tet2 | −.241 [−.421,−.062], .0762 | −.185 [−.320,−.051], .0618 |
| Tet3 | +.071 [−.062,.205], .604 | +.081 [−.052,.213], .545 |
| Dnmt1/3a/3b | NA | NA |
| Bap1 | −.123 [−.335,.090], .568 | −.178 [−.375,.020], .301 |
| Mecp2 | +.095 [−.090,.279], .623 | +.077 [−.103,.258], .709 |
| Slc23a1 | +.048 [−.252,.348], .907 | +.135 [−.127,.397], .632 |
| Slc23a2 | −.110 [−.302,.083], .573 | −.095 [−.281,.092], .640 |
| Slc2a1 | −.264 [−.592,.064], .378 | −.226 [−.542,.090], .451 |
| Slc2a3 | −.392 [−.672,−.112], .0597 | −.502 [−.771,−.234], .00446 |

The early Tet1 increase is robust to the exchanged mutant library. Early Tet2 decreases in both versions, with nominal p<.01 and BH q>0.05. A one-sample replacement changes the early Slc2a3 adjusted p-value appreciably while preserving its negative effect estimate. A direct genotype-by-stage exploratory DESeq2 interaction refit of the inferred integer grid for common genes gives adult-minus-early Tet2 effects +.294 (SE .118, q=.162) in TAD and +.235 (SE .105, q=.238) in methylation. Tet1 adult-minus-early is −.202 (SE .092, q=.260) or −.166 (SE .091, q=.402). Slc2a3 adult-minus-early is −.368 (SE .153, q=.194) or −.260 (SE .150, q=.444). The changing effect estimates deserve follow-up; these interaction fits are exploratory and omit covariates. They are also restricted to common released genes. The [24-library analysis](#complete-public-24-library-rna-analyses) below includes covariates and the complete deposited cohorts.

### Early covariate refit of the released subset

Using the inferred exact integer counts and original size factors for the released gene sets, I refit DESeq2 baseline, sex-adjusted, and (for TAD only) sex/collection-day-age-adjusted models. Sex is independently supported by the Y-gene QC in both early releases. The additional age model assumes the strongly supported, but provisionally inferred, public TAD identity mapping. The original genotype-only baseline log2 effects reproduce the workbook with correlation 0.9999973 (TAD) and 0.9999955 (alternate), median absolute discrepancy 2.3×10⁻⁵ / 4.2×10⁻⁵, respectively. Reconstructed FDR is limited to released genes and the subset dispersion refit.

Under the TAD sex+age model, Tet1 increases +.302 (SE .078, q=.00209), Tet2 decreases −.231 (SE .101, q=.149), Tet3 +.099 (SE .079, q=.577), and Slc2a3 −.376 (SE .096, q=.00180). The effects are consistent in direction with the previous results. The sex-adjusted alternate workbook also gives positive Tet1 +.275 (q=.011), negative Tet2 −.185 (q=.164), and negative Slc2a3 −.483 (q=.033) without unsupported age assignment. These fits strengthen the early Tet1 and Slc2a3 effects after sex/day sensitivity. The uncertainty in Tet2 remains appreciable. For Eomes and early maturation/cycling genes, see [COMPOSITION.md](COMPOSITION.md), where the sex/age adjustment substantially improves precision of the TAD marker scores. All results are in the files named p12_*_released_subset_genes.tsv, generated by [early_workbook_covariate_refit.R](early_workbook_covariate_refit.R).

### Public early RNA sensitivity using eight original-FASTQ libraries

![Candidate cross-quantification comparison](figures/salmon_candidate_validation.png)

While two early mutants are being converted from the verified public normalized SRA archives, I fit an explicit route/omitted-library sensitivity using the eight available original-submitted FASTQ libraries (all five early controls and three early mutants: public mutant 1,3,5). This is a deliberately partial sample analysis, not the primary full 5+5 cohort result. The two absent public mutants are public 2 (P12 female) and public 4 (P11 male). Both have original FASTQ metadata without exposed original-file URLs. The model adjusts age and sex, uses GENCODE vM10 Salmon transcript quantification of the original pairs, tximport average transcript length offsets, and DESeq2 on the modeled gene features. All eight raw input read counts match the public manifest, and all infer ISR library orientation. The reduced mutant count substantially limits precision.

| Candidate | Early original-only sex/age adjusted LFC | SE | BH q |
|---|---:|---:|---:|
| Dnmt1 | +.402 | .137 | .098 |
| Dnmt3a | +.137 | .119 | .925 |
| Dnmt3b | −1.000 | .432 | .308 |
| Tet1 | +.322 | .127 | .215 |
| Tet2 | −.336 | .176 | .541 |
| Tet3 | +.053 | .134 | .998 |
| Slc2a3 | −.426 | .156 | .147 |
| Slc23a2 | −.078 | .127 | .998 |
| Gclm | −.568 | .171 | .0361 |
| Eomes | −1.458 | .186 | 3.98×10⁻¹² |
| Mki67 | +.653 | .140 | .000384 |
| Grin2c | −.835 | .160 | 3.45×10⁻⁵ |

Stable-ID matching between the sex/day adjusted full historical TAD release and this independent original-only adjusted Salmon fit gives 10,507 common genes with both baseMeans ≥50. Genome-wide LFC Pearson r=.826 and Spearman ρ=.786, median absolute effect difference .072 log2. Of 1,594 genes with |LFC|≥.25 in both analyses, 1,580 agree direction; of 601 genes with |LFC|≥.5 in the historical analysis, 591 agree direction in the partial independent fit. This quantifies broad computational agreement despite differences in counting and two absent mutant libraries. [Agreement audit](tables/gene_quantification_agreement.tsv). The first independent early Dnmt estimates (in this incomplete cohort) have remarkably similar effect sizes and directions to adult Dnmt1/3a/3b in the complete adult TE/targeted count analyses. This raises the possibility that altered RNA abundance of these methyltransferases is already present at P11/P12. Their q-values are high in this partial cohort, so this cannot establish early genotype differences before inclusion of both remaining mutants. Independent early Eomes repression and the Mki67 increase/Grin2c decrease are well supported even in the partial cohort; the direction matches the sex/day-adjusted workbook state signatures. Gclm and Slc2a3 effects are also directionally concordant with the original early workbook. See the [unadjusted original-only gene results](tables/salmon_p12_original_only_unadjusted_genes.tsv), [age/sex-adjusted original-only results](tables/salmon_p12_original_only_adjusted_genes.tsv) and log [analyze_salmon_p12_original_only.log](logs/analyze_salmon_p12_original_only.log).

All five early public control libraries independently match the exact old control ordering (1,2,4,5,8) through expression fingerprints; the mean pair-contrast correlation of the best assignment is .799 vs .545 for the next. Three available early mutants match 1,3,8. This set includes the old mutant 3 that exists in the TAD workbook and is absent in the alternate release. The partial expression matching analysis therefore strongly corroborates the TAD cohort membership suggested by sex and depth evidence. This was the interim partial correspondence; the complete ten-library correspondence is now confirmed above.

The partial early Salmon analysis also aggregates complete coding transcript families. The two annotated full-length 908-aa Dnmt3a transcripts together estimate ~20–32 TPM per library, with the 689-aa short family at 0 TPM in 6/8 libraries and <1 TPM in the other two. The age/sex-adjusted long-family LFC is only +.066 (SE .134, q=.997), while other incomplete/alternative annotated Dnmt3a transcripts have +.298 (SE .233, q=.869). Thus the small total Dnmt3a effect cannot yet be assigned to DNMT3A1. Estimated Tet3 short 1668-aa abundance dominates full-length 1803-aa RNA (about 18–25 versus 2–4 TPM across these libraries); adjusted short-family LFC +.029 and long-family +.360 are imprecise. Fragment allocation between shared transcript exons is model-dependent and alternative short Tet1 is absent from the index. These results are provisional. The directly observed adult splice evidence remains a distinct, stronger basis for inferring detectable isoform-specific RNA. [Partial transcript group results](tables/salmon_p12_original_only_isoform_group_results.tsv) and [group abundance](tables/salmon_p12_original_only_isoform_groups_abundance.tsv), computed by [salmon_isoform_groups.R](salmon_isoform_groups.R).

Once a ninth library completed, I additionally fit a pre-specified leave-largest-depth-out model (5 control, 4 mutant), excluding only public SRR37101592 with 78.56 million pairs. This model estimates Dnmt1 +.358 (SE .109, q=.0297), Dnmt3a +.123 (SE .092, q=.737), Dnmt3b −.779 (SE .363, q=.304), Tet1 +.263, Tet2 −.276, Tet3 +.043, Slc2a3 −.329, Gclm −.494 (q=.0173), Eomes −1.390 (q≈8.74×10⁻¹⁷), Mki67 +.543 (q=.000857), and Grin2c −.779 (q=6.33×10⁻⁷). Direction and approximate magnitude agree with the original-only model. This adds one normalized-archive converted mutant and helps check the sensitivity to library availability. This was the nine-library sensitivity; the full 10-library result is now available below. [Nine-library sensitivity](tables/salmon_p12_no_largest_adjusted_genes.tsv).

### Completed independent P11/P12 RNA re-quantification (5 + 5)

All ten deposited libraries completed Salmon quantification with exact processed read-pair counts and ISR orientation. Five controls use the same historical suffixes 1,2,4,5,8; the five public mutants map uniquely to historical suffixes 1,2,3,5,8 (full TAD version). This holds both in the exhaustive pairwise fingerprint analysis and in a separate match of length-normalized genotype-centered expression profiles across common genes. The latter identifies all ten library matches as unique mutual best, with r=.577–.711 and next-best lower. See [p12_workbook_salmon_library_matches.tsv](tables/p12_workbook_salmon_library_matches.tsv). The alternate mut6 is absent from the deposited libraries. Thus the previous TAD sex/age-adjusted fit's metadata assignment is now independently confirmed.

The transcriptome analysis uses the existing GENCODE vM10 Salmon index and Salmon 1.10.1 with automatic library inference, selective alignment, sequence and GC bias corrections, and tximport + DESeq2 effective-length offsets. Eight samples use verified original public paired FASTQ files. Two mutants used normalized SRA archive conversion with exact complete paired spot verification, after archive MD5/internal validation. Original-only (5+3) and objective leave-highest-depth-out (5+4) sensitivity fits give consistent candidate directions. The full primary models use all five controls and all five mutants. Mean mapped exon-compatible fragments are 36.62% of raw pairs in controls and 40.71% in mutants, with overlapping individual ranges (32.81–40.13%, 32.82–47.39%). These library capture differences merit caution about nuclear RNA composition. Counts are corrected for relative library size and annotated effective length, but this does not guarantee the same biological RNA fraction is represented.

| Gene | Full early sex/age-adjusted LFC | 95% CI | BH q |
|---|---:|---:|---:|
| Dnmt1 | +.361 | [.177,.544] | .00380 |
| Dnmt3a | +.124 | [−.025,.273] | .495 |
| Dnmt3b | −.640 | [−1.317,.036] | .377 |
| Tet1 | +.265 | [.087,.443] | .0538 |
| Tet2 | −.302 | [−.583,−.021] | .264 |
| Tet3 | +.047 | [−.138,.233] | .929 |
| Slc2a3 | −.307 | [−.548,−.066] | .135 |
| Slc23a2 | −.067 | [−.224,.090] | .849 |
| Gclm | −.500 | [−.751,−.248] | .00333 |
| Eomes | −1.409 | [−1.670,−1.148] | 3.34×10⁻²³ |
| Mki67 | +.547 | [.318,.776] | .000150 |
| Grin2c | −.760 | [−.994,−.526] | 2.78×10⁻⁸ |

The unadjusted model estimates similar directions (Dnmt1 +.390, q=.00966; Dnmt3a +.126; Dnmt3b −.624; Tet1 +.325, q=.0345; Tet2 −.325). The original-only and high-depth-omitted models agree with these effect magnitudes. Consequently Dnmt1 is supported as an early and adult RNA abundance increase, while Dnmt3a remains a small positive estimate at both ages and Dnmt3b a negative estimate with greater uncertainty early. Adult abundance results are stronger for Dnmt3b. Neither early nor adult gene-level Tet RNA supports a coordinated loss. The full early quantification corroborates the directional historical Tet1 increase and Tet2 decrease, with differing genome-wide q-values when controlling age/sex and including the complete annotation-derived gene universe. Results remain relative nuclear transcriptome counts in the same animals as historical data.

Transcript-group analysis estimates the early complete long 908-aa Dnmt3a family at +.106 (SE .0967, q=.745); group baseMean ≈3946 fragments. The short 689-aa group has mean ≈6.7 fragments and highly imprecise or missing adjusted significance. Most estimated early Dnmt3a expression therefore supports the annotated long family, without an established genotype increase specific to that family. Tet3 1668-aa short-group RNA +.058 (SE .079, q=.875), while 1803-aa long group +.432 (SE .179, q=.156). This motivates a direct ratio comparison with mature samples; group-level differences in nominal significance alone do not prove isoform redistribution.

Complete early results [unadjusted](tables/salmon_p12_unadjusted_genes.tsv), [sex/age adjusted](tables/salmon_p12_adjusted_genes.tsv), [isoform group results](tables/salmon_p12_isoform_group_results.tsv), and [full sample fingerprint](tables/p12_partial_fingerprint_10_libraries.tsv) supersede the partial estimates for primary interpretation while preserving those as sensitivity.

## 4. Independent adult gene counts

Inputs from the lab's May 2026 TEtranscripts execution are under `/data2/rs_256/rnaseq/mouse/TE_analysis/260530_results/`:
- `TE_analysis.cntTable`, 49,715 features, integer per-library raw counts for all 14 samples.
- `TE_DESeq2_results.csv`, original DESeq2 results.
- Execution scripts `/data2/rs_256/rnaseq/mouse/aligned/TEtranscripts.sh` and `/data2/rs_256/rnaseq/mouse/TE_analysis/TE_analysis_DESeq2.R`.

TEtranscripts used mm10 GENCODE vM10 and RepeatMasker, multi-mapping mode, and unstranded counting. The experimental design in the original script is `~ condition` and the coefficient is explicitly mutant over control. The original script filters total counts <10, rounds retained count values, and uses DESeq2. The reconstructed analysis has 25,297 retained gene/TE features, including 24,047 GENCODE genes with statistics. I used the read-only laboratory R_env (DESeq2 1.46.0) to reproduce this analysis. All six columns (baseMean, LFC, SE, Wald statistic, p, q) have identical missing patterns and match within maximum absolute 8.84×10⁻⁸ for adjusted p-values. LFC discrepancy <1.1×10⁻⁹. Four features undergo DESeq2's original outlier replacement. See [rerun log](logs/reanalyze_te.log).

The count table contains all 48,440 GENCODE vM10 gene IDs in addition to TE features. Direct GTF extraction supplies 0-based half-open mm10 gene coordinates, strand, versioned and unversioned Ensembl IDs. Exact symbol-to-ID assignment is ambiguous for some workbook gene names; therefore, use the ID-based gene table for any analysis requiring precise locus identity. The workbook annotation column is explicitly a vM10 symbol-based mapping, not an asserted source annotation.

A sensitivity model fits `~ stratum + condition` using the public joint age, sex, collection date and birth date strata. All strata are balanced by genotype. The model retains Dnmt1 and Dnmt3b effects, the modest Dnmt3a increase, and Slc2a3 reduction. The age/sex model does not establish exact same litter pairs. It controls measured biological covariates affecting both groups.

Across 8,634 common stable-ID genes with baseMean≥50 in both adult historical and TE results, LFC Pearson r=.963, Spearman ρ=.918, median absolute effect difference .035 log2. All 1,331 genes with |LFC|≥.25 in both agree direction. [Agreement audit](tables/gene_quantification_agreement.tsv). The adult TE quantification is an independent count-processing implementation over the same underlying RNA libraries. Evidence from the two adult results strengthens computational robustness. Their agreement supplies no additional independent animals.

### Adult animal-level consistency and influence

The public metadata admit 4 possible one-to-one genotype matchings within age, sex, birth and collection strata (because P50 and P82 each have two same-stratum libraries per genotype). I assessed all four candidate pairings, taking log₂(normalized count+1) mutant minus control and repeating the mean after omitting each individual comparison.

Dnmt1 and Dnmt3a are **positive in 7/7 matched comparisons across all four pairings**, while Dnmt3b and Slc2a3 are negative in 7/7. Eomes decreases and Hcrtr2 increases in 7/7 as well. Across both the four pair definitions and every leave-one comparison, Dnmt1 LFC range +.299 to +.385, Dnmt3a +.127 to +.180, Dnmt3b −1.087 to −.807, Slc2a3 −.681 to −.520. These observations corroborate the consistency of the modest Dnmt3a RNA increase despite its original genome-wide BH q=.106 and age-adjusted q=.084. The targeted consistency across animals is independent of the model's dispersion fit. Nominal exact sign-test p=.015625 for 7/7 same direction, but candidate selection and multiple comparisons matter. Tet1 is positive in 6–7/7 and remains positive under every leave-one comparison. Tet2 and Tet3 are variable and small in either direction. Hcrtr2's positive effect is consistently observed but its sparse RNA counts warrant caution.

![Individual adult matched comparisons](figures/adult_candidate_pair_robustness.png)

This display uses one metadata pairing and the envelope of 95% paired-summary CIs across the four possible pairings. Matching uses measured public metadata; litter pairing is unspecified. The data are the same 14 adult RNA libraries from TEtranscripts, and the per-animal log counts use its size factors. The [pair-level observations](tables/adult_candidate_pair_sample_counts.tsv) and [all estimates and leave-one ranges](tables/adult_candidate_pair_sensitivity.tsv) are independently auditable. These results support a reproducible Dnmt abundance association within this cohort, without establishing protein changes or an effect of DNMT dosage on methylation.

### Strand-aware adult gene-body and exon count sensitivity

The original TEtranscripts counting is unstranded even though the RNA libraries are stranded. I examined selected genes directly using primary uniquely mapping NH=1 RNA fragments from the existing adult STAR BAMs. For the first-strand paired-end library (Salmon infers ISR), read1 aligns antisense and read2 sense to the RNA. I count distinct fragment query names with aligned blocks overlapping the annotated vM10 gene body, separating fragments with any annotated exon overlap from intronic-only fragments. Same-strand overlaps with other genes are excluded. Complementary results normalized by the original TE size factors or STAR unique-pair library depth are similar. Splice fragments and reads on the opposite strand are also counted for diagnostics. This assay is still a relative nuclear RNA count, where intronic reads may reflect nascent transcription, processing and/or retained introns. Exon-overlap reads can also derive from precursor RNA. The exact annotated junction observations are local splicing evidence, rather than proof of the complete mature transcript. It does not isolate steady-state mature cytoplasmic RNA or true transcriptional initiation rates.

Age/sex/date-stratified animal-level log₂ count effects (normalization by TE size factors):

| Gene | Whole body | Any exon | Intronic only |
|---|---:|---:|---:|
| Dnmt1 | +.297 | +.339 | +.139 |
| Dnmt3a | +.150 | +.156 | +.152 |
| Dnmt3b | −.892 | −1.003 | −.832 |
| Tet1 | +.152 | +.154 | +.150 |
| Tet2 | +.041 | +.056 | −.004 |
| Tet3 | −.008 | −.004 | −.010 |
| Slc23a2 | +.090 | +.097 | +.085 |
| Slc2a3 | −.783 | −.597 | −1.037 |
| Gclm | −.786 | −.622 | −.978 |

Thus adult Dnmt3a's modest increase is consistent in intronic and exonic fractions, and gene-body results reinforce the lack of a coordinated Tet RNA decrease. Slc2a3 and Gclm show stronger decreases in intronic-only versus exon-overlapping fragments (direct ratio contrasts −.440, nominal p=.027 and −.356, nominal p=.024, respectively). This gives additional context for their lower total nuclear RNA, with transcription, processing and stability mechanisms remaining plausible.

One important correction concerns Slc23a1 (SVCT1). Across all 14 adult libraries, the direct strand-aware counting yields only **3 sense gene-body fragments, 1 with annotated exon overlap**, versus 3,878 opposite-strand fragments. 2,907 of these antisense fragments (75%) overlap the opposite-strand protein-coding gene Paip2 at mm10 chr18:35614603–35617186 (0-based). The locus therefore has negligible observed authentic Slc23a1 RNA in the adult genomic alignments, and the unstranded gene-model counts should not be treated as evidence of appreciable adult transporter expression or its genotype regulation. Most selected genes show the expected overwhelming sense-read orientation; Slc23a2 has mean ~1,803 sense-body fragments and only ~2 antisense per library. Its adult expression is well above Slc23a1 and stable to modestly positive. This distinction reinforces focusing on SVCT2 (Slc23a2) for ascorbate transporter RNA, while direct ascorbate measurements remain necessary.

See [adult targeted fragment counts](tables/adult_targeted_gene_body_counts.tsv) and [animal-level effects](tables/adult_targeted_gene_body_effects.tsv), generated by [adult_targeted_gene_body_counts.py](adult_targeted_gene_body_counts.py) and [adult_targeted_gene_body_summary.R](adult_targeted_gene_body_summary.R). This targeted sensitivity analysis does not estimate genome-wide FDR. The direct STAR alignments contain the same biological libraries, and their use is an alternative count extraction, not independent animal replication.

## 5. Bap1 exon-level deletion

The manuscript describes reduced Bap1 protein by immunoblot and the lab discussion specifies exons 6–12 of the floxed Bap1 allele. This exact floxed span is also documented for the canonical transcript ENSMUST00000022458.10 in primary literature. [Regulation of B lymphocyte development by histone H2A deubiquitinase BAP1, 2021, allele methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC8072452/).

I used the 14 indexed STAR-aligned BAMs under `/data2/rs_256/rnaseq/mouse/aligned` and the same GENCODE vM10 principal protein-coding Bap1 transcript. The code counts aligned bases in each annotated exon among primary uniquely mapping reads (NH=1), excluding secondary/supplementary/QC-fail alignments. The per-library ratio divides average depth across exons 6–12 by average depth across exons 1–5 and 13–17. CIGAR N operations are used to count the exact exon 5→13 skipped intron, 0-based chr14:31253575–31257288, and independently checked against retained STAR junction tables. The STAR table counts match the distinct sequenced fragments identified by query name.

Every mutant has depleted targeted exons relative to its retained exons. The mean ratio is 0.423 (range .318–.645) in mutants versus 1.253 (.901–1.602) in controls. The mutant/control ratio of these group means is 0.338. The groups have complete separation (exact two-sided Mann–Whitney U=0, p=.000583 for the seven vs seven library summaries). Every mutant has at least one unique exon 5→13 junction fragment (range 1–11; 33 total), and controls have zero. The read coverage patterns are shown above with individual libraries.

This is a locus-specific demonstration of the targeted molecular event. The persistence of RNA from unaffected exons and some intact floxed exons is expected with bulk nuclear RNA from cerebellum under a lineage-specific conditional deletion. It cannot estimate recombination efficiency quantitatively without additional assumptions about RNA regulation and the fraction of target cells. It also explains why gene-level Bap1 counts alone underestimate the magnitude of the perturbation to functional transcript.

### Adult Dnmt3a isoform evidence

The GENCODE vM10 annotation contains two complete 908-amino-acid protein-coding Dnmt3a transcripts (ENSMUST00000020991.14 and ENSMUST00000174817.7) and two complete 689-amino-acid transcripts (ENSMUST00000172689.7 and ENSMUST00000111186.7). These correspond by annotated coding lengths to the long and short DNMT3A isoforms. The long transcript's upstream exon-to-shared-coding-exon junction (chr12:3873428–3895542, 0-based intron) is also compatible with one incomplete annotated coding transcript. The short transcript's alternative first-exon junction into the shared exon (chr12:3891860–3895542) is unique to the two complete short transcripts in this annotation.

Direct extraction from adult STAR junction tables and independently from uniquely mapping BAM fragments shows long-family junction evidence in all 14 animals (92 fragments total in controls, 137 in mutants, range 6–30 per library). The alternative short-family junction has zero observed fragments in every library. Two strictly long-specific junctions supply sparse additional evidence, while short-specific junctions are not detected. These observations support predominance of the detectable long-family spliced RNA, with limited sensitivity for a rare short isoform. They establish no protein-specific effect.

Normalizing the per-library diagnostic junction counts by independently estimated TE size factors and fitting an unadjusted animal-level log2 linear model gives a positive but imprecise long-family effect +.340 (95% CI −.220,.899, p=.211); the metadata-stratified model gives the same effect, CI −.349,1.028, p=.288. Shared junction fragments increase by +.275 (95% CI .036,.514, nominal p=.0278), compatible in direction with the gene-level Dnmt3a RNA result. These targeted analyses are exploratory and use the same 14 RNA libraries. The evidence motivates examining DNMT3A1 abundance/localization, rather than treating total Dnmt3a RNA as an isoform-specific measurement.

See [isoform annotation](tables/dnmt3a_transcript_annotation.tsv), [junction annotation](tables/dnmt3a_junction_annotation.tsv), [animal-level splice counts](tables/dnmt3a_isoform_junctions_per_sample.tsv) and [sensitivity model](tables/dnmt3a_junction_sensitivity.tsv).

### Could adult Tet RNA mask an isoform shift?

Full-length and short TET1/TET3 proteins differ in their N-terminal DNA-binding domains. The short TET1 form lacks the CXXC domain and is expressed in mature mouse brain; isoform-specific neuronal repression affects transcription and physiology differently. Full-length TET3 has a CXXC domain with 5caC/CpG affinity and restricted neuronal promoter targeting, while short TET3 remains catalytically active. [Tet1 isoforms in the mammalian brain, J Neurosci 2021, PMID 33262245](https://pubmed.ncbi.nlm.nih.gov/33262245/); [Tet3 reads 5-carboxylcytosine, Cell Reports 2016](https://pmc.ncbi.nlm.nih.gov/articles/PMC4731272/). An isoform change is therefore a meaningful alternative to the total-Tet transcription hypothesis.

GENCODE vM10 annotates a complete 2039-aa Tet1 transcript (ENSMUST00000174189.1) and another 2007-aa long transcript, but the documented 1386-aa short form is absent. Consequently transcript assignment to that old annotation cannot directly establish Tet1-short abundance. The direct adult BAM analysis instead measures the canonical 5′ long coding exon depth relative to downstream shared coding exons and the long-specific exon junction. Long-junction fragments are sparse (6 control, 6 mutant across 7+7 samples). Downstream spliced fragments increase (240 control, 349 mutant; adjusted animal-level log₂ effect +.283 [+.022,+.545], nominal p=.037). The long-upstream/downstream CDS depth ratio averages roughly 2^−3.28 in controls and 2^−2.92 in mutants, i.e. lower coverage at the first coding exon and no convincing genotype difference (+.359 log₂ ratio change, CI −.249,+.967, p=.210). These are proxies for relative canonical upstream RNA. Nuclear RNA coverage and alternative promoter use prevent interpreting them as exact protein isoform fractions.

Tet3 GENCODE vM10 contains a complete 1803-aa long transcript (ENSMUST00000186548.6) and 1668-aa short transcript (ENSMUST00000089622.10). Their respective alternative 5′ exons join a shared exon through distinct annotated splice introns. Direct adult BAM fragments and independent STAR junction counts agree at both diagnostic sites. Long junction totals are 10 control and 10 mutant, short junction totals 51 control and 85 mutant, shared-junction totals 582 and 682. These counts show detectable RNA for both forms. After library-size-factor and age/sex/date adjustment, long LFC −.339 (CI −1.72,+1.04, nominal p=.587), short LFC +.576 (CI −.295,+1.446, p=.166) and shared +.006 (CI −.446,+.458, p=.976). The per-animal short/long log₂ splice fragment ratio (pseudocount .5) increases by +.994, CI −.685,+2.673, p=.209. This tentatively raises the question of more short-form Tet3 RNA, but sparse diagnostic counts and wide intervals cannot establish an isoform switch. A proposed large adult coordinated loss of TET transcripts is not supported by these additional RNA observations.

See [TET transcript annotation](tables/tet_isoform_annotation.tsv), [genomic 5′ feature definitions](tables/tet_isoform_features.tsv), [per-library coverage and junction fragments](tables/tet_isoform_per_library.tsv) and [targeted adjusted models](tables/tet_isoform_sensitivity.tsv). The targeted analysis is exploratory and uses the same adult biological libraries as the previous results.

## 6. Mechanistic interpretation and testable hypotheses

- **Adult diminished total Tet transcription is disfavored.** Two analyses of the same 7+7 adult libraries estimate small or positive changes. A large coordinated adult decrease in all three Tets is inconsistent with these measurements. Specific TET activity or recruitment changes, differences in localization, and cell-state composition remain open.
- **Adult DNMT abundance may change.** Dnmt1 increases, Dnmt3a has a modest positive estimate, and Dnmt3b decreases from low expression. Postmitotic neuronal DNMT1 and DNMT3A can have overlapping maintenance functions, as demonstrated by conditional gene loss in mouse forebrain neurons. DNMT3A's role in postnatal neuronal methylation also has independent causal precedent. [Feng et al., Nature Neuroscience 2010](https://pmc.ncbi.nlm.nih.gov/articles/PMC3060772/); [Dnmt3a knockout in excitatory neurons, eLife 2022](https://elifesciences.org/articles/66909).
- **Slc2a3 is a supported RNA observation and a tentative metabolic mechanism.** GLUT3 can transport dehydroascorbate and glucose. Vitamin C can promote TET-mediated hydroxymethylation in embryonic stem cells and mouse fibroblasts. However, cultured neuronal studies show a predominant role of SVCT2 for intracellular ascorbate, and the adult Slc23a2 estimate is stable to slightly positive. It would be premature to equate lower Slc2a3 RNA with lower nuclear ascorbate or TET activity. Measurements of glucose uptake, intracellular reduced/oxidized ascorbate, protein localization, and TET activity in the relevant neurons would distinguish competing interpretations. [Rumsey et al., JBC 1997](https://www.sciencedirect.com/science/article/pii/S0021925818390781); [Blaschke et al., Nature 2013, DOI 10.1038/nature12362](https://www.nature.com/articles/nature12362); [Ascorbate and TET activity in mouse fibroblasts, PMID 23548903](https://pubmed.ncbi.nlm.nih.gov/23548903/); [Functional role of SVCT2 in primary mouse hippocampal neurons, DOI 10.1002/jnr.21204](https://onlinelibrary.wiley.com/doi/10.1002/jnr.21204).
- **Mecp2 RNA shows small positive estimates.** These results provide limited support for a transcriptional change in the endogenous reader. The laboratory's exogenous GST-MeCP2 assay has distinct biological meaning and does not directly measure endogenous Mecp2 transcription or protein occupancy.
- **Early Tet2 could be developmentally distinct.** Its lower estimates at P11/P12 and the near-zero adult estimates motivate a direct age-by-genotype test while accounting for sex and sample composition. The current approximate interaction fits are suggestive but have q-values above .05.

None of these findings establishes which loci have altered TET or DNMT occupancy, where catalytic activity changes, or whether expression changes cause the methylome or reflect secondary changes in cellular state. Gene expression can inform candidate mechanisms within the integrated project alongside methylation and chromatin evidence.

### Candidate regulators of TET recruitment and cellular metabolism

A targeted exploratory panel considered established TET recruitment/regulation factors, base-excision-repair genes and transcripts relevant to alpha-ketoglutarate, Fe and antioxidant metabolism. The entire panel and both positive/negative findings are preserved in [tet_regulator_candidates.tsv](tables/tet_regulator_candidates.tsv) and [all estimates](tables/tet_regulator_candidate_effects.tsv). These tests are hypothesis-generating.

- Egr1 decreases in adult workbook (−.317, q=.203) and metadata-adjusted TE counts (−.346, q=.043), while early sex/day adjusted estimate is +.082 (q=.894). EGR1 was shown to recruit TET1 to activity-dependent loci in mouse frontal cortex/cortical neurons [Sun et al., Nature Communications 2019](https://doi.org/10.1038/s41467-019-11905-3). Adult reduced Egr1 RNA therefore motivates a specific TET1-recruitment hypothesis at EGR1 binding sites, with unclear applicability to cerebellar granule neurons. Other activity genes are mixed (Arc adult +.520, q=.00976; Fos +.118, q=.861; Npas4 +.050, q=.957), so evidence does not justify a general reduced neuronal activity conclusion.
- Cxxc4/IDAX strongly decreases in adult workbook (−.601, q=6.86×10⁻¹²) and adjusted TE (−.582, q=4.08×10⁻¹⁰), early estimate −.303 q=.115. IDAX can recruit TET2 and regulate its caspase-dependent protein degradation in differentiating embryonic stem cells and a monocytic line [Ko et al., Nature 2013](https://doi.org/10.1038/nature12052). A model based simply on greater IDAX-mediated TET2 degradation would predict increased Cxxc4 RNA, opposing these data. Lower recruitment and/or altered TET2 protein regulation remains an unresolved mechanistic possibility.
- Gclm decreases substantially in both ages. Adult workbook −.899, q=1.75×10⁻⁸; adjusted TE −.605, q=2.08×10⁻⁷; early sex/day adjusted −.671, q=.00127. Gclc decreases modestly and other glutathione/antioxidant transcripts are variable. GCLM supports glutathione synthesis, and Gclm-null mice have depleted brain GSH. Glutathione can also support reduction of dehydroascorbate into ascorbate [Gclm knockout brain redox measurements](https://pmc.ncbi.nlm.nih.gov/articles/PMC3404268/); [DHA reduction in SH-SY5Y cells, PMID 16791474](https://pubmed.ncbi.nlm.nih.gov/16791474/). Gclm and Slc2a3 RNA reductions together motivate a redox/metabolic hypothesis. Gclm-null whole-brain ascorbate did not show compensatory increase in the cited study, and reduced Gclm transcript abundance does not establish a reduction in neuronal GSH or ascorbate. This is an additional candidate for direct metabolite/protein/activity measurements. In the external sorted-nucleus reference Gclm mean whole-gene CPM is highest in granule cells (36.7, versus 10–25 in other measured classes). Adult loss is appreciably greater than the broad adult reference granule RNA signature change. That observation argues against invoking a simple equally scaled granule-RNA dilution as the complete explanation; exact cell-specific mutant transcription remains unknown.
- The tested alpha-ketoglutarate and iron-related enzyme/transport transcripts show no coherent large decrease. No substrate/cofactor concentration can be inferred directly from these RNA measurements, and the selected genes do not support a general transcript-level loss of the tested metabolic functions.

## Complete public 24-library RNA analyses

All 24 public libraries were quantified successfully with exact processed read-pair counts matching the public run manifest, and all inferred ISR first-strand orientation. The two normalized-SRA archive-derived early libraries passed archive MD5 and internal validation, and their paired-read conversion verified exact spot identity and expected pair counts. The old transcriptome index has 116,148 transcript entries and zero decoy sequences. Adult local raw pairs map at mean 27.11% control and 29.06% mutant; early 36.62% and 40.71%. The adjusted percentage-point genotype differences are +1.95 [−.86,+4.76] in adult and +1.92 [−5.70,+9.53] in early. These mapping rates reflect relative capture of exon-compatible fragments from total nuclear RNA and differences in assay/data processing, and the relevant annotation does not include every isoform. The modest adjusted mapping-rate differences provide no clear evidence of a systematic large genotype QC imbalance. All counts and SHA256 hashes of quant.sf files are in [public_salmon_qc.tsv](tables/public_salmon_qc.tsv) and [mapping summaries](tables/public_salmon_mapping_condition_summary.tsv).

The direct original TE genomic alignment rates (~55% unique adult) and adult transcriptome rates (~27–29%) are consistent with considerable nuclear RNA outside the known exon transcriptome and/or differing assignment criteria. The precise source of all unmapped reads was not investigated further. Nuclear exon-compatible fragments include partially spliced RNA. These results are measurements of relative abundance, not exact molecule counts per nucleus.

All 14 adult public libraries independently match historical workbook labels by centered expression fingerprints over stable-ID matched genes, unique mutual best for every library (best r=.479–.601, maximum next-best .332). This is a fourth source of adult correspondence evidence after accession maps, TE residual expression matching and age/sex metadata. RNA sex signatures are concordant in 24/24 public samples when combining Xist and the more discriminating Y markers Ddx3y and Eif2s3y. Initial median-Y classification using four genes and threshold 20 was concordant in 22/24, with low Salmon-assigned Kdm5d and moderate Uty counts in female libraries, consistent with Y/X paralog multi-assignment. Xist expression in those females is abundant and both Ddx3y and Eif2s3y near zero. The explicit revised diagnostic separates all sex labels and illustrates why transcriptome assignment of homologous genes or low-abundance transcripts deserves caution. [Adult fingerprint mapping](tables/adult_workbook_salmon_library_matches.tsv), [RNA sex QC](tables/public_salmon_rna_sex_checks.tsv).

### Complete adult transcriptome comparison

![Full candidate RNA validation](figures/salmon_candidate_validation.png)

The independent adult genomic/TE and public transcriptome estimates agree closely in direction and magnitude, even when significance changes (particularly sparse Dnmt3b). All values below from the age/sex/date-stratified Salmon stage-specific model:

| Candidate | Adult Salmon LFC [95% Wald CI] | BH q |
|---|---:|---:|
| Tet1 | +.129 [−.070,.327] | .609 |
| Tet2 | +.030 [−.136,.197] | .934 |
| Tet3 | +.001 [−.135,.137] | .998 |
| Dnmt1 | +.316 [.150,.482] | .00388 |
| Dnmt3a | +.153 [−.019,.325] | .378 |
| Dnmt3b | −.921 [−1.785,−.058] | .229 |
| Slc2a3 | −.634 [−.852,−.417] | 5.36×10⁻⁷ |
| Slc23a2 | +.112 [−.074,.297] | .654 |
| Gclm | −.596 [−.964,−.228] | .0215 |
| Eomes | −1.454 [−1.758,−1.149] | 2.33×10⁻¹⁸ |
| Egr1 | −.386 [−.636,−.137] | .0319 |
| Cxxc4 | −.724 [−.945,−.503] | 9.70×10⁻⁹ |

Adult Dnmt1, Slc2a3, Gclm, Egr1, Cxxc4 and Eomes preserve their prior directions and genome-wide support under independent quantification. Dnmt3a's estimate is almost identical to the TE age/sex fit (+.156). The modest effect is highly consistent across adult metadata matches and targeted genomic counts, with uncertainty in statistical detection at the whole-transcriptome scale. Dnmt3b's estimate is large and negative in each independent adult count-processing method, with a wider exon-transcript model SE and q>.05. Sparse RNA and model uncertainty reduce confidence about its magnitude. Slc23a1 receives small apparent transcript estimates but direct strand-aware genomic counts show negligible sense RNA; given reference assignment ambiguity, this is not adequate evidence of SVCT1 abundance in adult.

Across 9,296 common stable-ID genes with adult TE and adult Salmon baseMean ≥50, the adjusted genotype LFC Pearson r=.916, Spearman=.837, median abs LFC difference .051. Of 1,438 genes with |LFC|≥.25 in both, 1,434 agree direction. The early TAD adjusted workbook/Salmon comparison similarly gives r=.881 across 10,620 genes, median abs difference .056, and 1,616/1,623 direction agreement at |LFC|≥.25 in both. These are reproducibility checks across count-processing methods over the same animals. See [agreement table](tables/gene_quantification_agreement.tsv).

### Joint genotype-by-stage comparison

The 24-library model uses a distinct baseline for each joint age, sex, birth and collection stratum. A binary adult-mutant interaction estimates the difference in genotype effect between adult and early while accounting for the stage-nested strata. A separate common-genotype model shares one genotype coefficient across stages. These models use the same 10 early and 14 adult libraries, not new biological replication. The common coefficient is interpretable only together with the direct age interaction and reported uncertainty.

| Gene | Common adjusted genotype LFC [95% CI], q | Adult minus early genotype effect [95% CI], q |
|---|---|---|
| Dnmt1 | +.331 [.224,.439], 9.01×10⁻⁸ | −.030 [−.255,.194], .997 |
| Dnmt3a | +.146 [.030,.263], .0993 | +.028 [−.217,.273], .997 |
| Dnmt3b | −.781 [−1.377,−.186], .0768 | −.354 [−1.598,.891], .987 |
| Tet1 | +.181 [.041,.321], .0845 | −.127 [−.414,.160], .950 |
| Tet2 | −.099 [−.274,.075], .613 | +.351 [.021,.680], .445 |
| Tet3 | +.015 [−.081,.111], .929 | −.029 [−.230,.172], .995 |
| Slc2a3 | −.492 [−.664,−.320], 9.56×10⁻⁷ | −.369 [−.688,−.050], .351 |
| Gclm | −.551 [−.818,−.283], .00109 | −.117 [−.678,.444], .991 |
| Eomes | −1.428 [−1.630,−1.227], 9.20×10⁻⁴¹ | −.047 [−.469,.376], .997 |

Consistent Dnmt1 RNA increases in both stages and a supported common genotype effect suggest an early and persistent transcriptional response. Dnmt3a estimates are positive and modest in both stages, with a common effect around +10.7% (log₂ +.146), nominal interval [.030,.263] but q=.099. Dnmt3b is negative in both, with the common estimate suggestive and broad interaction uncertainty. Neither of these relative RNA measurements establishes increased enzyme protein/activity or locus recruitment. All direct DNMT interaction estimates have wide intervals covering zero, and Dnmt3b in particular allows substantial stage heterogeneity. A failure to detect interaction is not evidence of equal effects. Tet2 and Slc2a3 effects differ nominally across stages, but do not survive genome-wide multiple testing in this interaction model.

A notable direct interaction is Grin2c, adult-minus-early genotype log₂ difference +.581 (SE .120, q≈.0002), meaning the marked early decrease is much less evident in adult. This fits the early-specific maturation-marker pattern, while global adult RNA effects do not simply oppose normal developmental direction.

### Isoform groups across stages

Complete public transcriptome analysis confirms the long 908-aa annotated DNMT3A family dominates relative to the short 689-aa group. The long-family estimates: early +.106 SE .0967 q=.746, adult +.112 SE .0769 q=.520. Short-family mean estimated fragment counts are ~8–10 and highly uncertain. Abundance of DNMT3A1-related annotated RNA may therefore be mildly increased, with no strong isoform-specific RNA evidence. Direct adult long-family splice fragments support long-form RNA presence independently of transcript abundance assignment.

Tet3 short-family estimates remain small (early +.058 SE .079 q=.875, adult +.010 SE .0736 q=.977); full-length estimates are positive and uncertain (early +.432 SE .179 q=.156, adult +.357 SE .337 q=.705). Direct per-animal transcript TPM short/full ratio fits yield early log₂ genotype ratio difference −.370 [−.785,+.045], p=.0716; adult −.462 [−1.401,+.478], p=.290; direct genotype-by-stage ratio interaction −.043 [−1.210,+1.124], p=.938. The adult genomic splice ratio estimate +.994 had a different direction with broad CI, and the transcript model can allocate reads ambiguously among group-shared exons. Together these analyses do not establish an isoform switch. Annotated full coding transcript detection does not establish corresponding intact protein or catalytic activity.

Verification confirms all 24 outputs, identical 116,148 index transcript records, and all 48,440 GENCODE gene rows represented in each stage result. The primary models fit 22,196 early and 21,398 adult genes after total estimated count ≥10. The unadjusted normalized group mean ratio directions agree with the DESeq2 coefficient for 5,102/5,102 eligible early and 4,561/4,562 adult genes (|LFC|≥.25, baseMean≥10). The single adult Pla2g4c exception has nearly identical normalized group means (16.90 control, 16.66 mutant), a wide LFC estimate +.263 (SE .459, q=.890) and can reflect count-model weighting; it is unrelated to any mechanistic candidate. Both joint interaction vectors equal their corresponding adult and early genotype-contrast difference to <9×10⁻¹⁴ in all 23,654 nonmissing genes. See [final population/direction checks](tables/final_gene_model_verification.tsv), [interaction algebra verification](tables/joint_interaction_verification.tsv) and [verification code](verify_final_outputs.py).

Results and reproducibility:
- [Adult public stage-specific adjusted gene table](tables/salmon_adult_adjusted_genes.tsv), [unadjusted](tables/salmon_adult_unadjusted_genes.tsv)
- [Full common genotype effect](tables/salmon_joint_adjusted_common_genotype.tsv), [interaction](tables/salmon_joint_adjusted_genotype_age_interaction.tsv), [joint early estimate](tables/salmon_joint_adjusted_early_genotype.tsv), [joint adult estimate](tables/salmon_joint_adjusted_adult_genotype.tsv)
- [Complete isoform group results](tables/salmon_all_isoform_group_results.tsv), [per-animal isoform abundances](tables/salmon_isoform_abundance_per_library.tsv), [Tet3 ratio fits](tables/salmon_Tet3_ratio_models.tsv)
- [Candidate summary across all quantifications and models](tables/all_candidate_quantifications.tsv)

The quantitatively strongest conclusions are the cross-stage Dnmt1 RNA increase, robust adult/early Slc2a3 and Gclm decrease, strong Eomes decrease, and absence of evidence for a generalized adult Tet RNA decrease. The mechanistic explanations involving DNMT recruitment, TET localization, ascorbate/glutathione redox, and cell-state effects remain complementary hypotheses requiring the other molecular assays or direct tests.

## 7. Reproducing the completed work

Run from the Astra workspace root. The private activation script sets thread limits and the preverified research prefixes. Temporary output remains under this investigation's working tree.

```bash
source research/code/activate.sh
export TMPDIR="$WORK/scratch/rna"
study="$RESEARCH/investigations/rna"
rna_data=/data2/rs_256/rnaseq/mouse
mkdir -p "$TMPDIR" "$study/tables" "$study/logs" "$study/figures" "$WORK/retained/rna/reference"

"$MARINER/bin/Rscript" --vanilla "$study/export_workbooks.R" \
    "$REPOS" "$rna_data" "$study/tables"
"$PY" "$study/extract_annotation.py" "$rna_data/gencode.vM10.annotation.gtf" "$study/tables"
"$PY" "$study/map_workbook_labels.py" "$study/tables"
"$MARINER/bin/Rscript" --vanilla "$study/recover_workbook_counts.R" "$study/tables"

# Public archive metadata.
curl -fsS 'https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA1418631&result=read_run&fields=run_accession,sample_accession,sample_alias,experiment_title,library_strategy,library_source,library_layout,study_accession,first_public,fastq_bytes&format=tsv&download=true' \
    -o "$study/tables/public_bioproject_ena.tsv"
curl -fsS 'https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA1418631&result=read_run&fields=run_accession,sample_accession,experiment_title,library_strategy,fastq_ftp,fastq_bytes,read_count,base_count,fastq_md5&format=tsv&download=true' \
    | awk -F'\t' 'NR==1||$4=="RNA-Seq"' > "$study/tables/public_rnaseq_fastq.tsv"
bio_ids=$(awk -F'\t' '$4=="RNA-Seq"{a=substr($2,5); b=(b?b ",":b) a} END{print b}' "$study/tables/public_rnaseq_fastq.tsv")
curl -fsS "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=biosample&id=$bio_ids&retmode=xml" \
    -o "$study/tables/public_rnaseq_biosamples.xml"
run_ids=$(awk -F'\t' 'NR>1{b=(b?b ",":b) $1} END{print b}' "$study/tables/public_rnaseq_fastq.tsv")
curl -fsS "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=$run_ids&retmode=xml" \
    -o "$study/tables/public_rnaseq_runs.xml"
"$PY" "$study/extract_original_fastqs.py" "$study/tables/public_rnaseq_runs.xml" \
    "$study/tables/public_original_fastqs.tsv"

# Metadata-only command validates and generates the public manifest without downloads.
# The deposited XML, original FASTQ table, and source SRA-ID map are inputs.
export NCBI_SETTINGS="$WORK/scratch/rna/ncbi_settings"
"$PY" "$study/quantify_public_rna.py" \
    --metadata "$study/tables/public_rnaseq_fastq.tsv" \
    --original-metadata "$study/tables/public_original_fastqs.tsv" \
    --rna-data "$rna_data" --scratch "$WORK/scratch/rna/public_fastqs" \
    --retained "$WORK/retained/rna/public_salmon" --logs "$study/logs" \
    --manifest "$study/tables/public_rnaseq_samples.tsv" --threads 4 --manifest-only
"$PY" "$study/extract_public_metadata.py" "$study/tables/public_rnaseq_biosamples.xml" \
    "$study/tables/public_rnaseq_samples.tsv" "$study/tables/public_rnaseq_biology.tsv"
"$PY" "$study/compare_early_library_depth.py" "$study/tables"


# Additional stable-symbol crosswalk from the retained public NCBI gene_info.
curl -fsSL 'https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Mus_musculus.gene_info.gz' \
    -o "$WORK/retained/rna/reference/Mus_musculus_gene_info.gz"
"$PY" "$study/map_workbook_updated_symbols.py" "$study/tables" "$WORK/retained/rna/reference/Mus_musculus_gene_info.gz"

# Count-based adult verification and recovered workbook interactions.
export R_LIBS_USER="$WORK/retained/rna/empty_r_user"
mkdir -p "$R_LIBS_USER"
unset R_LIBS_SITE
/home/ubuntu/miniconda3/bin/conda run --no-capture-output -n R_env Rscript --vanilla \
    "$study/reanalyze_te.R" "$rna_data" "$study/tables"
/home/ubuntu/miniconda3/bin/conda run --no-capture-output -n R_env Rscript --vanilla \
    "$study/te_age_adjusted.R" "$rna_data" "$study/tables"
/home/ubuntu/miniconda3/bin/conda run --no-capture-output -n R_env Rscript --vanilla \
    "$study/recovered_interaction.R" "$study/tables"
"$MARINER/bin/Rscript" --vanilla "$study/match_libraries.R" "$study/tables"
"$PY" "$study/workbook_sex_correspondence.py" "$study/tables"
"$PY" "$study/audit_release_coverage.py" "$study/tables"
/home/ubuntu/miniconda3/bin/conda run --no-capture-output -n R_env Rscript --vanilla \
    "$study/early_workbook_covariate_refit.R" "$study/tables"
"$PY" "$study/tet_regulator_candidate_summary.py" "$study/tables"
"$PY" "$study/bap1_exon_junctions.py" "$rna_data" "$study/tables"
"$PY" "$study/dnmt3a_isoform_junctions.py" "$rna_data" "$study/tables"
"$MARINER/bin/Rscript" --vanilla "$study/dnmt3a_junction_summary.R" "$study/tables"
"$PY" "$study/tet_isoform_junctions.py" "$rna_data" "$study/tables"
"$MARINER/bin/Rscript" --vanilla "$study/tet_isoform_summary.R" "$study/tables"
"$PY" "$study/adult_candidate_robustness.py" "$study/tables"
"$PY" "$study/adult_original_alignment_qc.py" "$rna_data" "$study/tables"
"$PY" "$study/adult_targeted_gene_body_counts.py" "$rna_data" "$study/tables"
"$MARINER/bin/Rscript" --vanilla "$study/adult_targeted_gene_body_summary.R" "$study/tables"
export MPLCONFIGDIR="$WORK/scratch/rna/mpl"
"$PY" "$study/plot_core.py" "$study/tables" "$study/figures"
"$PY" "$study/plot_adult_candidate_pairs.py" "$study/tables" "$study/figures"
```

The long-running public quantification stage is reproduced by running the same quantify_public_rna.py command above without --manifest-only. It was executed in disjoint explicit accession batches with validated output skipping after interruptions. Two driver interruptions occurred: during a direct early FASTQ download, recovered with byte-resumed MD5-verified download; and during mapping of the deepest early sample, whose partial Salmon output was preserved in disposable scratch and whose fully validated pairs were reprocessed. The final outputs were validated. All 24 final quantifications are verified. The following commands reproduce the final RNA models after their complete quant.sf files exist:

    /home/ubuntu/miniconda3/bin/conda run --no-capture-output -n cleave Rscript --vanilla "$study/analyze_salmon.R" "$study/tables" "$WORK/retained/rna/public_salmon" p12
    /home/ubuntu/miniconda3/bin/conda run --no-capture-output -n cleave Rscript --vanilla "$study/analyze_salmon.R" "$study/tables" "$WORK/retained/rna/public_salmon" all
    /home/ubuntu/miniconda3/bin/conda run --no-capture-output -n cleave Rscript --vanilla "$study/salmon_isoform_groups.R" "$study/tables" "$WORK/retained/rna/public_salmon" all
    "$MARINER/bin/Rscript" --vanilla "$study/isoform_group_ratios.R" "$study/tables"
    "$MARINER/bin/Rscript" --vanilla "$study/match_early_libraries.R" "$study/tables"
    "$PY" "$study/verify_salmon_library_identity.py" "$study/tables"
    "$PY" "$study/public_salmon_qc.py" "$study/tables" "$WORK/retained/rna/public_salmon"
    "$MARINER/bin/Rscript" --vanilla "$study/public_mapping_qc_summary.R" "$study/tables"
    "$PY" "$study/salmon_candidate_comparison.py" "$study/tables"
    "$PY" "$study/plot_salmon_candidate_validation.py" "$study/tables" "$study/figures"

 The public quantification stage can operate independently of the TE and workbook fits. In the executed analysis, its manifest was generated early and then the other fits ran while reads were being processed. `logs/` contains stdout/stderr, package versions, validation and execution results. The SRA data retrieval initially attempted ENA FTP HTTPS (connection refused or timeout), followed by verified public SRA normalized-object conversion (functional but slow). I then found public S3 original-file links in the NCBI run XML, allowing direct checksummed FASTQ retrieval for eight early libraries. Two early accessions lack an exposed original-file URL and are handled using the validated SRA normalized archive conversion. Adult original raw SRA-converted FASTQs are already locally available.

## 8. Integration inputs

For parent research integration:
- [Adult workbook genes](tables/adult_genes.tsv), [early methylation genes](tables/p12_early_modality_genes.tsv), [early TAD genes](tables/p12_tads_genes.tsv), [young versus adult controls](tables/young_vs_adult_ctrl_genes.tsv). Complete released sheets with statistics, replicate normalized values, mean and 95% interval, and unambiguous GENCODE vM10 symbol match where available. For mixed-label mapping including original Ensembl-like labels, use the [crosswalk](tables/workbook_gene_label_annotation.tsv).
- [Adult TE genes](tables/adult_te_genes.tsv) and [age/sex adjusted adult TE genes](tables/adult_te_age_sex_adjusted_genes.tsv). Complete original GENCODE gene feature table with versioned IDs, unversioned IDs, mm10 BED coordinates and strand. The first includes integer raw and normalized counts. In both, unmodeled genes have NA statistical columns.
- [GENCODE vM10 annotation with BED coordinates](tables/gencode_vM10_genes_bed_coordinates.tsv) and [transcript-to-gene mapping](tables/gencode_vM10_transcript_gene.tsv).
- [Early methylation versus early TAD coefficients](tables/p12_workbook_gene_comparison.tsv), [shared-library audit](tables/p12_shared_library_audit.tsv), and inferred count-grid audits.
