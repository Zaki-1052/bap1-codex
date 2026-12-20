# Study - RNA - Overview

# Nuclear RNA investigation

Primary questions: Does Bap1 loss decrease Tet expression, do Dnmt genes change, how reliable are the historical RNA contrasts, and can developmental or cellular-state alternatives explain relative RNA changes?

**Status:** Historical workbook audit, adult raw TE counts reproduction, metadata identity, adult strand-aware genomic counts, cell marker and developmental alignment analyses complete. Independent public exon-transcriptome Salmon quantification and validation of all 24 public RNA libraries complete, including stage-specific and adjusted joint genotype/age models. All public read-pair counts match processed counts and all libraries infer ISR. Historical early 9-library and 8-library sensitivities remain preserved and explicitly partial. All worker processes exited normally after final validation. See [checkpoint](checkpoint.md) for execution history, recovery guidance and scientific conclusions.

## Main findings

- Adult Tet1 modestly increases, Tet2 approximately increases or stays stable, Tet3 stays near zero. The historical workbook, adult TE/targeted count analysis, and public transcriptome quantification over the same libraries contradict a broad adult Tet RNA decrease.
- Adult Dnmt1 (+.34 log2) and Dnmt3a (+.15) have positive matched RNA differences in every 7/7 comparisons. Dnmt3b is consistently negative (~−1 log2) from sparse expression. All three missing from historical workbook but present in the original adult integer count analysis. Direct stranded gene-body fragment sensitivity corroborates these directions. Full early Salmon estimates are directionally comparable: Dnmt1 +.361 q=.00380, Dnmt3a +.124 q=.495, Dnmt3b −.640 q=.377. Adult Salmon +.316 q=.00388, Dnmt3a +.153 q=.378, Dnmt3b −.921 q=.229. Joint metadata-adjusted common genotype effect Dnmt1 +.331 q9.0e−8. This RNA increase is supported across ages; Dnmt3a remains a modest positive estimate and Dnmt3b negative with uncertainty.
- Slc2a3 decreases robustly. Adult Slc23a1 true sense RNA practically undetectable (only 3 sense fragments across 14 libraries; 3,878 antisense fragments, mostly at Paip2 overlap). Slc23a2 substantial sense RNA unchanged/slightly positive. Gclm also decreases at both ages, a redox/cofactor mechanism candidate that needs direct measurements.
- Adult floxed Bap1 exons 6–12 depleted in all mutants, exon5→13 splice junction detected in 7/7 mutants and 0/7 controls. Distinct RNA locus evidence of deletion.
- Public metadata revise approximate cohort ages: early P11/P12 and adult P50–P126, with adult age/sex/date strata balanced. The deposited early cohort is verified by full independent expression fingerprints to match the TAD workbook version with old mut3, rather than alternate early-modality mut6.
- Early RNA markers are consistent with reduced mature granule-associated transcription and increased cycling/precursor activity. Adult broad independent sorted-nucleus granule signature largely stable, qualifying targeted marker decreases. This is evidence of relative RNA marker patterns, not measured cell fractions.
- Genome-wide adult mutant RNA only weakly opposes normal control maturation when distinct adult controls build each effect. Some adult-up genes do oppose development. A broad adult transcriptional delay is insufficient as sole explanation.

## Read these first

- [Complete scientific report](REPORT.md)
- [Cell identity and maturation-marker analyses](COMPOSITION.md)
- [Adult genotype versus normal developmental RNA](DEVELOPMENTAL_ALIGNMENT.md)
- [Adult Bap1 deletion RNA figure](figures/bap1_deletion_rna.png)
- [Candidate gene comparison figure](figures/salmon_candidate_validation.png)
- [Individual adult genotype RNA differences](figures/adult_candidate_pair_robustness.png)
- [Early/adult marker signature comparison](figures/cell_marker_scores.png)
- [Disjoint-control developmental association figure](figures/rna_developmental_alignment.png)

## Integration inputs

- [Adult historical genotype effects](tables/adult_genes.tsv)
- [Early TAD genotype effects](tables/p12_tads_genes.tsv)
- [Early alternate methylation-workbook genotype effects](tables/p12_early_modality_genes.tsv)
- [Full public adult sex/age/date-adjusted independent quantification](tables/salmon_adult_adjusted_genes.tsv), [unadjusted](tables/salmon_adult_unadjusted_genes.tsv)
- [Joint metadata-adjusted common genotype effect](tables/salmon_joint_adjusted_common_genotype.tsv), [direct genotype-by-age interaction](tables/salmon_joint_adjusted_genotype_age_interaction.tsv)
- [All candidate quantification comparison](tables/all_candidate_quantifications.tsv), [public read-mapping/library QC](tables/public_salmon_qc.tsv)
- [Control age contrast](tables/young_vs_adult_ctrl_genes.tsv) positive young/adult
- [Updated stable Ensembl mapping for original mixed workbook labels](tables/workbook_gene_label_annotation_updated_symbols.tsv). Exclude conflicting, ambiguous, duplicate mapped IDs.
- [Adult full TE gene count results with genomic coordinates/strand/IDs](tables/adult_te_genes.tsv), [metadata-adjusted adult TE results](tables/adult_te_age_sex_adjusted_genes.tsv)
- [Complete early sex/age-adjusted independent quantification](tables/salmon_p12_adjusted_genes.tsv), [unadjusted](tables/salmon_p12_unadjusted_genes.tsv), [early original-only 8-library adjusted independent quantification](tables/salmon_p12_original_only_adjusted_genes.tsv), [early 9-library no-largest sensitivity](tables/salmon_p12_no_largest_adjusted_genes.tsv) — the two latter are sensitivity subsets.
- [GENCODE vM10 mm10 BED gene coordinates](tables/gencode_vM10_genes_bed_coordinates.tsv)
- [Verified adult public sample identity mapping](tables/adult_workbook_te_library_matches.tsv), [public biological metadata](tables/public_rnaseq_biology.tsv)
- [Gene-level adult developmental alignment stability across splits](tables/rna_developmental_alignment_gene_effects_updated_symbols.tsv)
- [Adult targeted strand-aware body/exon counts](tables/adult_targeted_gene_body_counts.tsv), [TET regulators and redox candidate effects](tables/tet_regulator_candidate_effects.tsv)

All lab RNA sources originate from bulk cerebellar nuclear preparations. External reference sorted-nucleus datasets support marker interpretation. Exon-compatible nuclear RNA may include precursor fragments, while a diagnostic junction establishes local splicing only. Workbook versus TE versus public Salmon quantification overlap in animals. They are computational sensitivity analyses, not independent cohort replication. The reports document precise methods and uncertainty. Input-source hash tables and small public metadata/reference results are preserved in tables; larger public RNA quantification outputs and reference inputs live under work/retained/rna.


---

# Study - RNA - Developmental Alignment

# Adult genotype RNA versus normal developmental RNA changes

Genome-wide relative nuclear RNA changes in adult Bap1 mutants show **little alignment with a general delay of normal transcriptional maturation**. A weak negative association remains after avoiding shared adult controls. The direction is more evident among the adult upregulated genes than among downregulated genes. This does not exclude a biologically coherent subset of delayed neuronal maturation, and it is compatible with the marker-specific early maturation signal described in [COMPOSITION.md](COMPOSITION.md).

![Developmental transcriptome relation](figures/rna_developmental_alignment.png)

## Question and design

If mutant transcription broadly resembles an earlier stage, a gene that increases during normal development should tend to decrease after Bap1 loss in adult, and vice versa. Define development D = log₂(adult control / early control), genotype G = log₂(adult mutant / adult control). The naive correlation between these quantities is mechanically biased toward anti-correlation because the same adult control observations enter D and G with opposite signs. Sampling variability in those controls can produce this apparent biological signal.

I use 35 exhaustive splits of the seven adult control libraries into three controls to estimate D and four disjoint controls to estimate G. Each of the four genotype-contrast controls is matched to a mutant with the same recorded age, sex, collection and birth dates. Public sample identifiers supply these matched metadata groups but do not prove litter pairing. The remaining five young control libraries estimate the early end of D and never enter the adult genotype effect. This design reduces the shared-sample artifact. It is still an analysis of two developmental cohorts and requires attention to cross-stage composition, batch and sample-age structure. The splits are sensitivity estimates over the same animals, not independent replications.

The inputs are the reconstructed integer count grids for the historical workbook rows (verified in [REPORT.md](REPORT.md)) and the joint-stage DESeq2 size factors fit on shared features. I calculate per-library log₂(normalized count+1), averaging library values within each group, so effects are relative geometric-mean RNA abundance. I restrict to uniquely mapped autosomal GENCODE vM10 genes to minimize annotation ambiguity and sex-chromosome confounding. A gene's mean normalized count must exceed a fixed threshold in both age control groups (10, 50 or 100, with 50 the principal specification). The two early releases contain the same underlying control libraries, but their released gene sets and joint-stage size factors differ slightly. The original data were generated as nuclear RNA-seq, so RNA maturation signatures could reflect cell state, representation or RNA processing.

For every split, I calculate Pearson and Spearman correlation, the linear slope of G on D, and the direction/size fractions with predefined thresholds |D|≥0.5, |G|≥0.5, and G near zero (|G|<0.1). The gene-level threshold is exploratory, not a declaration of differential-expression significance. For spatial uncertainty, each 5-Mb genomic block is resampled with replacement jointly across all 35 splits, using the same block weights for each split. This measures approximate genomic variation in the average cross-fit correlation and slope conditional on the sampled animals. It does not establish population-level precision for all Bap1 mutant animals.

## Results

### Global association

Principal threshold normalized control mean ≥50:

| Early source | Genes | Naive Pearson r | Median cross-fit Pearson r (range) | Median cross-fit Spearman ρ (range) | Median G/D slope |
|---|---:|---:|---:|---:|---:|
| TAD release | 9,318 | −.064 | −.045 [−.088,−.002] | −.012 [−.105,+.065] | −.019 |
| Alternate release | 9,331 | −.063 | −.043 [−.086,+.0003] | −.012 [−.105,+.064] | −.018 |

The genomic block bootstrap 95% percentile intervals for the mean cross-fit Pearson correlation are [−.070,−.013] and [−.069,−.011], respectively. The slope intervals are [−.029,−.005] and [−.029,−.005]. Direction and magnitude are similar across minimum control mean thresholds 10, 50 and 100. Even where genome-wide association is detectable conditionally on these measured animals, the correlation and slope are very small.

At the TAD threshold of 50, there is a median 1,815 genes per split with D≥0.5 and 1,971 with D≤−0.5. The median proportions with an opposite-signed genotype effect of any size are 48.5% and 52.3%, respectively. Requiring opposite genotype magnitude ≥0.25 reduces these to 18.4% and 14.3%. The median signed genotype effect in the predicted opposite direction is near zero in both groups. The alternate release yields essentially the same fractions.

### Direction-specific subsets

Using independent split estimates and selecting mutant genotype effects at least 0.5 log₂ in magnitude:

| TAD release | Median genes per split | Median fraction strongly opposes normal development | Median fraction strongly matches development |
|---|---:|---:|---:|
| Adult mutant increase | 190 | 40.2% | 22.2% |
| Adult mutant decrease | 534 | 27.5% | 27.9% |

The alternate early release has median 191 adult-up genes (40.0% opposite, 22.5% matching) and 539 adult-down genes (27.2% opposite, 28.3% matching). The denominator is the selected genotype-up or genotype-down gene group within each split. Other genes have normal developmental |D|<0.5. For context, among genes with |G|<0.1 there are median 3,783 genes per TAD split, of which 16.4% are strongly development-up and 18.6% development-down. These conditional fractions are descriptive and are affected by expression, gene-specific variability and stage measurement reliability. They motivate focusing on a specific subset of genes normally decreasing during maturation that is elevated in adult mutants, rather than a general reversal of mature expression.

Across the 35 TAD-release splits, 55 genes consistently (≥80% of splits) show the large genotype-up/development-down pattern and 100 show large genotype-down/development-up. Similarly, 25 and 91 genes consistently show genotype-up/development-up and genotype-down/development-down. The robust delayed-development subset includes Barhl1, Cntnap5a and Nkain3 (genotype up, development down) and Bdnf, Hdac11, Ldlrad3, Ano3 and Gpr176 (genotype down, development up). Other strongly perturbed genes follow rather than oppose developmental changes, including Scn1a, Kcnb1 and Erbb4. These are candidate subsets selected during an exploratory analysis; their gene lists should be examined alongside specific chromatin and methylation evidence rather than treated as universal indicators of maturation.

All per-split statistics and exact denominators are in [rna_developmental_alignment_crossfit.tsv](tables/rna_developmental_alignment_crossfit.tsv). Per-gene full-data effects and the proportion of splits satisfying each directional pattern are in [rna_developmental_alignment_gene_effects.tsv](tables/rna_developmental_alignment_gene_effects.tsv). The full-data gene values share adult controls and should not be used alone to estimate anti-correlation. Conditional genomic bootstrap samples are in [rna_developmental_alignment_block_bootstrap.tsv](tables/rna_developmental_alignment_block_bootstrap.tsv).

## Reproduction and pending work

    source research/code/activate.sh
    export TMPDIR="$WORK/scratch/rna" MPLCONFIGDIR="$WORK/scratch/rna/mpl"
    study="$RESEARCH/investigations/rna"
    "$PY" "$study/developmental_alignment.py" "$study/tables"
    "$PY" "$study/plot_developmental_alignment.py" "$study/tables" "$study/figures"

When the complete public Salmon cohort fit is available, the script will also use the joint model's gene length/library normalized count table and test replication across quantification methods. That is an independent computational test using the same underlying animals. The currently available workbook results are stable across the two historical young versions, which share identical controls.


### Updated symbol mapping sensitivity

The subsequently generated NCBI stable-ID crosswalk resolves updated mouse gene symbols, raising the principal threshold-50 gene count from 9,318 to 9,819 in the TAD version and 9,331 to 9,832 in the alternate version. The repeated 35 cross-fits give median Pearson r=−.0483 and −.0472, Spearman ρ=−.0141 and −.0143, slopes −.0201 and −.0192. The genome-wide conclusion is stable to this expanded annotation. Outputs with suffix _updated_symbols preserve this analysis independently; rerun with the --updated-symbols flag.

## Independent all-stage public RNA result

The complete public Salmon 24-library cohort with joint-stage transcript length/library normalized counts allows the same 35 disjoint-control comparisons across 10,609 uniquely mapped autosomal genes expressed ≥50 normalized counts in both stage controls. The naive shared-adult-control Pearson correlation is −.091. Median cross-fit Pearson r is −.037 (range −.147,+.064), median Spearman −.015 (−.150,+.116), linear slope −.015. A conditional 5-Mb genomic block bootstrap of the mean across splits gives Pearson percentile interval [−.0793,+.0020] and slope [−.0323,+.0006]. Thus there is extremely weak genome-wide opposition after eliminating the shared-control artifact, consistent with the workbook sensitivity; the independent-count genomic interval includes zero.

The median normal-development-opposing fractions among strong adult genotype increases (median 262 genes/split) and decreases (median 602 genes/split) are 38.9% and 24.0%. The median development-concordant fractions are 19.2% and 33.5%, respectively. Remaining genes have |D|<.5. Both workbook versions and the independent public quantification therefore support a relatively small, directional adult-up subset that opposes normal maturation, with near-zero global rank correlation. The broad weak alignment coexists with much stronger early maturity/cycling-specific RNA marker changes and direct Grin2c genotype-by-age interaction. The available observations support selective developmental changes rather than a single global maturation-delay interpretation.

The final [cross-fit statistics](tables/rna_developmental_alignment_crossfit_updated_symbols.tsv), [block bootstrap](tables/rna_developmental_alignment_block_bootstrap_updated_symbols.tsv), [gene data and subset stability](tables/rna_developmental_alignment_gene_effects_updated_symbols.tsv) and figure now include the fully independently quantified public RNA libraries.
