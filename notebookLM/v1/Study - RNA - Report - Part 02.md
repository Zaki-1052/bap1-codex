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
