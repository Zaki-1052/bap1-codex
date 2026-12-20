# Cell-identity and maturation RNA markers

## What the released data suggest

**Bulk relative granule-lineage RNA abundance is lower in adult mutants.** Mature granule and granule-lineage marker scores decrease in the adult workbook and in independent TEtranscripts counting of the same RNA libraries. Broad non-target cell markers show small and imprecise changes. The pattern could reflect altered transcription within target granule neurons, changes in how different nuclei are represented, or both. The results do not identify cell fractions. 'Mature granule markers' denotes markers of the mature granule neuronal identity, not a claim that every sequenced nuclear RNA fragment belongs to a mature fully spliced transcript.

**Early granule maturation markers trend down and proliferation/precursor markers trend up.** The two early workbook versions show this same pattern, with substantial uncertainty and partial marker coverage. These data motivate a developmental state interpretation but cannot establish developmental delay or a difference in cell numbers. The early cohort has a sex imbalance (controls 1/5 female, mutants 3/5 female). RNA-derived sex markers and read-depth correspondence strongly support the public TAD workbook mapping. A provisional sex/collection-day adjustment strengthens the precursor/cycling increase and mature-marker decrease. Exact expression fingerprints from the ongoing independent quantification will further verify that mapping.

**Eomes is strongly reduced in both ages.** This is a candidate affecting the broader Math1 lineage. The cerebellar unipolar brush cell (UBC) marker Eomes/Tbr2 decreases consistently, while several other UBC-associated genes have mixed changes. UBCs arise from rhombic lip progenitors and Tbr2-positive UBC development depends on Math1. A change in the UBC transcriptional program or representation is therefore biologically plausible in this experiment, depending on the precise Cre lineage. The mixed marker effects do not demonstrate reduced UBC abundance.

The direct candidate-marker conditioning analyses preserve the main adult conclusions regarding Tet expression, Dnmt1, Dnmt3a and Slc2a3. Dnmt3b's decrease is attenuated under conditioning and becomes imprecise. Marker conditioning is an exploratory sensitivity analysis because these marker genes may themselves respond to Bap1 loss.

![Cell identity scores](figures/cell_marker_scores.png)

## Method

Before examining these RNA marker results I assembled a fixed panel of 55 marker genes assigned to broad cell-type or maturation classes, using established markers from the adult mouse cerebellar single-nucleus atlas, developmental cerebellar atlases and common cell lineage markers. Exact names and source notes are in [cell_marker_panels.tsv](tables/cell_marker_panels.tsv). The adult atlas's canonical Figure 1 marker gene plotting code is archived in the public [MacoskoLab notebook](https://github.com/MacoskoLab/cerebellum-atlas-analysis/blob/master/main_figures/cb_figure1.Rmd). I inspected the notebook source. Direct supplementary workbook retrieval failed from the PMC HTML interstitial and Europe PMC timeout. I therefore used the published canonical marker descriptions, available figure code and separate supporting studies. The atlas's complete supplementary marker list is not the source of these panel membership definitions.

The source normalized count matrices are the established adult workbook, adult TEtranscripts gene counts with DESeq2 sample size factors, and both young workbook versions. Given the incomplete historical workbook feature sets, each panel includes genes present in that source with mean normalized count ≥10 and detection in at least half of its libraries. This fixed detectability rule reduces noise from sparsely observed features, and every tested gene, including excluded/NA observations, is preserved in [cell_marker_gene_counts.tsv](tables/cell_marker_gene_counts.tsv). For each library and panel I calculate log₂(normalized count + 1) per gene, center each gene across the complete study-stage source, and average the remaining marker values with equal gene weights. A genotype coefficient is therefore the difference in average log₂ marker abundance, not a fold change in cell number or a proportion.

The broad non-target proxy is an equal-weighted mean of available multi-gene Purkinje, astrocyte, oligodendrocyte, OPC, microglia, vascular and inhibitory panels. The relative score subtracts the granule-lineage marker score. Each source-specific panel contains its own eligible genes. Because historical workbooks are filtered, comparisons of magnitude across quantification implementations should be qualified by marker membership. The RNA marker gene and score tables document these differences.

The unadjusted model is an animal-level linear regression of each score on genotype. Adult adjusted fits add the joint public metadata stratum (age, sex, birth and collection). Historical early genotype-only results are augmented by models using RNA-derived sex in both releases and provisional public age/collection day in the TAD workbook. The latter assignment has support from sex markers, order and depth ratios but awaits independent expression fingerprints. For the public transcriptome quantification, the same script can add age and sex in P11/P12 and metadata strata in adult. BH correction covers all tested marker panels separately for each source/model. Leave-one-library-out effect ranges are preserved for unadjusted fits. Counts, marker membership, all effects and CIs are in [cell_marker_panel_sensitivity.tsv](tables/cell_marker_panel_sensitivity.tsv), with the individual rows in [cell_marker_scores_per_sample.tsv](tables/cell_marker_scores_per_sample.tsv).

The implementation is [cell_marker_sensitivity.R](cell_marker_sensitivity.R), which operates on the generated RNA tables. The panel choice is exploratory and tailored to the scientific question. There is no per-gene independence assumption because each marker score is calculated at the animal level.

## Adult observations

Age/sex/collection-stratified effects and 95% confidence intervals:

| Panel | Adult TE counts (log₂ score difference) | Adult workbook (log₂ score difference) |
|---|---:|---:|
| Granule mature | −0.131 [−0.220,−0.042], q=.048 (4 markers) | −0.159 [−0.261,−0.057], q=.028 (3) |
| Granule lineage | −0.209 [−0.273,−0.145], q≈.001 (5) | −0.315 [−0.392,−0.238], q<.001 (3) |
| Broad non-target | +0.045 [−0.111,+0.201], q=.653 (26) | +0.106 [+0.001,+0.212], q=.162 (23) |
| Non-target minus granule lineage | +0.254 [+0.115,+0.393], q=.020 | +0.421 [+0.295,+0.547], q<.001 |
| Non-target minus granule mature | +0.176 [+0.018,+0.334], q=.132 | +0.266 [+0.100,+0.432], q=.028 |
| Unipolar brush (Eomes only) | −1.343 [−1.780,−0.906], q≈.001 | −1.315 [−1.760,−0.870], q≈.001 |

Purkinje marker estimates are slightly negative in both sources (−.140 and −.131). Astrocyte, oligodendrocyte, OPC and microglia estimates are modestly positive (adult TE microglia +.229, CI −.166,+.624). None of these specific non-granule panels meets q<.05. Thus a major generalized relative enrichment of non-target nuclei is not demonstrable through these marker scores, although some changes could be biologically important at this sample size.

Among individual granule markers the TE age-adjusted data are not uniformly decreased: Gabra6 +.040 (q=.866), Neurod1 +.014 (q=.972), Cbln3 −.319, Zic1 −.413, Zic2 −.261 and Pax6 −.230 (latter four q<.005). Cbln1 and Cdh15 estimates are modest and uncertain. The differences among granule marker genes argue that a single uniform dilution factor is inadequate to describe the adult pattern. Granule-lineage state regulation is one plausible explanation; different RNA capture across subpopulations could also contribute.

Nuclear RNA deletion-ratio correlations within only seven mutant libraries are exploratory. The non-target-minus-granule-lineage score has r=−.068 with residual targeted-exon depth ratio (p=.885). Granule-lineage score alone has r=−.856 (p=.014, nominal), whereas broad non-target score is also negative (r=−.474, p=.282). This is not the coherent positive relative non-target signal predicted if residual Bap1 intact-exon RNA is simply proportional to contamination. The ratio itself also depends on recombination, Bap1 transcription and splicing. Therefore this small within-mutant correlation analysis cannot establish why some samples retain more floxed-exon RNA. See [within_mutant_marker_deletion_ratio.tsv](tables/within_mutant_marker_deletion_ratio.tsv).

### Candidate robustness under marker-score conditioning

Adult TE animal-level log₂(normalized count+1) model estimates, controlling age/sex/date strata, with and without additionally controlling the non-target-minus-granule-lineage score:

| Candidate | Metadata only, log₂ effect | Plus marker score, log₂ effect | Plus marker score nominal p |
|---|---:|---:|---:|
| Tet1 | +.147 | +.211 | .103 |
| Tet2 | +.057 | +.235 | .166 |
| Tet3 | −.005 | −.022 | .841 |
| Dnmt1 | +.340 | +.375 | .022 |
| Dnmt3a | +.156 | +.141 | .084 |
| Dnmt3b | −.946 | −.592 | .185 |
| Slc2a3 | −.593 | −.877 | .001 |
| Slc23a2 | +.097 | −.033 | .779 |

The model fits target expression itself; it is not a reimplementation of genome-wide DESeq2. It uses a targeted continuous marker-score covariate estimated from the same animal and an ordinary log-count linear regression. Effect stability of Dnmt1, Dnmt3a and Slc2a3 supports those particular RNA observations under this marker specification. The Dnmt3b estimate is more dependent on conditioning. Limited precision precludes distinguishing granule-specific biology from contamination for Dnmt3b. These are nominal targeted p-values. Conditioning on a genotype-dependent marker can also remove part of the biological genotype effect or induce bias, so the primary genotype comparisons remain the metadata-adjusted counts and original unadjusted release. The full table is [candidate_cell_marker_sensitivity.tsv](tables/candidate_cell_marker_sensitivity.tsv).

## Early observations

The early TAD workbook's mature granule marker estimate is −.498 [−1.303,+.307] and the alternate workbook's estimate is −.706 [−1.470,+.057]. Precursor-marker values trend up (+.521, +.720) and cycling markers trend up (+.536 and +.633). Both young versions show near-zero granule-lineage marker differences (−.053 and −.073). These panel estimates are uncertain (all marker-panel q≥.288 except Eomes, details in table). The early genotype difference in maturity and cycling is compatible with a developmental state shift. Exact P11 versus P12 and sex-adjusted results need public cohort correspondence.

### Early covariate-adjusted sensitivity

The independently inferred sex from four expressed Y genes and public read-depth correspondence strongly support the ordered TAD workbook/public sample mapping. Public P11/P12 status is equivalent to the two collection days, so including age also adjusts for their shared date effect. The TAD sex+age model gives mature granule score −.522 [−.756,−.287], q=.008; granule progenitor +.556 [+.184,+.928], q=.042; cycling +.445 [+.244,+.647], q=.008. Granule-lineage score remains small (−.102, q=.553) and broad non-target score +.077, q=.499. Reduction in mature markers and elevation in cycling/progenitor markers survive this measured-covariate sensitivity and become more precise. The early alternate sex-only analysis preserves directions but has broad CIs. It lacks a justified age assignment for the alternate mutant. These adjusted marker results lend greater weight to a developmental state hypothesis in the early cohort while respecting the provisional TAD correspondence.

An independent DESeq2 sex+age refit of the visible TAD count grid estimates Grin2c −.809, q=7.85×10⁻⁹; Gli2 +.471, q=.0279; Mki67 +.489, q=.000303; Top2a +.433, q=.00227; Cdk1 +.433, q=.0181. Gabra6 is near zero (−.009, q=.983). This collection of affected markers supports a state-specific change rather than uniform granule transcript dilution. Cycling markers need not originate solely from granule progenitors. It remains uncertain how much is due to cell state, cell numbers and selective capture. The allele-targeted developmental question could be investigated with histology or lineage-resolved RNA measurements.

## Eomes/UBC signal and follow-up

I pursued Eomes after the marker score revealed the strongest single class marker effect. This follow-up is explicitly post hoc. Eomes is a canonical UBC marker in adult mouse cerebellum. UBCs and cerebellar granule neurons both derive from the Atoh1-expressing rhombic lip, and Math1-dependent UBC production is demonstrated by tracing and perturbation [Englund et al. 2006, PMID 16957075](https://pubmed.ncbi.nlm.nih.gov/16957075/). Eomes loss can disrupt UBC migration and differentiation [Unipolar brush cell differentiation and migration, 2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC7820753/). Therefore Eomes repression could have its own developmental consequences if it occurs within this lineage.

Gene-level metrics:

| Gene | Adult workbook | Adult TE, adjusted | Early TAD |
|---|---:|---:|---:|
| Eomes | −1.241 | −1.314 | −1.251 |
| Hcrtr2 | +1.293 | +1.421 | −0.189 |
| Plcb4 | +0.299 | +0.455 | −0.073 |
| Kirrel3 | −0.056 | −0.020 | −0.512 |
| Lmx1a | −0.225 | −0.240 | −0.269 |
| Rasgrf1 | −0.398 | −0.391 | −0.876 |
| Gprin3 | −1.374 | −1.203 | −0.748 |
| Galntl6 | −0.783 | −0.833 | −1.557 |
| Chrm3 | +1.466 | +1.467 | −0.081 |

The specific UBC markers are a mixed pattern. The recent cross-species developmental cerebellar atlas describes an EOMES-low HCRTR2-positive UBC population, verified in mouse P7 by immunohistochemistry [Cellular development and evolution of the mammalian cerebellum, Nature 2023](https://www.nature.com/articles/s41586-023-06884-x). Adult Eomes decrease and Hcrtr2 increase make a lineage-state hypothesis interesting, but Hcrtr2 has low adult expression (TE baseMean 10.84) and genes involved in UBC subtype identity may also be expressed in additional cerebellar or brain populations. The bulk observations do not demonstrate a subtype shift. Eomes is enriched in posterior lobules according to Kozareva 2021, so sampling regional composition is another plausible explanation. Contrasting regional granule markers Rasgrf1, Gprin3 and Galntl6 (anterior/posterior/nodulus in the atlas) all decrease, while Chrm3 increases in adults, giving no simple uniform regional composition explanation. See [followup_ubc_regional_gene_effects.tsv](tables/followup_ubc_regional_gene_effects.tsv).

A well-defined next prediction for the parent integration: assess whether Eomes and these other Rhombic Lip/UBC-associated transcriptional regulators show local H2AK119ub/methylation/accessibility changes consistent with direct locus regulation, and whether comparable patterns appear in other UBC-enriched genes versus ubiquitous genes. The independent proof of cell abundance or cell-specific expression would require composition measurement, appropriate spatial staining or lineage-labeled transcriptomics.

## Sources and reproduction

Source basis for panel membership includes the adult cerebellar atlas [Kozareva et al., Nature 2021, DOI 10.1038/s41586-021-03220-z](https://pmc.ncbi.nlm.nih.gov/articles/PMC8494635/), mature-granule marker Gabra6 developmental experiments [eLife 2021](https://elifesciences.org/articles/68045), developmental cerebellar cell identity and markers [Developmental and evolutionary dynamics of cis-regulatory elements in mouse cerebellar cells, 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC7611596/), granule/Purkinje/glial marker comparisons [Species and cell-type properties, eLife 2018](https://pmc.ncbi.nlm.nih.gov/articles/PMC6188473/), [early cerebellar development atlas](https://pmc.ncbi.nlm.nih.gov/articles/PMC6675628/) and [in situ late cerebellar differentiation markers](https://pmc.ncbi.nlm.nih.gov/articles/PMC387239/). These genes are RNA markers and vary in specificity. Several were intentionally grouped as broad lineage markers.

Run from Astra workspace root after activating shared verified prefixes:

    source research/code/activate.sh
    export TMPDIR="$WORK/scratch/rna" MPLCONFIGDIR="$WORK/scratch/rna/mpl"
    study="$RESEARCH/investigations/rna"
    "$MARINER/bin/Rscript" --vanilla "$study/cell_marker_sensitivity.R" "$study/tables"
    "$PY" "$study/followup_marker_genes.py" "$study/tables"
    "$PY" "$study/plot_cell_markers.py" "$study/tables" "$study/figures"

The scripts also read the independently quantified Salmon normalized tables when those exist. The report above describes the workbooks and adult TE results available at this point. The full early public quantification is now complete; the adult independent quantification remains in progress.


## Independent sorted-nucleus reference marker signatures

![External reference signature comparison](figures/reference_signature_validation.png)

To avoid relying exclusively on the targeted marker panels, I obtained the actual published adult mouse cerebellar sorted-nuclei whole-gene count table and specificity-index ranking from [Xu et al., eLife 2018, DOI 10.7554/eLife.37551](https://elifesciences.org/articles/37551), GSE101918. The public dataset uses sorted nuclei, cDNA amplification with Nugen Ovation RNAseq V2, STAR and RefSeq whole-gene featureCounts; this differs from our lab's library preparation and TEtranscripts annotation. The reference's six complete antibody-sorted cell classes (Granule, Purkinje, Basket, Astrocyte, Oligo, OPC) have 2–3 reference samples each. Reference data and Figure 1 source code are at [the authors' repository](https://github.com/xu-xiao/non_transgenic_cell_type_profiling), specifically data/mouse_gfp_antibody_wg_counts.txt, output/si_mouse.txt and R/figure_1_main.Rmd. The downloaded files are preserved under work/retained/rna/reference. Their independently published specificity ranks define the top 50, 100 and 200 candidate genes per cell type without consultation of our results. The same detectability and sample-level log2 score model as above is used (code [reference_cell_signatures.R](reference_cell_signatures.R)).

This independent reference supports the early granule RNA maturation observation and qualifies the adult targeted marker result. In adult TE counts, top-50 granule score +.029 [−.035,+.093], 49/50 eligible; top-100 −.039 [−.100,+.022], 97/100; top-200 −.039 [−.087,+.009], 196/200. The historical adult workbook is modestly more negative (top-100 −.128 [−.251,−.005], q=.256). No adult class in the six reference marker families is statistically significant after BH. The broader granule-specific set is largely stable in mature mutants; the targeted adult marker changes are more selective than global granular RNA depletion.

In the provisional sex/age-adjusted early TAD model the independent adult granule signatures decrease consistently: top-50 −.194 [−.298,−.091], q=.022; top-100 −.232 [−.368,−.096], q=.035; top-200 −.186 [−.322,−.050], q=.046. None of the other five cell classes meets q<.05 in the top-100 fit. This independently corroborates less mature granule-associated transcription at the early stage and is compatible with developmental dysregulation, with cell numbers unresolved. The alternate early sex-only model preserves negative granule scores with wide CIs. The reference is adult and cannot resolve early granule progenitor states.

The external sorted nuclei provide cell class context for DNMT and TET RNA. Dnmt1's mean whole-gene CPM is highest in granule cells (40.8 across three sorted nuclear libraries) relative to basket 26.0, Purkinje 19.0, astrocytes 26.4, oligodendrocytes 27.8 and OPCs 36.1. Thus a simple loss of represented granule RNA toward these other classes would favor decreasing, rather than increasing Dnmt1. The observed adult increase is unlikely to be explained by that simple compositional shift alone. Dnmt3a ranges from mean CPM 113 in Purkinje, 118 Basket to 190 granule, 212 Oligo/OPC and 268 astrocyte. Its modest adult increase could have multiple components including relative RNA representation and within-cell regulation. Dnmt3b is low in every reference class, with CPM 1.4–9.4, consistent with its low adult abundance in our TE counts. The reference lacks microglia, UBC and multiple cerebellar subtypes, and its library preparation/counting differ. Its abundances describe independent control nuclei and cannot quantify expression in mutant cell types or establish actual tissue fractions. See [reference candidate context](tables/xu_reference_candidate_context.tsv) and [sample metadata](tables/xu_reference_sample_metadata.tsv).

Detailed data:
- [External marker signatures and SI ranks](tables/xu_reference_marker_signatures.tsv)
- [Marker eligibility by lab expression source](tables/xu_reference_marker_eligibility.tsv)
- [Reference signature effects](tables/xu_reference_signature_effects.tsv)
- [Animal-level reference marker scores](tables/xu_reference_signature_scores.tsv)

Reproduce the added reference analysis after downloading the source data:

    source research/code/activate.sh
    export TMPDIR="$WORK/scratch/rna"
    study="$RESEARCH/investigations/rna"
    ref="$WORK/retained/rna/reference"
    curl -fsSL 'https://raw.githubusercontent.com/xu-xiao/non_transgenic_cell_type_profiling/master/data/mouse_gfp_antibody_wg_counts.txt' -o "$ref/xu_mouse_gfp_antibody_counts.tsv"
    curl -fsSL 'https://raw.githubusercontent.com/xu-xiao/non_transgenic_cell_type_profiling/master/output/si_mouse.txt' -o "$ref/xu_si_mouse.tsv"
    "$MARINER/bin/Rscript" --vanilla "$study/reference_cell_signatures.R" "$study/tables" "$ref"
    "$PY" "$study/reference_candidate_expression.py" "$study/tables" "$ref"

## Preliminary independent early RNA validation

The eight public original-FASTQ libraries (five controls, three mutants; two normalized-archive mutants pending) permit a partial independent quantification sensitivity. The length-offset normalized Salmon RNA marker analysis with age/sex metadata gives mature granule −.483 CI [−.832,−.135], precursor +.700 [.153,1.248], cycling +.485 [.157,.814]; marker-panel q=.092/.095/.092 respectively. Eomes marker −1.444 [−1.814,−1.073], q=.008; broad non-target +.082 [−.079,.242], q=.480. The external reference top-100 granule signature decreases −.198 [−.292,−.105], class-level q=.023. Basket signature −.095 [−.148,−.042], q=.023; other classes near-zero or imprecise. This independently corroborates the direction and relative specificity of the early maturation signal, particularly reduced mature granule-associated RNA. These are the same underlying biological libraries processed independently, and two mutant animals remain absent from this preliminary fit. Full P11/P12 results will test inclusion sensitivity.

## Complete public early RNA validation (5 + 5)

All ten public early RNA libraries have been quantified using the same transcript index and tximport length-offset normalization. Expression fingerprints verify the exact TAD historical sample set, so the sex/day metadata assignments used above are now independently confirmed. Age/sex-adjusted genotype effects in the complete Salmon nuclear RNA fit:

| Marker score | log₂ difference | 95% CI | BH q |
|---|---:|---:|---:|
| Mature granule (4) | −.447 | [−.672,−.223] | .013 |
| Granule lineage (5) | −.227 | [−.440,−.014] | .115 |
| Granule progenitor (2) | +.616 | [+.187,+1.044] | .042 |
| Cycling (5) | +.432 | [+.212,+.651] | .013 |
| Broad non-target (27) | +.062 | [−.050,+.174] | .462 |
| UBC (Eomes, one marker) | −1.387 | [−1.644,−1.129] | <.001 |

The independently defined Xu sorted-nucleus top-100 granule score decreases −.177 [−.245,−.109], q=.00211 using 97 eligible genes. The basket marker score also decreases modestly −.096 [−.131,−.061], q=.00211. Other broad reference classes lack a comparable decrease. The direction and approximate magnitude across workbook, partial and full Salmon analyses corroborate the selective early transcriptional state pattern. Individual adjusted gene effects include Mki67 +.547 (q=.000150), Grin2c −.760 (q=2.78×10⁻⁸) and Eomes −1.409 (q=3.34×10⁻²³). RNA marker measurements remain compatible with changes in cellular representation, activation and cell-intrinsic maturation. The data support an altered early lineage/maturation RNA program, while actual cell fractions and causal developmental timing remain unresolved.

## Integration-ready early sample identity

Complete expression fingerprints match the historical TAD worksheet (old controls 1,2,4,5,8 and mutants 1,2,3,5,8). Therefore the prior reconstructed TAD sex/day model tagged as provisional is now supported by independent identity verification. Its original filename preserves the historical sequence of analysis. The alternate old mut6 was not deposited in the public 5-mutant cohort.

## Complete adult public RNA validation (7 + 7)

The full public transcriptome-based adult genotype analysis confirms selective changes in granule-lineage marker RNA along with general stability of broad cell-type reference signatures. The metadata-stratified animal-level scores are mature granule −.111 [−.188,−.033], marker-panel q=.054; granule lineage −.189 [−.266,−.112], q=.005; cycling +.002 [−.480,+.484], q=.992; broad non-target +.017 [−.132,+.165], q=.894. Eomes-only UBC marker −1.430 [−1.778,−1.083], q<.001. The independently defined published top-100 granule signature decreases only −.043 [−.087,.000], q=.312 (97 markers), with all six adult reference cell-class signature q-values above .31. These results mirror the adult TE signature observations and reinforce the selectivity of adult granule RNA effects rather than widespread dilution of all granular marker transcripts.

By contrast, the complete early public reference signature decreases −.177 [−.245,−.109], q=.00211, and mature/progenitor/cycling targeted marker scores change coherently. The RNA evidence for a broad early maturation-associated state change is therefore stronger across quantifications than for persistent pan-granule RNA loss in adult. Neither stage establishes the cellular abundance of each subtype or causality. Both stage conclusions remain about relative nuclear RNA, measured through separate quantification methods on matched source cohorts.

The updated [reference signature figure](figures/reference_signature_validation.png), complete [marker scores](tables/cell_marker_panel_sensitivity.tsv) and [reference signature effects](tables/xu_reference_signature_effects.tsv) contain all workbook, TE and public cohort fits.
