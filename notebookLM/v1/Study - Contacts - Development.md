# Study - Contacts - Development

<!-- investigations/contacts/development.md -->
# Which regions fail to complete a developmental transition?

**The aggregate PC1 decline is similar in the two genotypes. A reproducible subset declines less in mutants, while other regions decline more.** At genes whose RNA normally falls with age, failure to enter B often coincides with higher adult mutant RNA. That combination is uncommon even within this selected cohort.

![Compartment trajectories and expression](figures/compartment_development.png)

[PDF](figures/compartment_development.pdf) · [SVG](figures/compartment_development.svg) · [Code](code/plot_development.py) · [Held-out Hi-C samples](results/switch_plot_libraries.tsv) · [Individual RNA observations](results/switch_RNA_sample_log2.tsv)

## What the original result shows

The lab's analysis record, `/data2/rs_256/hic/cool/paper/Figure4_development/STALLED_SILENCING_ANALYSIS.md`, distinguishes **remaining in A** from **shifting toward A relative to adult control**. The distinction is correct. The interpretation in its final section extends the roughly 30% fraction to genes normally silenced during maturation. I checked the transitions and the genes separately.

- I reproduced all **7,128** autosomal 25 kb bins with control H3K27me3 peaks at both ages and **1,414** with control PC1 > 0 at P13 and < 0 in adults. They span 816 unique 100 kb loci. At adult, 430/1,414 (30.4%) have positive mutant PC1. In 604/1,414 (42.7%) the mean mutant minus control PC1 exceeds +0.2. Both apply at 373 bins. The source labels use P12 control peak files and P13 Hi-C. These are related early stages with separate measurements.
- Among these 1,414 bins, the early control → adult control means are +0.494 → −0.446. The mutant means are +0.703 → −0.245. The genotype offsets are +0.208 early and +0.201 in adulthood. A positive adult difference can therefore reflect an offset already present at the younger age.
- The original peak-to-bin script included the endpoint of each BED interval. Correct half-open overlaps give identical counts here. Removing bins touching the lab, mm10 v2 and Cre masks leaves 1,376 bins, 589 higher by >0.2 and 419 still in A. Of the 1,376, only 28 lack any shared H3K27me3 peak bases across ages. Peak coverage changes at least twofold in 292, but median absolute change in mean control H3K27me3 rank is only 1.41 percentile points. Relative enrichment is generally maintained. Peak detection alone cannot establish a constant amount of the mark.

[Input paths and hashes](results/development_files.tsv) · [Original definitions and alternatives](results/original_trajectories.tsv) · [25 kb measurements](results/original_flip_bins.tsv.gz) · [100 kb reconstruction](results/original_loci_check.tsv.gz) · [Control H3K27me3 stability](results/switch_stability.tsv)

**Prior lab work.** The earlier `/data2/rs_256/hic/cool/exploratory/fig4_fixed_locus_and_buffering/` study had already considered genotype-by-age interactions and held-out controls at a broader set of 1,859 adult-marked switchers. Its reported interaction there is −0.0187. The present analysis checks the current both-age definition, tests divergence of selected subgroups in disjoint libraries, and links the same loci to trans contacts, DNA and RNA. [Original interaction](source/age_geno_interaction.csv) · [Earlier recheck](source/switch_heldout_recheck.csv) · [Sources](results/prior_files.tsv)

## Disjoint libraries reveal opposing trajectories

Pooling control PC1 to select the transitions and then reusing these values to estimate mutant differences can bias the estimates. I selected the transitions with two controls from each age, leaving the third control out. I also used two adult mutants to split bins by the adult PC1 difference and rotated the remaining libraries. Each estimate uses one control and one mutant per age excluded from selection. The 81 assignments exhaust the possible choices from the same twelve libraries. They are sensitivity checks with substantial reuse across assignments.

| Selection | Bins per split | P13 effect | Adult effect | Adult minus P13 | 95% chromosome range |
|---|---:|---:|---:|---:|---:|
| All marked A-to-B | 1,335–1,405 | +0.210 | +0.200 | −0.010 | −0.059 to +0.044 |
| Adult PC1 difference > +0.2 | 535–635 | +0.233 | +0.441 | +0.207 | +0.146 to +0.263 |
| Remaining bins | 758–827 | +0.192 | +0.022 | −0.171 | −0.202 to −0.141 |
| Positive adult mutant PC1 | 387–446 | +0.204 | +0.459 | +0.255 | +0.179 to +0.312 |

The +0.207 contrast ranged from +0.109 to +0.290 across assignments. The negative contrast among the rest ranged from −0.258 to −0.113. A stricter control transition from > +0.2 to < −0.2 and a requirement for ≥500 overlapping bases of H3K27me3 gave similar positive contrasts in the higher subgroup. Only about 60% of the adult ΔPC1 > 0.2 group has positive PC1 in an excluded mutant. Using the actual positive-PC1 criterion instead gives 94%. The grouping describes heterogeneity in the same cohort and depends on which adult outcomes we selected. It cannot identify a mechanism or establish discrete states.

Why does the overall adult picture look different? In a separate calculation on the same selection folds that retains all three mutants, the proportion of individual Hi-C tracks with PC1 > 0 differs by **2.4 percentage points** at P13 and **26.2 points** in adults. Most early measurements already exceed zero. A mean offset of the same size has a different effect on threshold crossings after maturation. A bin's PC1 sign in a bulk library does not tell us the fraction of nuclei placing that region in A.

[Summary](results/held_summary.tsv) · [Assignments](results/held_folds.tsv) · [Continuous test](results/held_continuous.tsv) · [Threshold and rank checks](results/crossfit_trajectory.tsv) · [Analysis](code/held_subset.py)

**Specificity to marked chromatin.** I matched bins with control H3K27me3 peaks at both ages to transitions with no control peak at either age. Each comparison had the same chromosome and similar selecting control PC1 at each age. The excess genotype offset in marked over unmarked bins rises from +0.014 to +0.079, an interaction of +0.064 [chromosome range +0.034, +0.093]. Under unrestricted reassignment within each age and repetition of selection, 24/400 choices were at least this extreme in absolute value. This tests a sharp null of no genotype effect and assumes exchangeability. Neither the 400 assignments nor the chromosome ranges supply independent animals. The average effect depends on the target population. Selecting transitions using the genotype-pooled PC1 trajectories gives a −0.083 interaction in marked bins and −0.129 at matched unmarked bins. The relative difference, +0.047, has the same direction. [Match diagnostics](results/crossfit_matching.tsv) · [Assignments by locus](results/crossfit_pairs.tsv.gz) · [Pooled comparison](results/blind_trajectory.tsv) · [Method](code/trajectory.py)

## A direct trans-contact check

I reproduced both of the original adult trans-affinity columns at all 816 loci with maximum discrepancy below 2 × 10⁻¹⁵. I then made a per-library reference for a separate test. I compared the mean observed/expected contacts with stable A versus stable B bins on other chromosomes. I used a common mask, retained zero pixels, averaged equally over partner chromosomes, and took a log₂ ratio. This reduces sensitivity to target visibility. Four adjacent 25 kb bins can contribute to a 100 kb locus, so each distinct 100 kb locus contributes once. Reference A and B require genotype-pooled PC1 above +0.25 or below −0.25 at both ages. The references and masks use all samples. Selection of the switching targets and measurement of their trans response use disjoint libraries within each fold.

- Measured in the excluded samples, Δ log₂(A/B) contact preference changes from +0.185 early to +0.481 in adults at the 273–318 loci per split selected for adult ΔPC1 > +0.2. The interaction is +0.296, positive in all 81 assignments. Other loci have an interaction of −0.065, ranging from −0.191 to +0.051. The aggregate +0.079 spans −0.035 to +0.212 across assignments and becomes much smaller on a percentile scale. Stage-specific scaling matters.
- Spearman correlation between the selecting and held-out PC1 genotype shifts averages 0.960 in adults and 0.819 early. Between the selecting PC1 shift and held-out trans preference it averages 0.838 in adults and 0.527 early. For the genotype-by-age interaction the correlation with trans preference is 0.736. The association makes a purely numerical PC1 artifact less likely. Cis and trans measurements still share Hi-C chemistry, cellular mixture, sequencing biases and underlying genome organization.

[Reproduction](results/trans_original_reproduction.tsv) · [Normalized reference](results/trans_reference.tsv.gz) · [Effects](results/trans_held_summary.tsv) · [Correlations](results/trans_correlations.tsv) · [Fold-level details](results/trans_held_folds.tsv.gz) · [Code](code/trans_test.py)

## Is RNA actually higher at genes normally shutting down?

The source panel contains 472 locus rows with RNA for 325 distinct gene labels. In the relative-retention category, 39/189 rows (20.6%) have significant positive adult RNA change. After counting each label once within that category it is 25/132 (18.9%). Some genes appear in more than one class. Averaging adult ΔPC1 across linked loci first and assigning one class gives 23/118 (19.5%) in the higher group and 3/86 (3.5%) in the negative-ΔPC1 group. Across the 325 distinct labels, RNA correlates with locus-averaged adult ΔPC1 (ρ = 0.258). Control expression declines with age in 214, significant for 161. These calculations substantiate the direction of the original association. They do not establish the target gene for a locus.

**A more restrictive assignment.** I required an unambiguous autosomal GENCODE vM25 coding gene, a clean gene body and TSS bin, both developmental and adult genotype RNA results, and a Hi-C measurement. Of the 325 original gene labels, 262 met these conditions. Only 184 had a TSS inside one of their linked 100 kb loci, and 124 had a TSS inside a linked marked 25 kb transition. This is a sensitivity comparison. The source used nearest genes and could capture regulatory elements far from the promoter.

I then started from **all** 12,100 eligible coding genes, without restricting to the original nearest labels. I mapped the first transcribed base of each gene to its own 25 kb bin and used the actual workbook comparisons. Significance means adjusted P < 0.05 within the original comparison. The table distinguishes positive mutant PC1 in adulthood from evidence that RNA rises.

| Population | Genes | Adult RNA significantly up | Significantly down | Mean adult log₂ fold change |
|---|---:|---:|---:|---:|
| Control A-to-B with H3K27me3 at both ages | 164 | 17 | 3 | +0.193 |
| Same, adult ΔPC1 > 0.2 | 61 | 12 | 1 | +0.345 |
| Same, remaining bins | 103 | 5 | 2 | +0.103 |
| Same, positive adult mutant PC1 | 46 | 13 | 0 | +0.442 |
| Control RNA declines and marked A-to-B | 93 | 8 | 2 | +0.227 |
| Same, positive adult mutant PC1 | 26 | 7 | 0 | +0.504 |
| Same, adult mutant PC1 ≤ 0 | 67 | 1 | 2 | +0.119 |

Among the 93 with a significant control decline, the fraction with a significant adult increase differs by 25.4 points (26.9% vs 1.5%, 95% chromosome range +5.7 to +47.8 points). Six of the seven in the positive-PC1 group also have a significant positive genotype-by-age RNA interaction in the joint reanalysis. Five of seven pass an adult increase threshold in the TEtranscripts count reanalysis. All use the same core adult biological samples. With a twofold or greater control decline, 21/66 such genes have positive mutant PC1 and five of those have a significant adult increase. Thus the **compartment** fraction near 30% recurs among this restricted RNA-defined subset. The complete combination of a measured RNA decline, positive mutant PC1 and a significant RNA increase occurs at **7/93**. Across all 3,944 eligible gene starts with a significant RNA decline, 93 meet the marked compartment criterion. The broad denominator and the selected one answer different questions.

The controls overlap across the two RNA contrasts. For an effect-size check I split the adult controls 35 ways and estimated adult mutant effects using only the four mutant libraries with the same age and sex labels as the genotype-comparison controls. For the 46 genes retaining A, 27–33 have a negative developmental estimate and a positive adult mutant estimate in the same split, without a significance threshold. This supports a directional subset, with limited evidence for a universal reversal. The control cohort and technical processing differ between ages. See also the [genome-wide RNA analysis](../rna/DEVELOPMENTAL_ALIGNMENT.md).

[Original label counts](results/switch_original_genes.tsv) · [Gene-averaged results](results/age_rna_summary.tsv) · [Correlations](results/age_rna_correlations.tsv) · [TSS assignments](results/switch_genes_annotation.tsv) · [All direct cohorts](results/switch_genes_summary.tsv) · [Spatial intervals](results/switch_atlas_intervals.tsv) · [Control splits](results/switch_genes_splits.tsv)

## Loci to examine and counterexamples

The seven genes in panel E are Adgrl2, Ntn1, Clip4, Pmepa1, Svil, Pkdcc and Bend7. All have positive A/B trans preference changes and positive PC1 in all three adult mutant libraries. Five retain the strict control sign classification in all six control libraries. The per-gene PC1 estimates, both library-based RNA contrasts, measured chromatin and CGs are in the [atlas](results/switch_atlas.tsv). The [shortlist](results/switch_reversal.tsv) also includes Pced1b, the one marked RNA reversal with negative adult mutant PC1.

- **Pmepa1** has a control decline of −1.66 log₂ and a mutant adult increase of +1.35. At its TSS bin, ΔPC1 rises from +0.18 to +0.41. Every control library has the expected age-specific sign. All three adult mutants have positive PC1. The adult genotype effects for 5hmCG and classified sum at the bin are +1.40 and −0.64 points.
- **Bend7** shows similarly robust PC1 signs and a stronger RNA increase. Its mean adult mutant RNA exceeds the early control level by 1.10 log₂ in the joint normalized data. This overshoot looks unlike a simple arrest at an earlier expression level. Pkdcc also lies above the early control mean (+0.35).
- **Ntn1** has adult control PC1 only −0.007 on average. Its PC1 difference is larger at P13 than in adults. The adult RNA increase in the historical workbook (adjusted P = 0.041) does not reproduce at threshold using the same cohort's TEtranscripts counts (adjusted P = 0.745). A positive genotype-by-age interaction is unsupported here.

All of these examples were selected using the data. The joint RNA contrasts derive from integer grids recovered from the young TAD workbook and the adult workbook. The alternate young release swaps one mutant. [Sample factors and code provenance](results/switch_RNA_files.tsv) · [Atlas summary](results/switch_atlas_summary.tsv)

## What can early measurements predict?

Within the 1,376 selected bins, early control sequence and local chromatin features predict adult ΔPC1 with Q² = 0.074 in ridge models that hold out each chromosome. Early genotype effects raise that to 0.152. Including nearby bins within 100 and 500 kb raises it to 0.249, a gain of +0.097 [0.037, 0.169]. The nonlinear model rises from 0.097 to 0.178 with neighbors. Lower P12 H3K27me3 Fold across the 500 kb neighborhood has ρ = −0.428 with adult ΔPC1. Bins without assigned peaks receive zeros and a separate count covariate. This predictor can reflect occupancy or breadth. Including both ages raises Q² to 0.481, but some features then include the same adult control that enters the outcome. Eligibility also uses both ages. Using early control A and early H3K27me3 only to select 7,467 bins, the early neighborhood model gives Q² = 0.321.

Other assays agree in some respects. Of the 1,376 clean bins, 1,366 have ≥10 common CpGs. Comparing 582 with ΔPC1 > +0.2 to 784 others, the excess mutant shift in the classified CG sum is +1.127 points [library interval +1.029, +1.225]. Of that difference +0.965 comes from 5hmCG and +0.162 from 5mCG. The H2AK119ub and H3K36me2 signals both show about +0.36 log₂ larger case-to-comparison ratios in adult mutants, despite much weaker evidence for increased 5mCG alone. In this group, variation in H3K36me2 change adds more to [prediction of the classified sum](k36.md) than H2AK119ub change. Distinct genomic contexts can thus support distinct biochemical hypotheses.

[Early models](results/pc_model_ridge.tsv) · [Tree sensitivity](results/pc_model_tree.tsv) · [Increment estimates](results/pc_delta_switch_ridge.tsv) · [Individual measurements](results/pc_early_measures_switch.tsv) · [Assay contrasts](results/multi25_contrasts.tsv) · [Library estimates](results/multi25_samples.tsv) · [Method](methods.md)
