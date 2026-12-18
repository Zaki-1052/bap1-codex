<!-- research/FINDINGS.md -->
# BAP1 and maturation of the cerebellar genome

**Interim findings.** The direction of the 5hmCG response changes within a few hundred bases of a regulatory center. A second distinction appears at 25 kb. H2AK119ub tracks how much CG modification is present, while nuclear RNA and the Hi-C compartment score track how much of that modification is 5hmCG. The data explain why a locus can gain both modifications at its center while a gene containing it gains 5mCG and loses 5hmCG. They do not settle the causal order.

I recommend starting with the [independent ATAC collections](investigations/specificity/figures/specificity.pdf), [cell-state comparisons](investigations/lineage/figures/states.pdf) and [regional effects](investigations/contacts/figures/cg_axes.pdf). All genotype differences refer to mutant minus control in Math1-Cre cerebellum. The [mouse and library crosswalk](investigations/cohorts/README.md) connects all 24 adult evoC contributors to the deep EM pools, and all 12 batch 2 animals to both H3K36 experiments. Each evoC library represents a pool of three. Adult batch 2 could be substantially older than its P60 analysis label. The current CG summary uses the sum of classified calls. Separate full modified counts including unclassified calls are still pending for adults.

## 1. Is the adult genotype effect a delay?

We let a [separate study of normal mouse development](https://doi.org/10.1038/nn.3995) identify 4,986 early and 5,524 late distal regulatory sites. In each Ferguson Lab H3K27ac library, we measured the late-to-early signal ratio. Mutants had a higher ratio at P12 and a lower ratio as adults, bringing the two site groups closer at each age. The direct interaction was −0.86 log₂ units, with a model-based 95% interval of −1.12 to −0.60. All 4 vs 4 P12 and 5 vs 5 adult libraries separated by genotype within age. The result survives matching on signal in separate controls. Filtered, duplicate-collapsed fragment counts independently reproduce the P12 effect (+0.355).

In the same external sets, the adult spatial 5hmCG contrast differs by **5.58 percentage points** between late and early elements. It differs by only −0.09 points at P12. These data support diminished developmental contrast. A uniform shift to a younger state predicts more than the data show. The [cell-resolved reference](investigations/lineage/README.md) separates differentiation from chronological stage. Among sites selective for mature granule cells, the P14-to-P4–7 ratio rises in P12 mutants and falls in adults. The adult P63-to-P14 ratio does **not** show the predicted reduction. The effect is +0.109 log₂ units [−0.015, +0.233]. Among P4–7 sites the mature-to-progenitor ratio falls in both lab stages. The mutation can therefore look qualitatively different depending on which developmental step a marker comparison captures. These measurements do not identify the stage of any individual mutant cell.

[Developmental comparison and alternatives](investigations/development/README.md) · [Figure](investigations/development/figures/time_specificity.pdf) · [RNA development check](investigations/rna/DEVELOPMENTAL_ALIGNMENT.md)

## 2. Why the window matters

At 3,782 sites with lower adult accessibility in mutants, the mutant 5hmCG fraction increases by **5.15 points within ±200 bp** and falls by **2.34 points 0.5–2 kb away**. 5mCG increases by about 6.95 points in both windows. Among these sites 2,218 show the estimated 5hmCG pattern individually, and 192 show its reverse. At sites gaining accessibility, both spatial directions reverse on average with smaller magnitudes. A shallow bisulfite pilot supports larger gains of total modified CG at closing centers than in their flanks. The [pooling records](investigations/cohorts/README.md) place all four pilot mice in the adult evoC cohort.

![Accessible element profiles](investigations/spatial/figures/paired_profiles.png)

[Spatial analysis, uncertainty and literature](investigations/spatial/README.md) · [Development by library](investigations/spatial/figures/development.pdf) · [Matched pilot sites](investigations/spatial/results/wgbs_pair.tsv)

### Can peak selection or the mixture of cells explain the result?

The [collection-split test](investigations/specificity/README.md) ranked external sites by genotype differences in raw ATAC in one of the two adult collections and checked the other collection. Every held-out mutant library showed a lower ratio of bottom- to top-decile accessibility than every held-out control. The difference between those deciles in the adult spatial 5hmCG response was +9.41 and +9.45 points when swapping collections. The same evoC cohort supplies each DNA estimate. The H3K27ac change accounts for substantial shared variation in a matched comparison of lab peaks. Matching H2AK119ub change alone makes little difference in that particular comparison.

The [adult reference test](investigations/composition/README.md) shows why both ATAC directions matter. Among 12 reference classes in external single-nucleus methylomes, granule cells have the lowest combined CG modification at **both** sets of centers. Simple dilution predicts increases in both. No exchange among these 12 measured classes fits all center and flank contrasts within their library intervals. Estimated granule weights depend strongly on whether regulatory sites can serve as markers. Unmeasured developmental states, mixed tissue and technical differences remain viable explanations for part of the signal.

## 3. Similar regional H2AK119ub gains can yield very different 5mCG changes

The 25 kb analysis is particularly promising. Within the highest fifth of relative H2AK119ub shifts, regions with the most negative compartment shifts gain 2.75 points of 5mCG and lose 1.59 points of 5hmCG on average. Those with the most positive compartment shifts gain only 0.10 points of 5mCG and gain 0.82 points of 5hmCG. Both gain in the sum. The difference in composition persists when balancing starting chromatin and H2AK119ub change. The compartment measure describes relative contact preferences. It does not establish whether structure directs the chemical change. **Nuclear RNA materially changes the interpretation.** Adding compartment change to a cross-chromosome prediction of 5hmCG share increases held-out Q² by 0.050 without RNA. Including RNA levels alone leaves 0.047. With measured RNA changes the increment is 0.009. Adding H2AK119ub change to the model with RNA and PC1 still adds 0.035 for the classified sum. The links persist away from ATAC peaks. This is shared predictive information, insufficient to establish mediation. See the [RNA comparison](investigations/contacts/figures/rna_axes.pdf) and [limits of the H3K36me2 interpretation](investigations/contacts/k36.md).

[Full contact analysis](investigations/contacts/cg_response.md) · [Figure](investigations/contacts/figures/cg_axes.pdf)

### Jai's denominator question

The original odds ratio of 3.115 (ordinary conditional interval 2.96–3.28) reflects 5,936/16,619 significant 5mCG gains at adult H2AK119ub gains versus 2,929/19,352 at peaks where H2AK119ub did not pass the threshold. All positive estimates give 10,866/16,619 vs 8,693/19,352. The median 5mCG difference at gains is +1.74 points. The relative effect is substantial, yet the direction and magnitude vary. Neighbors are dependent and calls are sensitive to read depth. [Reproduction](investigations/spatial/legacy/legacy_peaks.tsv) · [Odds](investigations/spatial/legacy/legacy_odds.tsv) · [Earlier plot](investigations/spatial/earlier/102k_mc_vs_k119ub_scatter.pdf).

### What do physical partners add?

The [early Hi-C comparison](investigations/contacts/contacts.md) asks which of two regions at equal distance has a more similar adult 5hmCG-share response. The more contacted region wins 57.2% of the time in the primary comparison. Much of that similarity overlaps with transcription and regional chromatin. Measured contact adds little to predicting RNA from local chromatin and activity weighted by distance. [The developmental study](investigations/contacts/development.md) also finds that opposite subgroups can cancel in the average PC1 trajectory. Fewer categorical A-to-B transitions need not mean that the whole group moves less.

## 4. What can be read from MeCP2-GST?

In the pooled adult EM-seq tracks, modified CAC rises at **7,395/7,518** GST gains and falls at **1,099/1,194** losses. Even among 634 gains with no reference CpG touching the 401 bp window, 623 have a positive CAC change. Adding CAC changes to a model with CG, sequence and chromatin raised chromosome-held-out R² from 0.281 to 0.521. Large changes matter disproportionately. This revises the interpretation from the earlier CG-only comparison. The assay uses an exogenous affinity reagent. These results don't measure endogenous occupancy or establish biochemical specificity. [Supporting analysis](investigations/noncg/README.md) · [Independent direct re-query](reviews/gst/README.md). The global CH estimate remains sensitive to conversion correction.

## 5. A genotype-linked fragment interferes with pUC19

Thirty-three mutant evoC reads carry shared junctions. The same junctions occur in ten mutant ATAC and H3K27ac libraries and none of ten controls. Excluding both strands of eight overlapping CpG pairs reduces a 13.28-point EM-seq control discrepancy to 0.82 points. The earlier argument that a control explains the evoC CH difference loses nearly all support. The genomic non-CG measurements still need caution. The DNA source remains unresolved.

[Read-level analysis](investigations/assay_qc/README.md) · [Control figure](investigations/assay_qc/spike_in.pdf) · [Before and after regression](investigations/assay_qc/regression_check.pdf) · [Supporting non-CG and recombinant MeCP2-GST work](investigations/noncg/README.md)

## 6. Corrections to review before using existing results

* In the EC2 [Hi-C panel 4G](investigations/contacts/audit.md), H3K27me3 direction labels were reversed. The corrected adult gain bins have more positive control PC1 than loss bins. The current 3 × 3 loop tables reproduce with TMM.
* The [adult nuclear RNA results](investigations/rna/REPORT.md) do not support the proposed reduction of Tet1, Tet2 and Tet3 transcripts. TET protein, activity and recruitment remain unresolved. The [early RNA workbooks](investigations/rna/tables/p12_workbook_gene_comparison.tsv) differ by one mutant library. [All ten deposited libraries](investigations/rna/tables/p12_workbook_salmon_library_matches.tsv) match the version containing mut3.
* Some genotype reference BigWigs are [single numbered examples](results/core/reference_identity.tsv). Primary genotype analyses here use replicate tracks where available. [ABC recovery](investigations/contacts/abc.md) also found contact and activity values set to zero when a promoter crossed an eligibility threshold.

## 7. What is still being tested?

A [provisional Polycomb result](investigations/polycomb/README.md) distinguishes a continuous rise in H3K27me3 from entry into a called peak. In 4,752 eligible H2AK119ub gains at active sites, the group with relatively high P12 H3K27me3 change and low adult H3K36me2 change contains 41/54 new peak overlaps. The rate is 41/694 versus 13/4,058. The low absolute frequency matters. The ratio is 18.44 with a chromosome interval of 9.54–39.82. The result recurs at 6/115 versus 5/730 on reserved chromosomes, where very few events determine the estimate. These are genomic holdouts from the same cohorts. Raw reprocessing continues. A separate [study of enhancer-dense neighborhoods](investigations/nuclear/README.md) has recovered external Etv1 and Brd4 perturbation data that were unavailable in the earlier lab analysis.

See [the test index](memory/hypotheses.md), [literature](literature/README.md), [review](reviews/design/assessment.md), [shared methods](code/core/README.md), [operational status](STATUS.md) and [outstanding work](CONTINUATION.md).
