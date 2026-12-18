<!-- research/FINDINGS.md -->
# BAP1 and maturation of the cerebellar genome

**Bap1 loss does not shift every measurement toward immaturity.** The most informative tests use another study to choose the same regions for every assay. Several normal transitions proceed in mutants. At the same genomic locations some other features fall behind or change more than in controls. These results constrain mechanisms without identifying the order of events.

Start with the [DNA trajectories](investigations/nuclear/figures/core_trajectories.pdf), [matched 3D changes](investigations/architecture/figures/matched.pdf), [site profiles](investigations/specificity/figures/specificity.pdf) and [enhancer contacts](investigations/nuclear/figures/lab100.pdf). All differences refer to mutant minus control Math1-Cre cerebellum. The [mouse and library crosswalk](investigations/cohorts/README.md) connects all 24 adult evoC contributors to the deep EM pools and all 12 batch 2 animals to both H3K36 experiments. Each evoC library represents a pool of three. The recorded dates suggest batch 2 is older than its P60 label. Current DNA results use the sum of classified 5mCG and 5hmCG calls. Full counts including unclassified modified calls are pending in adults.

## 1. What changes during maturation?

[Normal sorted granule-cell H3K27ac profiles](investigations/nuclear/timing.md) identified 7,280 earlier-active and 7,290 later-active regulatory sites with similar intermediate activity. At earlier-active centers the sum of 5mCG and 5hmCG rises with age by 15.81 points in controls and **18.50** in mutants. At later-active centers it falls by 17.61 points in controls and **10.44** in mutants. The relative difference in trajectories changes by +4.47 points [3.73, 5.22]. This includes both a stronger rise where the sites normally gain modification and a weaker decline where they normally lose it. At later-active sites 5mCG falls less and 5hmCG rises more. Tissue composition, age differences between experiments, timing, and distinct roles for deposition and removal all remain possible.

![DNA trajectories](investigations/nuclear/figures/core_trajectories.png)

In 213 pairs of megabase regions chosen from [normal single-cell architecture](investigations/architecture/README.md), the PC1 developmental contrast is 1.069 times its control size in mutants [0.944, 1.199]. Some offset is already present at P13. The same ratios are 0.715 for 5hmCG, 0.637 for 5mCG and 0.774 for long relative to nearer cis contacts. The DNA separation is reduced despite little evidence of reduced progression in the broad PC1 contrast. [Ratios and uncertainty](investigations/architecture/results/development_ratios.tsv) · [Independent arithmetic check](reviews/architecture/ratios.tsv) · [What PC1 misses](investigations/architecture/contacts.md).

### The acetylation result depends on the developmental step

We let a [separate study of normal mouse development](https://doi.org/10.1038/nn.3995) identify 4,986 early and 5,524 late distal regulatory sites. In each Ferguson Lab H3K27ac library, we measured the late-to-early signal ratio. Mutants had a higher ratio at P12 and a lower ratio as adults, bringing the two site groups closer at each age. The direct interaction was −0.86 log₂ units, with a model-based 95% interval of −1.12 to −0.60. All 4 vs 4 P12 and 5 vs 5 adult libraries separated by genotype within age. The result survives matching on signal in separate controls. Filtered, duplicate-collapsed fragment counts independently reproduce the P12 effect (+0.355).

In the same external sets, the adult spatial 5hmCG contrast differs by **5.58 percentage points** between late and early elements. It differs by only −0.09 points at P12. These data support diminished developmental contrast. A uniform shift to a younger state predicts more than the data show. The [cell-resolved reference](investigations/lineage/README.md) separates differentiation from chronological stage. Among sites selective for mature granule cells, the P14-to-P4–7 ratio rises in P12 mutants and falls in adults. The adult P63-to-P14 ratio does **not** show the predicted reduction. The effect is +0.109 log₂ units [−0.015, +0.233]. Among P4–7 sites the mature-to-progenitor ratio falls in both lab stages. The mutation can therefore look qualitatively different depending on which developmental step a marker comparison captures. These measurements do not identify the stage of any individual mutant cell.

A useful counterexample comes from [the sorted-cell comparison](investigations/nuclear/timing.md). Selecting on the P10 to P20 change at comparable P14 activity gives positive acetylation ratios in mutants at **both** stages. The direction in adults varies with whether the analysis emphasizes the strongest sites or weights each site equally. An analysis that also matches the other two normal ages weakens the case for a specific P14 effect. This is an important limitation on generalizing the P7-to-P60 result.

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

### Where does the association localize?

Comparing the right and left arms of the same element removes a uniform regional change. At 2–5 kb, after balancing control measurements the side with the larger H2AK119ub shift shows a +0.44 point **5hmCG** contrast with a −0.27 point **5mCG** contrast. At 12.5–50 kb both are positive, with the larger effect in 5mCG. Comparability of starting states falls at the widest scale. A [third withheld chromatin group](investigations/variant/README.md) recovers the signs. At shorter ranges a greater rise in H2A.Z is associated with lower 5mCG. Evidence on the first few hundred bases is limited by low split reliability. The [scale analysis](investigations/asymmetry/README.md) also repeats these tests on fixed genomic windows. When tested as absolute 25 kb regional measurements, the primary H2AK119ub association with classified sums is similar across the [two evoC batches](investigations/cohorts/README.md).

### Jai's denominator question

The original odds ratio of 3.115 (ordinary conditional interval 2.96–3.28) reflects 5,936/16,619 significant 5mCG gains at adult H2AK119ub gains versus 2,929/19,352 at peaks where H2AK119ub did not pass the threshold. All positive estimates give 10,866/16,619 vs 8,693/19,352. The median 5mCG difference at gains is +1.74 points. The relative effect is substantial, yet the direction and magnitude vary. Neighbors are dependent and calls are sensitive to read depth. [Reproduction](investigations/spatial/legacy/legacy_peaks.tsv) · [Odds](investigations/spatial/legacy/legacy_odds.tsv) · [Earlier plot](investigations/spatial/earlier/102k_mc_vs_k119ub_scatter.pdf).

### What do physical partners add?

The [early Hi-C comparison](investigations/contacts/contacts.md) asks which of two regions at equal distance has a more similar adult 5hmCG-share response. The more contacted region wins 57.2% of the time in the primary comparison. Much of that similarity overlaps with transcription and regional chromatin. Measured contact adds little to predicting RNA from local chromatin and activity weighted by distance. [The developmental study](investigations/contacts/development.md) also finds that opposite subgroups can cancel in the average PC1 trajectory. Fewer categorical A-to-B transitions need not mean that the whole group moves less.

### What happens to contacts across chromosomes?

[Using 195 external enhancer-dense windows](investigations/nuclear/trans.md), contact preference for one another rises by 54.47% in controls and 54.13% in mutants during maturation at 100 kb. Preference is 6.42% lower early and 6.62% lower late in the mutant. Direct genotype-by-stage interaction −0.22% [−6.05, +5.98]. Three biological replicates per group limit precision. We recovered the published Etv1-dependence ranking from the external maps, but the most Etv1-sensitive group shows little additional effect in adult Bap1 mutants. In a different comparison, long genes with lower expression after Brd4 perturbation lose more preference in Bap1 mutants than long genes with lower expression following Etv1 perturbation. These are exploratory comparisons of selected genes from different RNA assays. Finer maps, gene-level controls and external transcription comparisons are in progress.

## 4. What can be read from MeCP2-GST?

In the pooled adult EM-seq tracks, modified CAC rises at **7,395/7,518** GST gains and falls at **1,099/1,194** losses. Even among 634 gains with no reference CpG touching the 401 bp window, 623 have a positive CAC change. Adding CAC changes to a model with CG, sequence and chromatin raised chromosome-held-out R² from 0.281 to 0.521. Large changes matter disproportionately. This revises the interpretation from the earlier CG-only comparison. The assay uses an exogenous affinity reagent. These results don't measure endogenous occupancy or establish biochemical specificity. [Supporting analysis](investigations/noncg/README.md) · [Independent direct re-query](reviews/gst/README.md). The global CH estimate remains sensitive to conversion correction.

## 5. A genotype-linked fragment interferes with pUC19

Thirty-three mutant evoC reads carry shared junctions. The same junctions occur in ten mutant ATAC and H3K27ac libraries and none of ten controls. Excluding both strands of eight overlapping CpG pairs reduces a 13.28-point EM-seq control discrepancy to 0.82 points. The earlier argument that a control explains the evoC CH difference loses nearly all support. The genomic non-CG measurements still need caution. The DNA source remains unresolved.

[Read-level analysis](investigations/assay_qc/README.md) · [Control figure](investigations/assay_qc/spike_in.pdf) · [Before and after regression](investigations/assay_qc/regression_check.pdf) · [Supporting non-CG and recombinant MeCP2-GST work](investigations/noncg/README.md)

## 6. Corrections to review before using existing results

* In the EC2 [Hi-C panel 4G](investigations/contacts/audit.md), H3K27me3 direction labels were reversed. The corrected adult gain bins have more positive control PC1 than loss bins. The current 3 × 3 loop tables reproduce with TMM.
* The [adult nuclear RNA results](investigations/rna/REPORT.md) do not support the proposed reduction of Tet1, Tet2 and Tet3 transcripts. [Quantification of the 14 deposited adult libraries](investigations/rna/tables/salmon_adult_adjusted_genes.tsv) gives Tet1, Tet2 and Tet3 log₂ effects of +0.129, +0.030 and +0.001. Dnmt1 is higher in [young](investigations/rna/tables/salmon_p12_adjusted_genes.tsv) and adult animals (+0.361 and +0.316, adjusted P = .0038 and .0039). TET and DNMT protein, activity and recruitment remain unresolved. The [early RNA workbooks](investigations/rna/tables/p12_workbook_gene_comparison.tsv) differ by one mutant library. [All ten deposited early libraries](investigations/rna/tables/p12_workbook_salmon_library_matches.tsv) match the version containing mut3.
* Some genotype reference BigWigs are [single numbered examples](results/core/reference_identity.tsv). Primary genotype analyses here use replicate tracks where available. [ABC recovery](investigations/contacts/abc.md) also found contact and activity values set to zero when a promoter crossed an eligibility threshold.

## 7. What is still being tested?

A [provisional Polycomb result](investigations/polycomb/README.md) distinguishes a continuous rise in H3K27me3 from entry into a called peak. In 4,752 eligible H2AK119ub gains at active sites, the group with relatively high P12 H3K27me3 change and low adult H3K36me2 change contains 41/54 new peak overlaps. The rate is 41/694 versus 13/4,058. The low absolute frequency matters. The ratio is 18.44 with a chromosome interval of 9.54–39.82. The result recurs at 6/115 versus 5/730 on reserved chromosomes, where very few events determine the estimate. These are genomic holdouts from the same cohorts. Raw reprocessing continues. The H3K36me3 signal in apparently silent, H3K27me3-rich regions merits a separate specificity check. This concern does not extend automatically to H3K36me2 or to the gene-body component of the signal. See [the regional sensitivity analysis](investigations/cohorts/README.md).

See [the test index](memory/hypotheses.md), [literature](literature/README.md), [review](reviews/design/assessment.md), [shared methods](code/core/README.md), [operational status](STATUS.md) and [outstanding work](CONTINUATION.md).
