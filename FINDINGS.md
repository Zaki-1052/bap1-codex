<!-- research/FINDINGS.md -->
# BAP1 and maturation of the cerebellar genome

**Interim findings.** The same mutant can show less contrast between early and late regulatory sites, more 5hmCG at the center of closing elements and less 5hmCG nearby. At a broader scale, H2AK119ub changes track the sum of the two classified CG modifications, while changes in Hi-C compartment score track their relative composition. These distinctions help explain why a single 5mCG or 5hmCG direction is inadequate. The measurements do not yet settle the causal order.

## 1. Is the adult genotype effect a delay?

We let a [separate study of normal mouse development](https://doi.org/10.1038/nn.3995) identify 4,986 early and 5,524 late distal regulatory sites. In each Ferguson Lab H3K27ac library, we measured the late-to-early signal ratio. Mutants had a higher ratio at P12 and a lower ratio as adults, bringing the two site groups closer at each age. The direct interaction was −0.86 log₂ units, with a model-based 95% interval of −1.12 to −0.60. All 4 vs 4 P12 and 5 vs 5 adult libraries separated by genotype within age. The result survives matching on signal in separate controls.

In the same external sets, the adult spatial 5hmCG contrast differs by **5.58 percentage points** between late and early elements. It differs by only −0.09 points at P12. These data support diminished developmental contrast. A uniform shift to a younger state predicts more than the data show. Cell representation and assay effects require further study.

[Developmental comparison and alternatives](investigations/development/README.md) · [Figure](investigations/development/figures/time_specificity.pdf) · [RNA development check](investigations/rna/DEVELOPMENTAL_ALIGNMENT.md)

## 2. Why the window matters

At 3,782 sites with lower adult accessibility in mutants, the mutant 5hmCG fraction increases by **5.15 points within ±200 bp** and falls by **2.34 points 0.5–2 kb away**. 5mCG increases by about 6.95 points in both windows. Among these sites 2,218 show the estimated 5hmCG pattern individually, and 192 show its reverse. At sites gaining accessibility, both spatial directions reverse on average with smaller magnitudes. A shallow bisulfite pilot supports larger gains of total modified CG at closing centers than in their flanks. Two mice contributed to both assays.

![Accessible element profiles](investigations/spatial/figures/paired_profiles.png)

[Spatial analysis, uncertainty and literature](investigations/spatial/README.md) · [Development by library](investigations/spatial/figures/development.pdf) · [Matched pilot sites](investigations/spatial/results/wgbs_pair.tsv)

## 3. Similar regional H2AK119ub gains can yield very different 5mCG changes

The 25 kb analysis is particularly promising. Within the highest fifth of relative H2AK119ub shifts, regions with the most negative compartment shifts gain 2.75 points of 5mCG and lose 1.59 points of 5hmCG on average. Those with the most positive compartment shifts gain only 0.10 points of 5mCG and gain 0.82 points of 5hmCG. Both gain in the sum. The difference in composition persists when balancing starting chromatin and H2AK119ub change. The compartment measure describes relative contact preferences. It does not establish whether structure directs the chemical change. Verification of total modified calls and transcriptional alternatives is still in progress.

[Full contact analysis](investigations/contacts/cg_response.md) · [Figure](investigations/contacts/figures/cg_axes.pdf)

### Jai's denominator question

The original odds ratio of 3.115 (ordinary conditional interval 2.96–3.28) reflects 5,936/16,619 significant 5mCG gains at adult H2AK119ub gains versus 2,929/19,352 at peaks where H2AK119ub did not pass the threshold. All positive estimates give 10,866/16,619 vs 8,693/19,352. The median 5mCG difference at gains is +1.74 points. The relative effect is substantial, yet the direction and magnitude vary. Neighbors are dependent and calls are sensitive to read depth. [Reproduction](investigations/spatial/legacy/legacy_peaks.tsv) · [Odds](investigations/spatial/legacy/legacy_odds.tsv) · [Earlier plot](investigations/spatial/earlier/102k_mc_vs_k119ub_scatter.pdf).

## 4. A genotype-linked fragment interferes with pUC19

Thirty-three mutant evoC reads carry shared junctions. The same junctions occur in ten mutant ATAC and H3K27ac libraries and none of ten controls. Excluding both strands of eight overlapping CpG pairs reduces a 13.28-point EM-seq control discrepancy to 0.82 points. The earlier argument that a control explains the evoC CH difference loses nearly all support. The genomic non-CG measurements still need caution. The DNA source remains unresolved.

[Read-level analysis](investigations/assay_qc/README.md) · [Control figure](investigations/assay_qc/spike_in.pdf) · [Before and after regression](investigations/assay_qc/regression_check.pdf) · [Supporting non-CG and recombinant MeCP2-GST work](investigations/noncg/README.md)

## 5. Corrections to review before using existing results

* In the EC2 [Hi-C panel 4G](investigations/contacts/audit.md), H3K27me3 direction labels were reversed. The corrected adult gain bins have more positive control PC1 than loss bins. The current 3 × 3 loop tables reproduce with TMM.
* The [adult nuclear RNA results](investigations/rna/REPORT.md) do not support the proposed reduction of Tet1, Tet2 and Tet3 transcripts. TET protein, activity and recruitment remain unresolved. The [early RNA workbooks](investigations/rna/tables/p12_workbook_gene_comparison.tsv) differ by one mutant library.
* Some genotype reference BigWigs are [single numbered examples](results/core/reference_identity.tsv). Primary genotype analyses here use replicate tracks where available. [ABC recovery](investigations/contacts/abc.md) also found contact and activity values set to zero when a promoter crossed an eligibility threshold.

See [the test index](memory/hypotheses.md), [literature](literature/README.md), [review](reviews/design/assessment.md), [shared methods](code/core/README.md), [operational status](STATUS.md) and [outstanding work](CONTINUATION.md).
