<!-- investigations/lineage/README.md -->
# Bap1 loss has different effects at different steps of granule-cell maturation

**The mutant changes the balance between specific developmental programs. A single shift to a younger or older state fits poorly.** In P12 bulk nuclei the H3K27ac ratio of mature to progenitor sites defined at P4–7 falls. Yet the ratio of P14 to P4–7 sites rises, even among sites defining the same broad differentiation state. In adults the latter ratio falls. The strongest increase in CG modification appears at sites preferentially accessible in mature granule neurons.

These observations separate two aspects of development. Which regulatory sites distinguish a granule neuron from a progenitor at a given age? Which sites distinguish granule neurons at different ages? The questions need different genomic comparisons. A mutation that suppresses a transient regulatory program can make a tissue appear either older or younger depending on the comparison. We cannot yet tell how much comes from cell proportions or altered activity in the same cells.

![Regulatory intervals from a normal single-cell atlas measured in Bap1 cohorts](figures/states.png)

[Vector figure](figures/states.pdf) · [Normal atlas measurements](results/external_activity.tsv.gz) · [Lab chromatin by library](results/chromatin_libraries.tsv.gz) · [DNA by library](results/evoc_libraries.tsv.gz) · [Implementation and reproduction](methods.md)

## Separate stages using independently identified sites

[Sarropoulos et al.](https://doi.org/10.1126/science.abg4696) profiled mouse cerebellar nuclei across embryonic and postnatal development. From their normal atlas I used distal cis-regulatory elements that the authors found unusually accessible in one cell state. I checked the expected activity pattern by summing the published peak matrix for each stage, reference sample and cell class. The six postnatal groups [show maximum average signal in their assigned state](results/external_marker_matrix.tsv). This verifies the interpretation of the grouping. The authors already selected the sites for these properties. No Bap1 measurement enters the selection. These normal nuclei are independent of the mutant study.

The developmental labels belong to the **reference sites**. A “P63 site at P12” means that a lab P12 library was measured at genomic coordinates that were particularly accessible in normal P63 granule cells. The authors' P4–7 mature group represents a postmitotic granule-cell state present early, with a different accessibility profile from later mature groups. It does not mean those cells are equivalent to adult neurons.

For H3K27ac I computed the log₂ ratio of mean signal in the first versus second stated set within each lab library. Positive mutant minus control means the first set has more signal relative to the second. We compare ±500 bp windows, with 4 control and 4 mutant P12 libraries and 5 of each genotype in adults.

| Sites in numerator / denominator | Loci | P12 effect | Adult effect | Adult minus P12, 95% interval |
|---|---:|---:|---:|---:|
| Mature / progenitor, P4–7 | 778 / 784 | −0.176 | −0.304 | −0.128 [−0.295,+0.040] |
| P14 / P4–7, differentiating | 1,364 / 571 | +0.146 | −0.212 | −0.358 [−0.444,−0.271] |
| P14 / P4–7, mature | 781 / 778 | +0.173 | −0.261 | −0.435 [−0.625,−0.244] |
| P63 / P14, mature | 2,376 / 781 | +0.069 | +0.109 | +0.040 [−0.085,+0.165] |

[All effects](results/chromatin_effects.tsv.gz) including other cell classes, control levels and alternative specifications. The first row has lower H3K27ac in the ratio in both stages. The next two show strong differences between the stage-specific genotype effects. Those rows agree with the [Frank et al. comparison](../development/README.md). I repeated the analysis after excluding any reference window within 4 kb of a Frank primary center. The P14 vs P4–7 interactions remain −0.332 [−0.411,−0.253] among differentiating sites and −0.337 [−0.525,−0.149] among mature sites.

### One prospective prediction failed

I expected a lower P63-to-P14 mature ratio in adult mutants. The estimated effect instead was +0.109 [−0.015,+0.233] in normalized H3K27ac. The rank-based difference was near zero and the estimate differed among genomic subsets. There is little evidence for the proposed lowering. An unqualified interpretation of the Frank result as lost temporal contrast at *every* step of maturation should be discarded. See [what was predicted](../../memory/hypotheses.md).

Two checks use primary alignment data. In the eight [early H3K27ac libraries](../fragments/results/H3K27acEarly_effects.tsv), keeping high-quality fragments with distinct endpoints gave +0.178 [0.096,0.260] for P14 vs P4–7 mature sites and −0.194 [−0.267,−0.122] for P4–7 mature vs progenitor sites. In the 12 [adult ATAC libraries](../fragments/results/ATAC_effects.tsv), the equivalent P14 vs P4–7 mature comparison gave −0.285 [−0.444,−0.125]. P63 vs P14 in adult ATAC gave +0.117 [0.040,0.194]. This is consistent with preferential vulnerability of a stage-specific group. The assays measure different aspects of regulatory chromatin.

## DNA modification selects the later groups

The two mature reference sets both gain 5mCG and 5hmCG in the 401 bp center in adult mutants. The 5hmCG response in the flanks differs. At P63-selective sites 5hmCG decreases there, giving a strong difference between the two positions. At P14-selective sites the flanking effect is uncertain.

| Mature sites | Shared loci | Center Δ5mCG | Center Δ5hmCG | Flank Δ5mCG | Flank Δ5hmCG | Spatial Δ5hmCG |
|---|---:|---:|---:|---:|---:|---:|
| P4–7 | 735 | +2.14 | +0.67 | +0.48 | +0.36 | +0.32 |
| P14 | 730 | +3.63 | +2.14 | +2.75 | −0.23 | +2.37 |
| P63 | 2,283 | +4.73 | +2.96 | +5.93 | −0.99 | +3.95 |

Percentage points, adult mutant minus control. “Spatial” subtracts the 501–2,000 bp flank change from the center change. Among the P63 sites it is +3.95 [3.30,4.60]. The contrast between the P63 and P14 mature groups is **+1.58 [1.19,1.96]**. It is +4.91 [4.56,5.26] between P63 mature and P14 differentiating sites. Requiring the ±2 kb windows to be separate from the primary Frank sites gives +1.38 and +4.49, respectively. [All CG estimates](results/evoc_effects.tsv.gz).

The ordering in DNA differs from the H3K27ac comparison. P63 sites show the **larger** gain in the spatial 5hmCG contrast but no correspondingly larger relative fall in adult H3K27ac compared with P14 sites. The groups start differently. At P63 sites the control flanks contain 28.11% 5hmCG versus 23.31% around P14 sites. Control H3K27ac is also much greater at P63 sites. The result can reflect different starting chromatin, room for change, regional transcription or regulatory activity. It does not by itself establish a difference in the timing of molecular deposition.

## Implications for the developmental interpretation

The [RNA study](../rna/COMPOSITION.md) reports an early increase in cell-cycle and progenitor transcripts with a decrease in mature granule markers. A lower P4–7 mature-to-progenitor H3K27ac ratio is directionally consistent with that pattern. The P14-to-P4–7 and P63-to-P14 ratios make a single linear maturation shift an inadequate summary. These are genomic relationships across assay cohorts. Differences in the distribution of proliferating progenitors, cells in transition and established neurons may be part of the phenotype.

The [adult cell mixtures](../composition/README.md) and [matched and split-collection analysis](../specificity/) constrain simple technical and composition models. They leave several plausible mechanisms. A stage-resolved, lineage-purified comparison of accessibility, acetylation, nuclear RNA and separate CG modifications near P7, P12–14 and after synapse formation would tell us whether the lower P4–7 program reflects a smaller cell population or altered regulation within a stage. Intermediate times are especially important for distinguishing a retained 5hmCG peak from altered turnover.
