# Study - Lineage - Overview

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


---

# Study - Lineage - Methods

<!-- investigations/lineage/methods.md -->
# Cell-state reference, definitions and checks

[Sarropoulos et al., Science 2021](https://doi.org/10.1126/science.abg4696) is the source of all cell-level annotation and accessibility data in this analysis. Its developmental markers are independent of the Bap1 estimates. I inspected the [author archive](https://apps.kaessmannlab.org/mouse_cereb_atac/), the published methods and the following files at GitHub revision `042178ff03765b753a13aea2ae2f02880ec477ac`.

* [Peak calling](https://github.com/ioansarr/mouse-cerebellum-atac/blob/042178ff03765b753a13aea2ae2f02880ec477ac/001_processing_and_annotation/006_ArchR_PeakCalling.Rmd) uses ArchR's reproducible peak set and a peak-by-cell matrix.
* [Peak annotation](https://github.com/ioansarr/mouse-cerebellum-atac/blob/042178ff03765b753a13aea2ae2f02880ec477ac/001_processing_and_annotation/009_PeakAnnotation.Rmd) constructs the peak key directly from chromosome, start and end of the genomic ranges. It uses an accessibility frequency threshold for robust peaks. We use the range coordinates of the original keys. For all 261,642 rows the inclusive width is 501 bp. We subtract 1 from Start and keep End to get mm10 BED intervals. The source code also used coordinates as written in an intermediate BED file. This could affect some of the authors' edge annotations by one base. We calculate centers and distance to gene starts from the range convention.
* [Marker selection](https://github.com/ioansarr/mouse-cerebellum-atac/blob/042178ff03765b753a13aea2ae2f02880ec477ac/003_global_CRE_activity/003_DA_peaks_byCellState_ArchR.Rmd) calls ArchR markers at FDR <0.01 and log₂ fold change >3, then keeps robust markers assigned to one cell-type/state label. These are not explicit pairwise P14 vs P63 tests. I retain released membership, including values printed as 3.0 due to precision. The matrix has 50,815 such assignments.

## Processing

[reference.py](reference.py) retrieves the three [files and recorded hashes](results/reference_sources.tsv) and [reference_matrix.R](reference_matrix.R) reads the SummarizedExperiment with the private mariner R distribution. The 261,642 rows and 91,922 cell barcodes agreed in order with the two public text tables. The sparse matrix contains 681,742,741 nonzero entries, ranging from 1 to 5. We keep the original values. It is a processed peak matrix. We sum by cell type and source library and preserve the 466 group totals, including small subsets for diagnostics. Matrix multiplication agrees with all row and column sums and 5,000 individual direct group calculations. [Log and versions](../../logs/lineage_matrix.log).

For the normal reference only, each group-specific column is divided by its sum across peaks and multiplied by one million. Figure A shows the mean over marker loci, then the equal-weighted mean across samples for the relevant stage. For P4–7, combine the original postnatal cell-state assignments at P4 and P7, using one female and one male library per age. P14 and P63 groups have two reference libraries each. Require ≥50 nuclei in each reference library of the displayed group. The P14 and P63 markers can already be accessible in related states. That biological overlap matters in interpreting ratios. [Sample sizes](results/source_libraries.tsv) · [Cell group means](results/external_activity.tsv.gz).

I used the full 258,052 autosomal coordinates for lab signal extraction. Marker analyses require passing Cre and alignment masks across ±2 kb, the published intergenic or intronic label, distance greater than 2 kb from the nearest protein-coding gene start in GENCODE vM25 and no CpG island overlap. The external study's correlation-based targets are annotations only. [All sites and selection fields](results/cre_coordinates.tsv.gz) · [Anchor processing](anchors.py). Establishing a difference between two groups of loci does not establish that the same Bap1-mutant cell moved between developmental states.

[profiles.py](profiles.py) calls the same [library tests](../development/code/external_contrasts.py) as the independent Frank comparison. Chromatin contrasts use the difference between mutant and control group means of log₂ signal ratios. Each library supplies one value. Secondary methods use rank differences and contrasts of enrichment relative to signal 2,001 to 10,000 bp from the center. Other specifications include all clean loci, removal of CTCF, intronic/intergenic subsets, chromosome exclusions and separation from earlier Frank loci. The stricter separation test excludes any overlap between the ±2 kb windows of either set. The distinct `no_frank_peak` flag excludes overlap of the atlas 501 bp site with any of the Frank 401 bp anchor intervals.

CG analyses use the common 16-library grid, separately averaged by library, with classified fractions in each region. The 501–2,000 bp flanks subtract the 1,001 bp sums from the 4,001 bp sums after converting to integer thousandths. Require one or more measured CGs in *both* windows and weight loci equally. The group contrast and comparison between reference classes are direct differences within libraries. The 95% t intervals adjust for the recorded chromatin preparation groups or use separate genotype variances if no batch is known. The DNA analysis uses sex and batch strata in adults and sex at P12. The interaction subtracts the earlier effect from the adult effect and uses separate stage variances with Satterthwaite degrees of freedom. Label permutation diagnostics are conditional on exchangeability. The lab samples are the same underlying cohorts as other investigations. Exploratory P values in the output are nominal. They do not adjust for the choice of developmental labels, alternative definitions or assays. The [eight early H3K27ac and twelve adult ATAC alignment controls](../fragments/README.md) address processing, with more detailed age and batch data.

## Reproduction

Run [core preparation](../../code/core/README.md), [spatial analysis](../spatial/methods.md) and the [Frank anchor construction](../development/methods.md) first. The original R object is 2.06 GB. Its uncompressed analysis needs substantially more RAM.

```bash
source research/code/activate.sh
l="$RESEARCH/investigations/lineage"
"$PY" "$l/reference.py"
"$MARINER/bin/Rscript" --vanilla "$l/reference_matrix.R" "$WORK/downloads/lineage" "$WORK/retained/lineage"
"$PY" "$l/anchors.py" --phase metadata
"$PY" "$l/anchors.py" --phase measure --workers 3
"$PY" "$l/profiles.py" --stage DNA
"$PY" "$l/profiles.py" --stage chromatin
"$PY" "$l/figure.py"
```

[Retrieval](../../logs/lineage_ref.log) · [External counts](../../logs/cre_external.log) · [Lab panel](../../logs/cre_lab.log) · [CG calculation](../../logs/cre_dna.log) · [Histones, accessibility and GST](../../logs/cre_chromatin.log) · [Plot](../../logs/lineage_figure_counts.log). The [first plotting error](../../logs/lineage_figure.log) was an incorrect name for the number of eligible loci. The displayed count now uses `n1`. I inspected the final PDF rendering. [Chronology](../../memory/hypotheses.md).

### Distance sensitivity

The original prose incorrectly described the distance filter as applying to all genes. The code used [the coding-only table](../../results/core/genes.tsv.gz). The [developmental DHS and Zic analyses](../development/methods.md) call the full GTF parser instead. A check prompted by the [Zic1/4 locus study](../polycomb/) reproduced all 258,052 coding-gene distances in the normal atlas. Using every vM25 gene start excludes 7,608 additional sites, leaving 175,962 eligible elements. This rule does not address every transcript start.

The adult minus P12 log₂ H3K27ac effect for mature P14 relative to P4–7 sites shifts from −0.435 to −0.434. For differentiating granule cells the analogous effect changes from −0.358 to −0.356. The adult contrast at mature P63 versus P14 changes from +0.109 to +0.105. The [two collection splits](../specificity/README.md) now give +9.48 and +9.50 points in spatial 5hmCG, compared with +9.41 and +9.45 for the coding filter. These small differences do not change the interpretation. See [eligibility](results/distance_check.tsv.gz), [counts](results/distance_check_counts.tsv), [all granule contrasts](results/distance_check_effects.tsv.gz), [deciles](results/distance_check_atac.tsv) and the [execution record](../../logs/lineage_distance.log).

Run this sensitivity study after the [fragment analyses](../fragments/README.md) and the listed lineage commands with `"$PY" "$l/distance_check.py"`.
