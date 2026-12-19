<!-- investigations/evoc_strands/specificity.md -->
# What else follows the strand direction?

**Several enzyme profiles reproduce the direction of the T change. A prediction about the ordering of TET-favored sequences failed. The association extends to intergenic DNA.** These [follow-ups](predictions.md#how-specific-is-the-sequence-association) use the already studied Bap1 measurements. The choice of additional enzyme data came from [an independent review](../../reviews/strand_biology/README.md).

## Related enzyme profiles

I repeated the original all-library, ≥1 call per strand analysis at 78,951–83,323 normally gaining CpGs per selection. The first five models below include a constant, three competing scores and +21 bp A and TET negative controls. The last two include separate TET3 loss and net gain scores. [All fitted terms](results/specific_slopes.tsv.gz) · [Counts](results/specific_slopes_support.tsv.gz).

| Alternative to the original fit | Change in total modification strand slope, points per SD |
|---|---:|
| Original | −1.444 [−1.539,−1.349] |
| Continuous DNMT1 rate with methylated opposite cytosine | −1.371 [−1.470,−1.272] |
| With hydroxymethylated opposite cytosine | −1.302 [−1.401,−1.203] |
| With unmodified opposite cytosine | −1.387 [−1.480,−1.295] |
| Alternate DNMT3A reaction and continuous DNMT1 | −1.365 [−1.483,−1.248] |
| Original DNMT3A with TET3 cellular responses and continuous DNMT1 | −0.996 [−1.077,−0.915] |
| Alternate DNMT3A with the two cellular responses and continuous DNMT1 | −1.079 [−1.189,−0.968] |

The M, H, T and depth outcomes are fitted separately. I preserved the original conditional model for comparison. In the table the response is T and the reported coefficient is always the one for the indicated DNMT3A profile. The reference SD differs between assays. The continuous DNMT1 values use the log of the published substrate rates. The alternative DNMT3A values use empirical means for an oriented six-base sequence. In [a DNMT3A-only preparation](../../reviews/strand_biology/enzymes.md), the opposing profile indicates strong sequence preference but the conditional fit *also assigns a positive coefficient to DNMT1*. That is direct counterevidence to treating the model as a list of enzyme contributions. The alternative preparation has an unresolved orientation and repeat discrepancy. It does not replace the original score.

Gao et al.'s [Supplementary Table 1 and Fig. S9](https://doi.org/10.1038/s41467-020-17109-4) clarify another limitation. The main high-coverage CG experiments used hemimethylated substrate. In Fig. S9 the sequence preferences on methylated-partner and unmodified-partner substrates at NNCGNN correlate at 0.83 for DNMT3A and 0.91 for DNMT3B. I inspected both the table and figure. The orientation in our analysis cannot tell us which side a writer targeted first.

At strong A, restricting to 2,860–2,993 sites where the two cellular TET3 score differences are each under 0.5 SD gives a decline of **2.48 points** [1.89,3.06] in the T gap. Requiring a strong preference by the alternate DNMT3A measurement alone gives −3.37 [−3.62,−3.13] in the independently defined group of 22,861–24,038 CpGs. The decline extends beyond a single lookup table.

## A sequence-specific prediction that did not transfer

[Ravichandran et al.](https://doi.org/10.1126/sciadv.abm2427) measured the response to induction of a TET3 catalytic domain in cycling mouse embryonic stem cells. [The separate reanalysis](../../reviews/strand_biology/tet.md) measured the difference in ACE protection after induction. ACGA and CCGA gained more than their reverse complements, whereas CCGT gained less. I asked about the same signed contrast in *observed adult control H* in neuronal regions of normal gain. These are different biological and chemical comparisons.

| Oriented central four bases vs reverse complement | CpGs per selection | Adult H gap, points | Mutant change in H gap |
|---|---:|---:|---:|
| ACGA vs TCGT | 9,013–9,446 | +1.10 | +0.38 |
| CCGA vs TCGG | 10,584–11,314 | +4.49 | −0.22 |
| CCGT vs ACGG | 12,315–13,028 | +2.30 | −0.52 |

The control CCGA gap exceeds CCGT by 2.19 [1.94,2.43]. The ACGA gap is **1.21 smaller** [0.81,1.60], the reverse of the prediction. CCGT has the opposite sign from the stem-cell change. These data do not support using the response to that induction as a direct readout of the normal neuronal H profile. Different sequences, total modified fractions and substrate availability can all affect the result. [Sequence measurements](results/specific_sides.tsv.gz) · [Denominators](results/specific_sides_support.tsv.gz).

## Gene direction and nearby CpGs

I annotated CpGs at least 1 kb inside a single GENCODE vM25 protein-coding gene and inside the corresponding vM10 gene used for our RNA analysis, with consistent chromosome and strand. The expressed set required an average ≥100 normalized counts across the seven control libraries. This threshold is a selection by RNA abundance, unrelated to a differential-expression threshold. I used <10 for a low-count sensitivity, with the remainder separate. The distant group required a distance of >10 kb from overlapping any vM25 gene interval, subject to BED endpoints. The original T slope shift was −1.21 [−1.36,−1.06] among 27,488–28,488 sites in 2,182–2,211 expressed genes, and −1.47 [−1.64,−1.30] at 23,866–25,464 intergenic sites. Some independent transcription and annotations may be missing.

I matched the same reference 8-mer under both gene orientations. Each occupied word contributes weight equal to the smaller count, divided equally within each side. Half of the difference between plus-minus strand gaps when genes point forward and when genes point backward estimates the mean coding-minus-template difference for this word-balanced group. The matched mass was 9,685–10,080 per orientation. This gave +0.10 [−0.12,+0.32] for T in adult controls and −0.18 [−0.41,+0.05] for the genotype difference. A small M contrast remained (adult +0.25, effect −0.29). These choices cannot settle the direction of expression-related H asymmetry in all genes.

[Emperle et al.](https://doi.org/10.1093/nar/gkab600) reported more co-modification of particular pairs of cytosines separated by nine or twelve *intervening* bases. At 11 or 14 bp between forward C positions, I contrasted nearest neighbor to the right with nearest neighbor to the left, excluding ties and matching the central 8-mer as above. The comparisons had 730–784 units of matched mass per direction. The expected inward preference was unclear. Half the difference between reference strand gaps in adult control T was +0.09 [−0.90,1.08] and the mutant effect was +0.03 [−0.74,0.79]. At offsets 7–8 the corresponding values were +0.08 and −0.08. Other distances, four-base matching and further matching on number of CpGs within 100 bp are in the [full results](results/specific_other.tsv.gz) and [support](results/specific_other_support.tsv.gz). `8gc` denotes the local CpG-count bins 0–1, 2–3, 4–7, 8–15 and ≥16 additional CpGs. Even an exact zero would not exclude cooperative methylation of both sites on individual molecules.

[Annotation](context.py) · [Per-position data](results/context.parquet) · [All scores](results/alternative_profiles.tsv) · [Implementation](specificity.py) · [First attempt with wrong column suffixes](../../logs/evoc_context_part1.log) · [Verified field names](../../logs/evoc_annotation_part1.log) · [Model](../../logs/evoc_specific_slopes_part1.log) · [Sequence classes](../../logs/evoc_specific_sides_part1.log) · [Alternative axes](../../logs/evoc_specific_other_part1.log) · [Reproduction](methods.md).
