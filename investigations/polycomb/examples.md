<!-- investigations/polycomb/examples.md -->
# What do the manuscript examples establish?

**The Lsamp and Zbtb20 gene-body changes are clear in the mapped reads, even though their main intervals are absent from the archived H3K27me1 comparison.** The Rims1 and Mctp1 examples concern regulatory regions outside those genes. The interpretation depends on measuring a gene, a candidate enhancer or membership in a peak list.

The manuscript contrasts active H2AK119ub gains with low H3K27me3 near Mctp1 and Rims1 (Fig. 2G) against correlated H2AK119ub and H3K27me3 gains near Lsamp and Zbtb20 (Figs. 3D and 4A). The exact positions of those browser-view examples remain uncertain. I used every qualifying site under the definitions below, without selecting on the H3K27me3 response. These candidates should be distinguished from [the three Fig. S5D profiles](me1_design.md#direct-test-of-the-manuscript-illustrations), whose plotted coordinates could be recovered directly.

## Whole-gene measurements

The denominators and count models are described in [the gene study](methyl_states.md). The first three chromatin columns are edgeR log₂ mutant/control effects on retained, disjoint coding-gene regions including introns. The H3K36me2 column is a change in the genotype average of log₂(1 + normalized plotting signal), based on all six samples per genotype. The RNA estimates come from the [whole-gene joint RNA model](../rna/REPORT.md) at vM10-matched gene IDs. Bold estimates indicate FDR <0.05 in their respective analyses. H3K36me2 has no such test in this table.

| Gene | Adult H3K27me1 | Adult H3K27me3 | Adult H3K27ac | Adult H3K36me2 | P11–12 RNA | Adult RNA |
|---|---:|---:|---:|---:|---:|---:|
| Lsamp | **−1.117** | **+0.993** | **−0.950** | +0.265 | −0.041 | **−0.717** |
| Zbtb20 | **−1.300** | **+3.179** | **−1.095** | +0.040 | −0.059 | **−1.088** |
| Rims1 | +0.094 | +0.216 | +0.143 | +0.173 | +0.049 | −0.066 |
| Mctp1 | **−0.414** | −0.118 | **−0.237** | +0.348 | **−0.411** | **−0.640** |
| Syt1 | **−1.950** | **+3.023** | **−2.098** | +0.045 | **−1.710** | **−2.151** |
| Reck | **+1.615** | +0.211 | **+0.275** | −0.083 | −0.239 | +0.006 |
| Plxnb1 | **+1.842** | +0.362 | **+0.359** | −0.059 | +0.360 | +0.173 |
| Elovl2 | **+1.838** | −0.089 | +0.157 | −0.122 | −0.012 | −0.022 |

The RNA genotype-by-age estimates are −0.676 for Lsamp and −1.028 for Zbtb20, with adjusted P of 6.5 × 10⁻⁸ and 3.8 × 10⁻⁹. By P12, Zbtb20 already has increased H3K27me3 (+0.869, adjusted P = 0.00088). For Lsamp the corresponding estimate is +0.128 (adjusted P = 0.71). The early nuclear RNA estimates for those two genes have adjusted P near one. This does not prove the changes were zero. In Syt1, large RNA losses are already apparent at the earlier stage. The change of effect between ages has adjusted P = 0.15. Mctp1 shows an RNA decrease without a corresponding whole-gene H3K27me3 increase.

The last three genes are the H3K27me1 increase examples in Fig. S5D. For two, there is also evidence of an increase in **relative H3K27ac** in this analysis. Their adjusted P values are 0.043 for Reck and 0.021 for Plxnb1. The magnitude of an increase and the final level within the full interval are different questions. At the original Plxnb1 RefSeq interval, a mutant H2AK119ub consensus peak also covers 14.9% of the sequence. These observations qualify a general claim of little other chromatin signal. [Peak and read distributions in the full set of intervals](marker_context.md)

[All numerical estimates, false discovery rates, retained lengths and held-chromosome predictions](results/paper_profile_initial_genes.tsv) · [Coding interval assignments](results/h3k27me1_examples.tsv) · [Original assay contexts](results/marker_checked_initial_examples.tsv) · [Reconstruction](code/paper_profile.py)

## Local candidates

For Lsamp and Zbtb20 I required a summit within the vM25 gene span. For Rims1 and Mctp1 I searched the upstream 500 kb in transcript direction and required the summit itself to be outside every annotated vM25 gene, including noncoding genes. In all four cases the summit must have a significant adult H2AK119ub gain and be inside a control H3K27ac peak. I also recorded whether the whole ±2 kb interval cleared all genes, whether acetylation was significantly lower and whether the site met the [primary 4,752-site criteria](README.md).

The table uses the raw adult H3K27me3 count model. A supported increase refers to a genotype effect at a summit-centered 4,001 bp window. The endpoint test separately asks whether the mutant level can be distinguished from the lower decile of the signal in [an earlier late H3K27me3 set](adult.md). These sites share some windows and surrounding sequence. Counts across each selected neighborhood describe that locus and are not independent replications.

| Locus | Candidates | Supported H3K27me3 increases | Median log₂ change among fitted | Mutant endpoint below / above / unresolved / not fitted | H3K36me2 positive estimates |
|---|---:|---:|---:|---:|---:|
| Lsamp body | 22 | 20/22 | +2.769 | 22 / 0 / 0 / 0 | 22/22 |
| Zbtb20 body | 17 | 17/17 | +3.244 | 13 / 1 / 3 / 0 | 9/17 |
| Rims1 upstream | 5 | 2/5 | +1.184 | 5 / 0 / 0 / 0 | 5/5 |
| Mctp1 upstream | 4 | 0/4 | +0.423 | 3 / 0 / 0 / 1 | 4/4 |

None of the 48 candidate **points** lies in an adult mutant H3K27me3 consensus peak. Each candidate with a fitted H3K27me3 effect has a positive estimate. The Zbtb20 candidate ub_443 at zero-based chr16 position 43,505,942 has +3.332 log₂ and the only supported endpoint above the benchmark. At Lsamp all 22 candidates show H3K36me2 increases, with median +0.484 by the six-sample comparison. This combination of gains illustrates that the inverse association after matching is probabilistic. A single mark does not specify the local response.

For the Rims1 neighborhood two candidates have supported increases at chr1 positions 22,987,682 and 23,258,047. Their fold estimates are +1.335 and +1.370, with adjusted P 0.010 and 0.039, yet both end below the reference. Of the four Mctp1 candidates, ub_1377 lies within a promoter-interacting fragment in the [separate P7 granule-precursor study](pif.md). It has too few adult H3K27me3 counts for the fitted comparison. That P7 fragment does not identify the exact adult enhancer or establish regulation of Mctp1.

Thus the illustrations are consistent with different relative signal profiles and generally low final H3K27me3 at the upstream candidates. A browser view does not establish PRC2 independence, the absence of a small increase, the target gene, or a causal effect of coincident marks on expression.

[All candidate sites and effects](results/paper_profile_initial_candidates.tsv) · [Alternative criteria and counts](results/paper_profile_initial_counts.tsv) · [All 139 initial positions](results/paper_site_candidates.tsv) · [Independent P7 promoter contacts](results/paper_site_contacts.tsv) · [Selection and readout code](code/paper_examples.py)

