<!-- investigations/tet_reference/history.md -->
# What generated the binary TET response?

**Withdraw the numerical claim that Bap1 loss recreates 3–9% of a Tet triple-knockout effect.** In section 26, most genes labeled as losing every hydroxymethylated call still have positive 5hmCG signal in the source data. Reducing the simulated number of measured positions while holding wild-type composition constant nearly reproduces the reported result.

![The coverage artifact](figures/coverage.png)

[Vector figure](figures/coverage.pdf) · [Code](code/legacy_plot.py) · [Reconstruction](code/grid.py) · [Denominator test](code/legacy.py) · [Estimates](results/floor.tsv) · [Verification](logs/floor_ties.log)

## What the original comparison tested

[Original interpretation](historical/section_22_26_tet_dnmt3a_mechanism.md) · [Preprocessing](historical/preprocess_tet_ko_bigwig.R) · [Section 26](historical/section_26_tet_ko_comparison.R) · [Gene inputs](historical/tet_ko_gene_signal.tsv) · [Matched genes](historical/tet_ko_comparison_matched_genes.tsv) · [Reported statistics](historical/tet_ko_comparison_summary.tsv)

Within the synchronized `mariner_hi-c/biomodal/downstream/` repository, `docs/results/section_22_26_tet_dnmt3a_mechanism.md` lines 108–121 interprets a graded Bap1 effect compared with a predominantly binary TET response. It cites 68.5% of genes losing 5hmCG completely in the TET experiment, 3.3% absolute attenuation and 8.7% relative attenuation. The same absolute attenuation entered panel E in section 81, confirmed by `logs/a4/81_tet_mechanism.txt` lines 62–64.

The TET dataset is [Stoyanova et al., 2021](https://doi.org/10.7554/eLife.66973), [GSE166423](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE166423). López-Moyado et al. is an attribution error in the historical code and notes. The paper studies Purkinje cells with a Pcp2-Cre deletion of Tet1, Tet2 and Tet3 beginning around P7. Hydroxymethylation acquired earlier can persist. Even an ideally measured knockout need not erase 5hmCG at every locus.

I inspected `scripts/preprocess_tet_ko_bigwig.R` and `scripts/viz_sections/section_26_tet_ko_comparison.R`. The former imports single-base scores and averages weighted coverage over a whole gene, treating unobserved positions and non-CpG bases as zero (lines 159–164). If those two averages are M and H, the share H/(M + H) cancels the common length. But lines 202–212 set the ratio to zero whenever **M + H < 0.01 per gene base**.

That threshold acts on both CpG density and track coverage. It hits the sparser experimental track much harder. Across autosomes the adult control profiles cover 36,195,549 strand positions and the knockout covers 9,009,655. The average gene can fall below 0.01 even when many individual calls are positive. In Lypla1, the stored adult knockout averages are 0.002612 and 0.001025. The sum triggers the rule and a share near 0.282 becomes zero. The control share remains 0.3175, creating the appearance of complete loss. [Recomputed quantities by gene](results/legacy_remade.tsv.gz) · [Coverage](results/coverage.tsv)

Section 26 joins by symbol and computes a relative difference with a second floor on the control share. The historical comparison includes chrX. Of 20,851 matched genes, 14,292 have relative change −1. In **14,077 of those 14,292**, the table used to make that call has positive knockout H. Also, 5,602 of 5,632 genes with a stored control share of zero have positive control H. Rounded input values limit reconstruction near the cutoff. Eight matched names have a start discrepancy beyond the expected one-base convention. These small discrepancies cannot explain the result.

## Reproducing and perturbing the calculation

For 19,988 matched autosomal genes I imported the deposited scores in Python, converted the coordinates reported in `data/tet_ko_gene_signal.tsv` from 1-based inclusive to BED intervals, summed scores over covered positions of each strand, divided by gene length and reapplied the floor. Every original control and knockout 5mCG, 5hmCG and share value matched to the reported six-decimal precision. This verifies how the calculation arose. The next steps change one input or rule at a time.

| Calculation | Evaluable genes | Relative change −1 | Median TKO − WT share, points | Spearman ρ with historical Bap1 difference |
|---|---:|---:|---:|---:|
| Original rule | 19,988 | 13,862 | −26.43 | 0.217 |
| Same WT composition at TKO record density | 19,988 | 13,496 | −26.00 | 0.201 |
| Recompute shares without floor | 19,796 | 642 | +0.12 | 0.116 |

In the second row I multiplied each control M and H by the gene's ratio of knockout to control record counts, then applied the original rule to the resulting averages. Zero records produce zero under the original rule. No knockout modification scores enter this counterfactual. The modest apparent correlation with Bap1 can therefore arise even with no TET-dependent change in composition. The second row shows a sufficient artifact. It does not imply that the true changes are zero.

Removing the floor alone leaves a different set of cytosines in the two experimental groups and a low-depth measurement problem. The 642 remaining gene-level changes of −1 are estimates at those positions, often with few records, and cannot establish complete biological loss. The [matched comparisons](README.md) address coverage and use the actual changes at jointly covered CpGs.

## Consequences for the laboratory

The 3.3% and 8.7% comparisons, distributional contrasts, relative-loss categories and residual analyses from section 26 are unsuitable for mechanistic inference. The TET scatter comparisons in sections 61f and 78d also read the same delta column (lines 597–618 and 352–377 of their visualization scripts). Remove or replace that evidence and the corresponding section 81e attenuation panel. The [input hashes](results/input_hashes.tsv) identify the source files.

The error is specific to the external calculation. It leaves the internal Bap1 measurements intact. Separately, predicting a Bap1 change from control 5hmCG cannot identify the causal enzyme. There is a shared control in a control-versus-change regression. Baseline abundance can predict which changes exceed a threshold even for other mechanisms. The 5hmCG fraction depends on both deposition and oxidation dynamics, and the share of the modified pool measures composition. Neither measures catalytic flux. This audit did not refit the other sections' mechanistic models.
