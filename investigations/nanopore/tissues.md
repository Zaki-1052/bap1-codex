<!-- investigations/nanopore/tissues.md -->
# Cortex and cerebellum disagree at the same CpGs

**Across neighboring CpGs, the 5hmCG association with TET preference often reverses in whichever tissue loses modified CG.** I first used the cerebellar developmental labels in both tissues. A disagreement in the strand result prompted a separate test with cortical labels. Much of the difference in cortex depends on how much modification remains at P39.

![Different tissue labels and the association of H with TET preference](figures/tissues.png)

[PDF](figures/tissues.pdf) · [Plot data](results/tissue_figure.tsv) · [Full estimates](results/cortex.tsv.gz) · [Counts across assignments](results/cortex_support.tsv) · [Tissue contrasts](results/cortex_contrasts.tsv)

## Why compare the two tissues?

[Schutsky et al.](https://doi.org/10.1038/nbt.4204) used ACE-seq to estimate 5hmCG in purified NeuroD6-positive cortical excitatory neurons at about six weeks. Their [Fig. 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC6453757/) identifies two input amounts merged into each map. I use one aggregate observation for each of neurons, WT embryonic stem cells and Tet triple knockout stem cells. These are distinct from the two whole-cerebellum mice sequenced by nanopore. [Input audit](inputs.md#ace-seq-gse116016)

On 4,915,196 common dyads in 992,971 tiles, the preferred TET strand has higher H overall. Adjusting for the methyltransferase scores gives +1.28 [1.25, 1.31] points per oriented SD in cerebellar nanopore and +4.84 [4.80, 4.89] in cortical ACE. The same calculation gives +0.73 [0.71, 0.74] in WT ESCs and +0.019 [0.012, 0.026] in TKO ESCs. Even holding the immediate 4-mer fixed, slopes are +1.13, +4.46, +0.69 and −0.085, respectively. The residual TKO signal is small but detectable. The 21-base shifted score gives +0.007 and +0.052 in cerebellum and cortical neurons in the marginal model. [Same-position estimates](results/ace_comparison.tsv.gz) · [Methods](ace.py)

These are average associations. At an individual CpG, strand preference accounts for only part of the measured difference. After removing the chromosome-specific mean at each oriented 8-mer, the two nanopore mice have a correlation of 0.202 [0.197, 0.208] in plus-minus H differences. The correlation of their mean with cortical ACE is 0.027 [0.026, 0.029], with TKO ACE 0.0067 [0.0055, 0.0079]. Shared assay effects can contribute to the correlation between nanopore mice. Coverage and biological differences can reduce agreement between assays. [Covariance and correlation](results/ace_correlation.tsv)

Under the cerebellar loss labels, the **same-CpG H slope is −1.12 in cerebellum and +2.28 in cortex** on this common support. That disagreement remains in the record. The tissues, cell compositions, assays and ages differ together.

## What changes when cortical DNA defines the trajectory?

I [specified a follow-up](cortex_plan.md) using the control MethylC-seq samples from [Li et al.](https://doi.org/10.7554/eLife.66909), male frontal cortical excitatory pyramidal nuclei. The six P0 measurements represent one animal each. At P39 there are two controls, each pooled from two animals. These external age labels come from bisulfite resistance. I didn't construct a joint molecular fraction by dividing one cohort's ACE signal by another cohort's bisulfite signal. [Sample identities](results/li_inputs.tsv) · [Control coverage and selection](methods.md#comparison-with-cortical-neurons)

The following comparisons use sites shared by nanopore, neuronal ACE and the Li control libraries. ESC coverage is no longer required. Within a row the two measurements use identical CpGs. Between rows the genomic populations differ.

| Window selection | Eligible dyads | ACE H slope in a tile | Cerebellar H slope in a tile | ACE H slope across strands | Cerebellar H slope across strands |
|---|---:|---:|---:|---:|---:|
| Cerebellar loss | 79,965–83,537 | −0.84 | −2.68 | +2.35 | −1.12 |
| Cerebellar stable | 3,512,414–3,644,102 | +2.42 | +0.85 | +5.17 | +1.17 |
| Cortical loss | 595,820 | −2.00 | +0.51 | +1.02 | +1.60 |
| Cortical stable | 2,485,738 | +2.98 | +0.72 | +5.71 | +1.11 |
| Cortical loss, cerebellar stable | 305,483–317,724 | −1.57 | +1.13 | +1.49 | +1.82 |
| Cortical stable, cerebellar loss | 15,257–16,148 | +2.00 | −2.45 | +5.40 | −0.98 |
| Loss in both tissues | 33,257–34,913 | −3.18 | −2.95 | −0.22 | −1.29 |

For each assay, I calculated the loss-minus-stable slope difference under each tissue's labels and subtracted the cerebellar comparison from the cortical one. This gives −1.72 in ACE and +3.32 in nanopore for the within-tile slopes. Their difference is −5.04 [−5.23, −4.84]. The corresponding strand contrast is −4.65 [−5.07, −4.24]. The [signed contrasts](results/cortex_contrasts.tsv) use chromosome omissions across all groups jointly.

Across all 110,338 qualifying cortical loss tiles, the cortical ACE strand slope remains positive at +1.02 [0.93, 1.12]. It reaches −0.35 [−0.49, −0.21] in the preselected group ending below 40% modified CG at P39, with 234,767 dyads across 40,972 tiles. It is +0.82 [0.67, 0.97] at 40% to below 60%, and +3.03 [2.86, 3.19] at ≥60%. Requiring coverage in the two ESC maps too leaves −0.36 in that low group in neuronal ACE and +0.019 in TKO ESCs. In the overlap of both tissues' losses, the cortical ACE estimate of −0.22 has a genomic interval of [−0.60, +0.15].

## How much follows the endpoint?

I next [matched on the late control total](endpoint_plan.md). For each tissue I classified trajectories with part of the controls, matched windows on five-point bins of the same controls' late T, and assessed the remaining T difference using separate controls. I estimated each tissue's H slopes with its external assay on the shared CpGs. The cells in the table are differences in H slopes, in points per SD, for normal loss minus the indicated comparison.

| Tissue and comparison | Within tile, before → matched | Across strands, before → matched | Held-out late T difference after matching |
|---|---:|---:|---:|
| Cortical ACE vs stable | −4.90 → −0.43 | −4.59 → −0.36 | +0.57 |
| Cortical ACE vs gain | −2.37 → −0.46 | −2.29 → +0.34 | +0.71 |
| Cerebellar nanopore vs stable | −3.53 → −1.97 | −2.29 → −1.81 | +0.24 |
| Cerebellar nanopore vs gain | −2.45 → −2.09 | −2.19 → −1.15 | +1.17 |

[Matched effects and intervals](results/endpoint_key.tsv) · [All levels and variants](results/endpoint_matches.tsv.gz) · [Support and effective sizes](results/endpoint_support.tsv) · [Ten-point endpoint strata](results/endpoint_bins.tsv.gz)

The cortical result shrinks substantially. For loss versus gain, the sign of the cortical strand contrast changes after matching. In cerebellum, the loss-minus-gain difference in strand slopes remains −1.15 [−1.36, −0.94] even with similar measured late totals. Separate age groups, unequal initial states, residual differences in test T, 5hmCG content and different biological backgrounds all remain possible explanations. The P0-to-P39 comparison spans more of early postnatal development than P12 to adulthood.
