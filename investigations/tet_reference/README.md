<!-- investigations/tet_reference/README.md -->
# Does Bap1 loss resemble loss of TET activity?

**The laboratory should withdraw the numerical estimate of partial TET impairment.** At sites that normally become active later, the spatial distribution of 5hmCG changes in the same direction after either perturbation. Which sites show that pattern depends strongly on the developmental reference. The available TET profiles added little to predictions of Bap1 sensitivity among individual genes.

In [a comparison matched on P7 Purkinje modification and CpG density](balance.md), the late-versus-early spatial response in TKO is +3.05 points using normal Purkinje accessibility and +0.41 using sorted granule-cell acetylation. The corresponding Bap1 effects are +0.20 and +2.28. This supports a dependence on developmental context. Assay, age and element definitions differ as well as lineage.

![Normal history sensitivity](figures/history.png)

[Vector figure](figures/history.pdf) · [Estimates and intervals](results/history_primary_effects.tsv)

The TET experiments involve different cell types, genotypes, ages and chemistries. They test whether particular predictions recur under a TET perturbation. They cannot tell us how much TET activity remains in a Bap1 mutant.

**The control matters.** The [full six-library study](full.md) shows why. At 4,744 later-accessible Purkinje sites with the same CpGs represented across all assays, the raw TKO-minus-WT 5hmCG difference is positive at the center against either control (+2.83 or +4.23 percentage points). In the flanks the two controls give opposite signs (−1.10 or +3.92). Across 764 long genes the sign switches again (−1.26 or +2.17). Enforcing nonnegative estimates at individual cytosines before averaging increases the apparent center effect by 4.92 points under a pooled-control analysis.

![Sensitivity to control and estimation method](figures/technical.png)

[Vector figure](figures/technical.pdf) · [Numerical results](results/technical_plot.tsv) · [Read-level methods](full_methods.md) · [Quality and conversion](chemistry.md) · [How well the gene response transfers](genes.md)

These estimates use a Q20 threshold. I found unusually strong selection against C in early TKO reads. Removing the TKO threshold or discarding the first quarter before deduplication leaves the balanced PC-late versus early spatial difference at +3.12 to +3.24 points. See [the complete quality check](chemistry.md).

## One consequential correction

The historical comparison applied a cutoff to a quantity that falls as sequencing coverage falls. Among 14,292 genes labeled as complete 5hmCG loss after Tet1/2/3 deletion, **14,077 have positive knockout 5hmCG signal in the actual input.** With no biological effect, changing only the density of recorded bases reproduces nearly the original median shift and much of its rank correlation with Bap1. That undermines the reported 3.3% and 8.7% comparisons and the interpretation of an on/off TET response. [Reconstruction, downstream uses and proposed correction](history.md)

![Coverage effect on the historical ratio](figures/coverage.png)

## What a genetic perturbation tells us

[Stoyanova et al.](https://doi.org/10.7554/eLife.66973) used conditional deletion of Tet1, Tet2 and Tet3 in Purkinje cells (PCs), with recombination beginning around P7. Their [Figure 2](https://cdn.elifesciences.org/articles/66973/elife-66973-fig2-v1.jpg) shows normal developmental changes in expression, accessibility and DNA modifications. [Figure 4G](https://cdn.elifesciences.org/articles/66973/elife-66973-fig4-v1.jpg) focuses on PC regulatory regions with increased accessibility from P0 to adult that the authors associated with genes showing altered expression in the mutant. Both 5mCG and 5hmCG can remain higher after TET loss at sites that normally lose both. This is precedent for a counterintuitive observation. Less subsequent oxidation could leave previously acquired 5hmCG at the site. The measurements don't follow the same molecules over time or identify the final removal step.

I tested a broader population using the deposited WT ATAC peaks without conditioning on mutant RNA or DNA. For each age the peaks must overlap in both replicates. **Late** means a replicate-supported adult center with neither P0 replicate called there, and **early** the reverse. These are calls, so they do not establish de novo opening or complete closure. P7-to-adult methylation follows the interval when the knockout is expected to act. I used [the existing Frank H3K27ac history](../development/README.md) and [sorted granule-cell history](../nuclear/timing.md) to ask about the same genomic positions under Bap1 loss.

### The response follows developmental context

The main measurement is the mutant-minus-control 5hmCG difference inside ±200 bp of a center, minus that difference 501–2,000 bp away. I retained only CpG dyads represented on at least one identical strand in all four PC profiles and measured in every lab evoC library. An element must have such a dyad in both windows. Both experiments then contribute a measurement at the same element and the same dyads.

![Developmental history and spatial response](figures/spatial.png)

[Vector figure](figures/spatial.pdf) · [Data](results/paired.tsv.gz) · [Differences between groups](results/paired_contrasts.tsv.gz) · [Bap1 libraries](results/paired_libraries.tsv.gz) · [Crossed comparisons](results/crossed.tsv)

The table gives **late minus early** for this spatial measurement in percentage points. These figures use published tracks. Each interval resamples chromosomes with libraries held fixed. It addresses dependence over genomic regions and sensitivity to which chromosomes enter. It cannot measure mouse-to-mouse variation. The PC triple knockout (TKO) has just one public BS and OxBS assay pair. The control bigWigs merge replicates.

| Normal reference | Late / early sites | PC TKO | Bap1 mutant cerebellum |
|---|---:|---:|---:|
| PC ATAC, P0 to P56 | 29,469 / 11,460 | +5.37 [4.39, 6.53] | +0.28 [0.13, 0.42] |
| Frank cerebellar H3K27ac, P7 to P60 | 4,109 / 3,902 | +0.22 [−1.64, 1.92] | +5.27 [4.80, 5.78] |
| Sorted granule H3K27ac, P10 to P20 | 5,408 / 4,919 | +0.26 [−1.00, 1.60] | +1.89 [1.52, 2.28] |

At PC-late sites the processed TKO estimate rises at both center and flanks (+8.98 and +2.71 points). At Frank-late sites the adult Bap1 estimate rises at the center and falls in the flanks (+2.00 and −2.02). The broader similarity is relative enrichment of 5hmCG at the center. The predicted negative TKO flank response is unsupported in these profiles. Bap1 differences use four pools per genotype and age. See [sample relationships](../cohorts/README.md) for uncertainty about exact age and cell mixture.

The last two groups in the figure ask what happens when histories disagree. I developed that comparison after inspecting the table above. At the Frank center, 198 sites are late by PC ATAC and early by Frank acetylation. Another 121 are early by PC ATAC and late by Frank. Comparing those two sets in that order gives **+9.40 points in the TKO** [2.50, 16.43] and **−3.49 in Bap1** [−4.64, −2.36]. The Bap1 interval using the four sex-by-batch pool differences is [−5.58, −1.40]. But discordant sites using the sorted granule reference give inconclusive differences, +4.90 [−3.08, 13.54] and −0.27 [−2.09, 1.32]. The direct raw R1 check on the discordant Frank sites is inconclusive after matching (−0.31 [−13.99, 14.09] in TKO). The references also differ in developmental timing, assay, peak geometry and selection. The crossed result cannot uniquely identify cell type as the explanation.

At **930 sites** called late in both the sorted granule and PC panels, the WT center normally loses 5mCG in both comparisons. Normal 5hmCG at the center falls by 6.16 points in PCs but rises by 4.80 in the lab. Despite this difference in timing or developmental course, the processed spatial shift is positive in both experiments (TKO +5.63, Bap1 +2.75). This particular TKO estimate is sensitive to coverage. Requiring both strands leaves 185 sites and yields −0.38 [−3.67, 4.07]. Among the 252 with complete six-channel coverage, the estimated TKO BS sum still rises strongly in the center (+18.56 [13.99, 24.21]). The signed central H difference is +5.86 [−1.11, 14.09]. The strongest evidence for a shared direction concerns each experiment's own broader late set.

### Why a raw check matters

The [deposited profiles](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE166423) estimate a nonnegative 5hmCG difference between BS and OxBS. The constraint can inflate estimates at low depth. About 80% of TKO strand records and 31% of adult control records assign essentially the entire site to one state. In a [conditional example](results/lowdepth.tsv), one draw from each assay per site, with the published WT values as underlying probabilities, would inflate PC-late 5hmCG by 5.35 points at centers and 4.74 at flanks. Those assumptions are illustrative. Actual per-site read depths are absent from the tracks.

An initial [raw read check](raw.md) supports greater relative 5hmCG at PC-late centers. It was superseded by the [full Q20 comparison](full.md). It also shows why unadjusted channel subtraction across regions is unreliable. The BS and OxBS reads sample very different sets of CpGs. The sign of a small flank effect depends on how one adjusts for that sampling. Magnitudes from the processed profiles need particular caution.

## Which active genes respond?

I compared 764 clean autosomal protein-coding genes ≥100 kb with at least 100 jointly measured CpGs and adult expression evidence from both the PC and normal granule RNA references. RNA defines whether a gene is expressed independently of the Bap1 genotype effect. Exact criteria and sensitivity sets, including 2,229 shorter jointly expressed genes, are in the [methods](methods.md).

The processed estimates show why a common sign of the 5hmCG share is insufficient. The share falls for 520/764 genes in TKO and 649/764 in Bap1, including 458 in both. But the **amount** of 5hmCG increases at 574/764 genes in TKO and decreases at 659/764 in Bap1. Only 172 have negative estimates in both. At 487, it rises in TKO and falls in Bap1. These noisy gene estimates from different assays do not establish effects at individual genes. [Signs, means and medians](results/gene_groups.tsv.gz) · [Joint signs and correlations](results/gene_correlations.tsv.gz)

* WT adult share correlates across experiments (Spearman ρ = 0.615), as does WT adult 5mCG (0.651). The genotype changes in share correlate much less (0.130 [0.059, 0.194]). The correlation is 0.095 [0.024, 0.162] for the 5hmCG change and 0.012 [−0.065, 0.097] for the classified sum.
* Among the long active genes I identified those where controls lose at least two points of 5mCG and gain at least two of 5hmCG with age in both systems. I used a separate half of CpGs and a separate half of each lab group to measure the response. Across the two ways to split training and test sets (317 and 331 genes), adult Bap1 differences are +1.91 to +2.35 for 5mCG and −2.42 to −1.92 for 5hmCG. The processed PC differences are +6.25 to +6.27 and +1.35 to +1.62, respectively. PC sample and estimation biases remain shared across splits.
* In [leave-one-chromosome-out predictions](results/gene_predictions.tsv), both lineages' normal RNA and CG measurements plus gene length and density give Q² of 0.31 and 0.36 for the Bap1 5hmCG differences in linear ridge models. Adding the corresponding TKO estimate changes Q² by +0.0027 and −0.0003. Adding the TKO measurement in models with quadratic terms changes it by −0.022 and −0.010. That is little evidence of transferable prediction beyond normal state. Noisy measurements and different biology both attenuate transfer.

The original paper's examples illustrate why gene choice matters. Gpr63 goes from 22.1% 5hmCG at P7 to 5.5% in adult WT and 25.6% in TKO across 131 shared dyads. Calb1, already largely demethylated at P7, shows much smaller adult differences. At the same Gpr63 positions, adult lab values are about 7.7% control and 7.4% mutant. [Locus table](results/examples.tsv), including the study's large demethylated regions. These are checks on a published pattern. Regions selected for low adult WT methylation favor positive TKO differences and cannot establish an unbiased effect size.

## A second perturbation and the mechanistic boundary

An [independent cortical Tet1 comparison](cortex.md) uses a direct 5hmC assay and both a catalytic mutant and a deletion. Held-out responses are much larger within each study than across studies. Array layout and the different tissues limit a mechanistic interpretation. I would not treat weak agreement as evidence that TET enzymes are uninvolved.

The [actual adult RNA contrast](../rna/REPORT.md) argues against a large general fall in Tet1/2/3 transcripts. [Zhu et al.](https://doi.org/10.1016/j.neuron.2015.11.030) did observe lower global 5hmC after Tet1/3 knockdown in cultured P7 granule cells. That is relevant cell-type evidence, but their perturbation and readout do not identify which loci Bap1 would affect.

The comparison supports a specific possibility. TET-dependent removal at sites undergoing active remodeling can leave high central 5hmCG when interrupted. Bap1 mutant centers can also gain 5hmCG beyond both measured control ages. That feature requires a trajectory more complex than retention of the measured P12 average. Continued production from increased methylation supply, changes in later oxidation, selection of cells at an unmeasured intermediate state, altered gene activity and cell mixture remain viable. The most discriminating follow-up would combine measurements of the three TET proteins and oxidation intermediates with separate modified-C species in the same granule-cell stages, including intermediate ages. A matched TET perturbation and Bap1 comparison in the same lineage would test whether the same loci and flanking changes actually recur.

[Methods](methods.md) · [Reproduction](reproduce.md) · [Search history](checkpoint.md) · [Historical correction](history.md)
