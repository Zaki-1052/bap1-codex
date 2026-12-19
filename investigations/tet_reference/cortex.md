<!-- investigations/tet_reference/cortex.md -->
# A catalytic Tet1 reference in cortex

**Bap1-sensitive CpGs show much less separation in the Tet1 comparisons than in held-out Bap1 samples.** I see a small association with Tet1 knockout and little support for a broad site-by-site match to the catalytic mutant. The plate design and different lineages limit the comparison.

![Transfer to held-out sample groups](figures/transfer.png)

[Vector figure](figures/transfer.pdf) · [Held-out contrasts, intervals and sample values](results/array_heldout.tsv) · [Original splits](results/cortex_transfer.tsv.gz) · [Unselected groups](results/cortex_groups.tsv.gz)

## Why this assay?

[Foong et al., 2024](https://doi.org/10.1080/15592294.2024.2374979) tested a catalytically inactive Tet1 allele (HxD) and a germline deletion. They used whole cortex from male mice at 3–5 months. The [GEO profile](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE271375) contains 8 WT, 8 HxD and 8 KO animals with separate bisulfite (BS) and BS plus APOBEC (bACE) treatments. I use their deposited beta values, following their definition of bACE as the direct 5hmC measurement and BS as 5mC plus 5hmC. Estimating 5mC by subtraction couples that estimate to 5hmC. These are array signals. Their sensitivity, specificity, range and scale can differ from evoC.

The direct 5hmC readout avoids a positive-only difference between two noisy low-coverage sequencing measurements. The single-gene perturbation, lifelong exposure, tissue mixture, age and probe design make this a challenging comparator. This dataset provides no calibration of TET activity in developing granule cells.

From 283,955 CG-targeting entries in the [mm10 MM285 manifest](https://github.com/zhou-lab/InfiniumAnnotationData/tree/main/Anno/MM285), I required autosomal sites with high mapping quality (≥30 on A, also on B for type I), a unique target coordinate after this filter, complete SeSAMe calls on all 48 arrays and no overlap with the lab's two exclusion masks. I checked all 185,259 remaining coordinates against reference CpGs. Exactly 178,687 also had calls in all 16 lab evoC pools. This selection is sensitive to genotype-dependent missingness. It emphasizes measurable array probes. [Mapping code](code/cortex.py) · [Audit](logs/cortex_fixed.log)

## Why I changed the split

The original odd/even split showed a large shared component between Tet1 knockout and HxD, with much smaller associations to Bap1. The change in average bACE signal across KO rep numbers and substantial variation between specimens prompted an audit of plate identity. I used both channels of the original IDAT files for each processed profile. [Scanner metadata](results/array_design.tsv) retains GEO labels and matching processed names before any corrections. The `mean` column is a processed mean over common type II probes under that name. See [code](code/array_qc.py), the [IDAT field definitions](https://rdrr.io/bioc/illuminaio/src/R/readIDAT_nonenc.R) and [source log](logs/array_qc.log).

* The control and KO arrays share no barcode in either channel of treatment. Knockout and plate effects therefore can't be separated from that comparison alone.
* For type II probes, I correlated each processed sample's residual pattern with each raw green/(green + red + 1) profile in the corresponding treatment. I removed each probe's mean across arrays and each sample's mean residual. This checks sample identity. I used the deposited values for the analysis. In both treatments 17/24 raw samples matched their nominal processed label best. Six matched another number in the **same genotype** with high correlation. Processed WT5, WT6, WT7 and WT8 correspond most closely to raw WT6, WT7, WT8 and WT5. HxD5 and HxD7 exchange places. Neither processed HxD6 profile has a confident raw match. This could reflect differing numbering or input sets. It doesn't establish a genotype error. [All correlations](results/array_label_check.tsv.gz)
* The principal sensitivity drops the two unmatched HxD6 profiles. HxD8 shares chips with KO1–4, which would link the two splits, so I dropped that sample as well. The resulting [high-correlation matches](results/array_correspondence.tsv) all exceed 0.8. Test half 1 uses processed numbers 1–4 on each genotype. Half 2 uses 5–8, with only HxD5 and HxD7 available in HxD. No chip appears across halves. HxD and WT arrays within each half share chips, but position effects remain possible. I kept each processed genotype assignment unchanged. The exploratory check that kept HxD8 failed the chip independence criterion and stopped [before analysis](logs/array_heldout.log).

## What transferred?

Within each training half, I divided probes by assay design and control values. For each of bACE and adult control evoC 5hmCG, I used eight quantile bins. For each corresponding sum I used three. I compared the lowest and highest fifths of the training mutant-minus-control 5hmCG change within each joint stratum, using equal counts in the two tails and dropping strata with fewer than five probes. The unadjusted and genotype-mean strata in [the sensitivity table](results/array_heldout.tsv) address dependence on this choice.

A cell in the figure is the held-out mutant effect in the low group minus its effect in the high group. A negative value means the original ordering recurs. Each split uses two adult Bap1 pools per genotype from one batch to define or match groups, and the two pools per genotype from the other batch to test them. The two genotype contrasts within each cortex half share WT samples. The Bap1 comparison uses a separate experiment. Splits reverse train and test roles and reuse the same loci.

At sites selected for **Bap1 5hmCG response**, the Bap1 differences are −1.87 and −1.70 points. Those same sites give +0.06 and −0.02 points in HxD, and −0.16 and −0.25 points in Tet1 KO. Conversely, selections by HxD and KO give differences between −0.08 and −0.40 points in Bap1. They give much larger differences, −1.31 through −2.69 points, in the two cortical perturbations. [Code](code/array_heldout.py) · [Logged matrices](logs/array_heldout_fixed.log)

Matched and unmatched point estimates differ. For example, the HxD selection gives −0.40 and −0.37 in held-out Bap1 without adjustment and −0.24 and −0.08 after control matching. Conditioning on noisy control measurements can introduce or suppress an association. The two halves each contain few animals. Pointwise 95% intervals use Welch's method for cortex differences and sex-stratified paired differences within a batch in Bap1 (only two differences per split). They ignore plate confounding and all selection across analyses. I would not use a small point estimate here to rule out a meaningful Tet1 contribution.
