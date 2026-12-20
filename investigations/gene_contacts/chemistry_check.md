<!-- investigations/gene_contacts/chemistry_check.md -->
# Another chemistry detects the increase in total modified CG

**The local increase that helps explain the 5hmCG result is also visible in EM-seq.** I made this [prediction before the comparison](chemistry_check_plan.md), after inspecting the [5 kb result](scale.md) in evoC and other data from the EM-seq and WGBS studies. I kept both sets of ranks fixed. The top 584 genes have the highest mean H3K27ac in a normal P20 granule reference. Within each gene, high and low refer to the two extreme fifths of 5 kb positions by that same signal.

I asked whether the **mutant-minus-control difference in total modified CG is larger in the high positions**. Neither new comparison separates 5hmCG from 5mCG. They cannot verify the two forms individually or their ratio, even when they agree on the total.

## Compare all eight adult pools at the same CGs

The [deep EM archive](../em_strands/methods.md) contains a random 0.5% sample of the earlier eligible sequence grid and a sample enriched for normal developmental changes. I used the random selection first. Keep each CpG with both strands observed in all eight EM samples and the original common evoC support. A gene needs sampled CpGs at both ends of its local H3K27ac ranking. Give those CpGs equal weight in each tail, and then each gene equal weight. This changes the weights and the subset from the original 5 kb calculation. The evoC comparator below uses exactly the same CpGs as EM.

| P20 rank, paired positions | Genes | CGs high / low | High change | Low change | High − low [95% over chromosomes] |
|---|---:|---:|---:|---:|---:|
| Top, EM-seq | 147/584 | 317 / 304 | +4.34 | −1.29 | **+5.63 [3.81, 7.46]** |
| Top, evoC | 147/584 | 317 / 304 | +4.75 | −1.89 | **+6.65 [4.80, 8.50]** |
| Rest, EM-seq | 416/2,338 | 852 / 763 | +0.22 | −0.98 | +1.20 [0.47, 1.94] |
| Rest, evoC | 416/2,338 | 852 / 763 | +0.45 | −0.94 | +1.39 [0.42, 2.36] |

The top group's EM change exceeds the remaining genes’ by +4.43 points [2.38, 6.48]. The EM minus evoC difference in the top group's high-minus-low contrast is −1.02 [−2.49, +0.46]. Each bracket in this paragraph uses chromosome omissions. The observation is clearer for direction than magnitude.

All four EM pool contrasts in the top group are positive, ranging from +5.34 to +6.33 points. A separate t interval over these four sex-by-batch differences is [4.88, 6.38] around their mean of +5.63. **The two assays use all the same 24 adult donors.** To compare separate donors, male EM gives +5.86 and female evoC +6.77. Female EM gives +5.41 and male evoC +6.52. Each of these uses only two pools per genotype. Reversing assignments reuses the samples. [All genomic estimates](results/chemistry_check.tsv) · [Four individual pool contrasts](results/chemistry_pools.tsv) · [Sample links](../cohorts/results/deep_EM_evoC.tsv).

The direction persists when requiring three observations per strand in each EM library (+5.39 at 137 genes), weighting strands by depth (+5.57), or allowing a different set of genes in each arm and weighting each CpG equally (+5.92 in EM and +6.28 in evoC). The P21 ranking gives +2.79 in EM and +3.91 in evoC in 99 genes with both arms. In the separate targeted sample of the developmental extremes, 240 top P20 genes have both arms and give +9.30 and +9.28. Selection uses the control age contrast and the two samples can overlap. The larger estimate is specific to those positions.

## Four pilot mice

I also applied the prediction to [the pilot Bismark files](../../results/core/wgbs_samples.tsv) from four individual male mice. Each mouse later contributed one third of a deep pool. I used the two contrasts defined by those pool batches, then the other two pairings as sensitivities. They reuse the mice. The female evoC comparison uses separate mice. Each row requires coverage of a dyad in both WGBS samples and in both local tails within a gene. WGBS counts both strands together where present.

| Mutant − control | Top genes covered | Shared CGs high / low | WGBS gap [genomic interval] | evoC gap | Female-only evoC gap |
|---|---:|---:|---:|---:|---:|
| 3391 − 3139 | 580 | 21,581 / 21,057 | +2.86 [1.50, 4.22] | +5.09 | +5.26 |
| 3201 − 3200 | 463 | 4,750 / 4,899 | +3.59 [0.82, 6.36] | +5.51 | +5.64 |
| 3201 − 3139 | 495 | 5,948 / 5,921 | +2.96 [0.77, 5.16] | +5.19 | +5.05 |
| 3391 − 3200 | 578 | 17,265 / 17,195 | +3.65 [2.38, 4.93] | +4.64 | +4.94 |

In the first pair, WGBS is 2.23 points below evoC [−3.54, −0.93]. Even the two deep male pools containing those mice differ by +4.82. The second pair is less precise. Matching only calls on the same strand gives +2.52 and +3.06 in those two pairs. All four mice together cover both tails of just 204 genes at common dyads (+8.45 [3.88, 13.02]). Requiring a shared strand across all four leaves 84 genes and +1.57 [−6.21, 9.35]. For the second P21 ranking one original pair gives a top-minus-rest estimate of −0.71 [−4.24, 2.82]. Small differences in protection efficiency, site representation and the contributions of individual animals are plausible. No interval over genomic locations measures variation between independent pilot cohorts.

## What was checked

The [extraction](code/chemistry_sites.py) starts from the [earlier exact CpG grid](../discordance/code/same_gene.py), [frozen weights](results/scale_weights.parquet), [pilot strand counts](../direction/strands.py) and [original zip payloads](../../verification/check.py). The four WGBS rows in the stored panel are in the order 3139, 3200, 3391 and 3201 in the analysis. The sample names govern. A zero-based reference cytosine at p maps to Bismark positions p+1 and p+2. At each CpG I cross-checked the pilot count sums and confirmed that the complete per-bin evoC measurements reproduce the 5 kb observations. Among 1,685,102 common CpGs in either set of extremes, 511,140 have at least one pilot per genotype. Another selection identifies 28,680 in the EM panel, including 5,900 with the random indicator. The union contains 531,775. [Numerical panel](results/chemistry_sites.parquet) · [Coverage](results/chemistry_coverage.tsv) · [Inputs](results/chemistry_sources.tsv).

The [comparisons](code/chemistry_contrasts.py) average the two observed EM strand fractions within a CpG, with a depth-weighted sensitivity. For the evoC dyad use all modified observations divided by all usable reads. For the WGBS strand check, average only strand fractions observed in all mice in a comparison. The [pool table](code/chemistry_pools.py) uses a nominal 95% t interval with 3 degrees of freedom. For the genomic intervals use the 19 autosomes as omission units, with selection fixed and weights renormalized. No group fell below the minimum support stated in the plan.

The [independent calculation](../../synthesis/code/verify_chemistry.py) reads both original strand archives and separately selects and aggregates the tails. It checks 144 matched estimates and their genomic intervals. In its source-data mode I also recovered every retained pilot count from the four Bismark coverage files. [Source check](../../synthesis/logs/chemistry_source.log) · [Extraction](logs/same_bases.log) · [Calculation](logs/other_chemistry.log) · [Pool estimates](logs/chemistry_pools.log).

A downloaded copy suffices for `python -B synthesis/code/verify_chemistry.py` from `research/`. To rerun collection from earlier retained matrices use a private research copy, [the S10 inputs](methods.md#rebuild-the-analysis), [pilot WGBS and sequence grids](../direction/reproduce.md) and these commands from the EC2 workspace root.

~~~bash
source research/code/activate.sh
cd research/investigations/gene_contacts
bash code/run.sh new_sites code/chemistry_sites.py
bash code/run.sh new_measurements code/chemistry_contrasts.py
bash code/run.sh new_pools code/chemistry_pools.py
cd ../../synthesis
bash code/run.sh new_counts_check code/verify_chemistry.py --raw-wgbs
~~~

Only the first and last commands that run Python in this sequence require larger external materials. The result increases confidence in the regional **total** response. It does not supply a second Bap1-mutant cohort or independent measurement of the hydroxymethylated share.
