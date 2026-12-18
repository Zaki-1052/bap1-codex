<!-- investigations/architecture/boundary.md -->
# The boundary table needs a row check

**The per-type boundary counts in the deposited mouse Table S6 of [Tan et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC11059189/) generally disagree with the test statistic printed on the same row.** The values match almost perfectly as an unordered set. This matters for analysis at the stated coordinates. It does not affect our primary 1 Mb calculations, which use Table S4 and the contact data.

![Statistics check and contact comparison](figures/boundary_check.png)

[Vector figure](figures/boundary_check.pdf) · [Plot code](code/audit_plot.py) · [Audit](results/boundary_audit.tsv.gz) · [Original source and hash](../nuclear/results/supplements_files.tsv)

In A, brighter hexagons contain more rows. In A and B, the dashed line indicates equality. Panel C uses 29,031, 30,611 and 31,678 eligible 25 kb bins for the printed rows, and 29,030, 30,610 and 31,676 for the reassignment. The window sizes and outcomes are method checks. Agreement in C played no role in matching individual counts to statistics.

## How I checked the assignment

The supplement reports 41,028 selected mouse loci, all with FDR below 0.001 for a multi-type difference. For each structural type, I checked that probability equals boundary count divided by total cells. The fractions agree in all 15 columns. I then reconstructed the 2 × 15 table of cells with and without a boundary by structural type. I calculated the Pearson χ² statistic and checked it with a second formula and scipy.stats.chi2_contingency on a systematic sample.

- Only 17 of 41,028 agree in row order at relative tolerance 10⁻⁸. In the first row at chr5:131,875,000–131,900,000 (within Auts2), the counts imply 58.036, versus 1,183.781 printed. The Spearman correlation across rows is −0.066.
- Sorting yields a maximum absolute discrepancy of 9.78 × 10⁻¹². The sorted match is strong evidence for misalignment of columns. It does not by itself show which coordinates belong to each statistic.
- I inspected supplementary Fig. S23B. It centers four examples on prominent peaks in a genomic χ² track. Within each 8 Mb image interval the largest deposited statistic is at the depicted center on chromosomes 16, 4 and 15. On chr5 the peak lies 100 kb from the displayed center, within the central elevated stretch. This supports preserving the coordinates together with their printed statistics.
- I inferred the count row for each genomic row by matching the statistic to absolute tolerance 10⁻⁹. I retained 41,014 unique matches. I excluded one group of 12 and one pair with tied candidates. For Auts2 the match is Excel row 32,812. In that row the late Purkinje boundary probability is 0.364, against 0.011 in S4 granule cells.
- The inferred mapping restores spatial continuity without using genomic proximity in the match. Across 36,480 consecutive same-chromosome pairs of 25 kb positions, correlation of S4−S2 probability changes is 0.942 after reassignment and 0.135 in printed order. Correlations of individual stages S1–5 are 0.971–0.977 after reassignment and 0.106–0.188 originally. Smoothing is expected from the imputed maps. This also shows why these positions cannot be treated as independent observations.

[Recomputation](code/audit_s6.py) · [First log](logs/audit_s6.log) · [Unique reassignment](code/recover_s6.py) · [Excel row mapping and probabilities](results/recovered_boundaries.tsv.gz) · [Reassignment log](logs/recover_s6.log) · [Neighbor checks](results/boundary_continuity.tsv) · [Code](code/boundary_checks.py)

This is an inferred reconstruction. The authors have not confirmed it. I cannot identify the original cause. I did not test the human sheet. The script does not modify the deposited table.

## Does independent bulk Hi-C support the reconstruction?

I measured insulation in the lab samples as minus log₂ mean observed/expected of cis pixels bridging the candidate, skipping the central 25 kb bin. Each side spans 100, 200 or 400 kb. This uses [the shared 25 kb contact bands](../contacts/code/band25.py) from the same lab 5 kb data, original sample labels and the [same chromosome-specific ICE and distance normalization](../contacts/hic_methods.md). Coverage must include ≥80% of crossing pixels across all libraries. The alternative subtracts the mean score at the two flanking positions one window plus one bin away. It tests for a local peak above neighboring insulation.

I regressed each sample's insulation score on the probability change from S2 to S4, then compared the slopes across samples. The original [as-printed analysis](results/boundary_effects.tsv) and [local version](results/boundary_local.tsv) are invalid for interpreting signs. The reassigned data yield the following.

- At 400 kb the correlation between probability change and control age difference rises from −0.044 to +0.296. Slope per SD is +0.090 [95% library interval +0.066, +0.115] in controls, +0.087 [+0.064, +0.110] in mutants. The interaction is −0.003 [−0.027, +0.021]. The 200 kb correlation is +0.199. The 100 kb value is +0.072 and approaches zero after adjustment for the S2/S4 midpoint and chromosome. S5 versus S1 shows broadly similar size dependence, but S1 includes 1,390 cells, versus 1,359 in the cerebellum-only S4 metadata subset. The original designation also occurs outside the cerebellum.
- The local comparison gives a control maturation correlation of +0.262 at 400 kb. Its interaction is −0.009 [−0.025, +0.008]. At 100 kb the adjusted-for-flanks interaction is −0.0048 [−0.0079, −0.0016], opposite to the unadjusted +0.0048. The direction of modest genotype effects depends on the window and scoring rule. The stronger observation is that both genotypes exhibit age-related separation.
- Among 36,324 matched bins with ≥100 common cytosines and an external megabase score, rising boundary prevalence accompanies a smaller age increase of 5hmCG in control cerebellum. Adjusted for mean S2/S4 boundary prevalence, chromosome and regional partner CpG change, the control age slope is −0.816 percentage points per SD of prevalence change. Its mutant-minus-control difference is +0.162 [+0.132, +0.192], chromosome interval [+0.125, +0.202]. The corresponding differences for 5mCG and classified sum are −0.220 and −0.058. These are weak associations across loci (interaction r = +0.085, −0.076 and −0.027). The independent references share cells, structure labels and measurement chemistry. These data cannot isolate a molecular effect of insulation.

[Bulk calculation](code/boundary.py) · [Local background](code/local_boundary.py) · [Reassigned estimates](results/recovered_effects.tsv) · [Local estimates](results/boundary_local_reassigned.tsv) · [Molecular comparisons](results/boundary_molecular.tsv) · [Per-bin ICE](results/boundary_ice.tsv.gz) · [Per-bin unbalanced](results/boundary_raw.tsv.gz). The raw signal tables preserve the original S labels for auditing. Use the separate mapping above for subsequent analysis.

**Caution at Auts2.** A separate [coverage check](results/low_coverage.tsv) found zero common CpG dyads across chr5:131.5–132.5 Mb in the 16 evoC libraries. Only 0–14 of 9,716 reference CpGs were represented per library in the supplied tracks in this window. This is missing information. No claim about the DNA modification or genomic integrity of this interval follows. It does not affect the Hi-C result.
