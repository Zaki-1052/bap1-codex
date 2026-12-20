<!-- paper/Hi-C-review.md -->
# Bap1 Hi-C results to check together

**The main loop associations hold up. The priority is to verify which overlap tests reached the current layout.** In the EC2 reference panels, some peaks fall outside their comparison sets and most randomized peaks fall outside the intended space. I would set aside the affected significance calls until we compare versions.

## Which files supplied the figures?

The December 6 plots in `hic/cool/paper` match their source tables in all 68 cells of 1C and all 42 cells of 2E, including dot sizes, colors and shading. The 2E notebook identifies the server plot as a reference. A separate local layout or subsequent correction could differ.

| Version | Domains and compartments | Loop enrichment |
|---|---|---|
| September Figures.docx | 1D. The volcano is 1C. | 2H has eight pink cells. Its 2E is a smaller plot. |
| December EC2 exports | 1C has two pink cells. | 2E has four pink cells, including H3K27ac loss × loop gain. |

The September 2H shading matches the July results in 42/42 positions. All 24 chromatin cells in December 2E match the November capped full-peak run. None match the summit run across the recorded fields. The December correction restoring chr1 and chr2 TADs is present. The current 4G H3K27me3 labels are also correct.

## What holds up in adult cerebellum?

Weakened loop anchors occur more often at genes with lower nuclear RNA, regions losing H3K27ac and regions gaining H2AK119ub. This persists using uncapped peaks and choosing the finest loop resolution available in each group of candidates.

| Weakened anchor overlap | Selected group | Other tested loci | Log₂ odds ratio |
|---|---|---|---|
| RNA decreases | 472 / 1,169 | 1,670 / 13,407 | +2.25 [2.04, 2.44] |
| H3K27ac losses | 1,708 / 6,585 | 1,392 / 18,453 | +2.10 [1.87, 2.34] |
| H2AK119ub gains | 2,302 / 16,411 | 1,427 / 24,221 | +1.38 [1.18, 1.60] |

Each gene body or full peak counts once per target. The 95% ranges resample chromosomes. There are three Hi-C libraries per genotype. These overlaps cannot assign a regulatory partner or prove that contact loss caused a change in expression.

## What would resolve the version question?

Could we compare the CSVs, code or run IDs behind the current 1C and 2E, including any downstream fixes? Two useful checks are H3K27ac gains at strengthened loops and H2AK119ub gains in control A. If the final layout uses a different analysis, its own inputs and random placements should be checked before applying these conclusions.

<!-- page -->
# Which comparisons need revision?

## Figure 2E · Placement of chromatin peaks

The 24 histone and ATAC cells come from `261101_HM_in_loops/spatial_fullpeak`. The script passes 76,172 intervals to the genome argument of randomizeRegions. With regioneR 1.38.0, each interval end acts as a chromosome length. The start is ignored. In 12 replay draws only **1,409 of 59,928 placements** stayed wholly inside the intended four-assay footprint. The largest discrepancy between this model and the 24 archived null means was 1.46 Monte Carlo standard errors.

For H3K27ac gains at strengthened anchors, the saved run found 570 hits among 4,994 peaks and expected 242. Restricting to the 4,965 peaks fully inside the intended space retains all 570 hits. The original placement model predicts about 241 here. Requiring the randomized peaks to fit inside the same space raises that expectation to 799. Dot color describes base-pair coverage. Shading tests peak counts. These statistics point in opposite directions in 7 of 24 cells.

**The biological question determines the background.** For the 4,963 peaks fitting both candidate footprints, 569 touch strengthened anchors. Uniform placement at those widths predicts 798 hits in the pooled footprint but 409 in the H3K27ac footprint. To ask whether gains are unusual among tested H3K27ac peaks, compare them directly with other tested peaks at full width. With the original loop calls that gives 570/4,994 versus 1,249/20,044, log₂ OR +0.96 [0.77, 1.13].

The six RNA cells use gene labels. The lower 12 cells use anchor labels. Only 2,944 of 5,152 separately merged gained-anchor blocks exactly match an all-anchor block. Labeling each distinct tested anchor once per class preserves all 12 directions.

## Figure 1C · Which peaks and bins enter the test?

In `261206_TAD_chr1chr2_fix`, the label shuffle requires a fixed population. Yet 2,562/9,037 ATAC gains and 1,735/16,412 H2AK119ub gains touch no peak in their stated backgrounds. The H3K27 lists match much more closely. Merging adjacent bins before excluding artifacts also drops 8,400 otherwise usable A bins and 11,899 B bins.

For H2AK119ub gains in control A the saved log₂ OR is **+0.406**. Using the tested peaks and masking 25 kb bins first gives **−0.534** [−0.83, −0.21]. Most gains overlap A, but other tested peaks do so more often, 12,579/16,411 versus 20,010/24,221. Removing the 10 kb cap changed no direction in 96 revised chromatin comparisons across 1C, 2E and S1F.

## Loop selection and next steps

All 461,442 raw contact sums reproduce. The earlier merge selected nearby candidates with the lowest differential FDR on the same maps. Adult calls number 8,354/38,053 on those coordinates, 7,055/38,066 using the finest choice and 8,204/38,069 testing each candidate group. The differences measure sensitivity to selection. They cannot tell us how many calls are false positives.

**For revision**, use the same statistic for the effect and test. Update Table Sx, including S1F, which uses P12 peaks and RNA against P13 compartments. For the separate histone paper, the saved runs matching the 4M and S1G Methods have the same placement issue. Confirm which versions supplied the submitted artwork before attributing it to those panels.
