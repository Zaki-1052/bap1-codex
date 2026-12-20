# Review - Paper Supplement - Overview

<!-- reviews/paper_supplement/README.md -->
# S1F compares P12 changes with P13 compartments

**All 12 histone comparisons with increases or decreases in PC1 retain their direction when the comparison uses the tested peaks and masks each 25 kb bin first.** The strongest change in interpretation concerns baseline A membership. H3K27ac gains appeared to overlap A at almost the same rate as their background. With both repairs, 94.0% of gains and 85.1% of other tested H3K27ac peaks overlap A. The mask accounts for most of that difference.

[All 32 estimates](estimates.tsv) · [Archived values](archive.tsv) · [Alternative comparisons](variants.tsv) · [Interval membership](membership.tsv.gz)

To check the archived odds ratios and recount all revised cells from the 106,315 exported intervals, run `python3 verify.py` in this folder. [The check](verify.py) uses the standard library and needs no laboratory files. [Output](verify.log)

## What the figure uses

The active folder is `/data2/rs_256/hic/cool/paper/Supplementary/S1_data_quality_compartments`. Its README and `S1_plot.ipynb` identify the unlettered export `panels/S1_overlap_cmpt_P13` as **S1F**. The current `paper/METHODS_hic_analysis.docx` supplementary table describes the earlier two-mark `Fig1_P13_K27me3/K27ac_in_cmpt` comparison. S1F actually shows three P12 marks and P12 RNA against four P13 targets. These measurements come from adjacent ages. A PC1 change need not cross zero.

* `stage_s1_data.py` lines 54–71 read the full-peak results of `/data2/rs_256/workdir/overlap/runs/261105_P13_HM_in_cmpt`. [Replaying the lab test](replay.R) with an independent BED reader reproduced all 14 archived columns across all 32 cells. The largest P or adjusted P discrepancy was 3.4 × 10⁻¹⁶ or less. [Log](replay.log)
* The run's `run_261105_P13_HM_in_cmpt.R` calls `label_shuffle.R` separately for each assay. It draws one million counts per cell from a hypergeometric distribution, resetting seed 42 for each assay. The P values are Monte Carlo estimates. BH adjustment covers eight cells per assay. Each query interval can contribute one hit to each target. The test uses fixed genomic intervals throughout. The spatial placement error in adult 2E does not apply here.
* Executing the F block alone reproduced the saved CSV. The tenth notebook cell assigns colors by log₂ odds ratio, sizes by percentage of the query overlapping the target, and pink backgrounds when adjusted P ≥ 0.05. I verified all 32 colors and dot radii, both sets of labels and all seven pink cells in the archived SVG. [Code](stage.py) · [Log](stage.log)

## What changes on the tested populations

**Peak populations.** Among the 2,540 H2AK119ub gains retained after masking, 81 touch no interval in the stated consensus, and only two have an exact coordinate match. Among 269 losses, one has no overlap and none match exactly. The coordinate discrepancy remains before the 10 kb cap. For H3K27ac and H3K27me3 all selected uncapped peaks match their consensus intervals. After masking, those consensus sets include 631 and 459 more intervals, respectively, than the corresponding uncapped tested sets. Capping only the queries also changes some coordinates. Both RNA directions are exact subsets of the 13,849 retained gene intervals. [Support counts before and after capping](support.tsv)

**Mask order.** All four original merged target sets reproduce from the P13 HOMER reference. The loader in `regioneReloaded.R` lines 154–180 drops a merged interval when any part hits the mask. This discards 16,261 of 43,990 otherwise usable A bins and 19,751 of 50,410 B bins. It also loses 744 of 15,736 PC1 increases and 661 of 17,454 decreases. These counts use the overlap analysis mask. Other S1 panels use their own filtering. [Bin counts](mask.tsv)

**Magnitude.** The right column compares the selected rows with every other masked tested row in the same assay, including opposite changes. One base of overlap suffices. Brackets give the middle 95% of 10,000 resamples of the 19 autosomes, seed 8322. They summarize genomic variation conditional on these assays and calls. They cannot quantify biological replication or provide simultaneous coverage of all 32 comparisons.

| P12 query and P13 target | Archived log₂ OR | Query hits | Other hits | Revised log₂ OR [range] |
|---|---:|---:|---:|---:|
| H2AK119ub gains, PC1 decrease | +1.22 | 712/2,540 | 5,239/36,198 | +1.20 [0.94, 1.45] |
| H3K27me3 losses, PC1 increase | +1.48 | 3,822/7,040 | 5,398/18,022 | +1.47 [1.17, 1.74] |
| H3K27ac gains, control A | −0.006 | 1,592/1,694 | 22,959/26,972 | +1.44 [1.01, 1.85] |
| H2AK119ub losses, control A | +0.010 | 257/269 | 27,555/38,469 | +3.03 [2.45, 3.96] |
| H3K27me3 gains, control A | +0.40 | 2,309/3,145 | 16,704/21,917 | −0.21 [−0.57, 0.15] |
| RNA increases, PC1 increase | +1.16 | 78/447 | 1,174/13,402 | +1.15 [0.82, 1.46] |
| RNA decreases, PC1 increase | +0.59 | 125/998 | 1,127/12,851 | +0.58 [0.20, 0.86] |

H3K27ac gains in A give −0.023 with the corrected population and original targets, then +1.44 when masking bins separately. Five of 32 signs change between the archived and revised estimates. Four of the five revised ranges span zero. The fifth is the H3K27ac comparison whose original estimate was near zero. Of the 12 mark comparisons with PC1 changes, the range for H3K27ac losses versus PC1 decreases includes zero. Both H3K27ac gains and losses have positive estimates against PC1 increases.

**The RNA comparison depends on gene length and chromosome.** Matching the comparison group to each query's chromosome and within-chromosome width decile gives 152.05 expected overlaps for the 998 RNA decreases against PC1 increases. The observed 125 give an observed/expected ratio of 0.82 [0.67, 0.96]. The excess in the crude comparison changes direction. For RNA increases, 78 hits among 447 genes exceed the 43.57 expected after matching, a ratio of 1.79 [1.46, 2.15]. The 12 mark comparisons with PC1 changes keep their directions after matching. A genomic association does not establish that compartment movement caused a transcriptional change.

## Separate staging correction

**Later source update.** The shared paper stage changed at 08:27 UTC to the same bytes as the privately tested repair. The [new check](../../logs/paper_live_staging.log) ran the live code in scratch and verified the S1F CSV byte for byte. The failure below belongs to the [earlier file](../../paper/sources/stage_s1_data.py.txt). Do not apply the patch to the updated version. For reproduction use [the current version guide](../../paper/reproduce.md).

A fresh run stops before F because the assignment to `pcs` is in a comment on line 47. Line 49 then raises `NameError`. The [minimal patch](stage_s1.patch) restores the assignment on its own line. It leaves the original overlap calculations intact. I tested it on a disposable copy with the paper folder as the patch root. Four files, including F and both PC1 differential tables, were byte-identical. The two PCA score tables differed by at most 6.64 × 10⁻¹⁴. The laboratory files remain untouched. [Test](test_patch.py) · [Log](test_patch.log)

## Other supplementary panels

I found no other use of these interval samplers in the current supplementary [source and table inventory](scope.tsv). The P13 loop tables in the same overlap run do not appear in these panels. S6's `s6_upIR_overlap.py` uses paired Wilcoxon and Mann–Whitney comparisons. This scope check covers the available scripts, notebook cell sources, Markdown and tabular headers. It cannot identify every off-server source or prove which exports enter a later layout.

S9's Hox plots test a different question. `Figure6_strong_cPcG/scripts/hox_replicate_stats.py` lines 66–76 relabel six replicate scores. The 20 assignments form 10 complementary partitions for the two-sided statistic. All six displayed permutation P values agree with recalculation from the rounded replicate scores. Line 155 appends `(=floor)` unconditionally. The three adult values equal the floor of 0.10. The P13 values of 0.70, 0.40 and 0.40 do not. The Methods identify Welch P as displayed, whereas these SVGs label permutation P. [Displayed values and verification](hox_labels.tsv) · [Scope check](scope.py) · [Log](scope.log)

## Reproduction and limits

From `/data2/codex`, run `bash research/reviews/paper_supplement/run.sh` to regenerate the audit. An optional output directory keeps the current tables intact. The [driver](run.sh) uses private Astra Python and mariner environments with scratch under `work/scratch/paper_supplement`. The three small Parquet caches are named by workbook hash and regenerated by [extract.py](extract.py). [Workbook log](extract.log) · [Recount](recount.py) · [Log](recount.log) · [Repeated run](rerun.log) · [Source hashes](inputs.tsv) · [Stage inputs](stage_inputs.tsv) · [Scope inputs](scope_inputs.tsv)

I retained the autosomal mm10 mask and staged P12 gene-body intervals from `stage_degs.py`. That script names the 5-control, 5-mutant P12 RNA workbook. I tested interval membership without refitting RNA or reassessing its cohort. For each mark, the paper's full DiffBind Output sheet provided the tested rows. All six sets selected by FDR < 0.05 and sign of Fold match the staged full peaks and paired summits before capping. The sign agrees with mutant minus control concentration among selected rows. I used the [adult review's](../audit_contacts/panels.md) coordinate convention, 10 kb cap around an internal summit or otherwise the midpoint, and 0.5 added to each cell of the odds ratio. BEDTools and bioframe agreed on every revised overlap indicator.

In [variants.tsv](variants.tsv), `same_geometry` uses the original BED arithmetic for every tested row with the original targets. `same_targets` also restores the first base when converting inclusive coordinates to BED, changing estimates by less than 0.0004 log₂ units. `bin_mask` additionally masks individual 25 kb bins before combining them. `measured` keeps only rows overlapping a clean measured bin and preserves all 32 revised signs. The `matched_lower_ratio` and `matched_upper_ratio` columns report intervals on the ordinary observed/expected scale. Their corresponding point estimate `matched_log2ratio` is logged. Historic adjusted P values are retained only as provenance.

The Methods DOCX changed during the review at 08:23:30 UTC. The [initial](scope_inputs_initial.tsv) and [updated](scope_inputs.tsv) hashes differ. Repeating the [initial scope check](scope_initial.log) against the new file reproduced the S1 table row and the S9 statement about which P value is displayed. I did not compare unrelated portions of the document. A subsequent [hash check](check_inputs.log) matched all 64 recorded source files, including the updated Methods. Run `python3 check_inputs.py` here on the original server to [check for later changes](check_inputs.py).

Delegated review thread `01a28d5c-8e02-7e60-85ee-60866df612b9`. The review used the active local paper and linked laboratory overlap files on 2026-12-19 UTC.
