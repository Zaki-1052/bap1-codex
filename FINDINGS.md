<!-- research/FINDINGS.md -->
# First findings under review

**The direction of 5hmCG change depends on the window.** At 3,790 clean adult ATAC losses with a usable summit and at least one CpG observed across all 16 evoC samples in the central 401 bp, the mean mutant minus control difference was +6.94 percentage points for 5mCG and +5.15 points for 5hmCG. The wider 4,001 bp window on 3,890 loci gave +7.28 and −0.93. The first comparison uses different subsets. [Same-locus and orthogonal tests are pending](memory/hypotheses.md). The P12 and adult cohorts used different pipeline versions.

**Jai's denominator question.** The original odds ratio of 3.115 reflects 5,936/16,619 significant 5mCG increases in adult H2AK119ub gains versus 2,929/19,352 where H2AK119ub did not pass the threshold. Counting all positive estimates gives 10,866/16,619 vs 8,693/19,352. The median difference at gains is +1.74 points. See [reproduction](investigations/spatial/legacy/legacy_peaks.tsv) and [odds and conventional intervals](investigations/spatial/legacy/legacy_odds.tsv). Dependence and sample-level uncertainty are under review.

**Part of the methylation control appears to come from mutant DNA.** A group difference in evoC pUC19 readings is almost entirely attributable to 33 clipped reads. [The same junctions occur in ATAC and H3K27ac](investigations/noncg/results/puc19_summary.tsv). Earlier regression of evoC non-CG signal on this control loses nearly all explanatory power when those reads are excluded. This invalidates a specific diagnostic argument. The quality of evoC non-CG measurements remains a separate concern. [Results](investigations/assay_qc/regression.tsv).

**Two corrections.** See the [Hi-C direction audit](investigations/contacts/audit.md) and the [Tet expression table](investigations/rna/tables/workbook_candidates.tsv). Adult Tet1/2/3 estimates are all slightly positive in the supplied workbook. RNA alone cannot resolve TET activity.
