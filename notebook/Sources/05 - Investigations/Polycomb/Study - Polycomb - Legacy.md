<!-- investigations/polycomb/legacy.md -->
# What the earlier peak analyses measured

## H3K27me3 at H3K27ac intervals

The conclusion in Figure 4C of the supplied Wang et al. manuscript holds in the closely corresponding archived comparison. In the file `K27me3_inK27ac_Bap1_adult_diffbind_results.txt`, the lab found **1,617 H3K27me3 gains and 71 losses** at FDR below 0.05 among 18,138 adult H3K27ac regions. In all, 14,329 estimates were positive and 3,809 negative. The median reported log₂ fold change was +0.236. The analysis asks how H3K27me3 behaves where acetylation was detected. It does not establish that H2AK119ub directly stimulated trimethylation.

All 17,817 autosomal intervals match coordinates from `220310index25H3K27acLatePeakRegions_subtracted.bed` exactly when its numerical start and end are taken as one-based inclusive for the calculation. The nominal BED denotes a specific historical reference. These coordinates differ from both `P60_ctrl_K27ac.bed` and the control consensus `Epi/K27ac_ctrl.bed`. On all 1,669 significant autosomal intervals, the direction agrees with the independently averaged normalized BigWig signal. Full log₂ fold estimates and log₂ ratios of track means with 0.1 added to both means give a Spearman coefficient of 0.925 across autosomal intervals. Both analyses use related CUT&RUN measurements.

After removing intervals touched by Cre-related or alignment masks, 17,747 remain. Of the 4,961 containing at least one clean adult H2AK119ub gain summit, 1,252 (25.2%) have a significant H3K27me3 increase, 19 have a significant decrease and 4,480 (90.3%) have a positive estimate. A region can contain more than one H2AK119ub summit. The conditional tests use one record per H2AK119ub summit and include sites from another active-region definition.

For comparison, the archived adult DiffBind file for the mark's own 401 bp H3K27me3 summit windows gives 1,373 significant gains and 1,563 losses among 17,609 tested. The exported coordinate lists of 1,361 gains and 1,555 losses correspond exactly after excluding the two masks. The net direction depends on the genomic population. No global abundance estimate follows from either analysis.

[Sources and checksums](results/source_files.tsv) · [Coordinates](results/legacy_coordinates.tsv) · [Exact counts](results/legacy_genotype.tsv) · [Per-region data](results/original_me3_ac.tsv.gz) · [Code](code/audit.py) · [Execution](logs/audit_masks.log)

## What the H3K36 analyses can tell us about methylation

Two previous AI accounts draw different mechanistic conclusions. `biomodal/downstream/peaks/k36me2-3-results.md` suggests that H3K36me3 may point to a DNMT3B contribution. `docs/results/section_38_41_h3k36_dnmt_discrimination.md` in the same tree describes evidence against this mechanism. The underlying analyses use peak assignments and gene-body cytosine estimates. None of these measurements identifies the enzyme depositing a particular methyl group.

### Section 39 chose significant peaks first

The original script examines H3K36me2 peaks passing FDR below 0.05 near the 5 kb immediately outside called H3K27me3 peaks, with any overlap counted. The comparison recovers the two reported medians of +0.636 versus +0.524 and the Wilcoxon result. The set called “away” can include intervals inside an H3K27me3 peak. Restricting the test to significant changes also removes the center of the distribution.

| H3K36me2 peak set | Positive estimates at edges | Elsewhere | Median log₂ fold change at edges | Elsewhere |
|---|---:|---:|---:|---:|
| Significant | 564/660 | 3,612/5,966 | +0.636 | +0.524 |
| All tested | 14,104/25,672 | 181,452/377,451 | +0.019 | −0.007 |
| All tested, exclude overlap with H3K27me3 peaks | 9,682/18,864 | 176,426/368,833 | +0.005 | −0.008 |

Among the 660 significant edge peaks, 311 also touch the H3K27me3 peak set itself. The original large difference describes the tails of the H3K36me2 distribution. A claim of broad gain or reinforcement of a boundary through H3K36me2 needs a direct test of the signal on both sides.

[Original table](earlier/h3k36me2_k27me3_boundary_analysis.tsv) · [Reconstructed, all and restricted populations](results/old_boundary.tsv)

### Section 40 paired different genomic positions

I reproduced the [full 9 × 9 correlation matrix](earlier/h3k36_expanded_correlations.tsv) from the archived per-gene data. The pairs have different [denominators](results/old_corr_n.tsv). For H3K36me2 and H3K36me3, 1,517 of 20,915 entries had both estimates, with Spearman ρ = −0.082. H3K36me2 used the closest peak to the gene start among those passing its FDR threshold. H3K36me3 used the closest annotated peak regardless of FDR. Both sets used 401 bp summit-centered windows with occasional wider intervals in H3K36me2.

The saved fold and FDR together uniquely identify every reported H3K36 entry in the source files. The two intervals in a pair overlap in **109/1,517 cases (7.2%)**. Their median midpoint separation is 40,344 bp, with an interquartile range of 10,970–103,886 bp. In 629/1,517 cases, both touch the assigned gene body. The reported weak association cannot resolve whether H3K36me2 and H3K36me3 vary together at the same sites, or how conversion between the two states changes.

[Recovered coordinates](results/old_pairs.tsv.gz) · [Underlying and assigned measurements](results/old_profile.tsv.gz)

### Section 41 relied on 483 complete cases

The six-mark logistic regression retained **483 genes**, of which 227 passed the lab's significant 5mCG-gain criterion. All retained genes already had at least one significant H3K36me2 peak by construction. I reproduced each regression coefficient to within 0.000001. The reported H3K36me3 odds ratio is 0.998 with a nominal Wald interval of 0.456–2.187. Substantial associations in either direction are compatible with this result in this selected population. The outcome here is a 5mCG call and the input is a histone fold estimate. Neither the coefficient nor the pathway labels provide a measure of enzyme activity.

The 7,513-gene overlap classification uses 1,779 positive H2AK119ub calls, 428 positive H3K36me2 calls and 117 positive H3K36me3 calls. Just 991 have any saved H3K36me2 estimate and 5,286 any H3K36me3 estimate. The rules allocate multiple positive results by priority and treat a missing peak as no positive call. They reproduce the tabulated counts, including the 5,498 assigned to an unknown mechanism. Labeling a gene by overlap cannot quantify the fraction of its methylation attributable to a DNMT.

[Original coefficient table](earlier/extended_logistic_regression_6mark.tsv) · [Recovered model](results/old_recovered_model.tsv) · [Counts by availability and overlap](results/old_hyper_overlaps.tsv)

All three checks use [these source files](results/old_paths.tsv) in the lab's `mariner_hi-c/biomodal/downstream` work. See [the reconstruction](code/legacy.py) and [the successful execution](logs/legacy_width.log). These checks preserve the historical selections and are distinct from the masked, matched analyses of new questions.

## A warning about four P56 peak files outside the samplesheets

The older H3K27ac and H3K27me3 peak labels from the 230927 run appear transposed. The archived H3K27me3-labeled peaks at indices 5 and 6 have Spearman correlations of 0.974 and 0.971 between peak intensity per bp and mean H3K27ac track signal in the corresponding genotypes. The corresponding correlations with H3K27me3 are 0.053 and 0.075. For H3K27ac-labeled indices 7 and 8 the correlations with H3K27me3 are 0.971 and 0.938, and with H3K27ac they are 0.144 and 0.020. The same-genotype signal tends to be stronger than the opposite-genotype signal. In particular, this is not simply a property of the two marks marking nearby regions. Among the 35,175 H3K27me3-labeled, unmasked autosomal peaks from the two files, 27,992 midpoints hit H3K27ac alone and only 219 hit H3K27me3 alone in the 220310 reference pair. Conversely, among the 37,911 H3K27ac-labeled peaks, 23,936 hit H3K27me3 alone and only 197 hit H3K27ac alone. Counts combine two files and can include the same locus twice.

**No call here depends on relabeling the files.** The adult four-pair H3K27me3 and five-pair H3K27ac sample sheets omit all four. All original consensus intervals for those marks have exact reconstructions from the listed samples. In the five-chromosome fingerprint comparison, every accepted plotting track matches its own listed source more strongly than any of these four extra files. The H2AK119ub files in the same batch match their accepted same-mark tracks. I found the K27 labels in old listings in `repos/lab_notes/aws bams_2025-10-29.md` and `repos/lab_notes/outputs_2025-10-20.md`, but no verification of their original experimental identity. I leave them out of the scientific comparisons. The specific cause and history of the mismatch remain unknown.

[Files and checksums](results/plot_sources.tsv) · [Reference overlaps](results/extra_profile.tsv) · [Cross-mark correlations](results/extra_correlations.tsv) · [Individual tracks](results/extra_library.tsv) · [Listed sources](results/plot_best.tsv) · [Consensus coverage](results/consensus_coverage.tsv) · [Calculation](code/extra_peaks.py) · [Successful run](logs/extra_library_gt.log)
