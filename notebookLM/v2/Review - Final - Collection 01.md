# Review - Final - Coordinates - Overview

<!-- reviews/final/coordinates/README.md -->
# One base at the edge of a DNA interval

**The adult H2AK119ub association survives the coordinate correction. One gained peak no longer passes the 5mCG and total modified CG cutoffs.** In the early dataset, adding the missing base makes a further 22 summit windows measurable. A few individual effects change appreciably. I would use the restored intervals below for new analyses. Keep the historical coordinates for reproducing the laboratory and previous Astra counts.

[Corrected peak figure](peak_changes.pdf) · [Corrected gene figure](equivalence.pdf) · [All changed calls](changed_calls.tsv) · [Original calculations](../../../investigations/counts/README.md) · [Cohorts and software](../../../investigations/assay_model/methods.md).

## Where the discrepancy enters

The [lab inputs and archived jobs](../../../investigations/spatial/legacy/) define the historical results. Modality used the **zero-based position of the forward C and an exclusive right bound**. My P12 reconstruction verified the convention by recovering the exact measured counts, means and depths. In this audit I re-read every autosomal CpG and recovered all original regional integer counts before changing the intervals. The [adult gene release difference](../../../investigations/counts/versions.md) is already in those integers and is held fixed.

* **Adult H2AK119ub.** The PI BED entries equal the one-based, closed `Peak_Start` and `Peak_End` in the full-peak DiffBind table. The width equals end − start + 1. BED conversion requires subtracting one from the start. All 40,852 autosomal entries in the PI lists agree on direction with the source. [Seventeen additional full peaks](omitted_adult_peaks.tsv) without assigned summits were absent from the PI selection and remain outside this correction. All 40,497 measured intervals are retained.
* **P12 H2AK119ub.** The PI inputs give the one-based coordinates of a 401 bp summit, or 400 bp under the historical BED interpretation. Every distinct autosomal window matches the separate `_summits_400bp.bed` export after lowering the left coordinate by one. Of 39,337 initial rows, 21 lack summit coordinates. The 38,942 autosomal rows include [one duplicate](P12_duplicated_summit.tsv) on chr8. Two separate full peaks were assigned that same summit with identical below-threshold status. I counted its DNA once, as in the historical DMR comparison. Of 38,941 distinct intervals, 31,561 originally had a qualifying CG, increasing to 31,583.
* **Genes.** The supplied modality gene BED has the GTF start minus one, as expected, but also the GTF end minus one. I restored the last base. All 20,593 supplied distinct autosomal records matched full GENCODE vM25 spans after that change. I checked by gene ID, symbol, chromosome and boundaries against a separate GTF import in R. The 20,098 early and 20,109 adult measured records include distinct intervals that can share a symbol. The tested counts are unchanged.

[Inputs and hashes](inputs.tsv) · [Flow of regions](flow.tsv) · [Direct BED import](../../../logs/endpoint_bed_import.log) · [Endpoint checks](recount.py).

## Re-estimated outcomes

I refit paired-count edgeR with sex at P12 and sex plus batch in adults. Each observation is one library from a three-mouse pool. The first check recovered the prior count-model q values on the same coordinates. I then restored the endpoints, once holding the testing family fixed and once including new measured regions. Each eligible forward C requires mean depth ≥10 across eight libraries. Each region requires positive usable depth in every library. The models test 5mCG, 5hmCG and total modified CG separately. Total includes modified calls without an assigned type.

| Comparison | DNA increases at H2AK119ub gains | DNA increases below H2AK119ub cutoff | OR [95% genomic interval] |
|---|---:|---:|---:|
| Adult 5mCG | **4,967/16,471** | 2,243/19,085 | 3.24 [2.97,3.54] |
| Adult total | **5,466/16,471** | 2,219/19,085 | 3.78 [3.38,4.22] |
| P12 5mCG | 13/2,215 | 23/29,141 | 7.47 [3.07,18.19] |
| P12 total | 19/2,215 | 39/29,141 | 6.46 [2.77,15.04] |

These are descriptive odds at q < .05, with direction from the fitted genotype coefficient. Intervals omit whole autosomes and use a t multiplier on log odds. The original calculation used chromosome bootstrap intervals. Absolute P12 detection is low despite the large odds ratios. The early and adult rows differ in geometry, selection and support.

* At the 16,471 adult gains the corrected 5mCG test also finds 1,291 decreases and 10,213 without a resolved direction. Any positive estimate gives 10,781/16,471 vs 8,592/19,085. For total modification the counts are 12,134 vs 9,126, with 895 supported decreases at the gains. The one affected [chr2 peak](changed_calls.tsv) remains positive. Its +6.66-point 5mCG estimate becomes +5.72, with q .022 to .051. Its +7.97-point total becomes +6.01, with q .019 to .067.
* Only 14/40,497 adult peak intervals add a callable CpG. Among the previous P12 windows 379/31,561 add one. Of these 158 change the 5mCG estimate by more than one percentage point and 51 change its sign. No existing P12 peak crosses the count-model q cutoff. The [new regions](P12_peaks.tsv.gz) add one gain and 21 below-threshold H2AK119ub sites.
* Gene bodies add a measured position at 234 adult and 207 early records. Seven adult and two early gene tests cross the q cutoff. Olfr549 changes through refitting and multiple testing without a new position. [All 11 altered gene and peak tests](changed_calls.tsv) are available. P12 now has 1,179 5mCG calls, including 1,074 decreases. The 277 early genes with lower 5mCG and higher 5hmCG are identical.
* Adult genes with higher 5mCG and lower 5hmCG change from 5,560 to 5,559. Of these, 1,253 have higher total modification and 309 lower at q < .05. The [recomputed equivalence tests](equivalence.tsv) support a change inside ±1 point at 179 of 5,559, compared with 3,627 estimates inside the margin. Another 534 are supported above +1, nine below −1 and 4,837 unresolved. The [earlier groups](early_groups.tsv) retain their 100/244 versus 0/245 and 15/49 versus 0/50 reversal counts. The [GST intersection](gst_confirmed.tsv) gains one comparison gene. The [5mCG gap](gst_pools.tsv) remains +1.89 points.
* New studies using the [independent BED conversion](../../../code/core/regions.py), 500 bp tiled DNA and strand-specific positions do not rely on these old DMR boundaries. Other historical plots have not all been redrawn.

[Adult peak categories](adult_peaks_calls.tsv) · [Odds and masks](adult_peaks_enrichment.tsv) · [Adult genes](adult_genes_calls.tsv) · [Early peak categories](P12_peaks_calls.tsv) · [Early odds](P12_peaks_enrichment.tsv) · [Early genes](P12_genes_calls.tsv) · [Early effect shifts](P12_peaks_changes.tsv) · [Adult shifts](adult_peaks_changes.tsv) · [Plot data](plot_peaks.tsv) · [Gene histogram](plot_gene_counts.tsv).

## Does the difference with age persist at the same positions?

**Yes on the mean-effect scale.** The lab's adult §102 input uses full peaks but the P12 input has summits. I measured DNA at both ages in both geometries for each age's H2AK119ub selection. Require a unique 401 bp summit centered within the corresponding full peak. Exclude Cre and reference artifact intervals in either geometry. Require at least one usable call in all 16 pools and mean coverage ≥10 separately at each age at each included CpG. Both windows must have data. Average equally per CpG within a region and then equally across regions. The sites are identical across ages within each geometry. A summit window can extend outside the full peak.

For each library subtract mean total modified CG at peaks below the H2AK119ub cutoff from that at gains. Subtract controls from mutants within sex and adult batch or P12 suffix. The last column tests the difference of these effects between ages, with a Welch interval on four observed differences at each age. Suffixes are identifiers, without assumed animal pairing. [All 16 source profiles by region](age_comparison.parquet) · [Pool and genomic intervals](same_peak.tsv) · [Eligibility](same_peak_support.tsv).

| Selection and geometry | Gains / other measured | P12 contrast | Adult contrast | Adult − P12 [95% pool interval], points |
|---|---:|---:|---:|---:|
| P12 full spans | 2,186 / 28,628 | +0.90 | +2.30 | +1.40 [1.29,1.51] |
| P12 summit | 2,186 / 28,628 | +0.86 | +2.32 | +1.46 [1.24,1.68] |
| Adult full spans | 14,537 / 15,401 | +0.87 | +3.20 | +2.33 [2.13,2.53] |
| Adult summit | 14,537 / 15,401 | +0.86 | +3.33 | +2.47 [2.11,2.84] |

The 5mCG comparison shows a similar trend. The 5hmCG component varies. Over the full spans its contrast changes by −0.32 points using P12 selection but +0.47 using adult selection. These sets have some shared sites. The total response increases even among the **early** H2AK119ub gain loci. Different interval widths alone cannot explain that observation. Age, preparation and cohort remain inseparable. The association does not establish that ubiquitination caused subsequent deposition. Even at the adult-selected intervals the mean 5mCG effect at P12 is +0.18 in gains and −0.63 below cutoff. The difference does not imply a large absolute increase at P12.

## Download and rerun

The zero-based, half-open BED4 files carry chromosome, start, exclusive end and group or gene ID. The separate header-bearing tables follow the region schema of the lab's supplied modality input with `Chromosome`, `Start`, `End`, `Annotation`, `Name` and chromosome labels without `chr`. The peak names use the corrected coordinates. These are autosomal. I ran the count reconstruction and R import locally. I did not launch the vendor toolkit on the remote cluster.

| Analysis | Standard BED4 | Labeled regions | Counts and eligibility | Results by site |
|---|---|---|---|---|
| Adult peaks | [BED](adult_peaks.bed.gz) | [Regions](adult_peaks_regions.tsv.gz) | [Counts](adult_peaks.tsv.gz) | [Models](adult_peaks_effects.tsv.gz) |
| P12 peaks | [BED](P12_peaks.bed.gz) | [Regions](P12_peaks_regions.tsv.gz) | [Counts](P12_peaks.tsv.gz) | [Models](P12_peaks_effects.tsv.gz) |
| Adult genes | [BED](adult_genes.bed.gz) | [Regions](adult_genes_regions.tsv.gz) | [Counts](adult_genes.tsv.gz) | [Models](adult_genes_effects.tsv.gz) |
| P12 genes | [BED](P12_genes.bed.gz) | [Regions](P12_genes_regions.tsv.gz) | [Counts](P12_genes.tsv.gz) | [Models](P12_genes_effects.tsv.gz) |

The count-table columns `start,end` are historical keys. Use `zero_based_start,exclusive_end` for BED intersections. `source_idx` links measured rows to earlier interval counts. `row_id` also indexes unmeasured regions. `original_call` and `original_q` refer to my paired-count test at historical coordinates. `endpoint_call` and `endpoint_q` correct coordinates at fixed eligibility. `call` and `q` also admit newly measured rows. Signs −1, 0, 1 denote supported decrease, below threshold and supported increase. The column `effect` is in points. `beta` is the edgeR log₂ odds coefficient. “Invariant” is the original label for H2AK119ub below cutoff.

After the [count analysis](../../../investigations/counts/methods.md), [fixed autosomal grid](../../../investigations/acquisition/reproduce.md) and [GST handoff](../gst.md), repeat from the workspace in a separate copy.

~~~bash
set -e
source research/code/activate.sh
d="$RESEARCH/reviews/final/coordinates"
"$PY" -u "$d/recount.py"
"$MARINER/bin/Rscript" --vanilla "$d/check_ranges.R"
for stage in adult P12
do
    for unit in genes peaks
    do
        "$MARINER/bin/Rscript" --vanilla "$d/refit.R" "$stage" "$unit"
    done
done
"$MARINER/bin/Rscript" --vanilla "$d/impact.R"
"$PY" -u "$d/paired.py"
"$PY" -u "$d/finalize.py"
"$PY" -u "$RESEARCH/investigations/counts/figures.py" --corrected
~~~

[Input reconstruction](../../../logs/endpoint_bed4.log) · [P12 peaks](../../../logs/audit_coords_p12_peaks_part1.log) · [P12 genes](../../../logs/audit_coords_p12_genes_part1.log) · [Adult peaks](../../../logs/audit_coords_adult_peaks_part1.log) · [Adult genes](../../../logs/audit_coords_adult_genes_part1.log) · [Follow-up](../../../logs/endpoint_followup.log) · [Common coverage](../../../logs/endpoint_shape.log) · [Checks](../../../logs/endpoint_audit.log) · [Updated figures](../../../logs/endpoint_figures.log).

The [first pass](../../../logs/endpoint_recount.log) caught the duplicate P12 summit. The [second](../../../logs/endpoint_checked.log) stopped on a case-sensitive P12 manifest key. The [third](../../../logs/endpoint_verified.log) completed. After the fit I changed the gene export to standard BED4 and added separate region tables. The four source count tables remained byte-identical to the [recorded checksums](../initial/recovered_counts.sha256). The [direct import](check_ranges.R) reported a patch-version warning for rtracklayer. All gene and peak coordinates and labels matched. [Earlier copies](../initial/).


---

# Review - Final - Histone - Overview

<!-- reviews/final/histone/README.md -->
# Do regions that lose H2AK119ub during normal development also lose it after Bap1 deletion?

**More often over full developmental peaks, with little excess at the summit.** When I counted adult fragments directly at each normal developmental peak, 31.5% of the regions that normally lose H2AK119ub had a supported decrease in adult mutants, versus 20.4% of the other regions. The difference was small at 401 bp summits and disappeared within the subset marked by H3K27me3 alone in adult controls. Region width, the mature level of ubiquitin and chromatin context all matter for interpretation.

[Original question and review](../../histone_overlap/README.md) · [Draft and source versions](../../histone_overlap/versions.md) · [Why the permutations need replacement](placements.md) · [Plan following inspection of the overlap results](../audit_scope.md).

![H2AK119ub loss by normal developmental status and chromatin context](fixed_regions.png)

[Vector PDF](fixed_regions.pdf) · [Effect sizes and counts](figure_odds.tsv) · [All plotted samples](figure_samples.tsv) · [Plot code](figure.py).

## Why count outside the adult peak list?

The Bap1 paper at line 124 describes an association for gains and little relationship for losses. [Parmar et al.](https://doi.org/10.1371/journal.pgen.1011843) previously described the normal developmental redistribution. The two age labels in the control DiffBind table are early and late. I use the P12 and adult terms from the Bap1 legend to discuss that contrast. The [adult genotype libraries](libraries.tsv) in the new comparison have public labels P50–P68. They match the numbered lab tracks. The sample sheet says P51–P68 and the draft says three months. Reconcile the exact ages before using that caption. The [identity check](../../histone_overlap/methods.md#controls) argues against duplicated sequencing libraries across contrasts. It does not establish animal independence.

A developmental loss can leave too little signal to qualify as a peak in a separate adult analysis. Indeed, 4,893/12,969 of the developmental losses and 11,083/12,223 of the gains overlap an adult test. Treating the rest as negative gives a log₂ odds ratio of −0.65 for losses. Requiring peaks that maximize their shared bases in both directions gives +0.77. Both ratios quantify list overlap and the second requires substantial selection. See [the original queries, counts and uncertainty](../../histone_overlap/README.md) and [the independent R reproduction](overlaps.tsv).

I removed the requirement for a detected adult peak. The two experiments now use identical full intervals. **Among the 8,070 measurable developmental losses entirely outside the adult tested list, 2,790 had evidence for adult loss**, versus 622/3,406 other regions outside the list, log₂ OR +1.24 [0.98,1.53]. These 2,790 account for 68% of the 4,078 supported decreases after a developmental loss. Conditioning on absence from an adult peak list can select for low mutant or control signal. The primary comparison uses all regions.

## Direct measurement on the normal developmental coordinates

The full comparison uses 40,283 autosomal regions after the laboratory mask. There are 12,223 developmental gains, 12,969 losses and 15,091 below threshold. A separate filter on all adult libraries combined left 40,270 for the count analysis. Each row below compares one normal developmental group with **all other tested regions in that row**, including changes in the reverse direction. Intervals are the middle 95% of 10,000 resamples of whole chromosomes with calls fixed. They do not estimate replication over animals.

| Normal change and unit | Adult call in same direction | Adult call among others | log₂ odds ratio [genomic interval] |
|---|---:|---:|---:|
| Gain, full peak | 5,102/12,223 | 7,274/28,047 | +1.03 [0.84,1.24] |
| Loss, full peak | 4,078/12,963 | 5,559/27,307 | +0.84 [0.52,1.13] |
| Gain, 401 bp summit | 2,455/12,212 | 3,648/27,991 | +0.75 [0.53,0.98] |
| Loss, 401 bp summit | 1,057/12,920 | 2,286/27,283 | −0.04 [−0.38,0.26] |
| Gain, full peak with control H3K27ac only | 1,898/3,213 | 1,332/2,868 | +0.73 [0.50,0.98] |
| Loss, full peak with control H3K27me3 only | 2,340/5,759 | 2,559/5,850 | −0.18 [−0.54,0.12] |

“Only” distinguishes the two H3K27 marks. One mark overlaps the full region and the other does not. It does not imply a lack of other chromatin modifications. Results for other strata and the alternative normalization appear in the [complete table](enrichment.tsv). Among the full developmental losses, the adult model also finds 2,970 gains and 5,915 unresolved effects, with six intervals below the count threshold. Among full developmental gains the other counts are 1,932 losses and 5,189 unresolved. Positive estimates number 5,351/12,963 after normal loss and 7,909/12,223 after normal gain. Median log₂ effects are −0.112 and +0.157. [Both signs, quartiles and unresolved counts](directions.tsv).

The direct difference between the gain and loss log₂ odds ratios is +0.19 [−0.09,+0.49] for full lengths and +0.78 [0.43,1.17] for summits. After TMM normalization the corresponding differences are +0.26 [−0.01,+0.57] and +0.89 [0.56,1.26]. The TMM full loss counts are 4,675/12,963 vs 6,871/27,307. Absolute calls depend on the normalization. [Direct comparison](direct.tsv) · [Model outputs](tests.tsv.gz) · [Library scaling](norm.tsv).

### What is the scale of an adult change?

I also examined the mean of log₂(CPM + 0.25) across all regions in the group, separately for each adult CUT&RUN library. Relative to all others, the difference in mutant-minus-control signal is +0.168 for developmental gains and −0.141 for losses. The signs recur across six age- and sex-matched sample comparisons from four collections. The corresponding 401 bp contrasts are +0.099 and −0.067. The latter ranges from −0.192 to +0.015. Narrower intervals have fewer counts. A difference in the number of calls alone cannot localize the effect.

* With equal weight per collection, the full-peak difference is +0.177 [0.058,0.295] for normal gains and −0.150 [−0.319,0.019] for losses. These t intervals have three degrees of freedom. The six-sample-group calculation after averaging CPM **before** taking logs gives +0.103 and −0.063. In developmental losses alone the latter calculation gives +0.039 versus −0.050 when averaging log signal. There is no reliable absolute direction for every summary of the losses. These are relative library measurements.
* In the [three matched comparisons reprocessed against both references](../../../investigations/masking/ubiquitin.md), the relative log contrasts are +0.170 and −0.132 on the laboratory index, +0.159 and −0.119 on the full index. Both analyses retain the original developmental locations. New peaks exposed by remapping remain outside the test.
* In 39,653 peaks wider than the contained summit, I asked whether the proportion of the total fragment count at the summit also changes. In the 12,874 developmental losses, that fraction rose from 19.21% to 19.77% in adult mutants. In the other 26,779, it fell from 22.01% to 21.87%. The difference of changes was +0.70 points across the six comparisons (+0.74 [0.06,1.41] by collection). This modest relative shift argues for some contribution beyond a uniform decrease across the peak. Highly covered sites dominate a ratio of sums. This does not show where a particular nucleosome is lost. [Share and log ratio](summit_share.tsv) · [Library values](summit_samples.tsv).

[All mean effects](signal.tsv) · [All sample measurements](samples.tsv). The file labels `lab_six`, `lab_three` and `full_three` specify the six comparisons on the laboratory index and the three comparisons on both references. `group` refers to the indicated direction of normal change and `others` to the remaining peaks, unless the key is `up_vs_dn`. There it compares gains directly with losses. These two groups differ by +0.213 [range +0.103,+0.384] across the six comparisons.

### Does developmental direction explain the adult change beyond the normal endpoint?

**The marginal association is real in this dataset, but the same interpretation does not survive conditioning.** At developmental losses the expected adult H2AK119ub level is much lower than at most other peaks. More of these intervals overlap H3K27me3 without H3K27ac. Equalizing context alone changes the relative full-peak signal from −0.141 to −0.056. Equalizing width and late H2AK119ub density in the developmental series instead gives +0.064. Using both sets of covariates gives +0.166. The corresponding four estimates for normal gains are +0.168, +0.099, +0.082 and +0.006. The last comparison is included in the figure.

I formed joint strata of control H3K27ac and H3K27me3 status, deciles of log₂ width, and deciles of the late log₂ normalized count minus log₂ width. With n and m peaks per stratum I give each group total weight nm/(n+m) before renormalizing. For losses, 12,752 and 25,448 peaks contribute, with effective counts of 6,101 and 9,817. For gains the corresponding numbers are 12,209 and 23,787, effective 10,632 and 13,275. Adding chromosome, or using 20 bins for both continuous measurements, preserves the broad interpretation. [Weighting support](coverage.tsv) · [Balance checks](balance.tsv).

The normal late measurements used for matching helped define developmental status. I therefore repeated the comparison using three different adult controls to estimate H2AK119ub density, then evaluated only the other three controls and their matched mutants. I exchanged the P50/P55 and P60/P68 sets. Including control mark status and width, the relative effect in the two held-out comparisons was +0.106 and +0.070 for normal losses, +0.048 and +0.063 for normal gains. Some held-out control imbalance remains, up to 0.089 log₂ for those tests. The direct contrast of normal gains with losses moved from +0.207 and +0.219 to −0.065 and −0.019. Matching changes which genomic locations contribute. A reversal after matching can reflect the alternative baseline, imprecision, conditioning or true biological context. I would not propose reverse regulation from it. [Held-out measurements and sizes](held.tsv).

## Technical record

* [Source tables](inputs.tsv) · [All 18 fragment files and hashes](libraries.tsv) · [Per-peak data with integer counts](counts.tsv.gz). I restored BED starts from the one-based closed DiffBind positions and used the same mask for both directions. `dev_id` is the one-based original data row in the control table. The `width` column always refers to the parent peak. Actual measurement width is `end − start`. The 40,248 summit windows require a qualifying full peak, an overlapping unique reported summit and passage through the mask. I excluded both records in a tie, 18 records in total. Each adult fragment meets the [raw study](../../../investigations/masking/ubiquitin.md) criteria of proper mapping, both mates MAPQ ≥30 and duplicate outer coordinates counted once. For even lengths I use the left central base.
* The count model requires ≥24 fragments across the 12 libraries. I used edgeR 4.4.0 quasi-likelihood with robust empirical Bayes, a factor for the four collection dates, and a mutant indicator. The primary analysis uses each library's entire high-quality autosomal fragment total. The alternative recalculates TMM factors over supported regions. Both are relative. I applied BH at .05 across eligible developmental regions per geometry and model. The odds ratio adds 0.5 to each cell. Chromosome sampling uses seed 5901. The normal labels are the archived DiffBind late-vs-early FDR <.05 calls. Neither experiment measures the same cells over time.
* [Independent R comparisons](../../../logs/histone_overlap_recovery.log) reproduce all 216 directional tables across six source assays or contrasts and all 12 additional comparisons within the three principal contexts. The direct effect check re-imports the data in R, reproduces 24 directional frequency comparisons and 144 raw and weighted signal estimates, and tests the held-out and within-peak alternatives. The Spearman correlation with adult DiffBind Fold is .980 over measurable reciprocal full peaks. Both estimates use the same adult material.

After the [archived assignments](../../histone_overlap/reproduce.md) and [fragment preparation](../../../investigations/masking/ubiquitin.md#how-to-reproduce-this-comparison), use a separate output copy from the workspace. The downloadable count files suffice for the statistical analyses. The original inputs are needed to recount or verify region assignments.

~~~bash
set -e
source research/code/activate.sh
h="$RESEARCH/reviews/final/histone"
"$PY" -u "$h/recount.py"
"$MARINER/bin/Rscript" --vanilla "$h/overlap_check.R"
"$MARINER/bin/Rscript" --vanilla "$h/fits.R"
"$PY" -u "$h/compare.py"
"$MARINER/bin/Rscript" --vanilla "$h/check_signal.R"
"$PY" -u "$h/figure.py"
~~~

[Counting](recount.py) · [Region assignment](overlap_check.R) · [Model](fits.R) · [Contrasts](compare.py) · [Checks](check_signal.R) · [Counting log](../../../logs/histone_developmental_counts.log) · [Model log](../../../logs/histone_developmental_edge.log) · [Comparison log](../../../logs/histone_fixed_contrasts.log) · [Verification](../../../logs/histone_fixed_audit.log) · [Figure](../../../logs/histone_recount_figure.log).
