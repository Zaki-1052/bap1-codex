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
