<!-- investigations/discordance/README.md -->
# The DNA response changes over the width of a regulatory element

**Where H3K27ac falls, adult mutant DNA tends to carry more modified CG right at the accessible center. Where the main difference is increased H2AK119ub, the extra modification is easier to see on either side.** A separate set of centers gains H3K4me3, RING1B and accessibility and ends up with *less* modified DNA despite a positive H2AK119ub shift. The surrounding DNA can still gain modification. This spatial distinction argues against using a whole peak as the only unit for judging the lab's recruitment model.

[Original predictions](plan.md) · [Tests prompted by the first profiles](comparisons.md) · [Independent refit and raw-data checks](../../reviews/synthesis_recount/README.md) · [Methods and commands](reproduce.md)

| Question | Evidence |
|---|---|
| What happens when acetylation and ubiquitin responses separate? | The comparison below, [complete estimates](results/effects.tsv.gz) and [control and held-date diagnostics](results/held_summary.tsv) |
| Can DNA lose modification at the center of a gaining region? | [Exceptions and normal development](cores.md) · [Seven reference profiles](../../reviews/synthesis_maturation/README.md) |
| Where do normal features and other histone marks improve the prediction? | [Chromatin context](context.md) |
| Are the 25 kb and 1 Mb changes related? | [Nuclear RNA, other marks and DNA](regional.md) · [Sensitivity to measurement error](precision.md) |
| What does a gene-body rise in 5mCG mean? | [Chemical composition and peaks in the same genes](chemistry.md) |

All genotype differences below are mutant minus control in mouse Math1-Cre cerebellum. DNA differences are percentage points. One evoC pool of three mice is one observation. Each age has four pools per genotype. The adult EM-seq pools use those same 24 mice. Bulk preparations are enriched for granule nuclei. The two observed ages belong to different cohorts and processing series. Repeated assignment of the same libraries to different roles tests sensitivity without adding replication.

## A direct test of Fable’s prediction

[Fable suggested](../../reviews/FABLE_REVIEW.md#for-astra-with-existing-data) measuring DNA at sites where one mark changes and the other stays nearly flat. [Opus had found](../temporal_order/results/heldout_summary.tsv) such peaks. I independently recovered all 180 original selection sizes and every reported held-out mark mean from Opus's fragment table. I then [recounted the original fragments](logs/marks.log), including the 38 H2AK119ub and H3K27ac libraries, requiring exact agreement with that table. The reference list is the lab's full adult control H3K27ac consensus. Its [19,105 autosomal peaks](logs/region_axes.log) include 14,132 with a control ATAC interval midpoint inside.

For regional comparisons I used the full uncapped peak. To find out where a change occurs I also measured the 500 bp around the closest such ATAC midpoint to the center of each peak, both flanks 1–2 kb away, and DNA 3–12.5 kb away on either side. The same 13,221 centers met the mask and data requirements for every main spatial comparison. The core can include adjacent nucleosomes and part of a wider regulatory region.

* **U** had a measured H2AK119ub increase of ≥0.5 log₂ and an absolute H3K27ac change below 0.15 in the selecting dates.
* **A** had an H3K27ac decrease of ≥0.5 log₂ and an absolute H2AK119ub change below 0.15.
* **Both** met both large-change criteria. **Neither** met both small-change criteria. The four groups cover a subset of the candidate sites. The first screen also retained a separate exploratory group high for both marks.

These criteria describe **relative signals**. Each group includes small or uncertain changes. Reference peaks and count eligibility use the same collections as the response measurements. For the main comparison, entire experiment dates played separate roles in selection, balancing and measurement of each mark. Adult DNA controls entered the balance in one batch and the outcome in the other. Rotation gave 24 allocations of chromatin collections and two of DNA, reusing nine distinct combinations of chromatin selection dates. I matched the groups on their measured control states, including control DNA at both ages. The match changes their target population. [Rotations](results/rotations.tsv) · [Features and balance](results/balance_terms.parquet) · [Support](results/balance_checks.parquet)

| Adult comparison on matched sites | Neither | U | A | Both |
|---|---:|---:|---:|---:|
| Peaks per selection, mean | 695 | 723 | 411 | 2,232 |
| Effective count after weighting, mean | 183 | 142 | 99 | 317 |
| Held full-peak H2AK119ub, log₂ | +0.08 | +0.56 | +0.17 | +0.68 |
| Held full-peak H3K27ac, log₂ | −0.09 | −0.15 | −0.87 | −0.95 |
| Control total modified CG at core, % | 8.38 | 8.59 | 8.46 | 8.61 |
| **Total CG change at core** | **+1.79** | **+1.46** | **+5.24** | **+4.97** |
| **At 1–2 kb** | **+2.20** | **+3.37** | **+4.82** | **+6.03** |
| **At 3–12.5 kb** | **+0.61** | **+1.51** | **+1.86** | **+2.85** |
| 5hmCG share change at 1–2 kb | −2.61 | −2.26 | −5.37 | −4.69 |
| Protected CAC change at 1–2 kb | +0.19 | +2.23 | +1.90 | +5.75 |

The total includes rare untyped modified calls. The share is 5hmCG divided by 5mCG plus 5hmCG, using weighted means within each library. These ratios can be unstable in very low-modification cores. Protected CAC in EM-seq combines modified forms and comes from two group tracks. [Values and intervals](results/effects.tsv.gz), filter to `main / group / control`. See [the full roster](results/panel.parquet) and [sample order](../acquisition/results/libraries.tsv).

### What differences actually repeat?

At the core, acetylation loss distinguishes **+3.45** points [1.69, 5.21] between A and neither, and **+3.51** [2.63, 4.39] between both and U. The analogous extra change at larger H2AK119ub gain is −0.33 [−1.07, 0.41] and −0.26 [−2.35, 1.83]. These ranges leave room for a core contribution. At 1–2 kb the latter contrasts are **+1.17** [0.59, 1.74] and **+1.21** [0.12, 2.31]. They are positive in all four DNA pool comparisons, all 24 date rotations averaged across the two DNA folds and on a subset of nonoverlapping neighborhoods. At 3–12.5 kb they remain +0.90 and +0.98. Intervals in this paragraph omit one autosome at a time with the weights fixed. [Pool and chromosome results](results/effects.tsv.gz) · [All rotations](../../reviews/synthesis_recount/results/holdout_by_rotation.tsv) · [Spatial separation check](../../reviews/synthesis_recount/results/refit_differences.tsv)

The direct comparison of A with U is **3.43 points larger in the core than 3–12.5 kb away**, 95% intervals [1.43, 5.42] over chromosomes and [2.83, 4.02] over the four sex-by-batch contrasts. In the distal subset, away from coding starts and CpG islands, the point difference of differences is +4.86. At P12 the main contrast is already +1.23 [0.17, 2.29 over chromosomes]. Each stage uses fixed, adult-selected chromatin groups. This cannot establish when activity, modification or chromatin first changed.

I expected the U group would show a larger increase than A farther away. That prediction failed for total CG. At 3–12.5 kb A still exceeds U by +0.35 [−0.10, 0.80] points. At 1–2 kb U exceeds A for CAC by +0.33 [−0.28, 0.95] and changes places in a rank-based comparison. Both marks accompany the flanking changes.

**Full peaks.** Among 18,343 eligible peaks regardless of a selected ATAC center, matching on full-peak DNA and chromatin gives +2.59, +3.68, +7.31 and +8.92 points of total CG in the order in the table. U exceeds neither by +1.09 [0.64, 1.55], both exceed A by +1.61 [0.65, 2.58]. At this width both associations are apparent. The full-peak averages do not locate the effect. The full peak of a control H3K27ac site differs from the full interval of a differential H2AK119ub peak used in [the lab's §102 comparison](../../FINDINGS.md#peak-frequencies).

## How specific is the flanking association?

**A small full-peak H3K27ac change can conceal a flanking decrease.** In the reserved collections H3K27ac at 1–2 kb differs by −0.108 log₂ for U minus neither and −0.078 for both minus A. The corresponding H2AK119ub differences are +0.430 and +0.509. Higher H3K36me2 change also accompanies the U comparisons there. An [independent reviewer](../../reviews/synthesis_recount/README.md#can-weaker-activity-account-for-the-flanking-association) matched on a separate H3K27ac change measurement and concurrent ATAC and H3K36me2 changes. The two pairwise estimates for modified CG at 1–2 kb fell from +1.19 and +1.49 to +0.75 [0.31, 1.19] and +0.81 [−0.23, 1.86]. Evidence of residual activity differences remained. Marker changes could lie on the causal path. The four-group comparison with a broader adjustment for adult chromatin responses also reduces A versus U at the center, from +3.78 to +1.36. Support falls in that comparison, especially in the distal subset. [Exposure checks](results/held_summary.tsv) · [Pairwise estimates](../../reviews/synthesis_recount/results/residual_intervals.tsv) · [Weights and effective counts](logs/balance.log)

**A readout shared with protected CAC.** At 1–2 kb protected CAC rises 2.04 points more in U than neither, and 3.85 more in both than A. The differences are +0.04 and approximately zero for protected CC. [The two same-batch male pilot EM contrasts](logs/pilots.log) show the largest increases where both marks change. WGBS is more variable and undercovers the core. A large numerical interaction in the merged CAC tracks (+1.81 points at 1–2 kb) depends on selection. The effects on the two marks in the “both” group are themselves larger. Different pilot pairings give different signs of the interaction. I would not infer a biochemical interaction from the four means. [Pilot coverage](results/pilot.tsv.gz) · [All pairings](results/pilot_interactions.tsv) · [Known measurement issues](../noncg/technical.md)

I asked what happened to the modified CG comparison when regions also had similar CAC. Including **control** CAC levels and their squares in all three bands left +1.18 and +1.29 points at 1–2 kb in the two U comparisons. Including the **change** in CAC as well left +0.22 [−0.30, +0.75] and −0.48 [−1.55, +0.58]. The core A contrasts still measured +2.78 [1.30, 4.26] and +1.89 [1.04, 2.75]. This agrees with the [25 kb result](regional.md), which also shows that much of the H2AK119ub information for total CG is shared with CAC.

This is a post hoc comparison with a second DNA outcome from the same donors. It selects a different population. In particular the “both” group's held H2AK119ub shift at 1–2 kb drops from +0.86 to +0.71 log₂, and its H3K27ac shift from −1.00 to −0.78. At this point acetylation loss is *smaller* than in A. The data do not establish that CAC mediates anything or that the small residual comes from a separate process. [Design](comparisons.md#a-test-suggested-by-the-restricted-critique) · [Results](results/cac_balanced_effects.tsv.gz) · [Exposure and overlap](logs/cac_balance.log) · [Critique and reply](../../reviews/synthesis_critique/assessment.md)

## Could unequal starting modification produce the geography?

Most core CGs have much less modification than those farther out. A change in the odds of modification could yield different shifts in percentage points at different starting values. I took the log₂ odds of each weighted mean within each library before contrasting genotypes. At the core, U versus neither and both versus A give −0.044 and −0.041 on that scale. At 1–2 kb they give +0.095 and +0.103. The corresponding A contrasts at the core are +0.479 and +0.482. [Odds and intervals](results/odds.tsv)

That calculation still averages different positions. I also compared CGs **within each element** in the same five-point band of adult control total and ten-point band of P12 control total. Both matching observations came from other controls than the ones providing the DNA differences. A versus U at the core relative to 3–12.5 kb is now +2.38 [0.33, 4.42] versus +2.62 on all CpGs in those same elements. About 69% and 71% of group weight remains. The held control differences between center and outer DNA were −2.95 and −2.49 points. Their difference, −0.46, indicates some residual imbalance.

For the comparison of core with 1–2 kb only 33% and 31% of the A and U weight remains. The A versus U difference of differences is now +0.50 [−1.40, 2.41], and only +0.35 before reweighting positions on that support. Site retention alone changes the inference. I would describe a pattern at the sampled sites. These measurements cannot establish an intrinsic boundary at a particular distance. [Restricting and reweighting CGs](results/dynamic_range.tsv) · [Code](code/within_control.py) · [Earlier center and flank study](../dyads/README.md)

## Independent checks and the remaining limitation

The [source audit](../../reviews/synthesis_recount/methods.md) checked 152 sites in the original Tabix and BigWig files, recovered 1,040 estimates and intervals, and used a different solver for matching. On 9,167 nonoverlapping 25 kb neighborhoods the U contrasts at 1–2 kb are +0.92 and +1.27 points. Ranking mean **individual-library log** differences, which cancels an arbitrary library multiplier applied to the offset counts, gives +1.26 and +1.04. The original Opus cutoffs can move substantially after rescaling. Even a rank of a log ratio of within-date **arithmetic means** is sensitive to different multipliers within that date. [Alternative selections](../../reviews/synthesis_recount/results/scale_screens.tsv) · [Refits](../../reviews/synthesis_recount/results/refit_differences.tsv)

These results identify **where** two measurements supply different information. A change in accessibility or transcription earlier than either observed age could affect both. The largest U group contrasts for CAC are compatible with a shared process affecting CG and non-CG sites. Co-located shifts in activity, histone occupancy, DNA modification and enzyme accessibility could all contribute. A bulk endpoint does not assign those changes to the same cell or a specific enzyme.
