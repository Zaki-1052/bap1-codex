# Review - Histone Overlap - Overview

<!-- reviews/histone_overlap/README.md -->
# Histone manuscript audit of Figures 4M and S1G

**The lab runs that most closely match the Methods used the wrong randomization space.** Retire their permutation P values and z-scores. I could reproduce all 100 archived null means from the implementation error. The supplied Cell Reports draft has conflicting legends and no embedded scientific figures. Earlier analyses used other backgrounds. I cannot tell which version went into the submission. [Version evidence](versions.md) · [Methods](methods.md) · [Reproduction](reproduce.md)

## Figure 4M. Accessibility and histone changes

**The associations with H3K27ac and H3K27me3 persist. “Equally often” for H2AK119ub needs a denominator.** The [adult figure](figures/adult.pdf) shows two different questions.

* Among 9,038 tested regions with increased ATAC, 2,126 overlap H2AK119ub gains and 532 overlap losses. These frequencies are 23.52% and 5.89%, a difference of 17.64 points [12.65,22.80]. Relative to the 65,113 remaining tested ATAC regions, however, the two log₂ odds ratios are similar, +0.72 and +0.75. Their direct difference is −0.03 [−0.22,+0.17]. The underlying overlaps among comparison peaks are 10,248 and 2,335.
* Reverse the question and require paired, tested peaks. Among 9,947 H2AK119ub gains and 2,093 losses paired to ATAC regions, ATAC increases at 1,846 and 395 respectively. The difference is **−0.31 points** [−2.28,+1.72]. ATAC decreases at 1,030 and 107, a difference of **+5.24 points** [3.68,6.75]. A 401 bp summit definition gives +3.63 points [1.46,5.95] for ATAC increases and +5.11 [3.38,6.85] for decreases. The support changes. Avoid claims of equivalence across definitions.
* Among H2AK119ub gains, 3,161/16,415 overlap H3K27ac losses versus 937/24,233 others, log₂ OR +2.57 [2.39,2.75]. H3K27me3 gains occur at 1,005/16,415 versus 581/24,233, +1.41 [1.17,1.62]. H2AK119ub losses more often overlap H3K27ac gains (405/5,003 versus 1,008/35,645, +1.60 [1.34,1.82]) and H3K27me3 losses (731/5,003 versus 1,745/35,645, +1.73 [1.51,1.96]).

The comparison uses FDR-defined peak changes. It cannot establish absence of a normalized signal shift or determine how reader complexes influence accessibility. [Counts and effects](comparisons/effects.tsv) · [Direct differences](comparisons/direct.tsv) · [ATAC rates](comparisons/ATAC_rates.tsv) · [Within-query probabilities](comparisons/paired_difference.tsv)

## Figure S1G. H2AK119ub in controls during development and in mutants

**Both directions recur among regions tested in both comparisons. The apparent relationship with developmental losses changes sign when the denominator changes.** Just 4,893/12,969 developmental losses overlap an adult genotype test, compared with 11,083/12,223 developmental gains. [Developmental figure](figures/development.pdf) · [Eligibility](comparisons/support.tsv)

| Developmental query and same-direction adult genotype call | Query | Remaining tested rows | log₂ odds ratio [95% chromosome range] |
|---|---:|---:|---:|
| Gain, all developmental peaks | 4,551/12,223 | 5,436/28,060 | +1.30 [1.11,1.51] |
| Gain, reciprocal overlap | 4,169/10,190 | 4,889/15,962 | +0.65 [0.45,0.85] |
| Loss, all developmental peaks | 968/12,969 | 3,065/27,314 | −0.65 [−0.94,−0.38] |
| Loss, reciprocal overlap | 883/4,583 | 2,641/21,569 | +0.77 [0.47,1.05] |

The all-peak rows quantify overlap with a list. They treat every missing target opportunity as a miss. Reciprocal overlap selects two peaks that maximize shared bases in both directions. It makes the two lists comparable at 26,152 pairs. The direct difference between the gain and loss log₂ odds ratios is −0.13 [−0.42,+0.19]. Requiring reciprocal overlap of 401 bp summit windows gives +0.60 [0.39,0.82] for gains and +0.76 [0.44,1.05] for losses.

**The association depends on chromatin context.** Among pairs with adult control H3K27ac but no control H3K27me3 at the developmental region, 1,664/2,882 developmental gains overlap adult gains versus 1,131/2,419 other pairs, log₂ OR +0.64 [0.37,0.91]. Of the 883 same-direction losses, 721 occur in the converse H3K27me3-only group. Within this group the corresponding comparison is 721/2,703 versus 1,466/4,901, −0.23 [−0.59,+0.10]. Composition can explain part of the pooled association. The median adult genotype Fold among *all* paired developmental losses is slightly positive (+0.073), and 2,591/4,583 estimates are positive. Enrichment of a minority of significant losses does not imply a typical loss. [Context](comparisons/paired_context.tsv) · [Fold distributions](comparisons/continuous.tsv)

Starting from the adult genotype calls instead also matters. Developmental gains overlap 4,258/16,415 adult gains and 6,193/24,233 others, log₂ OR +0.03 [−0.18,+0.26]. Developmental losses overlap 948/5,003 adult losses and 3,855/35,645 others, +0.95 [0.64,1.25]. Restrict the developmental conclusion to tested, overlapping regions and distinguish it from a genome-wide claim. These overlap estimates are separate from the primary investigator’s direct adult fragment comparison on the developmental grid.

For the P12 genotype comparison there are 26,362 reciprocal pairs. Same-direction gains occur at 682/6,498 versus 1,022/19,864, +1.11 [0.89,1.32]. Losses are rare, 102/9,438 versus 119/16,924, +0.63 [0.02,1.24]. Young and adult peak opportunities differ. This is not a direct genotype-by-age test.

**Limits.** The [library checks](methods.md#controls) argue against reuse of control sequencing libraries in these data. Independent animal identity is unresolved. The brackets describe variation over chromosomes conditional on the measured calls, without simultaneous coverage for the exploratory comparisons. These results neither establish the modification's absolute abundance nor identify a biochemical mechanism.

### Proposed entries for the central index

* **Histone overlap audit, 4M.** Wrong spatial null in the matching workflow. Accessibility and active-mark associations survive. Similar ATAC gain frequencies apply to one paired comparison and change under the summit definition. No demonstrated equivalence.
* **Histone overlap audit, S1G.** Wrong spatial null in the matching workflow. Both gain and loss calls recur among matched tested regions, with strong dependence on eligibility and chromatin context. The broad loss claim requires qualification. Final artwork provenance remains unresolved.

Reviewer thread `01a28cd4-96d7-7121-8848-c46d8c7206e1` for primary Astra, December 19 2026. I changed no lab source or shared manuscript.


---

# Review - Histone Overlap - Versions

<!-- reviews/histone_overlap/versions.md -->
# Which run was used?

The supplied manuscript identifies itself as a Cell Reports draft. The copies in `repos/astra-sources/research/bap1-paper.md` and `repos/lab_notes/bap1-paper.md` [match by SHA-256](sources/archive_sources.tsv). The only Markdown image link is in the cover letter. I searched the synchronized research copies and lab project trees for the named panels, manuscript figures and relevant permutation artifacts. I found the underlying candidate runs and their plots. I did not find a source mapping the final layout to those runs, or a submitted PDF or panel source to compare against them.

The interpretation in lines 124 and 173, legends in lines 308 and 380, and Methods in lines 518–523 do not specify a single consistent implementation. The following candidates are in `/data2/rs_256/workdir/overlap/runs/`.

### Figure 4M

* **Strongest Methods match.** `261101_HM_crosswise/run_261101_HM_crosswise.R`, lines 33–58 and 69–99, uses each query mark's own consensus, a 10 kb cap, 10,000 randomizations and one hit per query. `261101_inputs_capped/prep_capped_inputs.py` stages the inputs. The [8 × 8 plot](sources/adult_candidate.pdf) colors log₂ base-pair odds and stars the count permutation results. [Underlying CSV](sources/adult_candidate.csv)
* **Plausible match to the whole-genome legend.** The object in `260304_randomizeregions` records `randomizeRegions`, 10,000 draws and a NULL universe. The saved object does not on its own establish the genomic mask. Lines 41–74 and 96–129 in `assoc_analysis_randomizeregions.qmd` pick the same eight full-peak sets from a larger table and calculate log₂ observed/expected. I reproduced all 64 counts using the adult full histone peaks with available summit information and all adult ATAC peaks, with their historical integer coordinates. For example, ATAC gains numbered 9,075, compared with 9,037 in the later masked run. [Archived plot](earlier/fullpeak_OE.png) · [Counts](earlier/genome_counts.tsv) · [Object parameters](older_genome.log). A [separate June table](earlier/resampled_candidates.pdf) uses `resampleRegions`.

### Figure S1G

* **Strongest Methods match.** `261023_H2Aub_fullpeak_rerun/build_beds.sh` lines 14–24 and `run_h2aub_spatial.R` lines 38–65 and 90–118 use distinct developmental, early genotype and adult genotype tested universes, 10,000 permutations and **all overlapping pairs**. The [6 × 6 plot](sources/development_candidate.pdf) shows log₂ base-pair odds and stars. The legend describes circle sizes and normalized z-scores instead. The later `261101_H2Aub_crossage` runs are restricted to H3K27ac or H3K27me3 footprints. They do not match the stated backgrounds. [October table](sources/development_candidate.csv)
* **Earlier normalized z-scores.** The objects in `260924_Milo_H2AK119ub_crosswise` and `260928_Milo_H2AK119ub_crosswise` record `resampleRegions` and `randomizeRegionsMasked` respectively. They both have 10,000 draws. Both sets of 36 counts reproduce exactly on six surviving 401 bp interval files. There are only 9,900 adult gains and 1,600 adult losses after masking, versus 16,412 and 5,002 in October. The earlier z-score format partly resembles the legend, but the exported plots use colored tiles. The later September export has 72 adult loss/developmental loss overlaps against 4.21 expected and a normalized value of 0.826 in that orientation. A small normalized value need not mean a small enrichment. [First plot](earlier/age_resampled.pdf) · [Second plot](earlier/age_masked.pdf) · [Older quantitative tables](earlier/older.tsv) · [R object parameters](archive.log) · [Hashes](earlier/inputs.tsv)

### Direct null-model check

The draft states regioneR 1.4.3. The current lab R environment, which the October driver names, reports regioneR 1.38.0 and regioneReloaded 1.8.0. I cannot reconstruct every historical package version. The [installed implementation](archive.log) in `randomizeFastWithNoOverlappingControl` takes the cumulative sum of **ends**. When an interval table is passed as a genome, an interval ending at E effectively becomes another chromosome prefix of length E. This duplicates sequence outside the intended peaks. The [sampler calculation](source_check.py) computes the corresponding expected counts, distinguishing any-overlap from pair counts, and checks the calculation by exhaustive enumeration on small intervals. It ignores the negligible half-unit rounding weights at the two outermost endpoints.

All 100 observed counts and displayed base-pair odds reproduce. Every null mean is within 2.20 Monte Carlo standard errors of the prefix prediction, with SD 0.97 across the 64 mark comparisons and 0.96 across the 36 H2AK119ub comparisons. For example, the adult loss versus developmental loss cell is 1,003 overlapping pairs from 948 adult peaks. The mean is 146.957 in the archive and 147.006 from the prefix model. Even the observed ATAC gain set has 2,562/9,037 peaks with no overlap with the declared own-mark background. [All null checks](sources/sampler.tsv) · [Reconstructed base-pair odds](comparisons/bp_odds.tsv)

The stars concern an overlap count. The colors concern covered bases clipped to the stated footprint. The statistics have different units, and the signs of z and log₂ odds disagree in 13/48 cross-mark and 11/24 cross-contrast entries. Keep the archived colors only if labeled precisely as those base-pair summaries. Their associated stars and z-scores cannot support the stated null. This conclusion applies to the matched computational runs. A separate figure source or layout is needed to establish which panel was actually submitted.

### Fingerprints for checking the final layout

* In the [earlier adult circular plot](earlier/fullpeak_OE.png), the ATAC gain row at H2AK119ub gain and loss shows +3.54 and +3.00. In the [later square plot](sources/adult_candidate.pdf) the corresponding values are +0.5 and +1.2, rounded to one decimal. These plots display different quantities.
* In the [September masked run](earlier/age_masked.pdf), the `GenoLate_down` query has 72 overlaps with `DevControl_down`, raw z 33.04 and normalized z 0.826. The reverse orientation has normalized z 0.370. In the [October run](sources/development_candidate.pdf) the corresponding rounded base-pair log₂ odds are +1.0 and −0.5. This is a useful discriminator if the original layer or source table becomes available. The filename and shape alone cannot establish which data went into a redrawn panel.


---

# Review - Histone Overlap - Methods

<!-- reviews/histone_overlap/methods.md -->
# Comparing fixed tested peaks

### Units and support

The scripts use the actual tested DiffBind rows in mm10. For adult ATAC, H3K27ac, H3K27me3 and H2AK119ub, these are the four `*_diffbind_results_summit_appended_ap.txt` files in `repos/mariner_hi-c/peaks/diffbind`. For H2AK119ub development and P12 genotype I used the full-peak tables with appended summits under `/data2/rs_256/workdir/DPA/Milo/261012_Milo_K119ub_ctrl_dev_diffbind` and `DPA/early/250823_Bap1_early_K119ub`. The inputs contain 40,521 developmental, 38,961 early genotype and 40,869 adult genotype H2AK119ub autosomal rows. [Source hashes](comparisons/inputs.tsv) · [Reconstruction](fixed.py)

A gain requires positive Fold and FDR < 0.05. A loss requires negative Fold and FDR < 0.05. All selected signs agree with late minus early control concentrations or mutant minus control concentrations, as appropriate. The comparison group includes the other direction and rows below threshold. No additional fold cutoff was imposed. The separate heatmap threshold described at lines 501–506 of the draft is outside the permutation comparison. The older full-peak staged H2AK119ub genotype universes omit 19 early and 17 adult rows with no matching summit. The uncapped developmental universe retains all 40,521. With historical coordinate arithmetic every archived directional interval is present among the reconstructed labels. [Counts](comparisons/labels.tsv)

1. **Primary intervals.** Use autosomes 1–19 and subtract one from the inclusive DiffBind start to form a half-open BED interval. Keep developmental comparisons at full width. For adult cross-mark comparisons, cap intervals longer than 10 kb at ±5 kb around their reported summit midpoint if the entire 401 bp summit lies inside the peak. Otherwise use the peak midpoint. Remove any interval overlapping the laboratory `mm10_permutation_mask.bed`. Check uncapped peaks and overlapping 401 bp summit windows separately. The summit comparison requires reported summit coordinates with a 401 bp width and an overlap with the parent peak. Its available rows differ from the primary set.
2. **Overlap.** For each orientation, score a tested query once for meeting any target in the indicated direction. A broad peak can touch both directions. Population `all` includes all eligible query peaks. Population `target` additionally requires overlap with a tested target of any direction. Population `reciprocal` requires each interval to choose the other by maximum overlapping bases among all tested regions. Ties favor lower start then lower end and row index. Sign and significance play no part in choosing the partner. Ratios in the reciprocal set are symmetric under exchange of query and target labels. Absolute frequencies need not be symmetric. The primary [per-peak table](comparisons/membership.tsv.gz) has one record per series, query assay, target assay and source row. Its `row` field is the one-based data row excluding the header. For each pair `up`, `dn` and `other` count target overlaps. `paired` and `partner_*` describe the reciprocal match. [BEDTools verification](direct.log) independently recovered the primary hits and reciprocal assignments.
3. **Shared location.** In 26,152 developmental versus adult reciprocal pairs, the median overlap is 1,918 bp. Median coverage of the larger interval is 81.7%. At the 26,141 pairs with two summit measurements the median separation is 182 bp [quartiles 72,409]. This is local correspondence between broad estimates. The two measurements need not refer to the same sequence positions, molecules or cells. [Pair-level support](comparisons/development_pairs.tsv.gz)
4. **Effect and uncertainty.** The odds ratio compares query peaks with remaining tested peaks. Add 0.5 to each contingency cell and report log₂ odds. `matched_*` standardizes the comparison rate to the query's chromosome and within-chromosome peak-width quantiles, collapsing tied bins and retaining strata with both groups. For each direct difference, recompute the two estimates jointly in the same 10,000 chromosome bootstrap draws, seed 4248. `pp_gain_vs_loss_query` compares the rate of a specified response across query gains and losses. `diff_log2OR_target_up_minus_down` compares the two relative enrichments among the same selected query direction. `diff_log2OR_gain_gain_minus_loss_loss` compares enrichment of same-direction gains with that of same-direction losses. The intervals cover spatial variation in fixed calls and are exploratory. They omit technical and biological uncertainty in those calls. No new multiple-testing-adjusted significance is claimed.
5. **Context.** H3K27ac and H3K27me3 refer to overlaps with the adult control `Epi/K27ac_ctrl.bed` and `Epi/K27me3_ctrl.bed` sets. I classified the developmental peak before considering genotype outcome. These are imperfect context indicators. Both marks can occur at one interval. The [all-query table](comparisons/context.tsv) gives only counts and percentages for the 71 dual-mark regions, including only three developmental losses. A 0.5 correction could otherwise produce a nonzero estimate even for 0/3 versus 0/68. The [paired table](comparisons/paired_context.tsv) omits this sparse stratum. An opposite sign by stratum can reflect genomic composition or selection into shared peak sets.

### Controls

Shared control errors are consequential here. Reusing an adult control would introduce its error with opposite signs in a developmental increase and the adult genotype contrast. Reusing an early control would introduce error with the same sign in development and the early genotype contrast. I checked both.

* [Sample sheets](controls/inputs.tsv) list four early and four late controls in `H2AK119ub_ctrl_dev.csv`, four per genotype in `P12_K119ubsamples_instance.csv`, and six per genotype in `K119ubsamples_instance.csv`. Developmental and early genotype normalized count columns reproduce all recorded log₂ group concentrations to within 6 × 10⁻¹⁴ when flooring group means below one at one. Only two means per P12 genotype needed the floor.
* The developmental and P12 control BAMs exist. The six adult genotype-control BAM paths are absent. I used all six public control libraries that match the recorded collection dates and the lab tracks, keeping the distinction explicit. Within-date sample-sheet order is unnecessary for the all-pairs check. For each public control the corresponding track had the strongest previously measured residual correlation, 0.897–0.955 in [the existing Q30 table](../../investigations/masking/results/read_identity.tsv). The paper's line 241 calls the adult samples three months old. The sample sheet labels them P51–P68. [Public metadata](../../investigations/fragments/results/public_metadata.tsv) list control ages P50–P68 and should be reconciled with that caption.
* I compared unique high-quality paired-fragment coordinates over left endpoints in 10–15 Mb on chromosomes 1, 5, 12 and 19. Identity requires matching chromosome, left endpoint, template width and read-one orientation. Threshold MAPQ ≥30 applies to read one in the BAMs and to both mates in remapped fragments. Among 24 developmental late versus adult genotype control comparisons, shared fragments were 0.14–0.53% of the smaller set. Among 16 developmental early versus P12 control comparisons the range was 0.04–0.19%. Ignoring orientation, every comparison across the two series was below 1%. Three remaps of the same public libraries to different references had exact agreement of 99.61–99.83%. [Libraries](controls/libraries.tsv) · [All pair counts](controls/identity.tsv) · [Code](controls.py)
* In those windows, residuals after removing each peak's mean log₂(1 + count) across same-group libraries matched the corresponding DPA columns with correlations 0.990–0.999 over 256 developmental and 279 P12 rows. All six public adult controls and six mutants supplied the comparison of group profiles at 173 adult peaks. The Spearman correlations with the stored control and mutant concentrations are 0.998 in each case, and 0.996 between the remapped group difference and Fold. The re-count checks identity and orientation. It does not replace the original differential model. [Measurements](controls/count_correspondence.tsv) · [Code](control_link.py) · [Inputs](controls/count_sources.tsv)

The evidence argues against reuse of the same sequencing libraries. Repeated tissue or animals across distinct library preparations cannot be ruled out by endpoint comparisons. I did not infer shared or independent mice from file labels. None of these checks identifies an individual cell type.
