# Study - Development - Overview

<!-- investigations/development/README.md -->
# Bap1 loss reduces the contrast between early and late regulatory elements

**The relative H3K27ac difference changes direction with age.** In P12 controls, sites active early in normal development have the stronger signal. In adults the late sites are much stronger. Bap1 mutants show a smaller separation at *both* ages. The effect recurs in the spatial pattern of adult 5hmCG, even at sites independently detected as accessible at both ages.

This comparison uses an external study of normal mouse cerebellum to choose genomic positions. No Bap1 measurement or methylation threshold enters the original site definition. Selection independent of the phenotype is useful here. The measurements of the genotype effects still come from the same Ferguson Lab cohorts.

![Cross-stage assay contrasts using external regions](figures/time_specificity.png)

[Vector figure](figures/time_specificity.pdf) · [Figure code](code/plot_external.py) · [Per-library H3K27ac and other signals](results/frank_tracks.tsv.gz) · [Per-library evoC](results/frank_CG_libraries.tsv.gz)

## The test

[Frank et al.](https://doi.org/10.1038/nn.3995) profiled accessibility across normal cerebellar development in vivo and granule neuron differentiation in culture. They found that some sites lose acetylation while remaining accessible and linked a subset of maturation-associated sites to Zic. [The public series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE60731) includes early and late H3K27ac peaks. We combined the public DNase summits across P7 and P60, required support in at least two libraries at one stage, and mapped the consensus centers to mm10. For the main contrast we retained positions outside CpG islands, over 2 kb from an annotated gene TSS, and outside the Cre and alignment masks.

* **Early sites** (4,986) overlap a public H3K27ac peak at the center in both P7 replicates and neither P60 replicate.
* **Late sites** (5,524) meet the opposite criterion.

These labels measure stage-specific detection. A missing peak does not imply absence of the mark. We call these candidate distal regulatory sites, without assuming that each one is an enhancer. The external developmental comparison is P7 vs P60, a different early time from the lab's P12. We asked whether the two groups also differ in the lab's controls, and how deletion changes their separation.

Within each Ferguson Lab H3K27ac library, we averaged signal across the same ±500 bp windows in each set and took log₂(late-site mean / early-site mean). This ratio removes an overall multiplicative scaling factor. A positive value means that the late-site set has the stronger signal.

| Lab age | Libraries per genotype | Mean log₂ ratio, control | Mean log₂ ratio, mutant | Mutant minus control, 95% interval |
|---|---:|---:|---:|---:|
| P12 | 4 | −1.133 | −0.781 | +0.352 [+0.175, +0.529] |
| Adult | 5 | +2.901 | +2.393 | −0.508 [−0.740, −0.277] |

Each P12 mutant ratio exceeds each P12 control ratio. Every adult mutant ratio falls below every adult control ratio. The direct genotype-by-stage contrast on this measure is **−0.861 log₂ units** [−1.117, −0.604]. Control log ratios change by 4.034 units between stages, mutant ratios by 3.174. These measurements do not imply the same absolute abundance of H3K27ac across ages. In particular, the adult mutant ratio can fall chiefly because early-site signal is relatively higher. The ratio alone cannot establish loss at every late site.

The P12 interval adjusts for the two known batches. The adult interval uses separate genotype variances. The interaction combines the two estimates with separate uncertainties. Exchanging genotype labels within P12 batches, there are only 36 assignments, giving a minimum two-sided probability of 2/36 (observed). For adult libraries under unrestricted exchangeability it is 2/252 (observed). The two age contrasts use different animals. The estimates are conditional on this choice of sites. Many other subsets were examined. [All contrasts](results/frank_contrasts.tsv.gz) · [Direct interactions](results/frank_interactions.tsv.gz).

## An independent prediction for DNA modification

The [ATAC analysis](../spatial/README.md) predicted a gain of 5hmCG in the center with a loss in the flanks at sites that lose mature activity. We next tested it using the external sets. Of these loci, 4,896 early and 5,364 late sites had common CpGs in both windows in every evoC library. The table shows mutant minus control, in percentage points, in adults.

| Reference set | 5mCG, center | 5mCG, flanks | 5hmCG, center | 5hmCG, flanks | Spatial 5hmCG contrast |
|---|---:|---:|---:|---:|---:|
| Early sites | −1.32 | −0.92 | −0.67 | +0.54 | −1.22 [−1.48, −0.96] |
| Late sites | +3.73 | +4.32 | +2.15 | −2.21 | +4.36 [+3.74, +4.98] |

The spatial contrast is the mutant effect in the central 401 bp minus its effect at 0.5–2 kb on either side. Late sites differ from early sites by **+5.58 points** [5.20, 5.96]. At P12 that difference is −0.09 [−0.44, +0.25]. The age interaction is +5.67 [5.26, 6.09]. Each estimate uses one contrast per evoC library. The control and mutant groups each have four libraries per stage. The ratio of 5hmCG to the classified sum is a separate measurement.

Control center 5mCG + 5hmCG rises from 14.52% to 38.65% at the early sites, while falling from 39.25% to 23.06% at the late sites. Mutants reach 36.66% and 28.95%, respectively. The two sets are less distinct in adults, particularly because sites normally activated late retain more classified modification. Reduced clearance, added deposition, different cellular inputs and developmental timing are all plausible. Neither chemistry nor sampling design establishes reaction rates. The processing version changed across age, so a genotype-dependent technical difference remains possible. [Results, including 95% intervals](results/frank_CG.tsv.gz). Use rows `core_matched`, `flank_matched` and `core_minus_flank` for the comparison above.

## What makes the result less likely to be a simple peak selection artifact?

1. **Sites detected by DNase at both stages.** Restricting to centers detected in at least two of three normal DNase libraries at each age leaves 1,996 early-acetylated and 1,842 late-acetylated sites. The H3K27ac interaction is −0.800 [−1.006, −0.594]. The adult 5hmCG spatial contrast differs between late and early classes by +3.70 points [3.24, 4.16]. Accessibility can change quantitatively within this population. The separation is visible without requiring complete opening or closure.
2. **Sites without detected Zic.** Requiring no overlap with the remapped in vivo Zic peaks and no center detection in the historical P7 or P60 peaks retains 1,066 early and 894 late sites. The H3K27ac interaction is −0.722 [−1.002, −0.443], and the adult spatial 5hmCG difference is +6.00 points in the eligible methylation subset. Zic is interesting but its detection is not required for the observation. Binding can be missed and downstream effects can be indirect.
3. **Signal range and background.** Repeating with percentile ranks, log-transformed per-site signal, capping the upper 1%, subtracting the average local 2–10 kb background, or taking a ratio of local enrichment preserves the direction at both ages. The interaction for local enrichment is −0.505 [−0.669, −0.341]. The background itself changes at P12. Local effects and broader shifts coexist. [Alternative estimates](results/ac_sensitivity.tsv) · [Libraries](results/ac_sensitivity_libraries.tsv).
4. **Starting signal in disjoint controls.** Within each age I used two control libraries to divide sites into 50 bins by mean H3K27ac and weighted the two history classes to the same distribution across bins. I measured the genotype contrast using only the remaining controls and the mutants. All four balanced P12 splits and ten adult splits retain the sign. The mean estimates were +0.274 at P12 (range +0.223 to +0.330) and −0.304 in adults (−0.359 to −0.282). These splits are dependent and noisy baseline measurements leave some residual imbalance. The smaller common population matters, particularly among adults. [Support](results/ac_holdout_support.tsv) · [All splits and bin counts](results/ac_holdout_all.tsv) · [Weights](results/ac_match_weights.tsv.gz).

A platform that adds background to all mutant tracks could compress raw ratios. The checks above argue against an overall scale difference as a sufficient explanation. They cannot eliminate all effects of changing cellular representation, antibody sensitivity, mapping quality or fragment characteristics. Raw reads and cell-type reference comparisons are useful further checks.

## Why focus on acetylation rather than assume a Zic mechanism?

The Ferguson Lab manuscript already noted Zic-family dysregulation and similarity to regions bound by lineage factors (`bap1-paper.md`, lines 120 and 227). An independent normal developmental study gives a more specific test. [Minto et al.](https://doi.org/10.1186/s12915-024-01989-9) reanalyzed the Frank et al. in vivo Zic1/2 ChIP data, then combined cultured-neuron CUT&RUN, RNA perturbation and published contact information. The two in vivo Zic analyses share the underlying experiment. Binding at early or late stages need not imply a particular transcriptional outcome.

At the Minto-defined distal Zic peaks we find a related H3K27ac preference change. It is most apparent where acetylation also varies in the same direction. We chose to test acetylation history directly following this screen. The [Frank reference reanalysis](results/frank_sites.tsv.gz) therefore refines a hypothesis developed from overlapping data. It is not an independent biological replication of the mutant phenotype. The chromatin and methylation assays test the same externally defined prediction in separate measurements. [Minto site definitions](results/zic_anchors.tsv.gz) · [Signal results](results/zic_contrasts.tsv.gz) · [CG comparisons](results/zic_CG.tsv.gz) · [Search history](../../memory/hypotheses.md).

See [methods and reproduction](methods.md). No laboratory action is required to reproduce this analysis once the listed input tracks and public archives are available.


---

# Study - Development - Methods

<!-- investigations/development/methods.md -->
# Developmental contrasts and replication

## Reference construction

[Frank et al. 2015](https://doi.org/10.1038/nn.3995) deposited the top 100,000 F-seq DNase peaks per library and separate Zic and H3K27ac peaks in [GSE60731](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE60731). Their DESeq analysis used counts in windowed unions. Our peak-detection scheme is a new descriptive definition. It does not reproduce their differential calls. Use [the public sample metadata](results/GSE60731_samples.tsv) for labels. File names for GSM1486393–95 contain “5d” despite GEO and the paper identifying day 3. We use the day 0 and day 7 endpoints for the culture classification.

The [reference script](code/frank_anchors.py) pools mm9 DNase summit positions from all three P7 and all three P60 libraries on autosomes. It joins consecutive summits at most 200 bp apart, then excludes groups spanning over 500 bp to avoid long chains. We retain clusters supported by at least two libraries of the same age. The median pooled summit rounded down gives the center. For each center the [public peak code](code/public_peaks.py) measures overlap at the base and a ±200 bp sensitivity, retains normalized peak ranks and checks the binary overlap in two implementations. The rank value is the strongest overlapping called peak's percentile rank within library. No call scores zero. The early and late ChIP classes require 2/2 vs 0/2 peaks detected, respectively, in the corresponding and opposite age. For DNase the rule is ≥2/3 vs 0/3, with both-stage presence defined as ≥2/3 at each endpoint.

The [liftover calculation](code/lift_frank.R) uses rtracklayer and [UCSC mm9 to mm10](https://hgdownload.soe.ucsc.edu/goldenPath/mm9/liftOver/) and [reverse chains](https://hgdownload.soe.ucsc.edu/goldenPath/mm10/liftOver/). Of 111,861 original centers, 111,814 map back uniquely to themselves. Requiring each ±200 bp boundary to have the same orientation and spacing within 5 bp leaves 111,795. The analogous 2 kb check passes for 111,741. A separate [reverse analysis](code/map_anchors.R) maps Ferguson Lab positions onto the mm9 data, keeping the two selection schemes distinct. [Mapping log](../../logs/frank_map.log) · [Source panel](results/frank_mm9.tsv.gz) · [Mapped positions](results/mm10_frank.tsv.gz).

The Zic panel comes from Minto et al. 2024, [supplement 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC11367862/#associated-data). The same Zic site can be listed more than once because of multiple intersecting DHS regions. I collapsed the 60,267 rows by coordinates, stage label, aggregate signal, motif category and overlap annotations, retaining one observation per unique site. The resulting [56,941 sites](../../logs/zic_regions.log) include 11,721 early, 10,468 late, 34,745 static and 7 unlabeled, with both signal columns zero for the 7. The paper's “static” means no significant differential call. The data dictionary repeats the early stage for the late column. Column header, authors' class direction and all 22,189 differential signs agree with late greater than early in the Late class and the reverse in Early. DNAse or H3K27ac overlaps with inconsistent significance labels are marked mixed. A missing call is labeled absent in this working table. The [analysis code](code/zic_anchors.py) does not equate absence with zero biological signal. Minto sites have the reported size of end minus start, and use their interval midpoint as the center. [Supplement manifest](results/minto_workbooks.tsv).

Both panels retain the source eligibility flags and apply shared exclusions across the ±2 kb study window. Zic analyses also mask the full peak. For distal analyses, sites must be farther than 2 kb from any GENCODE vM25 gene TSS and their central 401 bp must avoid CpG islands. These conditions do not exclude every alternative start. The no-Zic sensitivity requires no overlap with the labeled autosomal Zic peak file and no called Zic peak at the central base at either age in the separately processed historical files. No-CTCF variants exclude both reference peaks and motifs.

## Statistics

[external_contrasts.py](code/external_contrasts.py) uses arithmetic means of per-site signals within each library and class, then a log₂ ratio of those means. This preserves the original signal scale without introducing a pseudocount in the main ratio. The [library manifest](../../manifests/chromatin_tracks.tsv) distinguishes primary and sensitivity samples. ATAC, histone and GST signal comparisons within each study have a different number of libraries. The biological unit for the reported intervals is the library. The β differences between classes are internal relative comparisons and do not require individual-level matching across assays.

When more than one known batch is represented, the model includes separate intercepts by batch. Without known strata, it uses the Welch standard error of two independent means. Pooling all scale means first and then testing a genotype difference would lose the measurement variability. Age interactions use the difference of the two estimated effects with the sum of their independent sampling variances and Satterthwaite degrees of freedom. The `p_perm` column enumerates all genotype assignments within known strata at a single stage. The assumption of exchangeability within these groups may be imperfect. Effects are exploratory. The analysis includes multiple windows, assay comparisons and subset choices. Reported 95% intervals are pointwise.

At each common CpG we compare the original 5mCG and 5hmCG fractions. As in [the paired ATAC analysis](../spatial/methods.md), a window is eligible when it contains a site measured in all 16 libraries. The CG script explicitly pairs center and flanks for `core_matched`, `flank_matched` and their difference. Unpaired windows are included as diagnostics. A window contribution to a library average counts once regardless of CpG density. The genotype model uses separate intercepts for sex at P12 and sex by batch in adults (3 residual degrees of freedom), retaining the four independent adult library stratum differences. Each late minus early contrast within a stage uses the same library. The two stage groups use different libraries. This definition differs slightly from the main ATAC analysis, which uses additive adult sex and batch terms.

In [the background sensitivity](code/preference_controls.py), the signal 2–10 kb away from each summit is averaged over both sides. The local enrichment statistic subtracts the late/early log₂ ratio of that background from the corresponding central log₂ ratio. A second statistic subtracts the local background on the original intensity scale before taking ratios, when both excesses are positive. The winsorized score caps values at the 99th percentile across clean reference loci. The rank transform uses all autosomal mapped reference centers and preserves ties. The overlap sensitivity uses two disjoint controls for ranking by mean at each site. Within a quantile stratum with late share *p*, a late site gets weight 1 − *p* and an early site gets weight *p*. Normalizing the weights separately in each set matches their strata exactly. Splits preserve the two known batches at P12. We report results with 1, 10, 50 and 100 bins. The 50-bin comparison illustrates a densely stratified alternative. It cannot resolve differences below the precision of the training measurements or prove that the response is unique to developmental history.

## Reproduction

Begin with the [shared preparation](../../code/core/README.md). Source metadata, links and checksums are in [sample records](results/), the [archive log](../../logs/get_geo.log) and [chain log](../../logs/geo_sample_metadata.log). Original public reading copies and large archives remain in work/. The public accession listing includes a 615 GB unrelated brain-wide archive. It was not downloaded. The cell-type study uses only selected public libraries.

```bash
source research/code/activate.sh
d=research/investigations/development/code
mkdir -p work/downloads/geo work/downloads/literature
"$PY" "$d/list_geo.py" GSE60731 GSE212441 GSE166423 GSE236583 GSE211309
"$PY" "$d/get_geo.py" GSE60731 GSE212441 GSE166423
"$PY" "$d/external_metadata.py"
"$MARINER/bin/Rscript" --vanilla "$d/map_anchors.R"
"$PY" "$d/public_peaks.py"
"$PY" "$d/minto_download.py"
"$PY" "$d/parse_minto.py"
"$PY" "$d/zic_anchors.py"
"$PY" "$d/frank_anchors.py" assemble
"$MARINER/bin/Rscript" --vanilla "$d/lift_frank.R"
"$PY" "$d/frank_anchors.py" annotate
for p in zic frank
do
  "$PY" "$d/external_contrasts.py" "$p"
done
"$PY" "$d/preference_controls.py"
"$PY" "$d/plot_external.py"
```

The [Purkinje comparison](code/unpack_pc.py) uses a separate archive. Neither it nor GSE212441 determines membership in the two Frank H3K27ac groups. [Liftover checks](../../logs/mm9_mapping.log) · [Source calls](../../logs/reference_detections.log) · [Frank summits](../../logs/frank_union.log) · [Signal extraction](../../logs/frank_sites.log) · [Zic extraction](../../logs/zic_regions.log) · [Frank summaries](../../logs/frank_exact.log) · [Zic summaries](../../logs/zic_exact.log) · [Sensitivity](../../logs/ac_controls.log) · [Figure](../../logs/time_figure.log). Earlier failures with multi-annotation missing labels, incompatible chromosome ordering and an R function-name conflict are preserved in the logs and [source history](../../code/history/).
