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
