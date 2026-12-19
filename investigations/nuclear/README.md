<!-- investigations/nuclear/README.md -->
# Are the affected long genes in the same parts of the nucleus?

**Start with [the two DNA trajectories](timing.md) and [altered contact preferences](trans.md).** The first 100 kb trans results and the comparison against public Etv1 maps are ready. The [25 kb comparison](trans.md#the-comparison-at-25-kb) and [same-gene follow-up](../long_genes/README.md) test that interpretation. [Reproduction steps](reproduction.md). [Predictions before examining overlap](../../memory/hypotheses.md). The central scientific opportunity here is to place methylation, chromatin and transcription at loci defined in separate measurements of normal cerebellar development and perturbations of Etv1 and Brd4. The laboratory already knows that many of the longest genes and strongest enhancers are affected.

## Prior work in the lab

The earlier EC2 study, now at `/data2/rs_256/hic/cool/exploratory/megaenhancer_report/`, tested trans contact changes among large enhancer domains, links with RNA and peak changes, and gene length. I checked the README, the interpretation in scripts/08_make_report.py, the motif analysis and its output, the current Figure 5 README and normalization note in `/data2/rs_256/hic/cool/paper/`. The report used control peaks from this lab and a 25 kb stitch distance to define 171 domains spanning at least 100 kb. The current methods distinguish broad changes in regional contacts from discrete pairwise enrichments. These are related but distinct endpoints.

The README and `scripts/14_testJ_etv1.py` record that the exact enhancer-dense coordinates and Etv1-dependent lists were unavailable to that analysis. The motif test instead compared summits showing lower H3K27ac with nonsignificant summits, using a subsample of the latter and the presence of high-scoring sequence matches. The ETV1 result in `results/testJ_etv1_enrichment.csv` was weak (odds ratio 1.076, nominal P = 0.102). I have not independently replicated that motif test. A weak sequence-motif enrichment need not predict the answer to a direct comparison of two loss-of-function datasets. The earlier report is the laboratory's result, and the current [Hi-C analysis](../contacts/README.md) also supplies methods and competing explanations for interpretation.

## Material now available

[Zhao et al., 2026](https://doi.org/10.1038/s41556-026-02043-2) reported enhancer-dense nuclear neighborhoods in mouse cerebellar granule cells supported by Hi-C, SPRITE and imaging. In their system, both Brd4 and Etv1 affected transcription. Only a subset of perturbations altered long-range contact patterns. The [public article workbooks](results/nature_files.tsv) and [GEO series](results/series_sources.tsv) now provide data for a more direct test. Distinguish normal development between P6 and P22 from the series of days 2–28 after granule cell labeling at P6. Day 8 in this series corresponds to P14.

- [Supplement inventory](results/mega_sheets.tsv). In source workbook 4, Fig. 4e gives 195 enhancer-dense windows on the left and the same coordinates next to the post-labeling data on the right. Every interval is 105 kb and endpoints are multiples of 5 kb. Figure 4f is a different, variable-width enhancer list with H3K27ac measurements. In workbook 5, Extended Data Fig. 7e gives 261 gene-dense windows of length 100 kb. These are the paper's plotted regions. Do not identify them uncritically with the 500 kb bins used for subcompartment learning or every mega-enhancer. Some figure sample sizes differ from the number of spreadsheet rows. Check the numeric cells per time point before comparing means.
- Workbook 3, Supplementary Table 3 has three tables of **selected transcripts**. Their zero-based starting columns are 0 (Top1/2b), 20 (Etv1), and 40 (Brd4). The Brd4 title appears over column 42 but the IDs start at 40. I found 244, 1,662 and 656 transcript rows, reducing to 145, 779 and 344 unique nonmissing gene symbols. All reported logFC signs matched the difference of mean log₂ CPM between perturbed and control libraries in these rows. Match by gene, preserve repeated transcript results, inspect conflicting directions and avoid treating the absent rows as stable. The present arrays do not establish a full tested transcript universe. The RNA assay and its selection rules require attention, particularly nuclear versus ribosome-associated RNA.
- Extended Data Fig. 9c includes time-matched H3K27ac differences in the Etv1 perturbation. I retrieved the [six relevant H3K27ac or Brd4 signal tracks](results/external_marks.tsv), with genotype-level rather than per-replicate coverage. These can test effect distributions outside the selected regions. Mixed chromosome coverage, matched preparations and missing bases still need checks.
- [GEO sample inventory](results/public_samples.tsv.gz) and [available files](results/series_sources.tsv). Several processed files are at the **series** level even when a sample-level supplementary field says NONE. The first metadata pass missed numbered supplementary fields. The corrected version explicitly handles them. The files include d8 and d14 perturbation Hi-C maps and normal P6 and P22 maps. These can support contact-based tests if matched controls and depth are suitable. They are not all present on EC2 yet.
- Separate [reference workbooks](results/other_sheets.tsv) contain the gene-dense coordinates and developmental lists from [Scrutton Alvarado et al.](https://doi.org/10.1242/bio.062005) and additional supplementary tables from [Tan et al.](https://doi.org/10.1126/science.adh3253). The [mouse 1 Mb color files](results/external_dip.tsv) are being analyzed in the [architecture investigation](../architecture/).

## Retrieval

From the workspace, run

```bash
source research/code/activate.sh
n="$RESEARCH/investigations/nuclear"
"$PY" "$n/sources.py" nature
"$PY" "$n/sources.py" geo
"$PY" "$n/sources.py" supplements
"$PY" "$n/download.py" --task dip
"$PY" "$n/download.py" --task marks
```

[Retrieval](sources.py) · [Large files](download.py) · [Publisher log](../../logs/nuclear_nature.log) · [Corrections to source inventory](../../logs/nuclear_geo_urls.log) · [Additional tables](../../logs/nuclear_supplements.log) · [Dip-C](../../logs/nuclear_dip.log) · [ChIP tracks](../../logs/nuclear_marks.log). Reading copies and public coverage tracks remain in work/downloads/nuclear.
