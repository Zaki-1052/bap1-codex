# Review - Strand Biology - Overview

<!-- reviews/strand_biology/README.md -->
# What a difference between the two strands can tell us

**The strongest finding is a change in the strand distribution of modified CpG in the adult conditional genotype.** Among CpGs with a strong sequence preference in regions of ordinary gain, the side favored by a DNMT3A assay averages 3.57 percentage points less modification in mutants. The other side averages 0.37 points less. The corresponding fitted slope decreases in all four sex-by-batch comparisons, including both female pools from outside the pilot. These experiments establish a pattern of strand frequencies in granule-enriched cerebellar DNA.

The enzyme interpretation is still open. In my [reanalysis of a purified DNMT3A reaction](enzymes.md), the same sequence rule predicts which side of a linked pair carries modification. The model also assigns a positive coefficient to the DNMT1 score in both DNMT3A reactions, despite DNMT1 having no assigned role in that assay. The coefficients measure resemblance to experimental preferences. They cannot count enzyme contributions.

[Closest prior studies](literature.md) · [Independent TET3 data and figure](tet.md) · [Methyltransferase controls](enzymes.md) · [Alternative explanations and tests](tests.md) · [Search and reproduction](methods.md) · [Proposed records](handoff.md)

## What is already established?

* **Asymmetric molecules occur in normal cerebellum.** [Halliwell et al., Fig. 4](https://doi.org/10.1038/s42003-025-07681-0) read both strands of individual DNA molecules. In their data, the largest class with two different bases is 5mC opposite 5hmC. Both contribute to the bisulfite-protected total, so that class alone produces no total strand difference. Their joint measurements are distinct from the [strand averages available here](../../investigations/nanopore/inputs.md).
* **A genomic strand can be favored repeatedly in neurons.** [Patiño-Parrado et al., Fig. 5](https://doi.org/10.1093/nar/gkx518) observed preferential loss of bisulfite protection on the sense strand at a short imprinted region in P15 mouse cortical neurons. Studies of active gene bodies report biases in 5hmCG and 5mCG with conflicting strand labels. [Wen et al., Figs. 5–6](https://doi.org/10.1186/gb-2014-15-3-r49) and the [Xu et al. preprint, Fig. 2](https://doi.org/10.64898/2026.02.18.706675) found reciprocal changes with little corresponding signal in total protection. Their orientation follows transcription.
* **Local sequence can make the two strands behave differently.** [Lin et al., Fig. 6](https://doi.org/10.1128/MCB.22.3.704-723.2002) documented this in vitro for murine Dnmt3a. In mouse ESCs, [Ravichandran et al., Fig. 6B–C](https://doi.org/10.1126/sciadv.abm2427) measured different rates of loss of total protection for a sequence and its reverse complement during TET3 induction. [Mukamel et al., Fig. 5](https://doi.org/10.1038/s41594-022-00885-6) used both strand preferences to predict average methylation in developing epiblast models.

What looks distinctive in the [normal analysis](../../investigations/direction/README.md) is that **the sign of a sequence-oriented difference in total modification depends on the independently classified developmental direction of the region**. This is an average across matched sequences at different positions. It does not establish that the two strands exchange rank over time at each CpG. The effect is largest in younger adult data, recurs under different chemistries, and is detectable within single granule nuclei. Those nuclei can supply reads from different homologs.

The [Bap1 comparison](../../investigations/em_strands/README.md) adds evidence that the difference contracts in a genetic model, including in regions where the mean rises. I found no earlier test of this particular combination in the [search performed](methods.md). I would avoid a priority claim.

## An internal check using the two chromatin groups

The difference in **means** between two disjoint groups increased at the same time as their within-CpG strand differences decreased. A single common linear change of scale with an offset cannot do both. This argument applies even if a different scale is allowed for each sex-by-batch pair.

I used the [reported estimates](../../investigations/em_strands/results/sides.tsv.gz) for the same strong sequence comparison, with at least three observations on both strands in all eight libraries. For any model of the form `mutant = a + b × control` common to sites and strands, each pairwise difference must be multiplied by the same b. These are ratios of average differences in points.

| Difference | Control | Mutant | Required b, chromosome interval |
|---|---:|---:|---:|
| Mean in lower H3K27ac group minus mean in higher H3K4me3 and RING1B group | 10.10 | 27.75 | 2.747 [2.314, 3.180] |
| Favored minus other strand in lower H3K27ac group | 4.52 | 3.28 | 0.726 [0.640, 0.812] |
| Favored minus other strand in higher H3K4me3 and RING1B group | 7.78 | 3.36 | 0.432 [0.363, 0.501] |

The first multiplier exceeds the second by 2.021 [1.548, 2.494] and the third by 2.315 [1.858, 2.771]. All four pairwise comparisons have the same ordering. Thresholds of one or five calls give the same qualitative result. The two groups contain 1,769–1,823 and 941–992 CpGs per primary screen. I used the project's 19 chromosome omissions and kept all donors, site definitions and the analysis choice fixed. This is a post hoc model check on the original measurements. [Ratios, uncertainties and individual pairs](affine.tsv) · [Calculation](affine.py) · [Verification](affine.log) · [Source counts](../../investigations/em_strands/results/figure_strands.tsv)

An assay error that uniformly attenuates all strand differences could still accompany a separate true change of means. Likewise, a biological process could add a site-dependent offset to each strand. Real mixtures have locus-specific cell profiles. The [empirical contraction test](../../investigations/em_strands/models.md) specifically allows the average at each site to change freely. Its success in predicting part of the gap change is consistent with this check.

## What changes when the chemistry is resolved?

[The added evoC comparison](tests.md#the-additional-evoc-measurements) on common, strongly oriented gain sites gives a 3.11-point contraction, with 2.28 points assigned to 5mCG. For the additional contraction at higher H3K4me3 and RING1B relative to lower H3K27ac, 5hmCG contributes the larger point estimate. The direct comparison of the two contributions in this smaller subset is imprecise. The chemistry of a group difference can differ from the chemistry of the average response.

## Limits on the mechanistic claim

The EM panel samples four matched pairs of pooled libraries. The 24 contributors also enter adult evoC and the four male pilot mice recur in EM. The stronger effect in normally gaining regions is clearest in absolute units, with weaker evidence for a larger fractional contraction than at stable sites. The H3K4me3, RING1B and acetylation groups use adult mutant measurements. The data cannot separate cell-state changes, Cre-associated effects, direct action of BAP1, substrate supply, oxidation, repair or copying of one modified strand to the other.

The [age comparison](../../investigations/em_strands/age.md) makes a useful distinction. A strand with the larger age increase tends to be relatively spared in Bap1 mutants. At those positions the two-strand means move in opposite directions. A single general advance through normal aging therefore does not explain the joint pattern. A smaller gap can also occur while the two sides still differ substantially in 5hmCG.

*Review scope.* I inspected the stated analyses, study designs, results tables and literature. The numerical work here reanalyzes public reference experiments and tests a restriction on reported EM summaries. I did not rerun the full laboratory pipeline. Subsequent laboratory tests of these profiles should be evaluated separately.


---

# Review - Strand Biology - Methods

<!-- reviews/strand_biology/methods.md -->
# Sources, execution and verification

Reviewer thread `01a28c53-e9ec-7803-ae4e-e53a2a1d06d3`. Work performed December 19, 2026 starting at 03:24 UTC. The assignment was to assess prior evidence and biological interpretations for the [strand analysis](../../investigations/direction/README.md). I first searched public sources without consulting the lab result files. I then read the existing results and searched more narrowly. The primary investigator authorized retrieval and verification of the small published sequence tables and selected WGBS and ACE endpoint libraries. Only the [scale comparison](affine.py) and [marginal feasibility illustration](feasibility.py) use new calculations from lab summary estimates.

## Search record

* [Web queries](web_queries.tsv) preserve the search strings in order by batch. Batches 1–6 were part of the initial search. I followed article references, author manuscripts, supplements and links to the authors' archived data. Search results depend on indexing and date.
* [PubMed queries](pubmed_queries.tsv) ran through NCBI ESearch and ESummary. The five queries returned 26, 103, 79, 206 and 107 records, with [456 distinct PMIDs](pubmed/citations.tsv). I screened titles and selected primary studies by measurement, cell type and relevance to the competing explanations. [Translations](pubmed/translations.json) · [Execution](pubmed.log). This targeted search does not exhaust work embedded in secondary figures or unindexed preprints. For example, following the references in a paper on neuronal mCA/mCG coupling [in press](https://doi.org/10.1038/s41467-026-79948-x) led directly to Ravichandran Fig. 6. The title/abstract search missed it.
* [Selected papers](references.tsv) include additional studies found by following references or related searches. The last column gives the evidence used, including the one metadata-only entry. [PubMed verification](references_expanded.log). Article access used PDF or journal pages and open reading copies. [BioC requests](read_pmc.log) and [slower retry](read_pmc_retry.log) include transient HTTP 429 responses, missing text and heterogeneous accession fields. The check failed closed when a returned ID was absent. The first Europe PMC full-text probes timed out. [Open XML text](read_xml.log), [further reads](read_xml_extra.log), [related studies](read_xml_related.log) and [GEO-linked articles](read_xml_archive.log) use the public PMC bucket, record successful checksums and retain missing-copy responses. The [Lin article](https://doi.org/10.1128/MCB.22.3.704-723.2002) was also available as a [PDF](https://citeseerx.ist.psu.edu/document?doi=70b0aa40edcf6499ce9cc2a714f486ba541bb2f1&repid=rep1&type=pdf). Reading copies remain disposable scratch. A failed download does not establish that the article is unavailable elsewhere.
* [GEO DataSets and SRA search](archive_scan.py) retained the [GEO calls](archive/gds_search.json), [GEO hits](archive/gds_hits.tsv), [SRA calls](archive/sra_search.json), [SRA hits](archive/sra_hits.tsv) and [warnings about unmatched phrases](archive_scan.log). Searches used broad synonyms for granule cells and cerebellum. Several hits concern the hippocampus or other tissues.

To repeat the bibliography searches, start at the project root. These examples write to fresh work directories. No DOI-based retrieval includes laboratory sample names or results.

~~~bash
source research/code/activate.sh
export TMPDIR="$WORK/scratch/strand_biology"
export XDG_CACHE_HOME="$TMPDIR/cache" PIP_CACHE_DIR="$TMPDIR/cache/pip"
export MPLCONFIGDIR="$TMPDIR/cache/matplotlib" POLARS_MAX_THREADS=1
mkdir -p "$TMPDIR"
review="$RESEARCH/reviews/strand_biology"
out=$(mktemp -d "$TMPDIR/repeat.XXXXXX")
"$PY" "$review/pubmed.py" "$out/pubmed"
"$PY" "$review/references.py" "$out/references.tsv"
"$PY" "$review/archive_scan.py" "$out/archive"
"$PY" "$review/read_xml.py" "$out/reading" PMC4707072 PMC9451156
~~~

To request additional accessible reading copies, substitute the PMC identifiers in [the index](references.tsv) in the last command. [read_pmc.py](read_pmc.py) accepts the same positional arguments for NCBI BioC. The [earlier version](read_pmc_initial.py) checked only one of the two ID fields. Preprint status is as indexed in the retrieved records.

## Additional public data

The following are leads and metadata checks. I did not initiate genome-scale downloads for these cohorts.

| Study | What the archive provides and what I checked |
|---|---|
| [GSE67292](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE67292), Gabel et al. | The 10–11 week control and Nestin-Cre Dnmt3a conditional libraries are GSM1643930/31 and GSM1643932/33. The [file listing](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE67nnn/GSE67292/suppl/filelist.txt) and first 65,536 compressed bytes of [one CG file](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM1643nnn/GSM1643932/suppl/GSM1643932_CB1_CG_cKO_dnmt3a.txt.gz) confirm the eight columns and sparse coverage. The second column encodes C/G on the reference. The last two report protected and total calls. The genome is mm9. The generic GEO pooling statement is difficult to reconcile with label-specific files. The [paper's S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC4480648.1/NIHMS664235-supplement-Supp_Table_S1.xlsx) distinguishes this experiment from the four eight-week wild types. Two libraries per genotype is the defensible unit without further evidence. The primary investigator subsequently [examined the full files](../../investigations/direction/predictions.md). |
| [Fig. 2 supplement 1 of Piccolo et al.](https://elifesciences.org/articles/51449/figures#fig2s1) | Granule-specific Neurod1-Cre Dnmt3a comparison. The article's [data availability statement](https://pmc.ncbi.nlm.nih.gov/articles/PMC6957317/) refers to included data. The [public file list](https://pmc-oa-opendata.s3.amazonaws.com/?list-type=2&prefix=PMC6957317.1/) has figures and a reporting form. I did not locate CG-level calls or a clearly matching sequencing accession in that release or the archive searches. An existing accession known to the lab would be useful. |
| [GSE95599](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE95599), Mellén et al. | Sorted granule-cell MethylC libraries GSM2517044–46 and oxBS libraries GSM2517047–49. GEO has a transcript summary and references [SRP100972](https://www.ncbi.nlm.nih.gov/sra?term=SRP100972). Reprocessing could test normal strand-specific chemistry. Replicate labels alone do not establish identical source animals. [Existing gene-level use](../../investigations/architecture/methods.md). |
| [GSE225372](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE225372), Beard et al. | Eight-week P900L and R878H mutants and corresponding controls, one male and one female per cerebellar group. The [workbook](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE225nnn/GSE225372/suppl/GSE225372_BrainRegion_WGBS.xlsx) has 278 rows and 33 columns of regional sample and motif summaries. NN-C-G-N is not centered on the dyad. The file lacks the genomic counts to test within-site differences. Deep libraries are cortical. WT identifiers 602-2 and 306-1 also occur in [GSE147898](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE147898). Avoid counting them twice without checking provenance. |
| [GSE72700](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE72700) | The Dnmt3a granule samples are from dentate gyrus, confirmed in [GSM1868597](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1868597). They cannot supply a cerebellar granule comparison. |

For sample-level checks I used the public GEO text endpoint, for example [GSM1643932](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1643932&targ=self&form=text&view=full). For GSE95599 I used [all sample records](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE95599&targ=all&form=text&view=full). Supplementary source fingerprints are in [reading_files.tsv](reading_files.tsv).

## Reproduce the numerical checks

The [orchestration script](rerun.sh) runs each stage separately. Source the same activation script and set `review`, `out` and scratch paths as above. Use a fresh output directory. Raw sources already available on the instance allow omission of `fetch`. On a fresh installation, the first assay pass also retrieves the journal S1/S2 zip and DNMT1 workbook.

~~~bash
bash "$review/rerun.sh" fetch "$out"
bash "$review/rerun.sh" assay "$out"
bash "$review/rerun.sh" geometry "$out"
bash "$review/rerun.sh" compare "$out"
~~~

The equivalent single command with a fresh output directory is `bash "$review/rerun.sh" all "$out"`. The download stage verifies sizes, archive MD5 values when available, SHA-256 and the original manifests. It accesses public endpoints even if data are cached. The calculation stages are deterministic. The [full run using cached inputs](recalculation.log) and [supplementary check after adding the evoC illustration](verification.log) matched all 35 [output hashes](results.sha256). The chart was checked as both raster and rendered PDF, with the placement of the negative label corrected before the repeat. Hashes can vary with other rendering libraries.

**Local inputs.** The reference is the 66-contig GRCm38 FASTA at `work/reference_data/mm10_full/mm10.fa` with its existing .fai. It is generated by [the lab-reference export](../../investigations/masking/export.R), SHA-256 `77b2ba3a7d3e35dd1f3d01332c3994f36744ffef8ce285bda0f4a11b5972b70d`. The [biochemical table](../../investigations/nanopore/results/biochemical_scores.tsv.gz) and [source score definitions](../../investigations/sequence/methods.md) supply 4,096 ordered contexts. The geometry stage requires [EM estimates](../../investigations/em_strands/results/sides.tsv.gz), [chromosome omissions](../../investigations/em_strands/results/sides_omissions.npz), [evoC table](../../investigations/evoc_strands/results/rates.tsv.gz) and [individual screens](../../investigations/evoc_strands/results/rates_by_screen.tsv.gz).

**Retained inputs.** All additional raw inputs are under `work/retained/strand_biology/`, about 113 MiB in total. They can be retrieved again. They are useful for rechecking measured substrate orientation, author-code conventions and public processed-call reconstruction. No original study scripts are executed.

| Path relative to that directory | Contents and provenance |
|---|---|
| `tet/` | 3.77 MB. [Dataverse names, URLs and hashes](tet_files.tsv). [Downloader](get_tet.py) uses public curl after [urllib received HTTP 403](get_tet.log). [Final log](get_tet_retry.log). Metadata for the same public release and checksums were available through the Dataverse API. |
| `geo/` | 94.53 MB. [12 endpoint libraries and annotation](endpoints.tsv) plus journal [S1 and S2](https://pmc-oa-opendata.s3.amazonaws.com/PMC9451156.1/sciadv.abm2427_data_files_s1_and_s2.zip), SHA-256 `4dab9fe02209e7d3472baac5aea12cb96915c4a8517474f8942c1cfa6f5b33a4`. [Downloader](get_endpoints.py) · [Metadata and log](get_endpoints.log). |
| `dnmt1.zip` | 1.30 MB. [Adam et al. 2023 supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC10359454.1/gkad465_supplemental_files.zip). [Workbook checker and download](maintenance.py) · [Hashes and comparisons](maintenance.log). |
| `controls/` | 17.98 MB. [Dukatz et al. and Adam et al., CC BY 4.0, file-level links and checksums](hairpin_files.tsv). Computed summaries use reclassified read pairs with the extraction rules [documented here](enzymes.md). [Downloader](get_hairpin.py) · [Log](get_hairpin.log). |

**Environment.** Project environment `work/environments/astra`, Python 3.12.16, NumPy 2.3.5, pandas 2.3.3, SciPy 1.18.1, openpyxl 3.1.5, pysam 0.24.1, Matplotlib 3.11.2, curl 7.58.0. Single process with numerical thread limits as in [the project activation](../../code/activate.sh). The initial count pass in [tet_counts_initial.py](tet_counts_initial.py) stopped on [non-CG positions](tet_counts_initial.log). [Inspection](mismatch.py) distinguished rare mismatches from a global indexing problem. The [working code](tet_counts.py) requires a valid reference CG, accounts for all exclusions and recovers the unrestricted WGBS results. The [first workbook check](tet_source_initial.log) failed on two incomplete non-CG flanks. The [revision](tet_source_check.py) verifies those cells are outside CG before skipping them. The [first feasibility run](feasibility_initial.log) stopped on a missing slice in a hypothetical table. The corrected version tests every margin. No failed pass supplies a reported result.
