<!-- investigations/nanopore/inputs.md -->
# What the two external assays measured

## Nanopore data, GSE279860

[Halliwell et al., Communications Biology 2025, 8:243](https://pmc.ncbi.nlm.nih.gov/articles/PMC11830040/) ([DOI](https://doi.org/10.1038/s42003-025-07681-0), PMID 39955446) studied whole cerebellar DNA from two eight-week-old female mice. The paper describes C57BL/6NCrl animals. The [GEO study](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE279860) lists C57/Bl6Cr for the samples and C57BL/6J in the extraction protocol. I retain the female, age, tissue and BioSample labels without assuming complete substrain identity with the reference genome. Whole cerebellum contains multiple neuronal and non-neuronal cell types. No member of this study is a laboratory Bap1 sample.

The [sample records](results/samples.tsv), [authors' dataset guide](https://github.com/DominicOH/Analysis-of-nanopore-epigenetic-sequencing/blob/e839c8e9f58eb5de98775be7a8f58937332db0aa/data/README.md) and supplementary Table S1 agree on the nested design. The two WGS preparations from a single mouse are technical replicates. I weight the two mice equally and retain the separate technical readouts.

| Mouse | BioSample | Technical preparation | GEO | Median valid strand depth | Valid calls | 5mCG % | 5hmCG % |
|---|---|---:|---|---:|---:|---:|---:|
| CBM2 | SAMN43041790 | 1 | GSM8582102 | 15 | 389,659,851 | 62.839 | 9.550 |
| CBM2 | SAMN43041790 | 2 | GSM8582103 | 17 | 442,519,412 | 62.618 | 9.546 |
| CBM3 | SAMN43041791 | 1 | GSM8582104 | 16 | 446,149,544 | 60.339 | 9.984 |
| CBM3 | SAMN43041791 | 2 | GSM8582105 | 16 | 436,343,532 | 60.521 | 10.367 |

These are ratios of count totals over all rows in each file. [Direct and published values including depth ≥5](results/public_totals.tsv) · [Supplementary tables S1–S2](https://pmc-oa-opendata.s3.amazonaws.com/PMC11830040.1/42003_2025_7681_MOESM1_ESM.docx). The unthresholded valid totals exactly reproduce the four published totals. Both CBM2 5hmCG values appear as 9.6% in S2. The underlying estimates are 9.54996 and 9.54615, respectively. The discrepancy with single-step rounding is below 0.06 point. The [review response to comment 10](https://pmc-oa-opendata.s3.amazonaws.com/PMC11830040.1/42003_2025_7681_MOESM5_ESM.pdf) explains that the authors used all raw counts for these summaries. Their depth rule for comparisons is separate. I use ≥5 valid calls on each strand of every preparation for the primary cross-site analysis.

### Strand and count audit

Halliwell et al. report PromethION R10 data called with Dorado 0.5.1, sup version 4.3.0 with 5mCG_5hmCG version 1 and mm39. Their methods cite modkit 0.2.8, while the GEO descriptions cite 0.2.4. The exact pipeline version and the confidence cutoffs per library are not recoverable from the bedMethyl summaries. The column definitions are consistent between [the 0.2.4 documentation](https://github.com/nanoporetech/modkit/blob/v0.2.4/README.md#description-of-bedmethyl-output) and the [0.2.8 release candidate documentation](https://github.com/nanoporetech/modkit/blob/v0.2.8-rc1/README.md#description-of-bedmethyl-output). [Source snapshots](results/source_files.tsv).

I parsed each of 206,337,724 bedMethyl rows. Each positive-depth strand-position has a matched h and m row. In a plus row, zero-based start is a C in a reference CG. In a minus row it is the following G. Count columns match on both rows after swapping the modified and other-modified counts. The shared valid depth equals H + M + canonical C. I counted this denominator once. Every displayed percentage agrees with its corresponding count ratio to within 0.0051 percentage point. The 1,714,672,339 valid calls comprise 169,232,787 H, 1,055,240,330 M and 490,199,222 C. There were also 179,041,553 confidence failures, 9.45% of valid plus failed calls. Deletions, different bases and canonical bases without a modification call occupy three additional columns. I retain all seven count types. [Parser](decode.cpp) · [Full-file audit and chromosome timing](logs/bed.log) · [Download sizes and fingerprints](results/downloads.tsv).

The paper also studied joint strand states using duplex reads. **The four processed files here contain only strand marginals.** The two sides need not come from the same molecules. A difference in frequencies can indicate a preferred orientation across calls but cannot determine the proportion of H/M, H/C or other same-duplex states. Reference sequence, local cell mixture, allele, molecule sampling, alignment and modification calling can all matter.

### Mapping and mask

I downloaded the UCSC [mm39 2bit reference](https://hgdownload.soe.ucsc.edu/goldenPath/mm39/bigZips/), [forward](https://hgdownload.soe.ucsc.edu/goldenPath/mm10/liftOver/) and [reverse](https://hgdownload.soe.ucsc.edu/goldenPath/mm39/liftOver/) chain files. The 2bit and reverse chain passed the published MD5 checks. The forward file was listed in the directory and absent from its checksum text at retrieval. I retained its SHA-256 and validated mappings in both directions. [Download inventory](results/downloads.tsv).

* Across the mm39 reference, 13,162,337 of 21,922,699 CpGs have both letters outside the soft mask. No deposited strand row overlapped a CpG with either letter in lowercase. Even CpGs crossing a mask boundary were absent. Thus loss of data is highly structured. The remaining flanking bases may be masked. [Counts per reference sequence](results/mm39.tsv).
* Of 18,698,728 shared laboratory mm10 dyads, 18,698,518 had the full 8-mer on a single chain block to the same chromosome and 18,696,311 also passed the reverse map. Requiring an unambiguous, identical 8-mer accounting for orientation retained 18,695,200. Of those, 12,007,819 were visible at both bases in mm39 and 11,824,851 throughout the 8-mer. I exchanged the two strand assignments at all 77,362 inversions. The reusable counts follow mm10 orientation. [Mapping table](results/mapping.tsv) · [Code](coordinates.py) · [UCSC chain specification](https://genome.ucsc.edu/goldenPath/help/chain.html) · [2bit specification](https://genome.ucsc.edu/FAQ/FAQformat.html).
* [A second implementation](check_map.R) with rtracklayer independently matched the 8-mer, chromosome, interval, strand and reciprocal transfer for 117,869 locations including all retained inversions and additional chain-edge probes. [Probe set](results/mapping_check.tsv.gz) · [Audit log](logs/check_map.log). A [separate raw extraction](check_counts.py) used gzip, grep and pandas at exact mm39 locations ending in 123. All 1,043,896 integer count entries agreed in the four mapped files, including masked zero rows and observed inverted loci. [Log](logs/check_counts.log).

### What could be recovered from raw reads?

The [NCBI SRA locator](https://www.ncbi.nlm.nih.gov/Traces/sdl/2/) lists the deposited BAMs and original machine archives under [PRJNA1144670](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1144670). The four mouse BAMs total 365,755,805,427 bytes. All four required cloud restoration at retrieval. An archive-normalized sequence product does not establish that the original per-read modification and duplex tags are present. I made no restoration request. The four mouse signal archives total 3,594,492,055,147 bytes. I checked only their first 65,536 bytes by anonymous HTTP range. All four contained FAST5 references within the first 8 KiB of the uncompressed tar. A reanalysis from signal might recover masked positions, probabilities and molecule identities. Reproducing the exact filtering and duplex pairing would require additional checks. [Metadata](results/archive.tsv) · [Header verification](logs/archive.log).

The paper states that raw machine data were unavailable for the commercial WGA standards. SRA also lists a 661,622,628,390-byte source under [SRR31880708](https://www.ncbi.nlm.nih.gov/sra/SRX27239290), labeled as methylated standard 1. The header check indicates FAST5 content. This alone cannot establish sample contents or completeness. All four standards' submitted BAMs required restoration. No human read data were retained or analyzed.

### Calibration

I recalculated call frequencies from the authors' published [unmodified WGA control summaries](https://github.com/DominicOH/Analysis-of-nanopore-epigenetic-sequencing/tree/e839c8e9f58eb5de98775be7a8f58937332db0aa/data/gc/controls), using the [original field definitions](https://github.com/DominicOH/Analysis-of-nanopore-epigenetic-sequencing/blob/e839c8e9f58eb5de98775be7a8f58937332db0aa/AnalysisTools/bin_gc.py). [Counts by GC bin](results/wga_controls.tsv) · [Calculation](calibration.py).

| Deposited GC bins | All calls | False H | False M | H among calls | H among calls classified modified |
|---|---:|---:|---:|---:|---:|
| ≤70% | 981,749,198 | 2,257,698 | 3,069,753 | 0.230% | 42.38% |
| >70% | 25,290,093 | 160,295 | 129,008 | 0.634% | 55.41% |
| Combined | 1,007,039,291 | 2,417,993 | 3,198,761 | 0.240% | 43.05% |

The two controls separately have 0.226% and 0.258% false H. Even a small per-base error can produce a large H share where very little DNA is modified. The paper reports about 1.1% false H in the methylated standard. Using both rates as a correction would require unjustified assumptions about assay sensitivity, context dependence and transfer from human WGA material. Neither standard contains known H-positive bases. The paper's Fig. 1 caption inconsistently mentions mm39 for the human standard, while Methods discuss both human and mouse genomes. I treat these as the deposited bins and cannot audit the original per-base human GC assignments. The 70% split summarizes their upper bins. It does not calibrate the 500 bp mouse windows.

## ACE-seq, GSE116016

[Schutsky et al.](https://doi.org/10.1038/nbt.4204) ([PMID 30295673](https://pmc.ncbi.nlm.nih.gov/articles/PMC6453757/)) provide [three aggregate mm9 tables](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE116016) corresponding to six [GEO samples](results/ace_samples.tsv). The neuronal sample is purified cortical excitatory neurons, approximately six weeks, male. The two ESC conditions are wild type and Tet1/2/3 triple knockout. Their Fig. 4 identifies merged inputs of 2 and 20 ng. I use one unsplit measurement per condition. ACE-seq measures cytosine nonconversion. The authors' spike-ins gave about 98.5% retention for 5hmC and 0.1% and 0.5% for C and 5mC. TKO ESCs provide an assay background. None gives a paired T measurement in the same sample.

[The extractor](ace_counts.py) verifies both rows at each of 20,364,700 autosomal reference CpGs and checks that coverage times frequency rounds uniquely to a nonconverted count. The maximum discrepancy from the nearest integer was 0.000064 calls. It reuses the [reciprocal mm9 transfer](../ring_dna/lift.R) and [exact 8-mer filter](../sequence/cross_assembly.py) with input hashes checked. On the original common lab grid, 18,673,462 dyads pass including 41,691 strand inversions. With ≥5 calls on both strands, 15,370,561 neuronal, 14,427,380 WT ESC and 13,612,860 TKO ESC dyads remain before joint restriction. [Files](results/ace_sources.tsv) · [Neurons](results/ace_WT.Neuron.tsv) · [WT ESC](results/ace_WT.ESC.tsv) · [TKO ESC](results/ace_TetTKO.ESC.tsv).

The tissues, ages, strains, sex and preparation differ from the main investigation and from each other. An ACE and nanopore association in the same orientation could arise through a shared sequence preference. Neither measures Bap1 effects. Shared CpGs and prior findings in some of these data limit novelty and independence. ACE assays add a distinct readout, different biological material and a background without authentic TET-generated 5hmC.
