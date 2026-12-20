
<!-- investigations/evoc_support/README.md -->
# Why Auts2, Rims1 and Nrxn2 lack interpretable evoC gene-body measurements

**Across the whole Auts2 gene body there are just 21 usable adult calls in all eight libraries combined.** This interval contains 11,084 reference CpGs. At neither age does any of the 16 libraries have three calls at a single CpG inside the gene. For Rims1 and Nrxn2 the adult counts are 20 and 10, respectively. No gene-body row for any of these three is present in either of the principal differential tables.

The gap boundaries coincide with alternative copies of the same genomic regions on GRCm38 FIX patch contigs. This strongly implicates reference handling. The four pilot WGBS samples, which come from animals that also contributed to the adult evoC pools, observe 8,700 distinct CpGs in Auts2, 2,623 in Rims1 and 1,492 in Nrxn2 between them. Thus these regions contain recoverable DNA. With their sparse coverage and two animals per genotype, these pilots cannot recover a precise 5mCG versus 5hmCG comparison.

![Coverage across the two gene bodies](figures/patches.png)

[Vector figure](figures/patches.pdf) · [Window and sample measurements](results/locus_plot.tsv.gz) · [Direct Tabix checks in every sample](results/tabix.tsv) · [Coordinates, per-gene counts and 50 kb flanks](results/focus.tsv) · [Pilot measurements](results/pilot.tsv) · [Why I checked](plan.md)

## How widespread is the problem?

The [UCSC mm10 patch alignment table](https://hgdownload.soe.ucsc.edu/goldenPath/mm10/database/fixSeqLiftOverPsl.txt.gz) places 54 distinct FIX sequences on autosomes in 68 alignments. FIX patches supply corrective sequence alongside the original chromosomes. The primary coordinates of GRCm38 remain relevant. This is different from the [additional hard mask in the CUT&RUN Bowtie 2 reference](../masking/README.md).

* In the union of these aligned **spans**, 2,282 of 176,886 CpGs have at least one usable call per pool across all 16 libraries (1.29%). Outside them, 18,696,475 of 20,206,737 do (92.5%). All CpGs count once per group. This direct coverage census does not additionally require older BigWig support. That restriction removes 29 more positions across the genome.
* In uninterrupted aligned **blocks** at least 10 kb long, only 127/169,093 CpGs have observations in every library. Only 184 have as many as three usable calls in even one library. The four shallow WGBS pilots observe 123,691 of those 169,093 positions in at least one animal. Although FIX spans contain less than 1% of the autosomal CpG grid, they contribute about 10% of the positions missing from at least one evoC pool.
* Across the full Rims1 patch span there are 46 adult calls on 4,578 reference CpGs. The two adjoining 50 kb regions have 42,863 calls on 309 CpGs and 41,215 calls on 318 CpGs. In the Auts2 patch span the equivalent numbers are 69 on 12,167, with 74,346 on 613 and 61,740 on 391 immediately outside.

[All denominators](results/overview.tsv) · [By chromosome](results/by_chrom.tsv) · [Per patch](results/patches.tsv.gz) · [Per library](results/per_library.tsv.gz) · [Independently found coverage gaps](results/long_gaps.tsv) · [Coding genes and individual chromatin peaks](results/patch_features.tsv.gz)

## Which claims are affected?

Treat an absent DNA measurement as **missing**. An overlap with a differential mark, an observed low methylation level and a lack of coverage have different meanings. The grant's Fig. 5D observation at Auts2 concerns GST-MeCP2 and two histone marks. The coverage issue does not negate that observation or measurements of non-CG DNA by a separate assay. The supplied evoC data cannot establish that the response there is independent of CG methylation. Five candidate peaks for the Rims1 example [identified in the chromatin study](../polycomb/results/paper_site_candidates.tsv) all lie outside the near-empty patch and have DNA coverage. Do not dismiss the upstream region because the gene body is missing. The exact plotted enhancer is a separate identification question.

The [source records](results/reference_evidence.tsv) identify the P12 and adult exports as GRCm38 primary-assembly Zarr data. The adult 1.5 run records a GRCm38 reference package and a BWA-MEM2 index. The [manufacturer's reference guide](https://software-docs.biomodal.com/projects/biomodal-cli/en/v2.1.0/guide.html) explains that its GRCm38 package includes additional patch contigs and drops alignments outside the primary assembly BED. The competing near-identical alignments offer a direct explanation for read loss. In this workspace there is no matched prefilter genome-wide BAM and index comparison establishing which combination of read assignment, mapping quality or patch removal caused each loss. The documented distinction is between packages with different sequence content. A shared assembly name alone does not guarantee the same genome can be measured.

For any next processing run, compare the current index with a verified primary-assembly-only reference on the same input reads. Record contig lists, checksums and the exact eligible BED. Compare coverage, mapping qualities and duplicate behavior at the affected genes and well-covered controls before interpreting changes. Do not replace existing measurements or infer that one package's output can be merged with the previous Zarr at isolated sites. The reference choice can change read placement elsewhere too. No original lab files have changed.

The [analysis sources](results/source_files.tsv), [downloads](patches.py), [coverage census](support_ledger.py) and [independent checks](focus.py) are complete. [Logs](../../logs/coverage_support_part1.log) · [Tabix and pilot log](../../logs/coverage_direct.log). [Effect on previous comparisons and reproduction](impact.md).
