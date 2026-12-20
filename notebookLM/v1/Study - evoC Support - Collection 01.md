# Study - evoC Support - Overview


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


---

# Study - evoC Support - Impact

<!-- investigations/evoc_support/impact.md -->
# What changes after the coverage audit?

**The missing data matter to specific loci. Very few patch-overlapping intervals were retained in the existing DMR tests.** Of 20,741 autosomal protein-coding GENCODE gene spans, 20,714 contain a reference CpG. Of the 250 spans with a CpG inside an aligned FIX interval, 216 have no CpG observed in all 16 samples, and 214 never reach three usable calls at a site in any single sample. The 20,464 CpG-containing genes outside the FIX group include 199 with no fully observed dyad and 184 that never reach three calls. The 216 missing genes comprise 52.0% of the 415 that lack a fully observed dyad despite containing reference CG. Adjacent or overlapping gene records are not independent.

* [Individual genes](results/incomplete_genes.tsv.gz) include gene records that overlap FIX placements or have less than half of the reference sites available in all libraries. [All region denominators](results/interval_scope.tsv) report native full peaks and raw gene records, with separate masked and unmasked populations. The columns include regions with zero reference CpGs, which cannot be lost to read placement. `no_shared` and `no_depth3` exclude these regions.
* [Dense gaps detected independently](results/long_gaps.tsv) use runs of at least 100 reference dyads covering at least 20 kb, with no dyad reaching three usable calls in even one sample. No patch map entered discovery. Of 127 such stretches outside annotated assembly gaps, 42 touch FIX at a CG. Those 42 stretches cover 74,724 reference CpGs, 74,313 inside FIX. Another 85 outside FIX cover 41,095 reference CpGs, 39,555 in annotated segmental duplications. The WGBS pilot observes 54,894/74,724 vs 2,720/41,095, respectively. [Complete accounting](results/gaps.tsv). Coverage failure has more than one cause. This analysis does not assert that every duplicated sequence is independently resolvable.
* I held the [earlier count models](../counts/README.md) fixed and removed **every tested interval** touching a FIX span in the primary chromosome coordinates. Only 8/40,497 H2AK119ub intervals and 32/20,109 gene records were affected. This is a test of contributions from already included intervals. It does not recover missing measurements, estimate what would have been found there or recompute the original multiple-testing correction.
* At H2AK119ub gains compared to peaks below cutoff, calls for total modified CG increases change from 5,467/16,471 vs 2,219/19,085 to 5,466/16,470 vs 2,219/19,079. The odds ratios are 3.776 [3.378,4.222] and 3.774 [3.375,4.220]. For 5mCG increases the revised counts are 4,967/16,470 vs 2,243/19,079, odds ratio 3.241 [2.971,3.536]. Intervals omit one autosome at a time, with the same calls retained. They differ slightly from the original chromosome bootstrap. [All calls and point estimates](results/peak_consequences.tsv) · [Affected intervals](results/tested_peaks.tsv).
* At the gene level the number of opposing 5mCG gain / 5hmCG loss calls falls from 5,560 to 5,553. The number of those meeting the one-point equivalence criterion remains 179. [Counts](results/gene_consequences.tsv) · [Affected records](results/tested_genes.tsv). The tested gene records include a somewhat different coding population and endpoint convention than the 20,741 full GENCODE spans. The comparison preserves each earlier definition.

## Reproduction

Start with the [shared reference, DNA and WGBS matrices](../../code/core/README.md), [adult count analysis](../counts/methods.md) and [fixed DNA windows](../acquisition/reproduce.md) through the tile build. The [Rims1 peak candidates](../polycomb/results/paper_site_candidates.tsv) are supplied by the [manuscript audit](../polycomb/code/paper_examples.py). They are search candidates. Exact identity with the figure was unnecessary to test the distinction between body and upstream coverage.

~~~bash
source research/code/activate.sh
d="$RESEARCH/investigations/evoc_support"
mkdir -p "$d/figures" "$d/results" "$WORK/retained/evoc_support"
"$PY" -u "$d/patches.py"
"$PY" -u "$d/support_ledger.py"
"$PY" -u "$d/focus.py"
"$PY" -u "$d/impact.py"
"$PY" -u "$d/figure.py"
~~~

The [source manifest](results/source_files.tsv) records exact UCSC tables and checksums. I used plus-strand mm10 C coordinates in half-open BED intervals for all panels. For the PSL data I used primary autosomes as the alignment target and kept patch names as identifiers. Intersections are unions of base positions. Per-patch, alternate, strain, segmental duplication and length categories can overlap one another. One row in the raw evidence table is one alignment, including split placements for some patch sequences. I checked block counts, aligned lengths versus reported matches, mismatches and gaps, and target chromosome lengths. The long-block definition uses individual aligned pieces at least 10 kb, excluding intervening alignment gaps. At each reference dyad I count usable evoC observations as `num_modC + num_C`. Neither the genome consensus nor the coverage ledger fills an unobserved modification fraction with zero. WGBS uses methylated plus unmodified counts.

The [initial check](../../logs/coverage_impact.log) expected identical names for patch and flanking rows and per-sample summaries for every comparison gene. The full ledger stores per-sample rows for the patch genes and targeted flanks, with whole-cohort totals for the other genes and peaks. I [fixed this join](impact.py). The [second check](../../logs/coverage_impact_corrected.log) reproduced all 17 gene and peak totals and verified 384 sample-by-region totals at 21 distinct gene, patch and adjacent intervals in the original Tabix tables. A shared patch can be queried by more than one gene. [Old check](impact_initial.py) is superseded. The first figure stopped on two Rims1 bins with no reference CpGs. The [inspected figure](figures/patches.pdf) leaves them blank. [Plot source](figure.py) · [Final run](../../logs/coverage_figure_final.log).
