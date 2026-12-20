<!-- investigations/cerebellar_dnmt/filter.md -->
# Does the modified-CH read filter account for the CG signal?

[Main estimates](README.md) · [Data and measurement](methods.md) · [Reason for this check](plan.md#checks-after-seeing-the-sparse-library-comparison)

[GSE67292](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE67292) reports exclusion of reads with three consecutive modified CHs, where H means A, C or T in the reference. Dnmt3a deletion can itself affect retention by this rule. [Supplementary Table 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC4480648.1/NIHMS664235-supplement-Supp_Table_S1.xlsx) reports whole-source CH fractions of 0.646% and 0.633% in controls versus 0.195% and 0.206% in deletions. The released CG summaries alone cannot reconstruct the missing reads.

**The three-CH rule made little difference to the measured shifts in this subset.** Adding it changed the total deletion effect at normal gains by −0.07 points [−0.17, 0.04] and the secondary A effect by −0.12 [−0.27, 0.03] points per score SD. A much more severe filter removed a large share of control CG observations and appreciably changed both estimates. This result is specific to the mapped subset and cannot rule out biases on unavailable fragments.

| Rule | Flox 1 T | Flox 2 T | Deletion 1 T | Deletion 2 T | T difference [genomic interval] | A difference [genomic interval] |
|---|---:|---:|---:|---:|---:|---:|
| No additional CH screen | 58.13 | 56.98 | 19.95 | 19.91 | −37.63 [−38.75, −36.50] | −4.77 [−5.89, −3.66] |
| Run of three | 57.87 | 56.86 | 19.76 | 19.59 | −37.69 [−38.88, −36.50] | −4.89 [−5.98, −3.81] |
| Any three or a run | 56.06 | 55.00 | 19.71 | 19.59 | −35.88 [−37.11, −34.65] | −4.82 [−5.93, −3.71] |
| Any protected CH or a run | 50.72 | 49.07 | 19.68 | 19.34 | −30.38 [−31.88, −28.89] | −3.79 [−4.93, −2.65] |

T is percent protected CG, averaged within dyad then over dyads and across four overlapping screens. Differences are deletion minus floxed control. For A, use the [seven-week reference and correction for mean shift and sampled positions](methods.md#quantities-and-comparisons), column `A_net` in mode `He`. The unfiltered estimates use 10,031–13,639 such sites per library and screen. The raw paired subset alone yields only 62–109 dyads per library and screen. This fails the main regression's minimum-support rule. [All counts](results/raw_support.tsv.gz) · [Full estimates and paired changes between filter rules](results/raw_effects.tsv.gz)

Screen 11 gives 159/14,970, 106/13,087, 60/11,625 and 172/15,006 normal-gain dyads touched by removal under the run rule, in the order of the table. Even if every affected dyad changed maximally, this subset allows **at most 1.93 points** of change in the genotype contrast in any of the four screens. Counting any three instead permits up to 9.39 points. Under the any-one rule the fraction of affected dyads averages 41.7% and 40.5% for floxed controls versus 8.7% and 10.1% for deletions. The corresponding reduction of the estimated total deficit is 7.24 [6.31, 8.17] points. This is a warning about sensitivity to extreme selection.

Before imposing a modified-CH rule, the total changes were −31.79 in KR gain, −39.99 in Aclow gain, −7.12 in stable and −5.62 in loss. The run rule changed these by +0.05, −0.45, −0.03 and +0.14 points. Stable and loss deficits are larger than in the released coverage files. The raw calls are highly selected.

| Library | ENA read pairs | Retained fragments | Fragments with run | Eligible unfiltered CG strands recovered in GEO / observed here | Same calls / shared one-call positions |
|---|---:|---:|---:|---:|---:|
| Flox 1 | 1,568,287 | 116,361 | 825 | 154,308 / 211,277 | 150,051 / 150,300 |
| Flox 2 | 1,755,441 | 88,677 | 523 | 129,968 / 175,193 | 126,301 / 126,527 |
| Deletion 1 | 1,363,037 | 65,857 | 368 | 109,585 / 149,305 | 107,090 / 107,228 |
| Deletion 2 | 1,619,868 | 88,025 | 707 | 138,319 / 192,108 | 134,673 / 134,934 |

The stringent mapper retains 4.8% to 7.4% of ENA read pairs across all contigs. On the fixed eligible autosomal grid, 72.0% to 74.2% of the unfiltered recovered CG strands also occur in the GEO summaries. This covers 24.5% to 29.2% of the original eligible GEO strand positions. At positions with one call in each analysis, agreement exceeds 99.8% in all four libraries. These measurements reuse the same sequencing data. [Per-library overlap with and without filtering](results/release_overlap.tsv)

## What the check measures

The [four ENA runs](results/raw_metadata.tsv) correspond by experiment and BioSample to the same four GEO libraries. They have 1,568,287, 1,755,441, 1,363,037 and 1,619,868 paired records, compared with 1,618,223, 1,829,457, 1,471,391 and 1,694,691 raw reads in the supplement. The reason for the discrepancy is unresolved. ENA read pairs, individual mates, aligned fragments, CG calls, unique CpG strands and paired dyads are different denominators. The run files may already reflect selection before deposition. “Unfiltered” below means no *additional* modified-CH screen on the subset we could recover. We cannot bound losses absent from the public archives.

[Alignment subset code](filter_subset.cpp) uses the full mm10 FASTA including alternative and unplaced contigs. It requires the 32 bases at offsets 8 through 39 of each read to place uniquely after C-to-T collapse on either strand of the entire reference, using the reverse complement of mate two. This read-centric implementation avoids a new large genome index. A rolling code with full key comparisons distinguishes unique from repeated hits. Both mates must support the same reference strand, in the proper order, with an inferred fragment length between the longer mate and 1,000 bp. All read positions must lie in unambiguous reference DNA. Keep ungapped alignments with at most four mismatches per mate after allowing converted reference C. Deduplicate by strand and outer endpoints, using the first observation. Resolve overlaps by higher quality, favoring mate one on ties. Require C or T at the target cytosine and quality ≥20 (Phred+33) for a CG call. Every reverse-strand call is assigned to the plus C of the same reference dyad.

This is a stringent deterministic subset chosen to check the effect of adding the filter. A unique seed on each mate and read-through exclusions select different fragments from a complete bisulfite aligner. These choices can disfavor repetitive, short or divergent fragments. The original BS seeker alignment was to mm9. All downstream comparisons use the same exact assembly-matched screen and the same laboratory grid as the released data comparison. The raw grid is **not** selected for observation in the GEO summary. The overlap with GEO is a check after mapping.

[The counts](results/raw_qc.tsv) classify each deduplicated fragment before analysis. Raw counts through `distinct` repeat on the four rows per library. Sum the remaining columns over appropriate mutually exclusive rows. Run detection checks each mate on its own, before resolving overlap and without censoring low-quality CH calls. Each successive reference CH must carry C, regardless of intervening non-CH positions. The additional checks count protected CHs on the union of both mates, using one base per position after resolving overlap.

| Rule in the tables | Fragments retained |
|---|---|
| none | All four flags |
| run3 | Exclude flag 3, any mate with a run of at least three |
| any3 | Also exclude flag 2, at least three protected CHs even if separated |
| any1 | Also exclude flag 1, any protected CH after overlap resolution |

Dropping a whole fragment whenever either mate meets the run rule may remove more CG observations than screening mates individually. The broader rules deliberately stress sensitivity. Discarding fragments containing any protected CH is a biologically selective intervention and could itself bias CG comparisons.

[Summarization](raw_summary.py) repeats genomic contrasts with each exclusion rule. Rows ending in `_minus_none` are direct differences from the unfiltered analysis, with chromosome omissions made together. [Dyads touched](results/filter_impact.tsv) count positions losing at least one observed call. For each library the maximum possible absolute change of the equal-dyad T average under an exclusion is bounded by 100 times the proportion of originally measured dyads touched. Untouched dyads retain their means and can only receive more weight per dyad as other positions disappear, so at least their original fraction of total weight stays fixed. A conservative bound on the shift in the genotype contrast adds the two genotype averages of these bounds. This bound applies to these raw subset totals only. Directional regressions can give some loci greater leverage.

## Reproduction

The [saved metadata](results/raw_metadata.tsv) include public HTTPS-compatible ENA file locations, sizes and MD5s for both mates. The [metadata request](logs/raw_metadata.log) gives the exact query. [Acquisition](raw_sources.py) cross-checks GEO experiments and BioSamples and verifies both mates. Download interruption with curl exit 18 in the [first attempt](logs/raw_sources_initial.log) prompted byte-range resumption. Concurrent [prefetch](prefetch.py) of the final two runs is optional. The ordinary sequential command verifies all eight files. [Prefetch log](logs/prefetch.log) · [Acquisition log](logs/raw_sources.log)

Use the same project root and private environment as in the [main analysis](methods.md#reproduction-and-checks), after `extract`. The raw check additionally requires g++, zlib and the existing full UCSC mm10 FASTA and index in `work/reference_data/mm10_full`. The [mapping stage](raw_map.py) checks autosomal sequence against the lab mm10 reference and records file hashes. It first generates a small test with known orientations, overlapping mates, duplicate endpoints and all four filtering categories. [Synthetic test](logs/fixture.log) gives 121 correct CG calls on eight retained fragments. This validates the specified behavior in the test cases, without proving all real placements correct.

~~~bash
bash research/investigations/cerebellar_dnmt/run.sh raw_sources raw_map raw_summary
~~~


[Verified source mates](results/raw_inputs.tsv) account for 1,197,660,990 bytes. The derived [per-call records](results/raw_outputs.tsv) in the same `work/scratch/cerebellar_dnmt` directory are named `SRR*_cg.tsv.gz`. Each row identifies the autosome or other contig, plus-C coordinate, strand (0 plus or 1 minus), binary protected status, fragment exclusion category and one-based index of the original read pair. [Mapping log](logs/raw_map.log) · [Summary log](logs/raw_summary.log). The [first mapping wrapper](logs/raw_map_interrupted.log) exited unexpectedly with status 143 during reference validation after waiting on the downloads. Restarting the mapping as a separate command completed successfully. Download retries included transfer interruption, timeout, connection refusal and an empty response. Every mate ultimately passed the reported byte size and MD5 checks.
