# Study - Cerebellar DNMT - Overview

<!-- investigations/cerebellar_dnmt/README.md -->
# Cerebellar Dnmt3a deletion affects both classes of normally gaining DNA

**Total modified CG was 34.60 percentage points lower in the deletion libraries at regions that normally gain modification, compared with 3.72 points lower in stable regions.** The large deficit occurs in both sets of chromatin locations where Bap1 mutants respond in opposite directions. A simple reduction of DNMT3A activity across both classes would miss the extra acquisition seen in the [Bap1 acetylation-loss group](../acquisition/activation.md).

The strand carrying a higher biochemical DNMT3A score also loses more of its advantage at normal gains than at stable regions. This second comparison has much less precision. A large fall in the total amount of modification can itself narrow the difference between strands. These are observations in whole cerebellum from **two floxed control and two Nestin-Cre deletion libraries**, all at 10–11 weeks. All intervals here measure genomic uncertainty with these libraries held fixed.

[Original predictions](../direction/predictions.md#another-writer-perturbation-in-cerebellum) · [Analysis choices](plan.md) · [Ledger summary](record.md) · [Methods, input and rerun guide](methods.md) · [Coverage](results/support.tsv.gz) · [All estimates](results/effects.tsv.gz) · [Matched comparisons](results/balanced_effects.tsv.gz) · [Independent checks](results/replication.tsv)

![Four individual cerebellar libraries and estimated changes in the strand slope](figures/gabel.png)

[Vector figure](figures/gabel.pdf) · [Plotted estimates](results/figure.tsv) · [Figure script](figure.py). In B, the normal T and mean shift check uses the external reference and centers each library on its own average departure. The +21 bp score uses the same correction.

## How large is the deficit?

Each cell in the four library columns gives percent protected C by bisulfite sequencing, which combines 5mCG and 5hmCG. The last column gives the deletion minus control difference in percentage points and a 95% chromosome jackknife interval. Each measured CpG gets equal weight after averaging the available strands. Results average four overlapping screens using separate choices of laboratory control groups.

| Normal laboratory trajectory | Flox 1 | Flox 2 | Deletion 1 | Deletion 2 | Difference [genomic interval] |
|---|---:|---:|---:|---:|---:|
| All eligible windows | 68.21 | 67.18 | 59.52 | 60.17 | −7.85 [−8.35, −7.35] |
| Stable | 69.23 | 68.28 | 64.63 | 65.44 | −3.72 [−4.10, −3.34] |
| Loss | 36.70 | 36.14 | 33.50 | 33.05 | −3.14 [−4.45, −1.83] |
| Gain | 58.83 | 56.94 | 23.03 | 23.53 | −34.60 [−35.33, −33.87] |
| Gain, KR | 47.87 | 42.47 | 10.76 | 14.26 | −32.66 [−36.72, −28.60] |
| Gain, Aclow | 58.33 | 58.85 | 20.51 | 22.20 | −37.23 [−39.62, −34.85] |
| Gain, none of the three criteria | 60.96 | 58.98 | 25.47 | 25.64 | −34.42 [−35.22, −33.62] |
| Loss, Aclow | 36.85 | 32.82 | 27.77 | 29.31 | −6.30 [−10.54, −2.06] |

Gain and loss mean ≥20 points in the indicated direction from P12 to adult in **other animals**. Stable means an absolute change ≤5. KR requires higher H3K4me3 and higher RING1B in the adult Bap1 comparisons. Aclow requires lower H3K27ac. The two labels exclude their intersection. The “none” row excludes even an isolated K or R increase. Weak and missing chromatin signals can fall outside all criteria. These groups do not partition the genome. No Dnmt3a chromatin measurements enter these labels.

The first screen illustrates the coverage problem. Counts refer to different units in the two tables. The four rightmost counts below are measured CpGs per library, before requiring both strands. The first two counts come from the fixed DNA grid, with the wider artifact exclusion in each age group.

| Screen 11 | Eligible 500 bp windows | CpGs with identical reciprocal 8-mer | Flox 1 | Flox 2 | Deletion 1 | Deletion 2 |
|---|---:|---:|---:|---:|---:|---:|
| All | 1,486,012 | 11,827,266 | 521,775 | 523,568 | 428,469 | 504,334 |
| Stable | 877,403 | 7,315,208 | 316,830 | 319,313 | 260,710 | 306,895 |
| Loss | 16,318 | 127,772 | 6,531 | 6,355 | 5,376 | 6,205 |
| Gain | 83,834 | 657,921 | 31,490 | 32,399 | 26,528 | 32,063 |
| Gain, KR | 3,138 | 31,318 | 1,434 | 1,555 | 1,357 | 1,543 |
| Gain, Aclow | 7,037 | 53,873 | 2,464 | 2,690 | 2,065 | 2,636 |
| Gain, none | 55,818 | 423,763 | 20,155 | 20,812 | 16,954 | 20,533 |
| Loss, Aclow | 3,017 | 23,333 | 1,119 | 1,106 | 1,120 | 1,196 |

[Eligible positions](results/eligible.tsv) · [Counts including calls, strands and windows](results/support.tsv.gz) · [Screen-specific results](results/splits.tsv.gz). Only 10,369–12,759 of 83,834 gain windows are touched per library. The estimates cannot establish how many individual windows respond.

**Regional specificity.** The gain deficit exceeds that at stable windows by 30.88 points [30.01, 31.76], and that at loss windows by 31.46 [29.82, 33.10]. Balancing the four libraries and both groups on local flank GC count and ten-point bins of independent seven-week normal CpG modification gives a gain versus stable difference of −29.28 [−30.13, −28.43]. KR and Aclow versus stable give −27.53 and −31.18 after the same procedure. The direct KR minus Aclow difference is +4.57 [−0.87, 10.02] before balancing, −1.09 [−5.14, 2.97] after. Their ranking is uncertain. [Matching counts and effective sizes](results/balanced_support.tsv)

**Unequal recovery.** Giving each measured gain window equal weight gives −33.99. Restricting each control–deletion comparison to the same windows gives −34.41 [−36.31, −32.51], with 1,595–2,060 shared windows per comparison and screen. Requiring the same physical CpG strand gives −36.06 [−38.57, −33.56], with 626–968 dyads. These four comparisons reuse libraries. For KR and Aclow the common-window estimates are −33.54 [−40.48, −26.60] and −35.51 [−39.28, −31.73]. In independent seven-week normal WGBS sampled at the precise strands recovered in each library, the apparent gain contrast is −0.10 [−0.66, 0.47]. In stable windows that diagnostic is −0.78 [−1.17, −0.40]. Recovery contributes to some estimates.

## Does the higher-scoring strand lose more?

The [frozen scores](results/scores.tsv.gz) describe in vitro enzymatic preferences. A is the forward minus reverse-complement DNMT3A score, in units of one single-strand reference SD. The main estimate fits forward minus reverse protected C at the **same CpG** against A with DNMT3B, TET, DNMT1 and two displaced sequence predictors. A positive coefficient means extra modification on the higher-scoring strand.

| Gain windows | Paired CpGs across screens | Paired A [genomic interval] | More widely sampled A, centered on the independent normal reference and library shift |
|---|---:|---:|---:|
| Flox 1 | 317–357 | +3.47 [−2.59, 9.52] | +4.53 |
| Flox 2 | 397–439 | +7.02 [1.96, 12.08] | +5.22 |
| Deletion 1 | 247–277 | +0.68 [−2.12, 3.47] | +0.84 |
| Deletion 2 | 371–390 | −1.20 [−3.69, 1.29] | +0.00 |
| Deletion minus control | | −5.51 [−9.61, −1.40] | −4.45 [−5.07, −3.83] |
| Separate eight-week normal cerebella, combined | 162,985–170,900 | +5.12 [4.89, 5.35] | |

In stable windows the direct paired shift is +0.47 [−0.56, 1.51]. The direct gain minus stable interaction is −5.98 [−9.99, −1.96]. Restricting gain to exactly one call per strand gives −5.04 [−9.55, −0.54]. The paired interval is wide enough that a change the size of the [Bap1 pilot estimate](../direction/README.md#the-bap1-pilot) would be hard to resolve. Neither two strands within a library nor two strands observed in the same cell would establish the state of an individual DNA duplex.

**Strand placement matters under a large overall deficit.** The more widely sampled column uses 22,759–28,864 dyads per library and screen with independent seven-week WGBS coverage on both strands in both mice. Signing a singleton relative to the normal dyad average alone gives a shift of −3.55. A control score 21 bp away gives +0.87 [0.37, 1.36]. Unequal strand recovery can turn a library-wide deficit into an apparent strand effect. Removing the contribution from a constant group-wide shift before signing yields −4.45 for A and +0.06 [−0.40, 0.52] for the displaced score. Repeating on the identical strands measured in one control and one deletion library gives −2.29 [−6.04, 1.45] before centering and −5.15 [−7.64, −2.66] after. In that comparison both libraries measure the same strand, but which strand they share is still sequence-dependent.

Replacing the sparse signal with the exact normal strand placements gives +0.008 [−0.26, 0.28] for A. Using the other normal cerebellar series at eight weeks as the reference instead of the seven-week data gives −3.82 [−5.15, −2.49] after centering. Exact 8-mer matching across both orientations and all four libraries gives −4.45 [−5.40, −3.51], with −0.02 for the same measured sides in the independent reference. Matched mass is 13,250–14,166 strand observations per library and screen from 1,495–1,523 reverse-complement pairs. These secondary comparisons can still conflate site differences with strand differences.

**Aligned and opposed preferences.** When both biochemical scores favor the same side, the paired gain gap is +10.08 in controls and −2.54 in deletions. The change is −12.62 [−25.35, 0.12] points from just 47–99 dyads per library and screen. At opposing scores only 22–37 such dyads remain. The matched, independently centered strand observations give changes of −7.32 [−10.71, −3.93] at aligned and −10.86 [−15.00, −6.71] at opposed preferences. In the independent eight-week tissue the directly paired aligned gap is +7.17 in gain and −1.82 in loss, compared with +11.23 and +4.86 at opposed scores.

**Chromatin subgroups.** There are only 14–21 KR and 16–34 Aclow paired gain dyads per library in screen 11. The secondary A estimates after correcting both the average shift and the reference placement are −2.02 [−5.45, 1.42] at KR and −1.97 [−3.96, 0.02] at Aclow. Their difference is −0.05 [−4.09, 3.99]. The total deficits are clear. How much strand separation each subgroup loses remains uncertain.

## Could the published read filter explain the shift?

The deletion study excluded reads with three consecutive modified CH sites. This matters because the perturbation affects CH modification itself. In a [new alignment of the same four public paired-read runs](filter.md), adding this screen changed the estimated gain deficit by −0.07 points [−0.17, 0.04] and the secondary A contrast by −0.12 [−0.27, 0.03]. Both shifts were already present without that screen. A deliberately extreme exclusion of any modified CH reduced the total deficit by 7.24 points. The stringent placement criteria recovered 24.5–29.2% of eligible GEO strand positions. The result constrains this source of bias in a subset. It does not recover any material lost before public deposition.

## A limit on the strand interpretation

When each side supplies one call, fewer discordant observations leave fewer opportunities for a gap. The frequency of discordance in gain falls from 35.39% to 21.37% [difference −14.02 points, −20.44 to −7.60]. Screen 11 supplies 112/345 and 158/428 discordant pairs in controls, 51/254 and 93/384 in deletions. Among these, the increase per A SD in log₂ odds that the **plus** side alone is protected goes from +0.389 to +0.011. The contrast is −0.378 [−0.875, 0.120]. This [additional diagnostic](results/allocation.tsv) is compatible with a change in allocation and also with no change. The sparse data cannot distinguish a change in relative strand odds from narrowing through a change in the total alone. [Counts by screen](results/allocation_counts.tsv)

The deletion affects neural lineages broadly. Whole-cerebellum composition, strain and technical selection can all contribute. These results show where the response to Dnmt3a deletion is large and how strongly it projects on a measured in vitro preference. They do not identify the mechanism of Bap1 antagonism, prove altered enzyme activity in Bap1 mutants, isolate 5mCG from 5hmCG, or provide a developmental time course of deletion effects.


---

# Study - Cerebellar DNMT - Filter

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
