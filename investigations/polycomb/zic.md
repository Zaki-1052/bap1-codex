<!-- investigations/polycomb/zic.md -->
# Different responses within one Zic1–Zic4 regulatory region

**Two comparably strong H2AK119ub gains near the same promoter pair have very different H3K27me3, RING1B and Hi-C responses.** The gain near 90.69 Mb lies in a previously studied cerebellar regulatory region. Its H3K27me3 increase is large enough to reach the lower tail of a late reference peak distribution, but a mutant consensus peak still misses the summit. A different pair of summits at 91.41 Mb gains clear peaks. Both fall inside a long noncoding gene.

[View the map (PDF)](figures/zic_map.pdf) · [PNG](figures/zic_map.png) · [Editable SVG](figures/zic_map.svg) · [Underlying chromatin](results/zic_tracks.tsv.gz) · [Displayed profiles](results/zic_signal_display.tsv.gz) · [Hi-C tracks](results/zic_profile_display.tsv) · [Contact ratios](results/zic_contact_choices.tsv)

I chose the locus after seeing large RING1B and H3K27me3 changes in the 91.41 Mb region. The comparison with the two more distant sites followed inspection of all 16 qualifying summits in this interval. The examples illustrate how responses can differ. The intervals quantify variability across libraries conditional on this selection. The [broader comparison](pif.md) tests how far the observation extends to other chromosomes.

## Two similarly affected H2AK119ub sites

All coordinates below are mm10 on chromosome 9. The exact summit positions are zero-based. Window effects are mutant minus control, measured as differences of mean log₂(1 + signal) in a 4,001 bp window. The final column tests that difference directly between sites, using a contrast inside each library first. Each assay contributes its own biological replicates. The two sites share their promoter-capture partners in a separate study of normal granule progenitors.

| Measurement | 90,692,826, ub_295 | 91,964,260, ub_223 | First minus second [95% interval] |
|---|---:|---:|---:|
| Adult H2AK119ub DiffBind peak, log₂ fold | +1.560 | +1.623 | Separate peak tests |
| Adult H2AK119ub window, 6 per genotype | +0.994 | +0.960 | +0.033 [−0.114, +0.181] |
| P12 H3K27me3, 4 per genotype | +0.136 | +0.330 | −0.193 [−0.491, +0.105] |
| Adult H3K27me3, 4 per genotype | +2.414 | +0.182 | +2.233 [+1.543, +2.922] |
| Adult RING1B, 3 per genotype | +2.832 | +0.661 | +2.170 [+1.603, +2.737] |
| Adult H3K27ac, 5 per genotype | −1.034 | −0.512 | −0.522 [−0.789, −0.256] |
| Adult H3K36me2, 5 per genotype | +0.057 | +0.424 | −0.367 [−0.691, −0.042] |
| Adult GST–MeCP2 probe, 7 per genotype | +2.452 | +0.765 | +1.687 [+1.306, +2.068] |

The adult H3K27me3 levels at the first site, as percentages of the separate late peak reference, change from 4.0% to 64.8%. At the second site they change from 2.3% to 4.6%. Neither site has a consensus peak covering the exact summit. The stronger late responder belongs to the *lowest* P12 response third and the middle adult H3K36me2 response third. The two-feature rule in the [main analysis](README.md) misses this site. The 90.69 Mb peak has strong genotype-associated signal in RING1B and in H3K27me3 measured across the old acetylated region, with a weak H3K27me3 starting level.

Both sites also gain modified CG. In the 43 shared CGs at the first site, the sum of 5mCG and 5hmCG goes from 7.3% to 38.5%, a change of +31.2 percentage points. In the 13 at the second site it goes from 46.6% to 69.7%, a change of +23.1 points. The difference in change is +8.1 points [0.1, 16.2]. The final **5mCG alone** is similar, 31.2% and 31.4%, while the final **5hmCG** fractions are 7.3% and 38.3%. The first site has a larger 5mCG gain and more measured CpGs. These differences make a simple comparison of modified-CG percentages insufficient to explain the GST–MeCP2 signal. The assay measures the binding of a recombinant probe.

[All 16 H2AK119ub sites and public contact intersections](results/zic_summits.tsv) · [Source measurements](results/zic_summit_libraries.tsv.gz) · [Effects and coverage](results/zic_summit_effects.tsv) · [Paired locations in each library](results/zic_summit_comparison.tsv) · [Adult H2AK119ub peaks](results/zic_peaks_ub.tsv) · [Adult RING1B peaks](results/zic_peaks_ring.tsv)

## Which of these sites can be linked to the Zic promoters?

[Riegman et al., reviewed preprint, Figure 1 and supplement](https://doi.org/10.7554/eLife.111003.1) combined two P7 granule precursor promoter-capture Hi-C libraries. At a broad scale the paper depicts three regions contacting Zic1 and Zic4. The [supplementary data](results/zic_riegman.tsv) reveal clusters of neighboring restriction fragments and **two** neighboring promoter baits with Zic transcripts. One bait spans the vM25 gene start for Zic4 at 91,362,412 and the other spans that of Zic1 at 91,365,809. Both published bait annotations list transcripts of both genes. Contact data at these resolutions cannot reliably separate their targets.

The 90.69 Mb region has additional evidence of regulatory potential.

* In the reviewed preprint, fragments 1.1 and 1.2 increased reporter expression in a granule progenitor-derived line. Both overlap the lab ABC interval 90,693,060–90,693,560. The VISTA element hs654 partially overlaps the reporter fragments. [Chen et al., Nature Genetics 2024, Figure 3](https://doi.org/10.1038/s41588-024-01681-2) found that deleting hs654 reduced Zic4 expression in embryonic midbrain by about 34%, with a smaller and statistically uncertain reduction in Zic1. This establishes regulatory function in another tissue and developmental window. Neither experiment tests the consequence of Bap1 loss in adult cerebellum.
* [Ramirez et al., BMC Genomics 2023, Figure 5](https://doi.org/10.1186/s12864-023-09368-4) reported developmental eRNA correlations. An interval mapped by reciprocal liftover to 90,693,084–90,693,374 falls inside the ABC interval. Its correlations with Zic1 and Zic4 are 0.825 and 0.768. [The supplementary table](results/ramirez_zic.tsv) has nine rows per gene, six with raw P < 0.05 each. Those P values match two-sided tests of correlation over 12 ages within 9 × 10⁻¹⁰. The text refers to eight correlations and to adjustment. These exploratory correlations do not establish the targets.
* [Minto et al., Figure 3 and Additional file 4](https://doi.org/10.1186/s12915-024-01989-9) annotate P56 H3K4me3 PLAC-seq and juvenile P22 Hi-C loops. Using anchor coordinates directly, adult loop 11721 links 90,690,000–90,700,000 with the Zic transcription starts in 91,360,000–91,370,000. Some reported gene labels also accompany loops with neither end covering those starts. I used the coordinates for this check. See [adult and young loop annotations](results/zic_minto_loops.tsv) and [independent accessibility and Zic calls](results/zic_external_nearest.tsv).

The exact ub_295 summit is 484 bp away from the ABC center. It lies in a different HindIII fragment from the ABC center, and both have significant promoter contacts. Neither of those individual fragments has the full three-mark annotation in Riegman et al. Other fragments in the cluster do. The 91.964 Mb site falls in a marked fragment. Assigning all properties of a 25 kb contact cluster to one underlying 500 bp element would be misleading.

## Adult Hi-C shows a change in the balance of contacts

Starting at the 5 kb bins containing the two gene starts, I measured contacts with each published P7 cluster in the lab's six P13 and six adult maps. I kept 5 kb bins that overlap a reported fragment and expanded each side of the comparison by one bin. Each contact pixel is normalized by cis ICE and divided by its chromosome-specific expected value at the same distance. I calculated the log₂ of the average observed/expected within each library. The [primary comparison](results/zic_contact_effects.tsv) has these mutant-minus-control effects.

| Independent P7 cluster | Adult change in log₂ observed/expected [95% interval] |
|---|---:|
| 90.684–90.713 Mb, includes the reporter region | −0.488 [−0.667, −0.309] |
| 90.823–90.832 Mb, overlaps the Gm28703 start | −1.763 [−3.157, −0.369] |
| 91.116–91.145 Mb | −0.496 [−0.918, −0.074] |
| 91.547–91.551 Mb, in Gm29478 | −0.373 [−0.583, −0.162] |
| 91.939–91.976 Mb, near Gm31409 | +0.046 [−0.072, +0.164] |

The contact with the 90.69 Mb cluster declined by **0.535 log₂ units relative to the 91.96 Mb cluster** [0.339, 0.731]. The relative change is −0.620 after distance normalization of raw counts and −0.491 using coverage normalization. Separate promoter bins give −0.599 and −0.458. The difference weakens after subtracting changes in neighboring pixels. Shifting both ends together at the same distance gives −0.359 [−0.766, +0.047]. Moving only the partner gives −0.218 [−0.973, +0.538]. Broader contact organization can contribute. The large 90.83 Mb effect is especially uncertain because only 12/20 candidate pixels passed the common filters and the smallest raw total among the six adult maps was 7 pairs.

At 90.69 Mb the P13 estimate is −0.010 [−0.390, +0.370]. The direct adult–P13 change in genotype effect there is −0.478 [−0.825, −0.131]. The corresponding change in the **contrast between the two outer clusters** is −0.363 [−0.746, +0.019]. One can make a stronger case for age dependence of the first contact alone. A shift in relative choice with age remains unresolved.

The original 25 kb loop from 90,675,000 to 91,350,000, using the starts of the bins, shows the same direction under the laboratory’s own count analysis. Its adult log₂ fold is −0.416 (FDR 1.8 × 10⁻⁵) and its P13 log₂ fold is +0.018 (FDR 0.94). In the historical ABC table, the two passing predictions in the 90.69 Mb cluster to Zic1 drop in summed score from 0.049 to 0.017. The three to Zic4 fall from 0.081 to 0.033. Both activity and the adjusted contact term contribute to smaller numerators. Scores for some promoter-proximal regions rise. There are no missing-side restorations in the selected two-gene comparison. ABC reuses chromatin and Hi-C data. It is a model of possible regulation.

[All eight regions including the near-overlapping pair around 92.04 Mb](results/zic_regions_p7.tsv) · [Library measurements](results/zic_contact_libraries.tsv.gz) · [Promoter and neighborhood sensitivities](results/zic_contact_sides.tsv) · [Direct age comparisons](results/zic_contact_interactions.tsv) · [Lab loop calls](results/zic_lab_loops.tsv) · [ABC decomposition](results/zic_abc_by_region.tsv) · [ABC audit](../contacts/abc.md)

## The new peaks at 91.41 Mb are a separate event

An initial coding-only annotation made these two sites appear intergenic. Both are in the first intron of Gm29478, at +1,285 and +5,470 bp from its annotated start. GENCODE vM10 and vM25 agree on the transcript span. The 91,405,758 and 91,409,943 summits map to distinct new H3K27me3 intervals, but **one** 5 kb contact bin. Their P12 H3K27me3 changes are +2.17 and +2.06, their adult changes are +2.92 and +3.03, and RING1B changes are +3.40 and +2.93 on the window scale. Both have negative H3K36me2 changes. The modified-CG changes differ in sign (−4.4 and +8.0 points). There is little basis to describe this as methylation-dependent local trimethylation.

Neither summit falls in a reported P7 Zic promoter contact. Both are close to accessible features. The nearest 501 bp [Sarropoulos et al. atlas](../lineage/methods.md) peaks are 252 and 380 bp away by center. The atlas links them to Zic1 and Zic4 respectively by correlation. The nearest [Minto Zic binding feature](results/zic_external_nearest.tsv) is more than 24 kb away. The shared 5 kb bin has a contact with the Zic promoter region that is weaker in P13 mutants (−0.420 [−0.798, −0.042]) and estimated to be weaker in adults (−0.370 [−0.752, +0.012]). The adult loop that the lab detected at this bin points to a different location, around 91.548 Mb (log₂ fold −0.672, FDR 0.0022). This latter fragment does contact the Zic promoters in the progenitor capture experiment. It is still inside the same long intron of Gm29478. A change in a gene-body contact is a plausible explanation for that loop. The data cannot establish the two summits as enhancers of either Zic gene.

[Gene annotations](results/zic_region_genes.tsv) · [Transcript exons](results/zic_rna_exons.tsv) · [Mutant H3K27me3 intervals](results/zic_epi_me3_mut.tsv) · [Cell-specific accessibility](results/zic_gc_atlas.tsv.gz) · [Frank sites](results/zic_frank.tsv.gz) · [Published Zic peaks](results/zic_minto.tsv.gz)

## Nuclear RNA supports several changes with different timing

I read the strand of the adult libraries using the ISR convention and grouped primary unique alignments by fragment. The Zic1 and Zic4 genes overlap on opposite strands. Keeping only fragments aligned to exons and avoiding the span of every opposite-strand gene, I estimate adult mutant decreases of −0.42 [−0.63, −0.22] and −0.61 [−0.73, −0.49] in log₂ normalized counts. These contrasts use seven controls and seven mutants with fixed effects for recorded age, birth and collection date and sex. The concordant reduction in Zic1 also appears at annotated splice junctions. The smaller number of Zic4 junction reads leaves that comparison unresolved.

| Gene | Early workbook log₂ fold | Adult workbook log₂ fold | Direct adult same-strand body change [95% interval] |
|---|---:|---:|---:|
| Zic1 | −0.05 | −0.43 | −0.42 [−0.55, −0.30] |
| Zic4 | −0.10 | −0.66 | −0.59 [−0.75, −0.43] |
| Gm28703 | −1.14 | −4.18 | −4.14 [−5.10, −3.18] |
| Gm29478 | −0.61 | −0.53 | −0.57 [−1.00, −0.14] |
| Gm31409 | −0.49 | −1.08 | −1.09 [−1.51, −0.68] |

The early estimates are from the methylation analysis's P12 workbook (five libraries per genotype, P11–P12). A direct age-by-genotype test using the recovered joint model gives −0.383 [−0.686, −0.079] for Zic1 and −0.561 [−0.916, −0.206] for Zic4, with BH-adjusted P of 0.164 and 0.045 respectively. That model uses inferred integer counts. The [RNA study](../rna/REPORT.md) describes workbook alternatives, re-quantification and limitations of the age comparison.

The supporting observations have different meanings. At Gm28703 the loss extends to exonic RNA. At Gm29478, on average 180.1 fragments per adult library overlap the gene body but only 2.2 overlap an annotated exon. Much of the signal is intronic. At Gm31409 the gene is called RP24-90N20.1 in vM10. The stable identifier and genomic interval agree with vM25. Gm28652 is a counterexample to an uncritical use of gene labels. The adult workbook has 23.4 inferred fragments on average, while direct counting gives only two sense fragments across all 14 animals and none overlapping an annotated exon. Opposite-strand coverage averages 25.4 fragments and correlates at 0.990 with the workbook across animals. I would avoid attributing those workbook counts to the annotated transcript.

[FANTOM5 CAGE tags](https://epd.expasy.org/mga/mm10/fantom5/fantom5.html) independently support initiation near the annotated starts of Gm29478 and Gm28703. All six P6 and P9 whole-cerebellum samples have positive sense tags within 100 bp of each start. Across 91.362–91.390 Mb, the strongest plus-strand 100 bp bin is 91,368,300–91,368,400 in all six samples, overlapping an alternative start of Zic4. That start and the vM25 Zic1 start share a Hi-C bin. The single P30 CAGE sample has its strongest plus-strand bin elsewhere. CAGE can localize a transcription start. It cannot establish the abundance of full-length mature RNA, a regulatory function or direction of causation.

[RNA assays and intervals](results/zic_rna_other.tsv) · [Fragment class estimates](results/zic_rna_effects.tsv) · [Every library](results/zic_rna_counts.tsv) · [Junctions](results/zic_rna_splice.tsv) · [Strand checks](results/zic_strand_check.tsv) · [CAGE source files](results/cage_sources.tsv) · [CAGE counts](results/zic_cage.tsv) · [Highest signal bins](results/zic_cage_top.tsv)

This case illustrates how regulatory contacts, chromatin shifts and transcript changes can occur together at one locus. The work does not resolve which of the two promoters a given element controls, whether the noncoding transcripts themselves matter, or whether changes in acetylation, trimethylation or spatial contacts are necessary for the RNA response. [Blank et al.](https://pubmed.ncbi.nlm.nih.gov/21307096/) studied perturbation of the Zic genes themselves during development. Their results provide a reason to follow up the locus. The observed changes here are smaller, temporally distinct and occur under a different genetic perturbation.

[Sources for the Riegman calls](results/riegman_sources.tsv) · [Boundary validation](results/riegman_boundaries.tsv) · [Contact calculation](code/zic_contacts.py) · [Multi-assay profiles](code/zic_locus.py) · [Site comparison](code/zic_sites.py) · [Direct transcriptional evidence](code/zic_rna.py) · [Side and annotation sensitivity](code/zic_sides.py)

## Location of the original 3 × 3 loop files

The current laboratory results directory has an additional diffhic component. The original and updated names and identical SHA-256 digests for the unannotated P13 and adult tables are in [the input crosswalk](results/zic_loop_inputs.tsv). The [current program](code/zic_locus.py) verifies the expected size, digest and anchor order at each resolution. Repeating the loop extraction with the new default and a separate directory supplied as DIFFHIC_RESULTS gave exactly the same 87 laboratory and 43 Minto output rows, including all genomic features. This was a change to source location only. [Original code and outputs](earlier/zic_paths/) · [New default run](logs/zic_loop_current.log) · [Override run](logs/zic_loop_override.log) · [Comparison](logs/zic_loop_current_check.txt)

