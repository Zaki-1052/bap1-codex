# Study - Cell Identity - Overview

<!-- investigations/cell_identity/README.md -->
# Eomes RNA and promoter acetylation fall together. Unipolar brush cell loss is a poor explanation.

Eomes (Tbr2) is widely used to identify cerebellar unipolar brush cells (UBCs). Those cells do express far more Eomes per unit of nuclear RNA than granule neurons. But in a normal adult atlas, **93% of all Eomes molecules counted were in granule nuclei**. Independent accessibility data show that granule nuclei also supply most of the signal at the Eomes promoter. In the Bap1 mutant cohorts, the decrease in Eomes RNA coincides with unusually strong loss of promoter acetylation and accessibility and increased H3K27me3.

A change in the granule lineage is a plausible major contributor. We cannot tell which mutant cells lose Eomes, whether they contain TBR2 protein or whether UBCs also change. The assays establish a locus response in bulk.

[Measurements and reproduction](methods.md) · [Evidence and references](index_proposal.md) · [Hypothesis history](checkpoint.md)

## Why a marker can give the wrong impression

The [first look at RNA](../rna/COMPOSITION.md) identified Eomes because it fell substantially at both ages. The full public Salmon analysis estimates a mutant-minus-control log₂ effect of **−1.41** at P11–12 (95% interval −1.67 to −1.15) and **−1.45** in adults (−1.76 to −1.15). These are reductions of about 62% and 63%. We considered a preferential UBC loss, an altered UBC subtype balance, spatial sampling and a broader response of the targeted granule lineage.

![Nuclear RNA contributions in the normal atlas and measured Bap1 RNA changes](figures/identity.png)

[Vector figure](figures/identity.pdf) · [Atlas totals](results/cluster_umi.tsv.gz) · [Atlas detection](results/cluster_det.tsv.gz) · [Individual laboratory scores](results/scores.tsv.gz) · [Models](results/effects.tsv)

In the [Kozareva adult mouse atlas](https://doi.org/10.1038/s41586-021-03220-z) 533/1,613 UBC nuclei had at least one Eomes count, compared with 13,224/477,176 granule nuclei. Within-class expression was 95.2 versus 11.0 counts per million UMIs. Across the entire sample, granule nuclei contributed 14,496/15,579 Eomes counts, UBCs 763/15,579 and all remaining cells 320/15,579. Thus the same gene is UBC-enriched per nucleus and granule-dominated in aggregate.

With exactly this starting RNA mixture and unchanged non-UBC RNA, losing all UBC signal would reduce Eomes by at most 4.9%, about −0.07 log₂ units. Losing 63% solely through loss of UBC RNA would require >30 times the reference UBC-to-other Eomes ratio. This arithmetic illustrates the discrepancy under a specific model. We cannot transport UMI fractions quantitatively to lab nuclear RNA. The lab enriches small nuclei, the atlas samples individual lobules, and the protocols capture different subsets of RNA.

The [Sepp mouse atlas](https://doi.org/10.1038/s41586-023-06884-x) independently assigns 128/146 Eomes counts at P14 and 85/114 in adults to granule nuclei, with 4 and 23 counts, respectively, in UBCs. At P0, however, 190/409 counts are in UBCs versus 131/409 in granule nuclei. Cell representation changes sharply across these samples. The later ages have just 17 and 14 labeled UBC nuclei from one donor each. These data support stage-specific interpretation and provide no exact P11 or P12 decomposition. [Stage totals](results/sepp_focus.tsv) · [Reference samples](results/sepp_groups.tsv)

### Could granule counts be technical carryover?

All 47 [region-by-mouse samples](results/by_mouse_region.tsv) from six adult mouse codes have Eomes RNA in the granule group, including anterior lobules I–III. The earlier [Xu sorted-nuclei analysis](../rna/tables/xu_reference_candidate_context.tsv) also found adult Eomes signal in both granule preparations (mean 1.84 and 8.97 whole-gene CPM, three libraries each). Cell labels may be imperfect. Neither sorting nor UMI detection alone guarantees expression in the assigned cell type.

There is a real regional association. Eomes CPM in granule nuclei correlates with local UBC frequency (Spearman ρ = 0.66 across 47 samples). Common anatomy and technical carryover could both contribute. But cells labeled as granule rarely show the full UBC signature. Among Eomes-positive nuclei, all 533 UBCs express at least one of six abundant UBC markers, compared with only 446/13,224 granule nuclei. Requiring Gabra6 and **none** of these six genes still leaves 11,437/15,579 total Eomes UMIs in labeled granule cells. This check used a second, independent extraction of targeted counts. [Co-detection](results/codetection.tsv) · [Per sample](results/codetection_by_sample.tsv) · [Marker definitions and diagnostic log](logs/ambient.log)

If all 15,082 counts of these six markers in granule nuclei were contributed by UBC material with the same Eomes-to-marker ratio as intact UBCs (763/36,041), we would expect about 319 Eomes counts there, only 2.2% of the observed 14,496. This rules against simple proportional contamination as the dominant source under these assumptions. It is not an upper bound on selective release of a single transcript. Markers were chosen on this same atlas for high UBC specificity, favoring this discrepancy.

### Do the other markers follow Eomes?

We took the 20 other genes with the highest UBC share in the normal atlas that met our preselected bulk expression rule. The mean log₂ score changes by +0.02 [−0.19,+0.23] early and +0.16 [+0.05,+0.26] in adults. In those 20, 8 decrease and 12 increase early, and 9 decrease and 11 increase in adults. The **Eomes-minus-panel** effect is −1.41 [−1.77,−1.04] and −1.59 [−2.01,−1.16], respectively. This is a direct within-library contrast. Each interval uses animals as replicates and adjusts for available metadata. [Membership](results/membership.tsv.gz) · [All genes, including excluded markers](results/gene_context.tsv.gz)

These 20 markers have an important weakness. Even the top gene derives only 29.6% of its normal atlas UMIs from UBCs. More selective genes had very few bulk reads and fell below the fixed count rule. The two with the largest UBC shares among eligible markers, Tpbg and Slc17a6, both decrease early. In adults the decrease persists for Tpbg while Slc17a6 is near zero (+0.13). The 10-, 50- and 100-gene versions lack a persistent decline across ages. These tests weigh against a common loss explaining the Eomes result. They do not establish preserved UBC abundance.

A separate test includes the six high-specificity markers Vwc2l, Lmx1a, Hs3st2, Samd3, Fam19a2 and Sln. Pooled normalized counts average just 69 early and 21 in adults. The log₂ effects of the pool are +0.10 [−0.43,+0.63] and +0.31 [−0.28,+0.90]. Summing estimated fragments per million mapped to genes before any count filtering across all nine UBC-majority marker genes gives −0.05 [−0.71,+0.61] and +0.25 [−0.52,+1.02]. TPM-based estimates trend more positive in adults. Despite limited resolution of smaller losses or a subtype-specific phenotype, no version suggests an Eomes-sized general decline. [Pooled markers](results/strong_effects.tsv) · [Before count filtering](results/unfiltered_effects.tsv)

The [Sepp developmental analysis](https://doi.org/10.1038/s41586-023-06884-x) showed an EOMES-low HCRTR2-expressing UBC subset. Here Hcrtr2 rises in adults (+1.59 log₂), but only **25/10,370** adult atlas Hcrtr2 UMIs belong to UBCs. Granule and Purkinje-layer interneuron nuclei account for 7,242 and 2,109. Independent non-Eomes/non-Hcrtr2 developmental subtype scores move in the opposite direction to an Hcrtr2-subset expansion, with Hcrtr2-type minus Trpc3-type effects of −0.18 early and −0.19 in adults. Those markers have poor specificity, with only 1.4–6.7% of the developmental reference signal from the designated Hcrtr2 group. An adult UBC switch cannot be inferred. Similarly, only 163/41,362 adult atlas Dnmt1 and 79/22,992 Bap1 counts are in UBCs. A specific change of these rare cells is unlikely to explain substantial bulk changes in those transcripts if these contributions transfer.

### Could anatomy or the Cre driver matter?

Yes. Markers selected for posterior lobules IX/X relative to other regions show different adult changes by class. The granule contrast is −0.24 [−0.40,−0.07], Purkinje +0.31 [+0.11,+0.51], Bergmann +0.10 [+0.02,+0.18] and molecular-layer interneuron type 1 +0.00 [−0.11,+0.12]. These [class-specific RNA scores](results/effects.tsv) weaken a single uniform posterior dissection explanation. They do not separate altered transcriptional state from differential recovery within classes.

The laboratory methylation outline names [JAX 011104](https://www.jax.org/strain/011104), a Math1-Cre line characterized in the [driver notes](index_proposal.md). In the same line, [Pan et al., Fig. 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC3023111/) showed delayed or incomplete recombination in posterior lobules, especially lobule X, with a different conditional allele. [Englund et al.](https://doi.org/10.1523/JNEUROSCI.1610-06.2006) established rhombic lip derivation and Math1 dependence of Tbr2-positive UBC development. These observations do not establish the exact fraction of Bap1-deleted UBCs.

## Does the signal include spliced coding RNA?

Yes, in bulk. Among the original adult STAR alignments, **392 control and 158 mutant** unique sense fragments span splice junctions. The metadata-adjusted log₂ difference is −1.63 [−2.09,−1.17] with the adult TE size factors. Fragments overlapping the coding sequences of the two complete transcript models also fall (745 and 363 raw fragments, −1.41 [−1.89,−0.93]). These features overlap. Raw totals do not account for differing library depths or sample strata. The earlier [intronic-only result](../rna/tables/adult_targeted_gene_body_effects.tsv) has little precision (−0.71 [−1.56,+0.15]). Sense signal outside the terminal antisense overlap with Gm33460 falls by −1.40 [−1.84,−0.95]. [Feature counts](results/adult_features.tsv) · [Models](results/feature_effects.tsv) · [Junction counts](results/adult_junctions.tsv) · [Local gene annotation](results/annotation.tsv)

Every annotated junction count agrees with the STAR junction output. The two exon 5–6 junctions distinguishing FL and ΔVR have 39 versus 17 combined fragments (−1.41 [−3.08,+0.26]). [Salmon estimates](results/isoform_estimates.tsv) summed over those models also decrease (−1.13 early and −1.20 adult). These are estimates from shared short-read evidence. The alternative ΔCTD transcript shares the first four junctions and has incomplete 5′ annotation. A few additional junctions are present. We cannot identify a full-length isoform change in granule cells from these data. [Talbot et al., Fig. 1](https://doi.org/10.3389/fcell.2022.982477) explain the isoform structures.

A separate published experiment gives useful granule-enriched checks. [Zhao et al.](https://doi.org/10.1038/s41556-026-02043-2) profiled sorted nuclei after postnatal electroporation. All three [first completed FANS RNA libraries](results/zhao_subset.tsv) show Eomes exon counts. One control has support for the four shared annotated junctions. The second control and the Etv1 knockdown have none, and no specimen in this initial subset shows either terminal junction. The [normal granule-enriched H3K27ac track](results/sorted_promoters.tsv) at Eomes ranks at the 77th percentile of 1,076 chromosome 9 promoters on day 8 after electroporation. These are aggregate tracks without library-level uncertainty. Brd4 knockdown also lowers all three reported Eomes transcript estimates in [Zhao's selected ribosome-associated RNA results](../perturbation_rna/results/published_transcript_mapping.tsv.gz), by −1.25 to −1.28 log₂ units. The transcript estimates share reads and the perturbation differs from Bap1 deletion.

TBR2 immunostaining is widely used in adult UBCs. [Krishnamurthy et al.](https://doi.org/10.1242/dev.202502) also detected TBR2 in an embryonic subset of granule precursors. These precedents and the nuclear RNA signals do not establish adult TBR2 protein in granule neurons.

## Eomes chromatin changes are strong at both ages

![Eomes promoter histones and DNA modifications for each laboratory library](figures/locus.png)

[Vector figure](figures/locus.pdf) · [Library signals](results/locus_libraries.tsv.gz) · [EvoC by sample](results/locus_dna.tsv.gz) · [All intervals](results/locus_effects.tsv)

The [normal Sarropoulos accessibility matrix](../lineage/methods.md) contains three peaks centered within 1 kb of the Eomes start. At P14, 2,687 of 2,906 peak-matrix counts are in granule-lineage nuclei and 11 in UBCs. At P63 the corresponding counts are 5,029/5,174 and 56/5,174. These [counts](results/site_normal.tsv.gz) provide evidence of accessible chromatin in granule cells independent of the RNA atlas, with no reliance on RNA assignment. They cannot identify which nuclei respond in a mutant. The two P63 samples include just 17 and 33 UBCs.

The Bap1 effects below use a fixed 2 kb promoter in mm10, chr9 118477211–118479211, zero-based half-open. They compare the mean log₂ signal of mutant libraries with control libraries. RNA uses the [shared Salmon gene analysis](../rna/REPORT.md). Laboratory age, preparation groups and sample number differ by assay.

| Measure | P11–12 RNA or P12 chromatin | Adult | Libraries per group, early / adult |
|---|---:|---:|---:|
| Eomes RNA | −1.41 [−1.67,−1.15] | −1.45 [−1.76,−1.15] | 5 / 7 |
| H3K27ac | −1.13 [−1.33,−0.93] | −1.27 [−1.76,−0.78] | 4 / 5 |
| ATAC | unavailable | −1.13 [−1.61,−0.65] | — / 6 |
| H3K27me3 | +1.54 [+1.06,+2.02] | +2.21 [+1.82,+2.60] | 4 / 4 |
| H2AK119ub | +0.20 [−0.26,+0.65] | +0.11 [−0.22,+0.43] | 4 / 6 |

The [genome-wide rank comparison](results/promoter_context.tsv.gz) uses the same promoter definition and adds 0.1 before taking chromatin logs to include zero measurements. Among 8,206 eligible non-overlapping coding genes, Eomes ranks 6th for adult accessibility loss, 16th and 32nd for early and adult H3K27ac loss, and 21st and 40th for RNA loss. The H3K27me3 gains rank 678th and 178th. H2AK119ub gain is much less exceptional (2,730th and 3,400th). The broader 6,975 bp [DiffBind H2AK119ub peak](results/locus_diffbind.tsv) overlapping the promoter has a significant positive change (+0.34, FDR 0.0027), consistent in sign with the smaller, imprecise fixed-window effect. We cannot infer an especially large focal H2AK119ub increase at the promoter, or that these marks co-occurred in one nucleus.

Eomes is also striking when assessed on raw differences instead of fold changes. The H3K27me3 increases rank 13th early and 6th in adults. A post hoc summary takes the least extreme rank across RNA and H3K27ac losses at both ages and adult ATAC loss. Eomes is second to Bmp5 by that summary. Adding both H3K27me3 gains places it 12th. Requiring the two H2AK119ub gains as well puts it 150th. These [ranks](logs/robustness.log) describe a selected case and depend on the readouts chosen.

The same neighborhood appears in the [RING1B analysis](../polycomb/ring.md). The H2AK119ub summit at 118477065 lies in a new adult H3K27me3 call, with a strong RING1B gain supported by [primary and earlier alignment comparisons](../polycomb/results/ring_events.tsv). The [fixed promoter RING1B measurement](results/ring_libraries.tsv) also increases, +1.67 [+1.20,+2.15] log₂ units in three libraries per group. All mutants exceed every control. With so few samples the most extreme possible two-sided label permutation fraction is 2/20. [Promoter test](logs/flanks.log). This H2AK119ub summit lies 1,146 bp upstream of the TSS, immediately outside our promoter interval. An additional H3K36me3 signal at that summit has a documented [assay specificity concern](../polycomb/specificity.md).

### Rare-cell chromatin is less decisive

At 764 independently defined differentiating UBC sites, H3K27ac relative to all distal sites decreases slightly at P12 (−0.08 [−0.13,−0.03]) with little adult evidence (+0.05 [−0.16,+0.26]). At 250 sites selected for high adult UBC contribution, the adult estimates are −0.08 [−0.75,+0.59] for ATAC and +0.58 [−0.28,+1.44] for H3K27ac. Matching the denominator to five other less abundant cell classes changes the estimates to −0.17 [−0.70,+0.35] and +0.23 [−0.22,+0.69]. Selection on a single normal adult sample leaves only 22–23% of counts in UBCs when measured in the other sample. Limited specificity and wide intervals leave genuine changes in this rare cell population unresolved. [Bulk estimates](results/site_effects.tsv) · [Normal specificity](results/site_normal.tsv.gz) · [Site membership](results/site_membership.tsv.gz)

## Adjacent regions have different CG responses

![Spatial profiles of individual chromatin and DNA libraries near Eomes](figures/tracks.png)

[Vector figure](figures/tracks.pdf) · [Underlying 1 kb estimates](results/locus_effects.tsv) · [Dyads and overlap controls](results/cg_local.tsv.gz)

At 90 common promoter CpGs the classified sum of 5mCG and 5hmCG is below 1% in all four age-by-genotype means. Changes are +0.21 percentage points early and +0.25 in adults. The 186 common gene-body CpGs, which include part of that promoter, change little in aggregate at P12 (−0.19 5mCG and −0.60 5hmCG). In adults 5mCG rises **5.14** points [2.65,7.63] while 5hmCG falls **4.38** [2.32,6.43]. The net change is +0.76 [−0.97,+2.50]. A summed bisulfite-like readout could miss this redistribution. The two forms share the same denominator, and their opposing changes do not identify a molecular conversion process.

Direct [adult-minus-P12 comparisons](results/dna_interactions.tsv) support different age effects in the gene body. The differences are +5.33 [3.01,7.65] percentage points for 5mCG and −3.78 [−5.69,−1.86] for 5hmCG. This comparison is across cohorts and stage-specific processing. It cannot establish the order of events within a cell.

The flanking regions behave differently. The same 1 kb display prompted these exploratory boundaries. All positions are on chr9 in mm10. The reported total is the classified sum. The two arms of the comparison do not share CpGs.

| Region, zero-based | Common CGs | Early Δtotal | Adult control → mutant | Adult Δtotal [95% interval] |
|---|---:|---:|---:|---:|
| Upstream 118468000–118470000 | 47 | −0.67 | 48.21 → 27.87 | −20.34 [−26.43,−14.24] |
| Gene interior 118480000–118486000 | 105 | −1.76 | 85.42 → 86.62 | +1.19 [−1.45,+3.83] |
| Downstream 118486132–118488000 | 70 | −2.46 | 47.94 → 17.45 | −30.49 [−35.15,−25.84] |

[Site-level reconstruction](results/cg_local_effects.tsv) · [Individual samples](results/cg_local_samples.tsv) · [Cross-age tests](results/cg_interactions.tsv). In adults, comparing the effect in the upstream or downstream segment directly to the gene interior yields −21.53 [−25.93,−17.14] and −31.69 [−36.92,−26.45] points. Adult-minus-P12 differences for these two contrasts are −22.62 and −30.99. Within each adult sex-by-preparation stratum the direction is the same, but only four pairs exist and 2/16 is the smallest two-sided permutation fraction. The interior gains 8.34 points of 5mCG while losing 7.15 of 5hmCG. Locally, an early 5hmCG decrease is already visible in the first interior bin. The P12 average masks this. The downstream interval overlaps Gm33460. A causal link to Eomes is unresolved.

The scale of the downstream effect gives a separate constraint on composition. A change in the proportion of UBC DNA alone, with unchanged UBC and non-UBC profiles and equal capture across loci, could change the modified fraction by at most the absolute change in UBC DNA fraction. Even complete loss would require UBCs to supply at least **30.5% of control DNA** to explain the point estimate (25.8% at the nearer interval endpoint). The normal [P63 ATAC reference](../lineage/results/source_libraries.tsv) contains 50 UBCs among 11,598 nuclei (0.43%). That is an illustration of rarity, not a measured fraction in the laboratory material. This argument applies to the CG signal and does not constrain the RNA response to occur in the same cells.

The upstream and downstream RING1B gain summits rank 30th and 108th for loss of adult total modification among 756 evaluable gains genome-wide. Summed modification falls by 26.10 and 13.99 points in 401 bp windows. The [overall average](../spatial/results/first_pass.tsv) is −4.51 points. Each of the other three local gain summits shows a different pattern. Two have almost no starting modification and little change. At 118464507, the RING1B peak overlaps a closing ATAC peak and the 401 bp window gains 13.23 points. [All five and comparison groups](results/ring_neighbors.tsv). RING1B gain alone cannot account for the direction of the local CG response.

[Pilot bisulfite data](results/cg_wgbs.tsv) are consistent with lower downstream total modification in the only informative mutant (3391) against both controls, with −47.6 and −46.7 points across 21 and 15 shared dyads. Mutant 3201 has no common downstream dyads. Upstream comparisons have only 1–10 shared sites. These same animals contribute to adult evoC. This is a limited check using another chemistry.

**What would change the interpretation?** The most informative evidence would separate anatomical and cell identity effects in the Bap1 model. Matched granule and UBC measurements of recombination, coding-region Eomes RNA, TBR2 protein, promoter activity and the flanking CG changes would test whether the RNA and chromatin phenotypes occur in the same cells. The present data support an unusually coherent locus response in mixed tissue. They leave its mechanism and UBC consequences open.
