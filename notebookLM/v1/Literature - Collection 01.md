# Literature - Acquisition

<!-- literature/acquisition.md -->
# What might connect loss of modified CG, H3K4me3 and Polycomb?

The [biochemical and cellular literature](acquisition.tsv) and [reciprocal direction studies](reciprocal.tsv) give reasons to test more than one order of events. I searched for CpG recognition and Polycomb recruitment, methylation at regulatory elements in neurons, enhancer silencing, cryptic initiation, BAP1-dependent enhancer activity, and how histone marks affect DNMT3A. This is a targeted search. It cannot support a claim that the new [cerebellar observations](../investigations/acquisition/activation.md) are unprecedented.

## Two routes from CG state to chromatin

[Thomson et al., Nature 2010](https://doi.org/10.1038/nature08924) compared methylated and unmethylated copies of Xist in brain, depleted Cfp1 in cultured cells and examined artificial promoterless sequences in embryonic stem cells. Their Figures 1–4 support preferential Cfp1 binding to unmodified CpGs and H3K4me3 enrichment even without a detectable RNA polymerase II peak at some inserts. They also describe unmethylated CpG islands in brain that lack both Cfp1 and H3K4me3, often with H3K27me3. The developmental context and density of CpGs matter.

[Farcas et al., eLife 2012](https://doi.org/10.7554/eLife.00205) identified KDM2B in a PCGF1-containing variant PRC1 complex, measured unmethylated CG binding, and tested the requirement for the KDM2B DNA-binding domain and the effect of depleting the protein. Their experiments (Figs. 1, 3, 4 and 6) support a route to RING1B occupancy at CGIs in mouse embryonic stem cells. A change in H2AK119ub or RING1B signal alone cannot establish that it operated in our samples. Different PRC1 complexes contain RING1B.

[Wachter et al., eLife 2014](https://doi.org/10.7554/eLife.03397) provide a useful objection. A synthetic sequence can acquire both H3K4me3 and H3K27me3 in mouse ESCs. H3K4me3 could still appear without Cfp1, and high GC composition alone did not suffice. Figs. 1–4 separate CpG frequency, base composition and chromatin. [Van de Lagemaat et al., Epigenetics & Chromatin 2018](https://doi.org/10.1186/s13072-018-0230-0) found CFP1 at some accessible enhancer candidates in erythroid and lymphoid cells. They selected these regions by accessibility and Pol II. An H3K4me3 peak is a poor substitute for a measured transcription start.

This matters because most of [the distant RING1B sites](../investigations/acquisition/results/summit_distance.tsv) are outside both canonical islands and promoter maps. Their average density is about 18 CpGs/kb, comparable with the RING1B peaks below threshold that also leave a young low-modification region. Assigning a mechanism on the basis of CGI literature would overstate this evidence.

## A route from chromatin to methylation

[McDonald et al., Nucleic Acids Research 2026](https://doi.org/10.1093/nar/gkag1354) compared full-length DNMT3A1 and mutant and truncated constructs with modified nucleosomes. Figs. 1–4 and 6 distinguish apparent binding, bulk velocities and the distribution of DNA methylation along a linker. H3K4me3 affected methylation close to the nucleosome core. In direct competition with an unmodified substrate, H3K36me2 favored methylation, whereas H3K4me3 disfavored it. The linker-swapped experiments were consistent. H2AK119ub gave relatively little difference in the competition assay despite binding preference of the isolated recognition domain. The authors observed little discrimination in several single-substrate measurements and discuss effects of assay conditions. These were simplified systems with small numbers of repeats. One kilobase of CUT&RUN cannot resolve the linker distribution. This is a reason to test H3K4me3 at a given H2AK119ub increase, without inferring occupancy, inhibition or exclusion in a neuron.

[Stroud et al., Neuron 2020](https://doi.org/10.1016/j.neuron.2020.06.008), Fig. 4, measured normal maturation and Dnmt3a deletion at previously active regulatory elements in cortical Sst and Vip neurons. Loss of the methylation increase accompanied modest increases in H3K27ac and H3K4me1 at the selected class. Their Mecp2 and whole-cortex experiments suggest a contribution of methylation readers. The mark was H3K4me1, and the lineage and perturbation differ from Bap1 loss. [Mahajan et al., Nature Communications 2021](https://doi.org/10.1038/s41467-021-22458-9), Fig. 6, illustrate why the reverse arrow cannot be assumed either. Developmental hypomethylation and H3K4me3 can coexist at B1a enhancer regions, yet deletion of Dnmt3a in B2 cells did not generally create the H3K4me3 pattern. The findings do not imply a universal switch.

[Richard Albert et al., Nature Structural & Molecular Biology](https://doi.org/10.1038/s41594-024-01405-4) studied redistribution of Polycomb and methylation during exit from naïve pluripotency. Their extended data, accessible [full text](https://pure.mpg.de/rest/items/item_3634085_1/component/file_3634086/content) and discussion consider replacement of H3K27me3 by 5mC at some regions and a possible role for variant PRC1. In [Gong et al., Journal of Biological Chemistry 2026](https://doi.org/10.1016/j.jbc.2026.113415), acute depletion of BAP1 did not prevent the loss of promoter H2AK119ub in a retinoic acid induction assay (Fig. 3), yet it affected enhancer establishment during ESC differentiation (Fig. 4). The authors explicitly describe a scaffolding interpretation as lacking direct recruitment evidence. Neither study tests the cerebellar chronology.

## Detectable RNA and control ages

[Dahlet et al., Nature Communications 2020](https://doi.org/10.1038/s41467-020-16919-w) saw examples of internal transcript starts in methylation-deficient embryos and tested one NRF1-sensitive case in stem cells. Their global ratio of downstream to initial exons did not support a universal shift (Fig. 6). The [FANTOM5 consortium](https://doi.org/10.1038/nature13182) and [Abugessaisa et al.](https://doi.org/10.1038/sdata.2017.107) describe the CAGE resource and its remapping to mm10. [Andersson et al.](https://doi.org/10.1038/nature12787) give an example of why divergent transcription at regulatory elements can be informative. The capped 5′ assay differs from our [nuclear RNA](../investigations/local_rna/README.md). Failure to detect a steady transcript need not exclude transient initiation.

[He et al., Science Advances 2020](https://doi.org/10.1126/sciadv.aba0521) used 7-week cerebellum to train a computational prediction model and tested it in other settings. The two age groups and [actual GEO coverage files](../investigations/acquisition/results/TAB_files.tsv) enable a distinct [comparison of endpoints](../investigations/acquisition/outside.md). I restricted our analysis to WGBS and TAB counts, combining technical replicates at the count level.

[Reference and assay identifiers](promoters.tsv) · [Reprocessed CAGE](tss_mapping.tsv) · [Stability](stability.tsv) · [Dynamics and sequence](kinetics.tsv) · [DNMT3A and B substrate profiles](dnmt_sequence.tsv). One initially queried DOI, 10.1038/nature13199, resolved to an unrelated article. I excluded it. The original target CAGE paper is 10.1038/nature13182. Retrieval records are in [acquisition](../logs/acq_mechanism_papers.log), [development](../logs/acq_reciprocal_papers.log), [additional references](../logs/acq_reference_papers.log) and [mapping](../logs/acq_reference_mapping_paper.log).


---

# Literature - Opus Novelty

# Prior-art check for three Opus findings (F1–F3)

Written 2026-12-19 by an Opus 5.5 literature subagent for the primary Opus investigator. The searches used public sources only. I consulted 42 sources. Forty were opened and two were seen only as search snippets.

Each citation carries an access tag:
- [F] means I grepped the full-text XML. The copies are in `work/scratch/.../lit/`.
- [A] means I read only the Europe PMC abstract.
- [S] means I saw only a search snippet.

Quotations come from grepped full text, except those tagged [A], which are verbatim from the abstract.

## Search log

**Web searches, verbatim:**
1. "Campagne 2019 Nature Communications BAP1 complex promotes transcription by opposing PRC1-mediated H2A ubiquitylation"
2. "BAP1 loss H2AK119ub enhancers KMT2C KMT2D H3K4me1 Polycomb COMPASS balance Wang 2018 Nature Medicine"
3. "Szczepanski 2020 ASXL3 bridges BRD4 to BAP1 complex enhancer activity small cell lung cancer H2AK119ub"
4. "Bap1 cerebellar granule neurons H2AK119ub euchromatin heterochromatin bioRxiv Ferguson"
5. "escholarship Bap1 cerebellum H2Aub H3K27ac active enhancers H3K27me3 heterochromatin dissertation UC San Diego"
6. "BAP1 oocyte H2AK119ub1 deletion maternal Polycomb H3K27me3 redistribution oocyte growth"
7. "BAP1 neurons brain H2AK119ub neurodevelopmental Küry 2022 BAP1 variants H2AK119Ub accumulation"
8. "BAP1 2019 Nature Cell Biology H2AK119ub enhancers He"
9. Lookups for Orlando 2014, Egan 2016, Lovén 2012, csaw, Reske 2020, Kumar & Elsässer 2019, MAnorm, Bonhoure 2014, ChIPseqSpikeInFree and Meers 2019.
10. "CUT&RUN CUT&Tag normalization comparison spike-in E. coli versus read depth global histone changes artifact 2023 2024"
11. "pitfalls of spike-in normalization ChIP-seq CUT&Tag histone modifications analysis 2022 2023 2024 paper"
12. "\"percentile\" normalization CUT&RUN bigwig scaled to highest peaks 99th percentile normalization histone genotype comparison artifact"

Queries 4 and 5 sent the PI surname, "UC San Diego" and generic topic words to the search engine. No unpublished text or data was sent.

**Europe PMC queries.** I screened the titles of the top 40–80 hits for each.
- `(BAP1 OR ASXL1 OR ASXL3 OR "PR-DUB") AND (neuron* OR neuronal OR brain OR cerebell* OR cortex OR cortical) AND (H2AK119ub* OR "H2A ubiquitin*" OR H2Aub)`, 2016–2026. 246 hits.
- `(BAP1 OR "PR-DUB" OR ASXL1) AND (H2AK119ub1 OR H2AK119ub OR H2Aub) AND (enhancer* OR H3K27ac) AND (knockout OR loss OR deletion OR depletion OR mutant)`, 2017–2026. 266 hits.
- `(BAP1 OR "PR-DUB" OR ASXL1 OR ASXL2) AND (H2AK119ub1 OR H2AK119ub) AND (Hox OR HOXA OR HOXD OR "Polycomb domain*") AND H3K27me3 AND (loss OR knockout OR deletion)`, 2015–2026. 125 hits.
- `(H2AK119ub1 OR H2AK119ub) AND ("H3K27ac" OR "transcriptional activity" OR "enhancer activity") AND (proportional OR correlat* OR scale*) AND (BAP1 OR deubiquitinase)`, 2018–2026. 183 hits.

## F1. Top-percentile peak scaling and apparent reciprocal changes

**Closest prior work.**
- **Lovén et al. 2012, Cell, PMID 23101621 [F].** When total output rises, normalization ends up "equalizing values that are actually different and producing the erroneous perception that some genes have elevated expression while a similar number of genes have reduced expression". The system was RNA in c-Myc-amplified cells.
- **Egan et al. 2016, PLoS One, PMID 27875550 [F].** Bioinformatic methods "assume invariance in the signal to noise ratio, the background signal level, or the height of shared peaks". These methods missed a global loss of H3K27me3 after EZH2 inhibition, and a fly spike-in recovered it.
- **Reske et al. 2020, Epigenetics Chromatin, PMID 32321567 [F].** In the same ATAC data, TMM showed "the majority… increasing", whereas loess "yielded more significant DA regions that were decreasing".
- **Calibration methods for histones.**
  - Orlando 2014 (ChIP-Rx), PMID 25437568 [A].
  - Bonhoure 2014, PMID 24709819 [A]: quantile-type methods "may miss uniform genome-wide increases or decreases".
  - Kumar & Elsässer 2019, PMID 31533047 [A]: a broad H3K27me3 gain in 2i while bivalent promoters "stably retain" their levels. Relative scaling would show those promoters as losing signal. That conclusion is my inference.
- **Frameworks for normalization assumptions.**
  - MAnorm, PMID 22424423 [A]
  - csaw, PMID 26578583 [full text read as a WebFetch summary, not grepped]: use background-bin TMM when global changes are expected.
  - quantro, PMID 26040460 [A]
  - Colando et al. 2025, PMID 40838784 [A]: three technical conditions, namely balanced differential occupancy, equal total occupancy and equal background.
- **CUT&RUN and spike-in limits.**
  - Meers 2019, PMID 31232687 [A]: E. coli carry-over as a calibrator.
  - Dickson 2020, siQ-ChIP, PMID 32994221 [A]: spike-in sensitivity problems.
  - de Mello 2024, Greenlist, PMID 38279652 [A]
  - Jin 2020, ChIPseqSpikeInFree, PMID 31566663 [A]
- **The lab's method (Parmar et al. 2025, PLOS Genet, PMID 41021627 [F]).**
  - Each sample is scaled by the ratio of the 99th-percentile local-maximum heights, after a 272-region blacklist.
  - The paper calls the method "conceptually similar" to conditional quantile normalization and to Bonhoure 2014. Bonhoure is one of the papers warning that such methods miss uniform changes.
  - In normal development, scaling was usually under 10%. The paper does not evaluate the method for genotype contrasts.

Context from the ESC literature:
- Spike-in studies report global increases after BAP1 loss. Fursova estimates H2AK119ub1 "increases ∼1.5-fold to twofold" [F]. Kolovos reports "approximately threefold" by mass spectrometry [F].
- The cerebellar manuscript reports little change in total H2AK119ub in nuclear lysates.

Whether a global shift exists in these neurons therefore decides how much relative scaling matters.

**Novelty statement (F1).** The principle is established. Relative normalization treats its reference set as invariant, so any change in that set appears as compensating gains and losses (Lovén 2012; Egan 2016; Reske 2020). Best practice is spike-in or background-based calibration, results reported under more than one normalization, and an orthogonal measurement of total level. No source I opened evaluates 99th-percentile peak-height scaling specifically or applies the argument to BAP1 data. The contribution is a demonstration specific to this data set, not a new method.

## F2. H2AK119ub accumulation in proportion to activity

**Closest prior work.**
- **Fursova et al. 2021, Genes Dev, mESC, spike-in, PMID 33888563 [F].**
  - Accumulation "appeared to be largely uniform throughout the genome… showing no preference for gene regulatory elements, including promoters and enhancers".
  - "States encompassing actively transcribed genes also showed a less pronounced increase".
  - This is the one calibrated result that conflicts with activity-proportional gain.
- **Conway et al. 2021, Mol Cell, spike-in, PMID 34186021 [F].** The gain is diffuse and intergenic.
- **Gains at active elements, mostly without calibration.**
  - Campagne et al. 2019, Nat Commun, HAP1 cells, RPKM, PMID 30664650 [F]: an "approximate twofold enrichment at putative promoter and enhancer regions over random peaks".
  - Wang et al. 2018, Nat Med, CAL51 cells, PMID 29785026 [F]: increased H2AK119ub "specifically at" enhancer-like clusters bound by MLL3.
  - Kolovos et al. 2020, Genome Res, mESC, spike-in, PMID 32747411 [F]: a "local increase" at BAP1/FOXK-bound regions that were mostly active.
  - Gong et al. 2026, JBC, PMID 42567521 [A]: BAP1 catalysis restricts H2AK119ub1 at nascent enhancers.
  - Zhang et al. 2024, Nat Commun, PMID 38849395 [A]: ASXL–MLL4 binding recruits BAP1 to active enhancers.
- **Oocytes (Kang et al. 2026, Nat Commun, spike-in CUT&RUN, PMID 41851118 [F]).**
  - The accumulation was pervasive.
  - The paper sorts regions by whether they later lost H3K27ac, not by their starting H3K27ac level. I found no analysis of gain against H3K27ac level.
- **Nervous system.**
  - Duong et al. 2023, Glia, Schwann-cell Bap1 knockout, PMID 36790040 [A]: extragenic redistribution of H2AK119ub1.
  - Ding et al. 2026, Sci Adv, PMID 42777023 [A]: Asxl3 acts through altered H2Aub at Dio3.
  - Samal et al. 2026, hPSC neural progenitors, PMID 41864018 [A]: no mapping.
  - Küry 2022, PMID 35051358 [S]: patient T cells.
  - Parmar 2025 [F] covers normal development only. Late H2AK119ub is associated with strong active enhancers.
  - A UCSD dissertation abstract [S] (eScholarship 1fs7m0hn; embargoed to 2028; author and lab not confirmed) states that Bap1 loss in cerebellum increased H2Aub within H3K27ac regions and decreased it within H3K27me3 regions.
- **Citation corrections.**
  - He et al. 2019 is in *Science* (PMID 31000662 [A], apoptosis and RNF2), not Nat Cell Biol, and it does not map enhancers.
  - The KMT2C enhancer paper is Wang 2018, Nat Med.
  - Szczepanski 2020 (PMID 32669118 [A]) concerns ASXL3–BRD4 and H3K27ac.

**Novelty statement (F2).** The categorical pattern is published in cell lines and ESCs (Wang 2018; Campagne 2019; Kolovos 2020; Gong 2026). It is also stated publicly for cerebellum in a UCSD dissertation abstract. I found no source among the 16 F2 sources that reports a graded dose-response to H3K27ac with kilobase spread. The only calibrated test, in Fursova 2021, found less gain at active states. Because a broadly distributed increase under relative scaling produces "loss" in inactive chromatin (see F1), the finding should be stated as a relative-share result specific to neurons until it is calibrated.

## F3. H3K27me3 moves toward sites gaining H2AK119ub; Hox uncoupling

**Closest prior work.**
- **Conway 2021 [F].**
  - H3K27me3 "accumulated exclusively at genomic regions with low levels for this PTM". In contrast, "the few regions that have high levels of H3K27me3 (likely Polycomb target loci) reduced this modification".
  - Intergenic H2AK119ub1 "titrates PRC2 away from its normal target promoters".
  - BAP1 loss "did not lead to any additive accumulation in H3K27me3 when AEBP2 and JARID2 were not expressed".
  - **Fig. 4F is a HOXA browser view in Bap1-KO ESCs illustrating reduced promoter H3K27me3.** This runs opposite to Hox retaining H3K27me3. The text does not describe what H2AK119ub1 does at HOXA or at Polycomb target promoters after BAP1 loss.
- **Campagne 2019 [F].** Shows only the gain half: "gains of H2AK119ub1 were accompanied by an increase of H3K27me3".
- **Kang 2026 [F].**
  - Ectopic H3K27me3 forms at broad H3K27ac domains.
  - At PcG promoters, "a marked increase in H2AK119ub1" came with "a relatively modest decrease in H3K27me3".
  - The paper calls this reduction "insufficient to trigger derepression".
- **Other systems.**
  - Fursova 2021 [F]: H3K27me3 "modestly elevated" at PcG promoters.
  - Li et al. 2023, Asxl2-null ESCs, PMID 36959757 [A]: PRC1 is lost from highly occupied promoters.
  - Duong 2023 [A]: H3K27me3 also moves extragenic.
  - LaFave 2015, PMID 26437366 [A]: haematopoietic Bap1 loss raises H3K27me3 by upregulating Ezh2, an alternative route that does not involve recruitment.
- **Mechanism.** H2AK119ub1 recruits PRC2 (Blackledge 2014, PMID 24856970 [A]; Kalb 2014, PMID 24837194 [A]). JARID2 and AEBP2 bind the ubiquitin (Kasinath 2021, PMID 33479123 [A]). PRC2.1 and PRC2.2 cooperate (Healy 2019, PMID 31521505 [A]).
- **Uncoupling of H2Aub from repression.**
  - Repression is maintained without H2Aub in *Drosophila* (Pengelly 2015, PMID 26178786 [A]) and largely in early mouse development (Illingworth 2015, PMID 26385961 [A]).
  - The reverse holds in ESCs with catalytic-dead RING1B (Tamburri 2020, PMID 31883952 [A]; Blackledge 2020, PMID 31883950 [A]).
  - Hyperactive truncated-ASXL1/BAP1 erases H2AK119ub, depletes H3K27me3 and raises posterior HOXA expression (Balasubramani 2015, PMID 26095772 [A]; Asada 2018, PMID 30013160 [A]).

**Novelty statement (F3).** The redistribution is not new. Conway 2021 shows it in ESCs, with H3K27me3 lost at Polycomb-high loci, gained at low-level regions and dependent on PRC2.2. Campagne 2019 and Kang 2026 report related forms. Showing it in postmitotic neurons in vivo extends it to a new setting. I found no report that BAP1 loss removes H2AK119ub and RING1B at Hox while H3K27me3 and silence persist. The closest BAP1 data, Conway's HOXA panel in ESCs, shows reduced H3K27me3. The Hox observation therefore differs from ESC behaviour and resembles the H2Aub-independent maintenance of repression seen in Pengelly 2015 and Illingworth 2015.


---

# Literature - Sequence


<!-- literature/sequence.md -->
# Sequence preferences, technical controls and genomic coverage

The links here are primary studies unless marked otherwise. [Enzyme and kinetic references](kinetics.tsv) · [DNMT3A and B](dnmt_sequence.tsv) · [DNMT1](maintenance_sequence.tsv) · [Sequencing methods](emseq_bias.tsv) · [H3K36me2](k36.tsv).

* [Gao et al., Nature Communications (2020)](https://doi.org/10.1038/s41467-020-17109-4), Fig. 1, Supplementary Data 1 and the eRRBS rescue experiment. DNMT3A and DNMT3B activities depend strongly on flanking sequence, with different preferred substrates. The cellular comparison is in methyltransferase-deficient embryonic stem cells reconstituted with individual enzymes. Their readout includes genomic context, unlike a simple substrate assay. I used the individual activities in Supplementary Data 1 because the figure source ratios differ. [Numerical audit](../investigations/sequence/methods.md). [Mallona et al.](https://doi.org/10.1093/nar/gkaa1168) and [Mao et al.](https://doi.org/10.1021/acs.biochem.0c00339) offer independent evidence of sequence dependence. [Adam et al. 2020](https://doi.org/10.1038/s41467-020-17531-8), Figs. 3, 6 and 7 and Tables 1 and 2, motivate the ordinal sensitivity using DNMT1 preferences. These papers do not identify the enzyme acting at any one Bap1-responsive site.
* [Adam et al., Communications Biology (2022)](https://doi.org/10.1038/s42003-022-03033-4), Fig. 2, Supplementary Data 1 and validation in Fig. 3. The 5mC-substrate bisulfite experiment detects product after successive oxidations. The scores from the two substrates correlate strongly. [Erlitzki et al., Nucleic Acids Research (2026)](https://doi.org/10.1093/nar/gkag956), Figs. 3–6 and Supplementary File 2, model separate apparent efficiencies in TET2 titrations. A preferred context for depletion may still accumulate high levels of the intermediate in brain cells. Their reanalysis of existing neuronal 5hmC data establishes a precedent for sequence bias. The present [within-window and age-specific observation](../investigations/sequence/README.md) is more specific. I do not claim novelty of general sequence preferences or of the difference between flux and abundance.
* [Vaisvila et al., Genome Research (2021)](https://doi.org/10.1101/gr.266551.120) compare enzymatic and bisulfite conversion. Their Figure 4 and Supplementary Fig. 7 report both global methylation measurements and control recoveries. [NEB technical documentation](https://www.neb.com/en/tools-and-resources/feature-articles/enzymatic-methyl-seq-the-next-generation-of-methylome-analysis) describes the role of TET2 and separate protection of hydroxymethylation. [Guanzon et al., BMC Genomics (2024)](https://doi.org/10.1186/s12864-024-10605-7), Fig. 6, find substantial agreement between platforms in blood with divergences at high GC and strand coverage biases. The [Gu et al.](https://doi.org/10.1038/s41588-022-01063-6) data are a **different** study of P21 mouse cortex. Their Table S2 reports conversion rates. I found no separate control for complete CG protection reported in that table. [Our direct assessment](../investigations/sequence/em_check.md). This is not a general conclusion about EM-seq or biological CG coverage in every use of the kit.
* [Halliwell et al., Communications Biology (2025)](https://doi.org/10.1038/s42003-025-07681-0) compare nanopore 5mC and 5hmC with orthogonal technologies in cerebellum. Their whole-genome series has two female mice sequenced in duplicate, and the quoted median per-CpG duplex depth is only 2–2.5. Asymmetric states are biologically plausible and can also reflect classification. [An independent striatal neuron study](https://doi.org/10.1038/s42003-022-04269-w) reports strand bias especially for 5hmC using antibody-enriched DNA. That resolution does not identify same-duplex chemical states. These studies motivate explicit same-position technical checks and [the independent 8-week reference](../investigations/nanopore/holdout.md).
* [Weinberg et al., Nature (2019)](https://doi.org/10.1038/s41586-019-1534-3), Fig. 2, find a requirement for NSD-dependent H3K36me2 for normal intergenic DNMT3A targeting in mouse cell systems. [Hamagami et al., Molecular Cell (2023)](https://doi.org/10.1016/j.molcel.2023.04.001), Figs. 2, 5 and S5, found that broad neuronal H3K36me2 is more associated with non-CG methylation. The same NSD1 perturbation has marked CG effects at discrete postnatally methylated loci. Their normal and perturbation experiments address cortex, with histone and DNMT3A measurements and methylation measured at different ages. These distinctions matter for [the long-gene result](../investigations/inside_genes/README.md) and the question of lower starting levels.
* [Manufacturer documentation on mouse reference packages](https://software-docs.biomodal.com/projects/biomodal-cli/en/v2.1.0/guide.html), [Ensembl's description of assembly patches](https://static.ensembl.org/info/genome/genebuild/haplotypes_patches.html), [UCSC's public mm10 alignments](https://hgdownload.soe.ucsc.edu/goldenPath/mm10/database/fixSeqLiftOverPsl.txt.gz), the laboratory's run records and [the observed coverage](../investigations/evoc_support/README.md) support a reference-related explanation of the large genomic omissions. A product label alone cannot demonstrate which alignments were lost in these runs.


---

# Literature - Synthesis

<!-- literature/synthesis.md -->
# How earlier work changes the interpretation

This reading guide connects the [Phase 2 synthesis](../SYNTHESIS.md) to papers that constrain it. The [earlier collection](README.md), [bibliographic index](resolved.tsv), [Opus review](opus_novelty.md), [new 38-source mechanism review](../reviews/synthesis_mechanism/sources.tsv), its [scope and access limits](../reviews/synthesis_mechanism/scope.md) and the [3D evidence review](../reviews/synthesis_contacts/literature.md) contain the fuller record.

## Genes and contact neighborhoods

The gene question was prompted by the [paired DNA result](../reviews/synthesis_gene_check/README.md) and the earlier [Hi-C partner comparison](../investigations/contacts/contacts.md). I searched for studies connecting transcription, gene-body folding, hydroxymethylation and granule-cell chromatin. It matters which variable each experiment measured and what varied across samples.

* [Liu et al., Nature 2023, Fig. 4 and Extended Data Figs. 9–10](https://pmc.ncbi.nlm.nih.gov/articles/PMC10719113/) linked long-gene boundaries to methylation across cell subclasses in mouse brain. Their 10 kb interaction comparison used transcript-body **mCH**, after choosing highly variable contacts. Of the intragenic contacts in the correlation analysis, 88% of the significant correlations were negative. The same study shows complex domains at some individual genes. It gives a concrete reason for a gene and a contact boundary to coincide. That percentage cannot be transferred to a Bap1 genotype effect on 5hmCG. [Our measured disagreement](../investigations/gene_contacts/README.md) concerns equidistant intragenic positions and uses contact maps from independent age groups.
* [Salari, Fourel and Jost, Nature Communications 2024, Figs. 1–3](https://doi.org/10.1038/s41467-024-49727-7) reanalyzed Micro-C and polymerase profiles in mouse embryonic stem cells. They found a nonmonotone association between within-gene contact enrichment and polymerase occupancy. Length mattered too. Inhibiting initiation or elongation weakened intragenic interactions. Their proposed folding model is one interpretation of the data. The system illustrates how transcription could affect contact preference as well as correlate with DNA chemistry.
* [Bai et al., Genome Biology 2026, Fig. 3 and Supplementary Figs. 6–7](https://link.springer.com/article/10.1186/s13059-026-04351-0) measured RNA, 5mCG and 5hmCG in adult cortex, striatum, olfactory bulb and hippocampus. Cell-class contrasts tied expression and compartment scores to opposite changes of the two forms, sometimes with little change in the sum. They compared against existing conformation profiles. They also found characteristic changes around accessible sites. This is a precedent for the chemical contrast and a reason to take cellular mixture seriously. The static measurements do not establish the authors’ proposed oxidation rates.
* [Mellén, Ayata and Heintz, PNAS 2017](https://doi.org/10.1073/pnas.1708044114) give a closer comparison in cerebellar granule cells. They linked 5hmCG in expressed genes and the binding of endogenous MeCP2. Measurements of endogenous protein and the lab's recombinant affinity reagent answer different questions. [Binding evidence and limitations](../reviews/synthesis_mechanism/evidence.md#how-much-weight-to-put-on-mecp2-gst).
* The [Sepp et al. developmental atlas](https://doi.org/10.1038/s41586-023-06884-x) and [Zhao et al. granule-cell study](https://doi.org/10.1038/s41556-026-02043-2) supply **predictors** in the [new calculation](../investigations/gene_contacts/activity.md). I used the [donor pseudobulks](../investigations/perturbation_rna/README.md#normal-granule-maturation), [independent reference checks](../reviews/synthesis_activity/methods.md#inputs-and-units) and three normal H3K27ac tracks from [GSE339012](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE339012). The age labels P10, P14 and P20 reflect the nominal time after P6 labeling. A more informative profile at nominal P20 could reflect the emergence of granule-specific activity, differences in recovery, or a better proxy for mature state. It cannot date the initiating Bap1 defect.

I inspected the Liu and Salari primary texts in the public PMC archive, including their definitions of observations and the treatment and contact comparisons. XML reading copies are in `work/downloads/gene_contacts`, [Liu](https://pmc-oa-opendata.s3.amazonaws.com/PMC10719113.1/PMC10719113.1.xml) and [Salari](https://pmc-oa-opendata.s3.amazonaws.com/PMC11199603.1/PMC11199603.1.xml). The alternative Europe PMC retrieval returned HTTP 500 and the browser presented a challenge for several PMC pages. I used the public publisher text for Bai. See the [assay-specific reading record](../reviews/synthesis_mechanism/sources.tsv) for Mellén. No literature absence or priority claim follows from this search.

## Which molecular claim is at stake?

I would separate four decisions in the manuscript. Existing studies give a reason to take each possibility seriously and a reason for restraint.

| Claim | Evidence and complication |
|---|---|
| A relative excess of H2AK119ub at active sites contributes to reduced transcription | In Bap1-depleted embryonic stem cells, suppressing PRC1 catalysis prevented much of the transcriptional loss. [Fursova et al., 2021](https://doi.org/10.1101/gad.347005.120). In a differentiation model, catalytically inactive BAP1 partially restored enhancer-associated MLL4 and H3K4me1. [Gong et al., 2026](https://doi.org/10.1016/j.jbc.2026.113415). A deletion in the granule lineage perturbs both functions. |
| Ubiquitin recruits DNMT3A1 where DNA gains modification | [Gu et al., 2022](https://doi.org/10.1038/s41588-022-01063-6) support a postnatal role of the long isoform and its N-terminal region. A large deletion alters additional contacts. [Gretarsson et al., 2024](https://doi.org/10.1126/sciadv.adp0975) help separate specific interfaces. [Wapenaar et al., 2024](https://doi.org/10.1038/s44319-024-00306-3) distinguish binding from stimulation by H3K36me2. In a competing-substrate assay with full-length enzyme the ubiquitinated substrate provided 42–47% of linker methylation under two linker assignments. [McDonald et al., 2026](https://academic.oup.com/nar/article/54/22/gkag1354/9201573). A recruitment contribution in vivo remains compatible with these observations. A local DNA increase alone cannot demonstrate it. |
| Chromatin affects DNA modification through transcription | [Stroud et al., 2017](https://doi.org/10.1016/j.cell.2017.09.047) link early activation in other neuronal populations to lower gene-body DNMT3A binding and subsequent CA methylation. This makes regulatory activity a competitor for the regional association. [Hamagami et al., 2023](https://doi.org/10.1016/j.molcel.2023.04.001) implicate broad H3K36me2 changes in cortex, with CA and CG effects at different scales. Conversely, [Zhu et al., 2016](https://doi.org/10.1016/j.neuron.2015.11.030) link a perturbation of TETs to expression in developing granule cells. The order can run in either direction. |
| A newly occupied Polycomb site excludes DNA methylation | Normal unmodified CpGs can promote recruitment of chromatin regulators. [Farcas et al., 2012](https://doi.org/10.7554/eLife.00205). At Polycomb-associated promoters the methylation rise in Kdm2b-deficient cells exceeded those in several individual Polycomb knockouts. [Boulard et al., Fig. 7d](https://www.nature.com/articles/ng.3272/figures/7). Loss of PRC1 can change both H3K36me2 and DNA methylation at valleys in a different stem-cell system. [X. Lu et al., Fig. 8](https://www.nature.com/articles/s41556-025-01805-8/figures/8). Most of our selected sites have different annotations, and we find no sustained local H3K36me2 loss at the sampled adult age. |

[Source-specific access notes and assay details](../reviews/synthesis_mechanism/evidence.md) · [Counterexamples on Polycomb contacts](../reviews/synthesis_contacts/literature.md). The developmental evidence for H2AK119ub at active sites in cerebellum includes the [lab's earlier study](https://doi.org/10.1371/journal.pgen.1011843). That experiment is a developmental reference. The new work asks which spatial relationships hold under the Bap1 perturbation.

## What the additional normal comparison tests

I rechecked [Zhao et al. (PMID 42575995)](https://pubmed.ncbi.nlm.nih.gov/42575995/) and the [GSE339012 selection and age labels](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE339012). For [the study across two scales](../investigations/gene_contacts/scale.md), the P20 age is the reference used to rank sites in other animals. P12 and the adult group are the ages at which the Ferguson Lab measured the DNA outcome. The [Laas et al. preprint](https://doi.org/10.64898/2026.05.05.722847) supplied an alternative selection at P21 using a separate preparation and signal relative to input. [Accession-level IP and input tracks](../investigations/polycomb/results/laas_original_files.tsv) · [Direct measurements](../investigations/gene_contacts/results/secondary_checks.tsv). The initial DNA contrast varies appreciably with this choice. I would avoid claiming an effect specific to the third postnatal week.

The [earlier cerebellar work](https://journals.plos.org/plosgenetics/article?id=10.1371%2Fjournal.pgen.1011843) establishes a reason to look at H2AK119ub in active chromatin. [Wapenaar et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC11624362/) and the [McDonald et al. full-length kinetic and competition tests](https://academic.oup.com/nar/article/54/22/gkag1354/9201573) motivate separating binding from catalysis. During the closing citation check the DOI resolver was inaccessible through the web reader and one PMC landing page requested a browser check. I used the available publisher text, bibliographic records, GEO entries and the earlier [review of primary evidence](../reviews/synthesis_mechanism/evidence.md).
