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
