<!-- research/reviews/synthesis_mechanism/scope.md -->
# Evidence scope

**Review of existing evidence, December 20, 2026.** I reviewed primary publications and earlier results. I did no new analysis of biological data. My context included the existing reports and Fable’s interpretation, so this is critical review with prior exposure. All cross-system analogies and the temporal prediction in [the main note](README.md) are retrospective hypotheses.

[Study-by-study evidence](evidence.md) · [Bibliographic records, reading routes and access limits](sources.tsv) · [Earlier literature index](../../literature/README.md) · [Prior assessment of enzyme specificity](../strand_biology/literature.md).

## Searches and evidence checks

I searched the public web and Europe PMC by topic, then followed references, concentrating on primary work through December 2026. I compared methods, figures or figure descriptions and results for the claims used here. These searches cannot establish novelty or rule out unindexed articles.

| Terms and questions | Checks that changed the reading |
|---|---|
| DNMT3A1, H2AK119ub1, UDR, PWWP, N-terminus, ADD, JARID2, recruitment, point mutations | Distinguish the long and short isoforms, acidic-patch loss from ubiquitin interaction, protein mutation from substrate modification, and competition from a single substrate. |
| H2A ubiquitination, NSD1/2/3, SETD2, H3K36me2, PRC1, H3K4me3, DNA methylation valleys | Trace evidence for an effect on establishing H3K36me2 separately from evidence for methylating DNA on an already modified substrate. |
| KDM2B, FBXL10, KDM2A, Polycomb, island protection, CXXC, CFP1, neuronal methylation | Compare full valleys, CpG-rich promoters, individual knockouts and compound perturbations. Inspect the figures behind a frequently quoted protection model. |
| Neuronal non-CG, 5hmCAC, CG oxidation, TET, transcription, MeCP2 MBD and nucleosome binding | Check neuronal lineage, age, chemistry and whether endogenous protein, a GST fusion, a peptide or a whole nucleosome was studied. |

I used Europe PMC metadata and the public PMC archive, including existing reading copies. For new reading copies I ran a duplicate of [the retrieval helper](../../literature/get_papers.py) in scratch storage. I checked key articles also through the publisher, PubMed Central HTML or an author-hosted PDF. The table gives the final reading source for each citation and the indexed Europe PMC publication year, which can differ from the issue year. Article text and images remain outside the downloadable record.

For X. Lu and Boulard, I inspected the publisher’s public figures and captions and the abstracts. I could not check the full underlying methods from that access. The browser connector could not open their article pages directly. The public figure pages were readable from EC2. For Liu, the author’s PDF was readable through web search despite a separate local certificate error. A direct preprint PDF request returned HTTP 429. Laas was available in the [previously retrieved public record](../../investigations/polycomb/results/paper_followup.tsv). The additional Yamada preprint lead was left out. A failed lookup for the 2018 valley study used a wrong DOI prefix. Its correct DOI is [10.1186/s13059-018-1390-8](https://doi.org/10.1186/s13059-018-1390-8). X. Lu et al. reused the Eed-null data from this article, so those comparisons give no extra replication. Separately, Y. Li et al. found little additional effect of Eed loss on valley methylation in the Tet triple-null background.

## Proposed hypothesis register entry

Could excess H2AK119ub promote DNMT3A1 binding while impeding productive methylation locally? Fable suggested a regional H3K36me2 requirement and Polycomb protection at selected centers. The public experiments support reader binding, show separable catalytic effects and support both chromatin-to-DNA and DNA-to-chromatin routes. Early H3K27me3 differences extend into the flanks. The **untested** prediction is lower establishment of H3K36me2 before the DNA deficit in affected cores, even with comparable ubiquitin gains. Persistence of the deficit despite well-resolved normal early H3K36me2 acquisition would argue against this specific mechanism. A full Dnmt3a knockout tests dependence on the enzyme. Reader selectivity, occupancy and DNA chemistry need separate evidence. [Sources and competing explanations](evidence.md).
