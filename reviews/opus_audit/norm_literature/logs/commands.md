# Command and query log (norm_literature)

All times UTC, December 19, 2026. Python: /data2/codex/work/environments/astra/bin/python -I.
Scripts in ../code/. Raw downloads (JSON, full-text XML) in /data2/codex/work/scratch/opus_audit/norm_literature/.

| Time | Action | Output |
|---|---|---|
| 19:29 | Read pi_notes.md, spike/README.md, OPUS_REPORT.md opening, literature/opus_novelty.md | — |
| 19:31 | `epmc_search.py` with 21 title queries (first batch: TMM, csaw, DiffBind, MAnorm/MAnorm2, ChIP-Rx, Egan, Bonhoure, Skene 2017/2018, Meers 2019, ChIPseqSpikeInFree, siQ-ChIP, Guertin, ICeChIP, Shah, Reske, Chen 2015, Hu 2015, MINUTE-ChIP) | logs/epmc_search1.log |
| 19:31 | `epmc_search.py` second batch (Colando 2025 and de Mello 2024 by PMID, SpikChIP, PerCell, SES, NCIS, SEACR, CUT&Tag, suspect list, EpiTOF, Parmar 2025 by title, Fursova 2021, Kolovos 2020, Sidoli 2016, quantro) | logs/epmc_search2.log |
| 19:32 | WebSearch (extended), verbatim: `CUT&RUN CUT&Tag normalization spike-in benchmark global histone modification change 2023 2024 2025` | results summarized in logs/websearch.md |
| 19:33 | `epmc_list.py 25` two screening queries (CUT&RUN/CUT&Tag normalization 2019–2026; ChIP-seq spike-in titles 2018–2026) | logs/epmc_search3.log |
| 19:34 | `epmc_abstract.py` core records for Ambani 2026, Salzler 2026 (BASIN), Roule 2026 (GNOMES), Cao 2026 (Ryder), Liu 2021, Dickson 2022 preprint, Colando 2025, de Mello 2024 | logs/epmc_abstracts_recent.log |
| 19:36 | Advisor consultation (Fable) on structure and verification standard | summarized in README.md |
| 19:37 | WebFetch DiffBind vignette PDF (binary, unreadable); then read installed vignette source `/home/ubuntu/miniconda3/envs/diffbind/lib/R/library/DiffBind/doc/DiffBind.Rnw` (DiffBind 3.16.0; cleave env has 3.20.0) | logs/diffbind_vignette.log |
| 19:37–19:38 | WebSearch (standard), verbatim: `EpiCypher SNAP-CUTANA spike-in panel list K-MetStat K-AcylStat H2AK119ub1 nucleosome barcoded`; WebFetch EpiCypher support page; SNAP-CUTANA user guide PDF saved by WebFetch, text extracted with pdftotext | logs/vendor_snap_cutana.log |
| 19:36–19:39 | `fetch_fulltext.py` (Europe PMC fullTextXML) returned 503s/timeouts; stopped by PID (16866, own process) | logs/fetch_fulltext.log (empty: output was buffered) |
| 19:40 | `fetch_fulltext_ncbi.py ft2 <36 PMCIDs>` via NCBI efetch db=pmc: 34 with body text, 2 front matter only (PMC7523640 Jin 2020; PMC4760223 Chen 2015) | logs/fetch_fulltext_ncbi.log |
| 19:40–19:49 | `grep_claims.py` on each full text with claim-specific regexes | logs/claims_*.log |
| 19:41–19:43 | WebFetch Orlando 2014 (Cell Reports) failed (redirect, 403); abstract via `epmc_abstract.py` for Orlando 2014, Jin 2020, Chen 2015, Skene 2018, Ross-Innes 2012 | logs/epmc_abstracts_nonOA.log |
| 19:43 | WebFetch ChIPseqSpikeInFree GitHub README (summary) | quoted in review.md (tier W) |
| 19:43 | curl EpiCypher TDS 18-1401, CST datasheet 40366, Active Motif 2279.pdf (403); pdftotext | logs/vendor_ecoli_yeast.log |
| 19:44 | WebSearch (extended), verbatim: `CUT&RUN normalization quantify total genomic DNA remaining in nuclei after digestion per-cell calibration spike-in`; WebFetch CST blog "Reliable Data Normalization for CUT&RUN and CUT&Tag with Whole Workflow Spike-In Controls" (summary) | logs/websearch.md |
| 19:44–19:46 | bioRxiv full text (WebFetch 429; then curl with a generic user agent): Ambani 2026, Salzler 2026 (BASIN), Roule 2026 (GNOMES); HTML stripped to text in scratch/preprints | logs/claims_ambani.log, logs/claims_basin_gnomes.log |
| 19:46 | `epmc_search.py` Patel 2024, Patel 2026, Taylor & Posch 2014; NCBI full texts; abstracts | logs/epmc_search4.log, logs/claims_patel.log, logs/epmc_abstracts_patel.log |
| 19:47 | `epmc_list.py` siQ-ChIP or DNA-content calibration with CUT&RUN; neuron CUT&RUN spike-in | logs/epmc_search5.log |
| 19:49 | Ross-Innes grep; Thompson & Byrd 2025 abstract | logs/claims_rossinnes.log, logs/epmc_abstract_untargeted.log |
| 19:50 | Wrote review.md | review.md |
| 19:52 | Wrote references.tsv | references.tsv |
| 19:53 | `fill_citations.py references.tsv`: bibliographic fields replaced from Europe PMC metadata by PMID; no DOI mismatches | logs/fill_citations.log |
| 19:55 | Wrote README.md; counted tiers (54 sources: F 40, A 7, V 3, W 3, L 1); checked all local links resolve | README.md |
| 20:00 | Advisor consultation (Fable) before finishing; see README "Advisor consultations" | README.md |
| 19:59–20:01 | curl + grep of CST blog, ChIPseqSpikeInFree raw README, EpiCypher support page; Ambani v2 full text; Skene 2017 spike placement; Fursova aliquot context; lab_trace §4 and lab DPA scripts for `dba.normalize`; lab_notes/celery spec for E. coli/CUTANA records | logs/web_sources_grep.log, logs/claims_ambani_v2.log, logs/claims_skene2017_fursova_context.log |
| 20:02 | `fix_references.py references.tsv` (unescape, no CSV quote doubling, corrected Fursova/Skene/Ambani/W-tier rows) | logs/fix_references.log |
| 20:03–20:05 | Edits to review.md (Patel quote, Skene 2017, E. coli two readings, lab_trace citation, ESC-size column, assumption labels, uncited references placed) and README rewrite | review.md, README.md |
