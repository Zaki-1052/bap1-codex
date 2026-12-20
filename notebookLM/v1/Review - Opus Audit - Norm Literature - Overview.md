# Review - Opus Audit - Norm Literature - Overview

Source file: research/reviews/opus_audit/norm_literature/README.md
# norm_literature: how to normalize CUT&RUN when a mark's global amount may change

Delegate unit for primary Opus, wave 3 of the Opus audit (normalization stretch goal), 19:29–20:05 UTC on December 19, 2026. This is a literature review only: no lab data were recomputed. The main document is **[review.md](review.md)**, and the verified references are in **[references.tsv](references.tsv)**.

## Question

Which normalization approaches for CUT&RUN, CUT&Tag and ChIP remain valid when a perturbation may change the global amount of a histone mark? For each approach:

- what it assumes is invariant per nucleus;
- what it needs;
- whether it can be applied to the existing adult Bap1 cerebellum libraries;
- how it fails.

The review is written for the lab's situation:

- Nuclei are counted before the reaction, but neuronal nuclei lyse unevenly during it.
- E. coli DNA, if added at all, goes in at the end.
- DiffBind is run without spike-in normalization.
- The lab plans to quantify the DNA remaining at the end of the reaction and calibrate a spike-in to it.

## Inputs

- Cole's notes, verbatim, in [memory/pi_notes.md](../../../memory/pi_notes.md).
- Opus O1–O5 numbers from [OPUS_REPORT.md](../../../OPUS_REPORT.md), [memory/hypotheses.md](../../../memory/hypotheses.md) and [investigations/ub_composition/](../../../investigations/ub_composition/README.md). These include the [E. coli analysis](../../../investigations/ub_composition/spike/README.md) and the [DiffBind trace](../../../investigations/ub_composition/lab_trace/README.md). They are used as given, not recomputed.
- 54 sources, each opened. The access tier for each is in [references.tsv](references.tsv):
  - **F** (40): full text retrieved and grepped. Peer-reviewed papers came through NCBI E-utilities as JATS XML. Three 2026 bioRxiv preprints came as HTML; both versions of Ambani were read.
  - **A** (7): abstract only.
  - **V** (3): vendor PDF, converted with pdftotext and grepped.
  - **W** (3): vendor web page or software README, retrieved with curl and grepped.
  - **L** (1): the installed DiffBind 3.16.0 vignette source.
- The lab's own paper (Parmar 2025) was looked up by title, never by an author query.

## Method

- **Searches.** Targeted searches in Europe PMC and on the web. All queries are recorded verbatim in [logs/commands.md](logs/commands.md) and [logs/websearch.md](logs/websearch.md). No investigator names, lab name or institution appeared in any query.
- **Quotations.** Every quoted sentence in review.md was matched in retrieved text with [code/grep_claims.py](code/grep_claims.py) or grep. The matches are saved in `logs/claims_*.log`, `logs/web_sources_grep.log`, `logs/vendor_*.log` and `logs/diffbind_vignette.log`.
- **Bibliographic fields.** These were filled from Europe PMC metadata by PMID, not typed from memory ([code/fill_citations.py](code/fill_citations.py)). Later corrections were made with [code/fix_references.py](code/fix_references.py).
- **Model.** Each method was placed in one model of the reads, R = k·G·(e·m + β·g) ([review.md §2](review.md#2-a-model-that-shows-what-each-method-assumes)). The model shows which factor each normalization divides out and which it assumes is constant.
  - G is the number of genomes in the tube during digestion.
  - e is capture and cleavage efficiency.
  - m is epitope per genome.
  - β·g is untargeted background.
  - k is the library and sequencing factor.

Scripts are in [code/](code/). Raw downloads (JATS XML, HTML, PDFs) are in `/data2/codex/work/scratch/opus_audit/norm_literature/` and can be regenerated from the logged commands.

## Advisor consultations (Fable)

| Time (UTC) | When | Advice | Action taken |
|---|---|---|---|
| 19:36 | Before writing | Organize the review around which factors are separately identifiable. Treat background-anchored methods as assuming the quantity O5 left open. Label preprints. Grep sentences rather than rely on metadata. Disambiguate "DNA remaining". Frame the retrospective strategy as bounding, not recovery | Adopted as the spine of review.md |
| 20:00 | Before finishing | Six checks: read references.tsv back (quote doubling, `&amp;`, uncited rows); grep the web-tier quotes; correct the Patel 2024 quote; give two readings of the E. coli source; cite lab_trace for the DiffBind scale; and check the Fursova context, Ambani v2, an ESC-size column and the assumption labels | All applied. Fursova's genomic DNA aliquot turned out to belong to nuclear RNA-seq, not ChIP, and was corrected. Ambani v2 exists and its wording differs from v1 |

## Results

The full method table, with sources, is in [review.md §3](review.md#3-table-of-methods).

1. **Cole's premise holds; his conclusion does not follow.**
   - The premise is that end-added DNA corrects only library preparation and sequencing, not lysis or antibody efficiency. Three sources support it:
     - Patel et al. 2024 (F): "a means for normalization of library preparation", which "does not account for variation from antibody efficiency".
     - Skene & Henikoff 2017 (F): signal normalized to the spike was "proportional to the starting cell number".
     - CST (W): the spike "can't correct for differences in starting cell number or early handling steps".
   - That limit does not justify the 99th-percentile method. Every relative normalization removes lysis only by declaring something else constant per nucleus. The percentile method declares the height of the top 1% of local maxima constant, and after Bap1 loss gained peaks dominate that percentile (Opus O1).
   - Bonhoure 2014 (F), which Parmar 2025 cites as the conceptual model, says that quantile-type methods "may miss uniform genome-wide increases or decreases".
   - GNOMES (2026 preprint) reimplements the lab's method. It was not validated against a known global shift.
2. **The data-driven alternatives all assume per-nucleus untargeted background is constant.**
   - This covers background bins (csaw; DiffBind `background=TRUE` with 15 kb bins), the greenlist, BASIN IgG anchors and the enriched-to-background balance used by ChIPseqSpikeInFree.
   - For H2AK119ub, 49% of control reads lie in unmarked chromatin, so that assumption is the open O5 quantity.
   - Calibrated ESC data show BAP1 loss raising H2AK119ub1 broadly (Fursova 2021, F; Kolovos 2020, F).
   - The 2026 CUT&RUN benchmark (Ambani, preprint) favoured data-driven or library-size and background methods, but its targets were the transcription factors CTCF, BRG1 and ER.
3. **E. coli DNA calibrates per reaction, not per nucleus.**
   - Meers 2019 (F) shows E. coli carry-over calibrating reactions "using the same batch of pAG/MNase", across a range of cell numbers.
   - In these libraries the E. coli DNA is one recurring fragment pool whose dose varies about 170-fold between dates.
   - Two readings fit the data, and the records do not decide between them. It could be carry-over that was already fragmented in one enzyme lot, or a pre-fragmented commercial stop-buffer spike ("digested and purified", EpiCypher TDS).
   - The enzyme catalog and lot, and the stop-buffer recipe, would decide which.
4. **The lab's DiffBind calls and its tracks use different scales.**
   - The DiffBind calls use the library-size (depth) scale. The lab scripts never call `dba.normalize` ([lab_trace §4](../../../investigations/ub_composition/lab_trace/README.md)), and the 3.16.0 default is full library size.
   - The plotted tracks use the percentile scale.
   - The two scales differ by a genotype-dependent factor: −0.28 log2 for H2AK119ub.
5. **No retrospective method recovers the per-nucleus scale.** The proposed approach ([review.md §5](review.md#5-retrospective-strategy-for-the-existing-libraries)) has four parts:
   - Lead with scale-free contrasts within each library.
   - State each class-level claim as a function of the unknown per-library factor x, with the value of x at which its sign flips.
   - Obtain one orthogonal per-nucleus total: a quantified blot, mass spectrometry or a western.
   - Use background-anchored scales only as labelled sensitivity analyses.

   Illustrative arithmetic on Opus depth-scale shares:
   - DiffBind-gained peaks and control active sites keep their sign from the lab scale (x = −0.28) to the top of the within-date E. coli interval (+0.53).
   - Control H3K27me3-only domains flip sign at x = +0.165.
   - DiffBind-lost peaks flip sign at x = +0.51. At an ESC-sized rise in total (1.5-fold, x = +0.58), even they no longer fall per genome.
6. **The lab's planned method has precedent in ChIP but none in CUT&RUN.**
   - The precedent is the input-ratio correction used in calibrated ChIP: Hu 2015; Fursova 2021 (matched inputs for ChIP); Patel 2024 and 2026. All four are F-tier.
   - I found no application to CUT&RUN.
   - The proposed design ([review.md §6](review.md#6-prospective-design)) has six parts:
     - Quantify total genomic DNA per reaction (beads plus supernatant) with a species-specific method.
     - Record a defined spike amount rather than adjusting it.
     - Run an IgG tube per genotype with the same measurements. This gives background per genome, the b_ctrl/b_mut ratio of O5.
     - Add an efficiency control. For methyl marks this can be SNAP-CUTANA K-MetStat, which the lab already used in Parmar 2025. The SNAP guide lists no ubiquityl panel, so H2AK119ub needs a custom nucleosome or a tested Drosophila cross-reactive epitope.
     - Run replicate tubes. The target SD is ≤0.10 log2; current same-date duplicates are 0.38.
     - Measure total H2AK119ub per nucleus once by an orthogonal method.
   - The handling of lysed nuclei in this design rests on stated assumptions, not on sources.

## Limitations

- The search was targeted, not systematic.
- Three preprints are not peer reviewed, and Ambani v1 and v2 disagree in wording.
- Four key sources are abstract-only: Orlando 2014, Jin 2020, Chen 2015 and Skene 2018. The ChIPseqSpikeInFree algorithm is described from its README.
- The "assumed invariant" column in the method table is my reading of each method against one model, except where quoted.
- The arithmetic in review §5 reuses Opus numbers. It is not an independent estimate.
- I found no literature on uneven nuclear lysis during CUT&RUN, and none applying siQ-ChIP or measured-genome calibration to CUT&RUN. A targeted search cannot establish absence.

## Proposed register entries (for primary Opus; not written to memory/hypotheses.md)

| # | Finding | Existing claim it changes | Severity |
|---|---|---|---|
| NL1 | The lab's stated rationale for percentile scaling rests on a correct premise and an unsupported conclusion. The premise is that an end-added spike cannot correct lysis. But the percentile method also removes lysis only by assumption (invariant top-peak height), it is violated by Bap1 gains, and it has not been validated against a global shift (Bonhoure 2014 warning; GNOMES unvalidated) | Cole's 17:36 UTC note that this "made it okay to do the normalization the way we do"; the manuscript's normalization justification | major |
| NL2 | Published background-anchored normalizations (bins, greenlist, BASIN, ChIPseqSpikeInFree) assume constant untargeted background per nucleus, which is the open O5 quantity. The only CUT&RUN benchmark favouring them used transcription factors | Any proposal to adopt one as a neutral retrospective fix (stretch goal, `norm_compare`) | minor |
| NL3 | Class-level claims should be stated as functions of the per-library factor x, with break-even values. The sign of the domain change is not identified (break-even +0.165), and lost peaks stop falling at ESC-sized x | Wording of heterochromatic-loss claims (extends O1/O5) | minor |
| NL4 | DiffBind calls are on the library-size scale (lab_trace §4; 3.16.0 default) while tracks are on the percentile scale | Methods text should name both scales | minor |
| NL5 | The lab's planned DNA-quantified calibration has ChIP precedent but needs species-specific total-genome counting, an IgG-per-genome tube and an efficiency control. No ubiquityl SNAP panel is listed | Prospective design recommendation | note |
| NL6 | The E. coli source is unresolved: carry-over from one lot, or a pre-fragmented stop-buffer spike. Either way it is a per-reaction amount | Spike README interpretation (unchanged conclusion) | note |
