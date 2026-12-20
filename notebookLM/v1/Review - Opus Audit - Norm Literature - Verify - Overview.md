# Review - Opus Audit - Norm Literature - Verify - Overview

Source file: research/reviews/opus_audit/norm_literature/verify/README.md
# Verification of unit `norm_literature`

Adversarial check for primary Opus, December 19, 2026, 20:05–20:25 UTC. I tried to refute each critical, major or minor finding of the [norm_literature review](../review.md) (NL1–NL4) with my own minimal check. I also re-opened the cited sources myself rather than reading the unit's logs. I wrote only to this folder and to `work/scratch/opus_audit/norm_literature_verify/`.

## Bottom line

- **NL1 (major): partly confirmed.** The core argument holds. End-added DNA cannot correct lysis, but that fact does not select the percentile scale over any other relative scale, and no source validates percentile scaling against a known global change. Three sub-claims need correction:
  - The review describes the lab method as "99th percentile of local maxima", which is the Parmar Methods text. The script behind the adult Bap1 tracks takes the 99th percentile of all non-zero 50 bp bins.
  - The statement that Bap1 gains "violate" the invariance assumption is not shown. The percentile scale is equivalent to asserting x = −0.276 (17.4% fewer total reads per genome in mutants), an untested assumption with only indirect evidence against it.
  - The review leaves out a point that strengthens NL1. Parmar 2025 states the method's purpose as correcting "slight differences in sequencing depth", and its only validation used replicates sequenced at different depths.
- **NL2 (minor): confirmed, and the effect is larger than stated.** On the 12 adult H2AK119ub libraries, background-bin normalization (15 kb bins) implies x = +0.208 by RLE and +0.238 by TMM. Each of the four dates is positive (+0.16 to +0.29), and all six mutants sit above all six controls. This is about 0.5 log2 above the lab's percentile scale.
  - The sibling unit `norm_compare` obtained the same scale independently: its M5 median-of-ratios at 10 kb agrees with my 10 kb RLE within 0.005 on every date.
  - On this scale, control H3K27me3-only domains change by about 0 per genome (mean +0.04; +0.01 to +0.11 by date), against −0.44 on the lab scale. Quiet chromatin is also about 0, as it must be: the median 15 kb bin is unmarked chromatin, and O1 found domains minus quiet ≈ 0. This illustrates NL2. It is not independent evidence about domains.
  - Both Ambani versions state the same caveat themselves: background normalization is vulnerable to "very promiscuous binding". The review did not cite this.
- **NL3 (minor): partly confirmed.**
  - All arithmetic and break-even values reproduce exactly from the O1 table. Two standard scales put the domain change at −0.44 (lab) and about 0 (background bins), which confirms that its sign is not identified.
  - Correction to the "ESC-size" column: mapping a 1.5-fold rise in epitope to x = +0.585 assumes no untargeted background. If a constant background fraction b is retained, x = log2(1.5(1−b)+b), which is +0.26 to +0.38 for b = 0.4–0.6. DiffBind-lost peaks stop falling at a 1.5-fold rise only if b ≤ 0.15.
- **NL4 (minor): confirmed, with a wording fix.** DiffBind 3.16.0 resolves the defaults to DESeq2 with library-size normalization on full BAM read totals, no background and no spike-in (printed from the installed package). The scripts that produced the adult outputs never call `dba.normalize`. The claim that the lab's scripts "never" call it is too broad, because the repo's `diffbind_peaklist_edgeR.R` does call it (TMM). No output has been tied to that script.
- **Sources.** I checked 20 cited sources at the level of their text: full text, abstract, the vignette, web pages, and the BASIN v1 full text. I checked 4 more at the metadata level only (Jin 2020 front matter, Orlando 2014, Patel 2026, Chen 2015). Every quoted claim I checked, more than 30 phrases in all, was found verbatim with the stated meaning. DOIs, journals and years agree, with two exceptions: Chen et al. is 2016 in print, and BASIN has a v2 (2026-12-16) that the review did not read.

## Inputs

- The unit's [review.md](../review.md), [README.md](../README.md) and [references.tsv](../references.tsv), and its returned JSON.
- Primary sources, re-fetched by PMCID, PMID or DOI:
  - NCBI E-utilities (PMC JATS XML);
  - Crossref and Europe PMC metadata;
  - the bioRxiv API and JATS;
  - the vendor web page;
  - the GitHub README.
- The installed DiffBind 3.16.0 package (lab env `diffbind`, used read-only).
- Lab DiffBind scripts: `/data2/rs_256/workdir/DPA/*.R` and `repos/mariner_hi-c/lab/pipeline-scripts/DPA/*.R`.
- Opus O1 per-date class shares: [`investigations/ub_composition/results/date_effects.tsv`](../../../../investigations/ub_composition/results/date_effects.tsv).
- The 12 adult H2AK119ub fragment files in `/data2/codex/work/retained/fragments/`, with the Opus 50 bp labels (`labels_50bp.npz`, code 7 = unreadable).

## Method

1. **Source check.** [code/fetch_pmc.py](code/fetch_pmc.py) downloads the full text and metadata. [code/grep_text.py](code/grep_text.py) strips tags and prints each regex match with context. Logs: [grep_sources_1](logs/grep_sources_1.log) through [grep_sources_4](logs/grep_sources_4.log), [grep_preprints](logs/grep_preprints.log), [fetch_pmc](logs/fetch_pmc.log), [preprint_metadata](logs/preprint_metadata.log).
2. **DiffBind defaults.** [code/diffbind_default.R](code/diffbind_default.R) prints the formals of `dba.normalize`, the default-resolution block of `pv.normalize` and the default `dba()` config. Output is in [logs/diffbind_default.log](logs/diffbind_default.log). The vignette and lab-script greps are in [logs/diffbind_checks.log](logs/diffbind_checks.log).
3. **Background-bin scale (new, for NL2 and NL3).** [code/background_bins.py](code/background_bins.py) processes each library as follows:
   - takes unique MAPQ≥30 autosomal fragments and assigns their midpoints to non-overlapping 15 kb and 10 kb bins;
   - keeps bins that are at least 50% readable on the lab reference and outside the three Cre artifact regions (105,231 bins at 15 kb);
   - computes DESeq2-style RLE size factors across all 12 libraries, and edgeR-style unweighted TMM (30% M trim, 5% A trim) for each mutant against its same-date control.

   The implied x is the log2 mutant/control ratio of total reads per genome that the scale asserts, relative to the depth or share scale. Here x = log2((N_mut/sf_mut)/(N_ctrl/sf_ctrl)) for RLE, and −log2 TMM factor for TMM. Results are the mean over the four collection dates. See [results/background_bins.tsv](results/background_bins.tsv), [per library](results/background_bins_libraries.tsv) and [log](logs/background_bins.log).
4. **Arithmetic.** [code/recompute_numbers.py](code/recompute_numbers.py) recomputes:
   - the class shares and break-even values;
   - per-genome changes at each x;
   - the E. coli and blot conversions;
   - the background-fraction mapping;
   - paired-t power with statsmodels.

   Output is in [logs/recompute_numbers.log](logs/recompute_numbers.log).

Commands and times are in [logs/commands.md](logs/commands.md).

**Advisor.** I called the advisor first at about 20:11 UTC; the call returned a rate-limit error. A second call at about 20:22, after the first README draft, succeeded. It agreed with the four verdicts and asked for five changes, all made:
- correct this statement;
- reword the domain result to "about 0" and label it as an illustration;
- separate text-level from metadata-only source checks, and try the BASIN v1 full text, which succeeded;
- cross-check sibling units;
- log the per-date lab-scale values.

## Results by finding

### NL1 (major). The lab's rationale for percentile normalization. Verdict: partly confirmed

**Confirmed from the sources:**
- Patel 2024: "carryover E.coli DNA … added to CUT&RUN as a means for normalization of library preparation", and this "does not account for variation from antibody efficiency".
- Skene & Henikoff 2017: "1 ng of Drosophila DNA was added after the cleavage reaction"; "the number of cleavage events is proportional to the starting cell number".
- CST blog: "yeast and E. coli DNA can't correct for differences in starting cell number or early handling steps".
- Bonhoure 2014 abstract: "Widely used normalization methods that include a quantile normalization step … may miss uniform genome-wide increases or decreases in site occupancy".
- Parmar 2025 says its method is "conceptually similar to previous approaches for RNAseq [60] and ChIPseq [61]". Reference 61 is Bonhoure.
- GNOMES v1 cites Parmar as its reference 11. It is illustrated only on public P12/P21 cerebellum H3K27me3 ChIP-seq (Mätlik 2023) together with expression data, with no simulation and no known global shift. The text grep for "simulat", "ground truth" and "synthetic" found nothing. It does claim not to assume "equal total chromatin occupancy".

**What I could not refute.** Cole's note says only that an end-added spike cannot correct sample loss. That says nothing about which per-nucleus invariant to assume instead. Depth, background bins and the 99th percentile each remove the number of surviving nuclei (G) together with any real global change.

**Corrections:**
1. *Wrong description of the lab's implementation.* review.md §1 point 2 and the §3 table row describe "the height of the top 1% of local maxima". That is the Parmar Methods text. The script that produced the adult Bap1 tracks, `backup_backupnormalization.r`, takes `quantile(x, .99)` over all non-zero 50 bp bins, with a 158-interval mask and no local-maxima step ([lab_trace](../../../../investigations/ub_composition/lab_trace/README.md), bottom line 4 and §1). The argument is unaffected: gained peaks make up 42–54% of the top-1% bins in mutants against 17–25% in controls. The description should name the bin-based rule actually used.
2. *"Bap1 gains violate that assumption" is not demonstrated.* The percentile scale equals asserting x = −0.276. In words, mutant nuclei would carry 17.4% fewer total reads per genome (2^−0.276 = 0.826). Gains moving into the top percentile make that assumption arbitrary, not false. The evidence against x = −0.276 is indirect:
   - within-date E. coli gives +0.225, but this is per reaction and confounded by uneven lysis;
   - an unquantified blot showing "little change".

   Suggested wording: "the percentile scale is equivalent to asserting a 17% lower total per genome in mutants; no measurement supports that, and the indirect evidence points the other way."
3. *A point the review leaves out, which strengthens NL1.* Parmar 2025 introduces the method "to account for slight differences in sequencing depth". It validates it by comparing "replicates that were sequenced at drastically different depths" (S1F/S1G). The method was designed and validated as a depth correction. Cole's lysis rationale was added later and was never part of its validation.
4. *"Conceptual model" is too strong.* Parmar says "conceptually similar", and Bonhoure's own method is a spike-in procedure (SAP). The Bonhoure warning concerns methods "that include a quantile normalization step". Extending it to scaling at a single quantile is an inference. The inference is sound, because equalizing one quantile removes any uniform rescaling of peaks, but it should be labelled as an inference.

The severity of major is appropriate, because the finding changes how the lab's stated justification should be read. No number changes.

### NL2 (minor). Background-anchored methods assume what O5 left open. Verdict: confirmed; effect larger than stated

**Sources:**
- DiffBind 3.16.0 vignette, lines 1806–1811 and 1820: enrichment is "expected to occur over relatively narrow intervals (roughly between 100bp and 600bp)", the default bin is 15,000 bp, and "Any differences seen should be technical rather than biological".
- csaw (Lun & Smyth 2016): 10 kbp bins; "TMM normalization with binned counts is more appropriate when global changes in binding are expected".
- Ambani v1 and v2 (bioRxiv versions dated 2026-05-25 and 2026-10-22) both say background normalization "may be more susceptible to differences in overall distribution of a protein with very promiscuous binding, violating the assumptions that most bins (without detected peaks) only contain background reads". The authors thus state NL2's caveat themselves. The review attributes the caveat to its own reasoning and should cite them.
- Targets: CTCF, BRG1 and ER, with no histone mark; the grep for "H3K" or "histone mark" found 0 matches in both versions. BRG1 is a SWI/SNF ATPase rather than a transcription factor, so "non-histone chromatin proteins" is more accurate.
- The README's 1 kb bins and "not recommended … without any biological evidences like Western Blotting" are confirmed.
- de Mello 2024 reports a centromere bias.

**Empirical check, new.** Background-bin scale on the 12 adult H2AK119ub libraries:

| Bins | Statistic | Implied x by date: 2023-09-27, 2024-01-03, 2024-07-25, 2025-05-14 | Mean |
|---|---|---|---:|
| 15 kb | RLE (DESeq2-style) | +0.216, +0.266, +0.191, +0.159 | **+0.208** |
| 15 kb | TMM (edgeR-style) | +0.265, +0.289, +0.211, +0.185 | **+0.238** |
| 15 kb | −median bin log2 share change | +0.270, +0.295, +0.234, +0.209 | +0.252 |
| 10 kb | RLE / TMM | — | +0.219 / +0.248 |

- Every mutant library has a higher log2(depth/size factor) than every control: 23.84–23.93 against 23.62–23.75. Ctrl3, the Cre-positive Bap1-intact control, falls with the controls.
- The background-bin scale therefore asserts about 16–18% more total reads per genome in mutants. That is +0.48 to +0.51 log2 relative to the lab's percentile scale, and close to the within-date E. coli value (+0.225), which may be coincidence.
- **Independent agreement.** The sibling unit `norm_compare` ([adult_offsets_wide.tsv](../../norm_compare/results/adult_offsets_wide.tsv)) reports M5 median-of-ratios on 10 kb bins of +0.227, +0.276, +0.199 and +0.166 by date. My 10 kb RLE gives +0.230, +0.281, +0.202 and +0.165. Its M4a TMM on 10 kb bins (+0.248, +0.235, +0.211, +0.190) is close to my TMM (+0.274, +0.301, +0.223, +0.193). The small differences reflect trimming and weighting choices.

**Consequences on this scale** (mean over dates, RLE to TMM; per-date values are in [recompute_numbers.log](logs/recompute_numbers.log), block 3b):

| Class | Per-genome change, background-bin scale | Lab scale |
|---|---:|---:|
| H3K27me3-only domains | +0.04 to +0.07 (RLE by date: +0.11, +0.02, +0.03, +0.01) | −0.44 |
| Quiet chromatin | +0.04 to +0.07 | −0.44 |
| DiffBind-lost peaks | −0.27 to −0.30 | −0.79 |
| Active sites | +0.54 to +0.57 | +0.05 |

The background-bin scale pins quiet chromatin near 0 almost by construction, because the median bin is unmarked chromatin. Domains then follow quiet chromatin, because O1 found domains minus quiet ≈ 0 at the class level. So this shows how much the scale choice moves the domain claim, from −0.44 to about 0. It says nothing new about domains themselves.

**Limits of this check.** It is not DiffBind's exact count: I used unique MAPQ≥30 fragment midpoints on readable bins, whereas DiffBind counts all BAM reads on chromosomes with peaks. Note also that `background=TRUE` with the default LIB normalization reproduces full-library scaling; only the RLE, TMM or NATIVE options on bins give this scale.

**Severity.** Minor is right for a caution. It should become major if any unit (for example `norm_compare`) proposes a background-bin, greenlist or BASIN scale as the primary scale, because that choice moves the domain change from clearly negative (−0.44 on the lab scale, −0.17 on depth) to about 0.

**BASIN v1, full text, retrieved on the second attempt.** BASIN v1 provides "a universal Drosophila melanogaster dm6 panel" and was validated on Set2Δ H3K36me3 loss and a ">100-fold cell-input titration". It also reports that BASIN "preserved expected H3K9me3 differences even when target signal overlapped anchor regions", using upper-tail trimming. That last point slightly softens the review's caution about anchors that carry H2AK119ub. The check is still worth making for a pervasive mark.

### NL3 (minor). State class claims as functions of x. Verdict: partly confirmed

**Recomputed shares** (mean of four dates, from the O1 table):

| Class | Share change | Per date |
|---|---:|---|
| Gained peaks | +0.7111 | 0.718, 0.799, 0.651, 0.676 |
| Active sites | +0.3296 | 0.153, 0.515, 0.368, 0.282 |
| H3K27me3-only domains | −0.1646 | −0.102, −0.245, −0.161, −0.150 |
| Lost peaks | −0.5118 | −0.514, −0.550, −0.440, −0.544 |

The break-even values (−0.711, −0.330, +0.165, +0.512) and every cell of the review's §5 R2 table reproduce to ±0.006: lab +0.435, +0.054, −0.441, −0.788; E. coli +0.936, +0.555, +0.060, −0.287; ESC +1.296, +0.915, +0.420, +0.073.

The same point can now be made with standard scales instead of hypothetical x values. The domain change is clearly negative on the lab scale (−0.44) and on the depth scale (−0.17), and about 0 on the background-bin scale (+0.01 to +0.11 by date).

**Corrections:**
1. *ESC-size column.* x is total *reads* per genome (signal plus untargeted background). An epitope-level fold change F maps to x = log2(F(1−b)+b) if untargeted background per genome stays constant.

   | Fold change F | x at b = 0 | b = 0.4 | b = 0.5 | b = 0.6 |
   |---:|---:|---:|---:|---:|
   | 1.5 | 0.585 | 0.379 | 0.322 | 0.263 |
   | 2 | 1.000 | 0.678 | 0.585 | 0.485 |

   DiffBind-lost peaks stop falling per genome only if x ≥ 0.512, which requires b ≤ 0.15 at F = 1.5 or b ≤ 0.57 at F = 2. O4 gives only an upper bound of 0.4–0.6 on b, and the cerebellar IgG tracks are close to territory-shaped. "At an ESC-sized global gain, even DiffBind-lost peaks stop falling per genome" should therefore be conditioned on a small background fraction or on F near 2. The Kolovos threefold rise (x = +1.58) would still make every class rise for any b ≤ 0.6, because x ≥ 0.85.
2. *Lab-scale sign of active sites.* The claim that active sites "keep their sign" from the lab scale to +0.53 holds for the four-date mean (+0.054). It fails on 2023-09-27, where active is 0.153 and the lab offset is −0.299, giving −0.146. It holds on the other three dates (+0.08, +0.20, +0.08).

### NL4 (minor). DiffBind calls on the depth scale, tracks on the percentile scale. Verdict: confirmed

- **DiffBind defaults, printed from the installed 3.16.0 package.**
  - `dba()` config `AnalysisMethod = DBA_DESEQ2`.
  - `dba.normalize(normalize = DBA_NORM_DEFAULT, library = DBA_LIBSIZE_DEFAULT, background = FALSE, spikein = FALSE)`.
  - In `pv.normalize`, `normalize == default` with DESeq2 and a library method other than reads-in-peaks resolves to `PV_NORM_LIB`, and `libSizes == full` uses `pv$class[PV_READS, ]`, the total reads in each BAM.
  - The vignette's line 1781 agrees.
- **Lab scripts.** The eight scripts in `/data2/rs_256/workdir/DPA/` and `diffbind.R` and `diffbind_peaklist.R` in the repo call `dba.analyze(dbObj)` with no `dba.normalize`.
- **Wording correction.** `repos/…/DPA/diffbind_peaklist_edgeR.R` does call `dba.normalize(method = DBA_NORM_TMM, library = DBA_LIBSIZE_FULL, normalize = DBA_NORM_NATIVE)` with edgeR, which lab_trace §4 records as unused. "The lab's DiffBind scripts never call dba.normalize" should say "the scripts that produced the adult H2AK119ub outputs do not". The version is inferred, not recorded.
- **Depth definitions.** "Full library" counts all reads in the BAM, including duplicates and non-autosomal reads. The Opus shares use unique MAPQ≥30 autosomal fragments. lab_trace found the two definitions give almost the same percentile offset (+0.273 against +0.275), so the difference does not change the finding.

### NL5 and NL6 (notes)

These were not formally tested. Their supporting sources were confirmed:
- Hu 2015: N<sub>C</sub>/N<sub>X</sub> = W<sub>C</sub>/W<sub>X</sub> from non-IP aliquots.
- Fursova 2021: matched inputs at 10% of the ChIP reaction; a genomic DNA aliquot "to quantitate the consistency of spike-in cell mixing" for cnRNA-seq; and also 50 ng of genomic DNA "to determine the exact spike-in ratio" in cATAC-seq. That last item is further precedent the review does not mention.
- Patel 2024: the input can "directly measure the sample/spike-in chromatin ratio".
- Meers 2019: carry-over E. coli DNA "is cleaved to small mappable fragments that are released during digestion", and stays proportional to the yeast spike "despite varying human cell numbers over two orders of magnitude".
- Skene 2018 abstract: "the vast majority of DNA is left behind".

One imprecision in NL5 and §6 E:
- The required "SD ≤ 0.10" (recomputed 0.096; d = 1.435 for 6 pairs, 80% power, two-sided α = 0.05) is the SD of a *within-date difference*.
- The per-reaction equivalent is 0.068.
- The observed 0.38 is a per-reaction duplicate SD, so it should be compared with 0.068.

The conclusion that current precision is inadequate only becomes stronger.

## Sources opened independently

| Source | DOI and year check | Claim used in the review | Found |
|---|---|---|---|
| Bonhoure 2014, Genome Res | 10.1101/gr.168260.113, 2014 ✓ | quantile-step methods "may miss uniform genome-wide increases or decreases" | yes (abstract) |
| Parmar 2025, PLoS Genet | 10.1371/journal.pgen.1011843, 2025 ✓ | percentile method "conceptually similar to … ChIPseq [61]" (Bonhoure); local maxima, 272/271 blacklist; K-MetStat used for antibody specificity; purpose and validation concern depth only | yes |
| Patel 2024, Nat Biotechnol | 10.1038/s41587-024-02377-y, 2024 ✓ | library-prep normalization; "does not account for variation from antibody efficiency"; 1.4-fold median, 12.4-fold extreme; 27 of 53; ratio "identical between conditions" assumed; input "directly measure[s]" the ratio | yes |
| Skene & Henikoff 2017, eLife | 10.7554/eLife.21856, 2017 ✓ | 1 ng fly DNA after cleavage; "proportional to the starting cell number" | yes |
| Fursova 2021, Genes Dev | 10.1101/gad.347005.120, 2021 ✓ | "largely uniform"; "∼1.5-fold to twofold"; matched inputs 10%; gDNA aliquot for cnRNA-seq | yes |
| Kolovos 2020, Genome Res | 10.1101/gr.261016.120, 2020 ✓ | ArgC + MS, "approximately threefold" | yes |
| Meers 2019, eLife | 10.7554/eLife.46314, 2019 ✓ | R² 0.96–0.99 "same batch of pAG/MNase"; cleaved during digestion; total-DNA protocol | yes |
| Lun & Smyth 2016, NAR | 10.1093/nar/gkv1191, 2016 ✓ | 10 kbp bins; "more appropriate when global changes in binding are expected" | yes |
| Lovén 2012, Cell | 10.1016/j.cell.2012.10.012, 2012 ✓ | "equalizing values that are actually different" | yes |
| Egan 2016, PLoS One | 10.1371/journal.pone.0166438, 2016 ✓ | methods "assume invariance in the signal to noise ratio, the background signal level, or the height of shared peaks"; fly chromatin + H2Av | yes |
| Hu 2015, NAR | 10.1093/nar/gkv670, 2015 ✓ | W<sub>C</sub>/W<sub>X</sub> from WCE aliquots | yes |
| Colando 2025, Brief Bioinform | 10.1093/bib/bbaf431, 2025 ✓ | "roughly half of the called peaks" DB under every method | yes (their own analyses concern TFs) |
| de Mello 2024, Brief Bioinform | 10.1093/bib/bbad538, 2024 ✓ | centromere bias | yes |
| Skene 2018, Nat Protoc | 10.1038/nprot.2018.015, 2018 ✓ | "the vast majority of DNA is left behind" | yes (abstract) |
| DiffBind 3.16.0 vignette | installed package | default full library size; 100–600 bp; 15,000 bp; RiP caution | yes |
| GNOMES v1 (bioRxiv) | 10.64898/2026.04.16.718722, 2026 ✓ | ref 11 = Parmar 2025; P12/P21 H3K27me3 ChIP-seq only; no known-shift validation | yes |
| Ambani v1 and v2 (bioRxiv) | 10.64898/2026.05.24.727463, 2026 ✓ | v1 "library size or (ii) background … most robust", "spike-in … least reliable"; v2 "data driven methods", "variable performance", "orthogonal assays"; CTCF, BRG1, ER; 20,000 S2 cells | yes, plus the uncited "promiscuous binding" caveat |
| CST blog | web page | "can't correct for differences in starting cell number…"; carry-over "varies from lot to lot"; ratio kept "as consistent as possible" | yes |
| ChIPseqSpikeInFree README | GitHub | Western blot advice | yes |
| BASIN v1 (bioRxiv) | 10.64898/2026.11.21.768281, 2026 ✓ | anchors "rises as specific signal falls"; dm6 panel only; Set2 H3K36me3 loss; >100-fold titration; CODA | yes (v1 full text). v2 posted 2026-12-16; its full text was refused (HTTP 429), but the v2 abstract repeats the sentence |
| Jin 2020, Orlando 2014, Patel 2026 | metadata only ✓ | — | Jin's PMC record gives front matter only, consistent with tier A |
| Chen 2015, Mol Cell Biol | 10.1128/MCB.00970-14 | listed as "(2015)", vol 36(5) | Crossref print and issue 2016-03; Europe PMC pubYear 2015 (online). Cite as 2016 |

## Proposed corrections and register entries for primary Opus

1. **review.md §1 point 2 and the §3 percentile row.** Replace "top 1% of local maxima" with "99th percentile of all non-zero 50 bp bins (the script used for the adult tracks; the Parmar Methods describe local maxima)".
2. **review.md and the NL1 summary.** Replace "Bap1 gains violate that assumption" with "equals asserting 17% fewer total reads per genome in mutants (x = −0.276); untested, and indirect evidence points the other way". Also add that Parmar 2025 designed and validated the method as a correction for sequencing depth (S1F/S1G).
3. **NL2.** Cite Ambani's own "promiscuous binding" caveat. Add the empirical background-bin scale: x = +0.21 (RLE) and +0.24 (TMM) at 15 kb, positive on all four dates, matching `norm_compare` M4a and M5. Under it, H3K27me3-only domains change by about 0 per genome.
4. **NL3 and the §5 R2 ESC column.** Condition the claim on background, using x = log2(F(1−b)+b). Lost peaks stop falling at F = 1.5 only if b ≤ 0.15. Note that active sites are negative on the lab scale on 2023-09-27.
5. **NL4.** Change "never call dba.normalize" to "the scripts behind the adult H2AK119ub outputs do not call dba.normalize (an unused edgeR variant does)".
6. **Minor fixes.** Chen et al. should be 2016. Note that BASIN has a v2. Label "SD ≤ 0.10" as the SD of a within-date difference (per reaction ≈0.07).
7. **Proposed register entry NLV1** (exploratory, post hoc; a cross-check of `norm_compare` M4a and M5, not a new finding). The background-bin normalization that DiffBind and csaw offer as the remedy for global changes implies x ≈ +0.21 to +0.24 for adult H2AK119ub, on all four dates. The lab's percentile scale implies −0.28. The two standard scales differ by about 0.5 log2.
   - They place the per-genome change at H3K27me3-only domains at −0.44 and about 0 respectively. The latter is close to 0 largely by construction, because the median bin is quiet chromatin.
   - The choice of normalization therefore decides whether a domain loss is reported.
   - Evidence: [results/background_bins.tsv](results/background_bins.tsv).

## Limitations

- The background-bin computation approximates DiffBind and csaw. It uses fragment midpoints, unique MAPQ≥30 reads and readable bins on the lab's hard-masked reference, and excludes the Cre regions. DiffBind would count all reads in the BAM. The four collection dates are the replication units (n = 4), so the date range is reported rather than an interval.
- I checked 24 of the 54 references: 20 at text level and 4 at metadata level. The remaining 30 rest on the unit's logs.
- The `parmar_method` unit was still a draft when I checked it, so I could not confirm from it which script produced the published 1J/1M panels. The script attribution in NL1 correction 1 rests on lab_trace.
