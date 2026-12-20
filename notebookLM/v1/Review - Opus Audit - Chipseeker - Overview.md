# Review - Opus Audit - Chipseeker - Overview

Source file: reviews/opus_audit/chipseeker/README.md
# W3-10: ChIPseeker annotation panels 1D, 2D, 3C, S3D and S6D

Delegate audit for primary Opus. Written 2026-12-19, 19:30–20:25 UTC. Read-only on lab files. All code, logs and tables are in this folder. Scratch is in `/data2/codex/work/scratch/opus_audit/chipseeker/`.

## Bottom line

1. **The lab's annotation reproduces exactly.** I reran ChIPseeker on the lab's own 401 bp summit windows (ChIPseeker 1.42.1, TxDb.Mmusculus.UCSC.mm10.knownGene 3.10.0).
   - All seven November 2026 workbooks agree with the lab's `annotation` column on 100% of rows, down to the exon and intron numbers. That holds only with `tssRegion = c(-1000, 1000)`; with the ChIPseeker default of ±3 kb, 92–93% of rows agree ([reproduction.tsv](results/reproduction.tsv)).
   - The workbooks therefore call a promoter at ±1 kb. For the drawn panels this is inferred, not proven, because no artwork or plot script was found.
   - The Methods do not state the window, and the coverage matrix assumed the ±3 kb default.
2. **The `select='first'` summit matching does not matter for the CUT&RUN panels.** At most 7 of about 18,000–41,000 rows per mark have a summit window centred outside their own peak. For ATAC (S6D) the matching is wrong for 5.9% of rows (4,494 of 75,658; 3,896 off-peak centres plus merged windows), but every S6D share moves by 1.2 points or less when those rows are repaired or dropped.
3. **Most category statements hold against all tested peaks. Two need qualifying:**
   - **1D, "promoters were more commonly depleted of H2Aub" (minor, wording).** As a relative statement this holds against all tested peaks, in both DiffBind generations and every geometry:
     - 14.5% of promoter peaks are down, against 11.8% of other peaks (OR 1.27, log OR 0.24 [0.15, 0.33]). The log OR ranges from 0.20 to 0.47.
     - Losses have a higher promoter share than gains: +6.6 points [4.4, 8.9].

     Three things weaken a literal reading:
     - Promoter H2Aub peaks were still gained more often than lost on DiffBind's scale (2,760 against 1,177; mean Fold +0.134 [0.075, 0.193]). This count depends on the global scale.
     - The promoter excess of losses over unchanged peaks is small and depends on the specification: +1.7 [0.2, 3.2]; +0.9 [−0.7, 2.4] at the peak midpoint; up to +5.1 on full peaks; null after adjusting for width.
     - Most of the relative effect is gains avoiding promoters: 16.5% against 21.4% of unchanged peaks.
   - **S6D, "regions with increased accessibility were more likely to fall within promoters" (major, but only for called peaks).**
     - The sentence holds against losses (24.1% against 10.0%).
     - It also holds on the unthresholded Fold. Promoters have the highest mean ATAC Fold (+0.140) and the fewest negative Folds (20.0%).
     - It fails for the share of called gains measured against unchanged peaks. Gains are less promoter-rich (24.1% against 28.9%, −4.8 [−6.5, −3.1]; up log OR at promoters −0.19 [−0.28, −0.10]) and enriched at distal intergenic sites (+5.9 [4.5, 7.3]).
     - This is generation B only; there is no generation A ATAC table.
4. **3C wording overstates two comparisons (minor).**
   - Adult H3K27me3 losses are not "similarly distributed to invariant regions". They keep an intron excess of +9.2 points (5.3 to 13.1). Their distance from unchanged peaks (total variation 0.092) is larger than that of the gains (0.048), although it is half the P12 value (0.206).
   - "Downregulated regions in the late cerebellum were distributed quite differently from those in the early cerebellum" rests mainly on the promoter share rising from 4.4% to 12.0%.
5. **Nothing changes sign.** Across full peaks, midpoint windows, the ±3 kb window, autosomes only, a priority-free GENCODE vM25 annotation and the older `summits=200` DiffBind runs, no class contrast that was resolved under the lab's specification reverses sign. A few small contrasts lose resolution ([robustness_changes.tsv](results/robustness_changes.tsv)).

## Claims and where they come from

Manuscript `repos/astra-sources/research/bap1-paper.md`:

- **1D (line 120):** "H2Aub overabundance was most common within intronic, and especially distal intergenic, sites … while promoters were more commonly depleted of H2Aub."
- **2D, S3D (line 136):** "At both ages, regions exhibiting significant reductions in H3K27ac were much more likely to reside within distal intergenic loci, whereas regions with increased or invariant H3K27ac were much more likely to reside within promoters or introns."
- **3C (line 144):** the early H3K27me3 gains are promoter-biased and the early losses intronic or intergenic. Adult losses "became similarly distributed to invariant regions". Adult and early losses are "distributed quite differently". Gains "lost most of their promoter representation by adulthood while gaining distal intergenic representation".
- **S6D (line 156):** "regions with increased accessibility were more likely to fall within promoters, whereas regions with decreased accessibility were more likely to reside within intronic and intergenic regions."
- **Methods (lines 493–495):** DiffBind with `summits=TRUE`, then a `dba.count(summits=200)` recount, matching by `findOverlaps`, then `annotatePeak` from ChIPseeker "v.1.4" with TxDb knownGene 3.10.

## Inputs

[inputs_inventory.tsv](results/inputs_inventory.tsv) records the path, sha256, row count and up/down count for each input.

- **Generation B: the annotated workbooks.** These are `/data2/rs_256/hic/cool/paper/reference/diffbind/fullpeak_diffbind/{adult,P12}_*_annotated.xlsx`, dated Nov 1, 2026. The Output sheet holds every tested peak, with the full peak in `Peak_*`, the 401 bp summit window in `seqnames/start/end`, and the ChIPseeker columns. Row counts:

  | Assay | Tested | Up | Down |
  |---|---:|---:|---:|
  | Adult H2AK119ub | 41,371 | 16,710 | 5,095 |
  | Adult H3K27ac | 25,664 | 5,076 | 6,706 |
  | Adult H3K27me3 | 18,321 | 2,293 | 4,810 |
  | Adult ATAC | 75,658 | 9,262 | 4,159 |
  | P12 H2AK119ub | 39,315 | 2,567 | 270 |
  | P12 H3K27ac | 29,280 | 1,703 | 5,013 |
  | P12 H3K27me3 | 25,872 | 3,192 | 7,144 |

  The lab's Upregulated and Downregulated sheets equal FDR < 0.05 split by the sign of Fold. These numbers match the `fullpeak_summits` BEDs in `Func_annotation_v2/.../{adult,P12}_DPA/`.
- **Generation B: the complete adult text exports.** These are `repos/mariner_hi-c/peaks/diffbind/*_diffbind_results_summit_appended_ap.txt`. Rows without a summit are missing from the workbooks: 21 for H2AK119ub (5 up, 2 down), 5 for H3K27ac, 3 for H3K27me3 and 209 for ATAC (1 up). That is negligible.
- **Generation A: the older DiffBind default runs** (`summits=200`, 401 bp windows; July/May/Aug 2025). They are in `DPA/fin_forfigures/{H2AK119ub_adult_BAP1_v2,_v3,H3K27ac_adult_BAP1,H3K27me3_adult_BAP1}` and `DPA/early/{K27ac_P12_08052025,H3K27ac_early_BAP1,K27me3_P12_08052025_CT,K119ub_P12_08052025}`. They have no annotation columns. I annotated them as a sensitivity check.
  - The text "slightly more H3K27me3 peak regions were significantly downregulated than upregulated" matches generation A (adult 1,563 down against 1,373 up). Generation B has 4,810 against 2,293.
  - The ATAC text figures (">13,000 of >75,000; 12% up, 6% down") match generation B.
  - Which generation fed each drawn panel is left to the `diffbind_runs` unit (W3-02).
  - No generation A ATAC table exists on EC2.

## What I checked

- **Code.** [extract.py](code/extract.py) reads the inputs. [summit_qc.py](code/summit_qc.py) checks the summit matching. [make_regions.py](code/make_regions.py) builds the region sets. [annotate.R](code/annotate.R) runs ChIPseeker. [stats.py](code/stats.py) computes fractions and contrasts. [claims.py](code/claims.py) builds the claim tables. [tv.py](code/tv.py) computes total-variation distances. [robustness.py](code/robustness.py) compares specifications. [gencode_check.py](code/gencode_check.py) runs the independent annotation.
- **Logs.** [commands.txt](logs/commands.txt) lists every command with its UTC time. Each script has a log in [logs/](logs/), including failed first attempts (a column-name clash, a chrM interval starting at 0, and a bioframe index dtype). The full ChIPseeker command is in [annotate.cmd](logs/annotate.cmd). `sessionInfo()` is at the end of [annotate.log](logs/annotate.log): R 4.4.2, ChIPseeker 1.42.1, TxDb 3.10.0, in the private `mariner_env`.
- **Region geometries.** Coordinates are kept 1-based inclusive, as DiffBind wrote them.
  - `lab_summit`: the lab's window.
  - `summit_1to1`: the lab window if it is a 401 bp window centred inside its own peak, otherwise the peak-midpoint window.
  - `midpoint401`: the peak-midpoint window for every row.
  - `fullpeak`: the whole peak.
  - `window401`: the generation A test window.
  - Each geometry was annotated at ±1 kb and at ±3 kb.
- **Units and intervals.**
  - The statistics count tested peaks, not animals.
  - Shares carry Wilson intervals.
  - Contrasts carry leave-one-chromosome-out jackknife intervals over chr1–19 and chrX. Neighbouring peaks are not independent.
  - Autosome-only results are given as a sensitivity check. chrX holds 1.5% of H2AK119ub losses (78 of 5,095).
- **Tested background.** For each category the tables report:
  - the share among up, down, unchanged and all peaks;
  - the differences down − unchanged, up − unchanged and down − up;
  - P(down | category) and P(up | category);
  - the log odds of a class inside the category against outside it;
  - the unthresholded mean Fold by category.
- **Width.** Full peaks put more of their length near promoters and exons simply by being wide. I added a logistic model, promoter ~ class + log10(width) + log10(width)², with chromosome-clustered errors ([width_adjusted.tsv](results/width_adjusted.tsv), [peak_widths.tsv](results/peak_widths.tsv)).
- **Independent annotation.** I used bioframe with GENCODE vM25 and no priority rules. The flags were: any transcript TSS within 1 kb of the window, overlap with any gene, and neither ([gencode_vM25_check.tsv](results/gencode_vM25_check.tsv)).

## Results

The tables use generation B, the lab's summit windows, ±1 kb and chr1–19 plus chrX unless stated. The full grid is in [fractions_coarse.tsv.gz](results/fractions_coarse.tsv.gz), [fractions_fine.tsv.gz](results/fractions_fine.tsv.gz), [contrasts.tsv.gz](results/contrasts.tsv.gz), [claims_table.tsv](results/claims_table.tsv) and [fold_by_category.tsv](results/fold_by_category.tsv).

### 1D, adult H2AK119ub: 16,710 up, 5,086 down, 19,557 unchanged

| Category | Up | Down | Unchanged | Down − unchanged | Up − unchanged |
|---|---|---|---|---|---|
| Promoter (±1 kb) | 2,760 (16.5%) | 1,177 (23.1%) | 4,194 (21.4%) | +1.7 [0.2, 3.2] | −4.9 [−6.7, −3.1] |
| Exon/UTR | 1,035 (6.2%) | 761 (15.0%) | 2,062 (10.5%) | +4.4 [2.8, 6.0] | −4.3 [−4.9, −3.8] |
| Intron | 6,604 (39.5%) | 2,042 (40.1%) | 7,996 (40.9%) | −0.7 [−3.1, 1.6] | −1.4 [−3.4, 0.7] |
| Distal intergenic and downstream | 6,311 (37.8%) | 1,106 (21.7%) | 5,305 (27.1%) | −5.4 [−7.9, −2.9] | +10.6 [8.2, 13.1] |

**Gains.** These are "most common" in introns (39.5%) only because introns hold about 40% of every class. Introns are not enriched among gains. Distal intergenic sites are clearly enriched among gains.

**Promoters among all tested peaks.**
- 14.5% of promoter peaks are down and 33.9% are up, against 12.3% and 40.4% of all peaks.
- The odds of a loss are higher inside promoters: OR 1.27 (log OR 0.24, interval 0.15 to 0.33). Most of that comes from gains being depleted at promoters.
- On DiffBind's scale the mean Fold is positive in every category: distal +0.332, intron +0.207, promoter +0.134 [0.075, 0.193], exon/UTR +0.050. Of promoter peaks, 41.9% have Fold < 0.

**How robust the promoter excess among losses is (+1.7 points against unchanged peaks):**
- peak-midpoint windows: +0.9 [−0.7, 2.4];
- GENCODE TSS ±1 kb, no priority rules: +1.4 [−0.3, 3.0];
- ±3 kb: +4.4 [2.6, 6.2];
- full peaks: +5.1 [3.3, 6.8];
- adjusted for width: OR 0.96 [0.88, 1.04] on summits and 1.05 [0.97, 1.15] on full peaks. Losses are wider (median 2,634 bp against 2,301 bp).
- Generation A v2: 27.0% against 22.4% (+4.6 [3.0, 6.2]). Promoter peaks there are still up more often than down: 1,127 against 440.

The depletion of promoters among gains survives every specification. It is −4.9 points on the lab's windows, with a width-adjusted OR of 0.72 [0.64, 0.81]. Losses also show a consistent exon/UTR excess (+4.4) and a distal deficit (−5.4).

**Verdict: holds as a relative statement, in both generations.** Measured against all other tested peaks (up plus unchanged), promoter peaks are more often lost:

| Specification | log OR for a loss at promoters |
|---|---|
| Lab summit windows | 0.24 [0.15, 0.33] |
| Midpoint windows | 0.20 [0.11, 0.29] |
| Full peaks | 0.41 [0.32, 0.50] |
| ±3 kb window | 0.37 |
| Generation A v2 | 0.42 [0.34, 0.51] |
| Generation A v3 | 0.28 [0.16, 0.40] |

The literal reading, more losses than gains at promoters, fails on DiffBind's library-size scale. The excess over unchanged peaks alone is small and depends on the specification. This is a wording issue.

### 2D and S3D, H3K27ac

**Adult (5,076 up, 6,706 down, 13,865 unchanged).**
- Distal intergenic: down 24.1%, up 3.7%, unchanged 5.2%; down − unchanged +18.9 [17.2, 20.5]. 63.9% of distal H3K27ac peaks are losses. **Strongly supported.**
- Promoter: up 22.3%, unchanged 49.4%, down 16.3%.
- Intron: up 61.2%, down 50.6%, unchanged 37.7%.
- Promoter plus intron combined: up 83.5%, unchanged 87.1%, down 66.9%. The combined statement holds. Taken separately, unchanged peaks are less intronic than losses (−12.9 points).

**P12 (1,703 up, 5,012 down, 22,548 unchanged).**
- Distal: down 37.6%, unchanged 13.0%, up 7.2%. **Supported.**
- Promoter plus intron: up 78.3%, unchanged 78.1%, down 55.2%.
- At ±1 kb, gains are not more promoter-rich than losses (15.1% against 13.5%, +1.7 [−1.2, 4.6]).
- Generation A: +6.4 points (August run) and +23.0 points (May run). The up-versus-down promoter contrast at P12 depends on the run and the window. The combined claim does not.

### 3C, H3K27me3

**P12 (3,192 up, 7,144 down, 15,521 unchanged). Supported in both generations.**
- Gains are promoter-rich: 31.3% against 21.5% of unchanged peaks (+9.8 [7.3, 12.4]). Generation A: 32.9% against 18.0%.
- Losses are intronic: 45.7% against 30.9% (+14.8 [10.2, 19.4]). Generation A: +14.0.
- Losses are intergenic: 42.9% against 37.1% (+5.8 [1.0, 10.7]). Generation A: +3.5 [−3.4, 10.4], not resolved.
- Losses are promoter-poor: 4.4%.

**Adult (2,293 up, 4,810 down, 11,217 unchanged). "Similarly distributed to invariant" is overstated.**

| Comparison | Promoter | Intron | Distal |
|---|---|---|---|
| Down − unchanged | −5.7 [−7.6, −3.8] | +9.2 [5.3, 13.1] | −2.3 [−6.4, 1.8] |
| Generation A | −1.9 | +9.6 | −7.2 |

Total-variation distance from unchanged peaks ([tv_distance.tsv](results/tv_distance.tsv)):

| Class | Adult | P12 |
|---|---|---|
| Down | 0.092 [0.053, 0.131] | 0.206 [0.185, 0.228] |
| Up | 0.048 [0.025, 0.071] | 0.098 [0.073, 0.124] |

Generation A gives 0.096 for adult down and 0.175 for P12 down. Adult losses moved halfway toward unchanged peaks. Adult gains are the class closest to unchanged peaks.

**Across ages** (adult minus P12 share; [h3k27me3_cross_age.tsv](results/h3k27me3_cross_age.tsv)):

| Class | Promoter | Distal | Intron |
|---|---|---|---|
| Up | −17.5 [−20.8, −14.1] | +11.1 [5.7, 16.4] | +8.8 [5.4, 12.3] |
| Down | +7.6 [6.2, 9.1] | −4.3 [−11.2, 2.6] | −3.8 [−10.5, 2.8] |

- **Gains** go from 31.3% to 13.8% promoter, while unchanged peaks moved only −3.8 and +3.9 points. Generation A: −19.0 and +11.7. **Supported.**
- **Losses** differ across ages mainly through the promoter share, from 4.4% to 12.0%. Generation A: +11.5 promoter and −8.1 [−16.8, 0.5] distal. "Quite differently" is a strong word for a change concentrated in one category.

### S6D, adult ATAC (9,262 up, 4,159 down, 62,214 unchanged)

| Category | Up | Down | Unchanged | Up − unchanged | Down − unchanged |
|---|---|---|---|---|---|
| Promoter | 24.1% | 10.0% | 28.9% | −4.8 [−6.5, −3.1] | −18.9 [−20.2, −17.7] |
| Intron | 37.4% | 45.7% | 38.8% | −1.5 [−3.3, 0.4] | +6.9 [4.3, 9.4] |
| Distal | 28.6% | 32.9% | 22.7% | +5.9 [4.5, 7.3] | +10.2 [7.1, 13.2] |

**Called peaks.** Measured against all tested peaks, called gains under-represent promoters.
- P(up | promoter) is 10.8%, against 12.2% of all peaks; up log OR at promoters −0.19 [−0.28, −0.10].
- The GENCODE flag agrees: 27.5% against 32.1%.
- Repairing the 4,494 mismatched summit rows gives up promoter 24.0% against 28.9%. Dropping them gives 22.9% against 28.1%.

**Unthresholded Fold.** This points the other way.
- Mean ATAC Fold is positive in every category, from +0.092 to +0.140.
- Promoters have the highest mean (+0.140 [0.130, 0.151]) and the smallest negative fraction (20.0% of 20,638).
- Many promoter peaks shift up a little without reaching a call.

**Verdict (generation B only).** The sentence holds against losses and on unthresholded Fold. It fails as a statement about the share of called gains measured against unchanged peaks.

### Full peaks against summits

On full peaks (generation B, ±1 kb, chr1–19 plus chrX), class shares in percent (up / down / unchanged):

| Panel | Promoter | Intron | Distal intergenic and downstream |
|---|---|---|---|
| 1D adult H2AK119ub | 20.3 / 32.4 / 27.3 | 31.5 / 25.7 / 30.1 | 35.7 / 18.9 / 25.1 |
| 2D adult H3K27ac | 27.6 / 20.1 / 53.9 | 47.7 / 41.4 / 29.7 | 3.1 / 22.6 / 4.3 |
| S3D P12 H3K27ac | 21.4 / 15.9 / 45.5 | 49.7 / 34.8 / 29.0 | 6.2 / 36.2 / 11.9 |
| 3C P12 H3K27me3 | 36.0 / 6.1 / 26.0 | 20.8 / 39.6 / 24.9 | 29.4 / 41.8 / 35.2 |
| 3C adult H3K27me3 | 18.2 / 16.6 / 23.5 | 27.6 / 32.2 / 24.4 | 40.3 / 36.6 / 38.3 |
| S6D adult ATAC | 23.8 / 9.7 / 28.6 | 38.3 / 46.9 / 40.1 | 28.8 / 32.9 / 22.9 |

Full peaks raise the promoter and exon shares of the broad marks. For adult H2AK119ub the promoter share of all tested peaks is 25.1% on full peaks against 19.7% on summits. Across 84 class contrasts, none resolved under the lab's specification reverses sign under any alternative. The ones that lose resolution are small exon/UTR and intron contrasts, ATAC down-versus-up distal (+4.2 [0.2, 8.2]), and the 1D down-versus-unchanged promoter excess ([robustness_changes.tsv](results/robustness_changes.tsv)). The width-adjusted odds ratios for the large contrasts barely move: H3K27ac distal losses OR 6.0–6.7, H3K27me3 P12 gain promoters 1.8–1.9, ATAC loss promoters 0.25.

## Limitations

- **Artwork and plotting code.** I found no artwork for 1D, 2D, 3C, S3D or S6D, and no `annotatePeak` or `plotAnnoBar` script for the histone manuscript, on EC2.
  - A targeted grep of `/data2/rs_256` found `annotatePeak` only in the Hi-C and biomodal scripts.
  - A wider grep across `/data2/rs_256/workdir`, `/media/rs_256`, `/data/rs_256` and `/home/ubuntu` timed out (exit 143) with no hit, so that search is incomplete.
  - The comparison target is therefore the workbooks' `annotation` column. The bar heights in the panels are assumed to be these shares, presumably with the plotAnnoBar categories ([fractions_fine.tsv.gz](results/fractions_fine.tsv.gz)).
- **The on-disk matching script may not be the one that ran.**
  - In `DPA/early/261031_P12_K27ac_fullpeak/`, `*_summits_400bp.bed` holds full-width intervals, while the `_ap.txt` table holds 401 bp windows. The exported BED cannot come from the `summits_gr` object the current script writes.
  - `ap_ml_diffbind_peaklist.R` uses a different, last-wins matching.
  - Whichever version ran, the window-centre check above measures the outcome directly.
- **The up and down classes depend on DiffBind's library-size scale.** Under the lab's percentile scale, which lowers mutant H2AK119ub by about 0.28 log2 (Opus O1), more peaks would be called down. Category rankings by mean Fold do not depend on a global offset; class membership does. See the normalization units (`offset_marks`, `norm_compare`); I did not redo them here.
- **These are associations between peak classes and annotation categories.** They are not mechanisms. Intervals describe peak sampling within one experiment, not replication across animals.
- **The 3C cross-age differences compare different peak universes.** The animals differ too. I report the unchanged-peak shift alongside them.

## Proposed corrections

- **Methods.** The November 2026 workbooks used `tssRegion = c(-1000, 1000)`, and their labels reproduce exactly with ChIPseeker 1.42.1. If the drawn panels came from these workbooks, which is likely but unverified, state the ±1 kb window and the actual ChIPseeker version. State that each summit window is matched to its own full peak, and that ATAC has 4,494 merged or misassigned windows.
- **1D text.** Replace "while promoters were more commonly depleted of H2Aub" with something like the following:

  > H2Aub gains were enriched at distal intergenic sites (37.8% of gains against 27.1% of unchanged peaks) and depleted at promoters (16.5% against 21.4%). Promoter peaks were lost somewhat more often than other peaks (14.5% against 11.8%), and losses were enriched in exons and UTRs (15.0% against 10.5%).

  Optionally add that on DiffBind's scale promoter peaks were still more often increased than decreased (2,760 against 1,177). Use "most common within introns" only as a statement about composition.
- **S6D text.** Say "regions with increased accessibility were more often at promoters than regions with decreased accessibility (24.1% against 10.0%), and promoter peaks had the largest average gain in accessibility. Among significant gains, promoters were slightly under-represented relative to unchanged regions (24.1% against 28.9%). Both gains and losses were enriched at distal intergenic sites, and losses also in introns."
- **3C text.** Replace "became similarly distributed to invariant regions" with "differed from invariant regions about half as much as at P12 (total variation 0.09 against 0.21), with a persistent intronic excess (+9 points)". Specify that the age difference among losses lies mainly in the promoter share (4.4% to 12.0%).
- **2D and S3D.** No change is needed for the distal statement or the combined "promoters or introns" statement. Optionally note that at P12 the promoter shares of gains and losses are similar (15.1% against 13.5%) under ±1 kb.

## Proposed register entries (for primary Opus)

- **W3-10a (minor, wording; both generations).** 1D "promoters more commonly depleted of H2Aub" holds as a relative statement: P(down | promoter) is 14.5% against 11.8% for other peaks, log OR 0.24 [0.15, 0.33], positive under every specification. It does not hold literally: promoter peaks were up 2,760 and down 1,177 on DiffBind's scale. The excess over unchanged peaks is +1.7 [0.2, 3.2] and is specification-dependent. Most of the effect is gains avoiding promoters (−4.9 [−6.7, −3.1]).
- **W3-10b (major for called peaks; generation B only).** S6D "increased accessibility more likely within promoters" holds against losses and on unthresholded Fold, where promoters have the highest mean (+0.140). It fails for the share of called gains against unchanged peaks (−4.8 [−6.5, −3.1]).
- **W3-10c (minor; both generations).** 3C "adult losses similarly distributed to invariant" is overstated: total variation 0.092 [0.053, 0.131] (generation A 0.096), intron +9.2 [5.3, 13.1] (generation A +9.6). The distance did halve from P12 (0.206).
- **W3-10d (minor, methods).** The November 2026 workbooks used ChIPseeker with tssRegion ±1 kb, not the default. That gives 100% reproduction, against 92–93% at ±3 kb. For the drawn panels this is inferred.
- **W3-10e (note).** The `select='first'` misassignment is negligible for CUT&RUN (≤7 rows per mark) and 5.9% of rows for ATAC, with no material effect. 2D/S3D and the 3C P12 and cross-age gain statements stand in both DiffBind generations.
