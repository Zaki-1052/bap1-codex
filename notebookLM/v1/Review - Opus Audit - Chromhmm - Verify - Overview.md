# Review - Opus Audit - Chromhmm - Verify - Overview

Source file: research/reviews/opus_audit/chromhmm/verify/README.md
# Adversarial check of the `chromhmm` audit unit

Written 20:05–20:50 UTC, December 19, 2026, by a verifier delegate of primary Opus. I tried to refute findings CH-1, CH-2 and CH-3 of [../README.md](../README.md), using checks that share as little as possible with the auditor's code and inputs. I also recomputed key numbers. This work read lab files only; I wrote only in this folder and in `work/scratch/opus_audit/chromhmm_verify/`. I sent no messages and did not read Slack.

## Verdicts

| Finding | Severity (auditor) | Verdict | What changes |
|---|---|---|---|
| CH-1: Fig 1L H2AK119ub decrease in the bivalent state depends on the percentile scale | major | **partly confirmed**: headline and severity stand; one supporting statement is refuted | The independent fragment route confirms the depth-scale effect: +0.020 for segments and +0.027 for ±5 kb windows, with 0/4 dates negative for either. The lab's own 6 v 6 matrix gives −0.218. **The auditor's statement that the `addison_` 4 v 4 matrix gives lab −0.24 is wrong.** That matrix itself gives −0.088 (window) and −0.044 (centre ±500 bp). Its coverage differs from the current tracks under the same labels, and even its scale-free contrasts disagree with the raw libraries (see below). If it fed the artwork, the lab-scale decrease is itself marginal, which strengthens CH-1. |
| CH-2: ChromHMM provenance undocumented; legends cite the MACS2 reference | minor | **confirmed** | Disk evidence adds support to the "P13 H3K9ac / Cdh1 mutant" caveat (details below). |
| CH-3: 4J "bivalent promoters" is mostly not promoters | minor | **confirmed** | 19.5% reproduced exactly. The most generous definition (any GENCODE transcript TSS ±2.5 kb) still gives only 38.0%. |

## CH-1 in detail

**Claim.** On the lab percentile scale, 1L shows H2AK119ub mutant/control at −0.22 log2 in state 3 (11,901 segments). On the depth scale (share of each library) it is +0.02 to +0.03, so the stated "reduction" depends on normalization.

**Why the auditor's second route is not independent.** The auditor's pyBigWig route and h5 route both renormalize the same percentile tracks. A per-library constant cancels in both by construction, so their agreement says nothing about the input data. I used two different inputs instead.

### 1. Lab scale read from the lab's own deepTools matrices

These matrices are the figure inputs. [code/matrix_scale.py](code/matrix_scale.py) streams each `matrix_*.gz` file and takes, for each sample, the mean over all rows and all 1,000 ten-bp bins ("window", which is the ±5 kb heatmap) and over the central 100 bins ("centre", ±500 bp). Collection dates come from track names. [Results](results/matrix_scale.tsv) · [per library](results/matrix_scale_libraries.tsv) · [log](logs/matrix_scale.log).

| Matrix (rows) | Window log2 mut/ctrl | Centre | By date (window) | Leave-one-library-out (window) |
|---|---|---|---|---|
| `Bullarda__h2ak119ub_state3_bivalent` 6 v 6 (11,901) | **−0.218** | −0.209 | −0.235, −0.389, −0.162, −0.175 | −0.239 to −0.185 |
| `addison_h2ak119ub_state3_bivalent` 4 v 4 (11,901) | **−0.088** | −0.044 | **+0.113**, −0.241, −0.116 | −0.168 to −0.005 |
| `Bullarda__h2ak119ub_state12_activeenhancer` (1I) | +0.166 | +0.145 | all 4 > 0 | |
| `addison_h3k27ac_state12_activeenhancer` (2C) | −0.179 | −0.215 | all 3 < 0 | |
| `bullard_h3k27me3_state12_activeenancer` (4E) | +1.056 | +1.006 | all 3 > 0 | |
| `bullard_h3k27me3_state12_activepromotor` (4F) | +0.917 | +0.889 | all 3 > 0 | |
| `addison_h3k27ac_state3_bivalent` (4J) | +0.494 | +0.628 | all 3 > 0 | |

- The 6 v 6 matrix reproduces the auditor's track-based lab-scale values: 1L −0.218 against −0.217 (windows); 1I +0.166 against +0.172; 2C −0.179 against −0.181; 4E +1.056 against +1.068; 4F +0.917 against +0.915; 4J +0.494 against +0.494.
- No single library carries the 6 v 6 1L decrease.
- **The `addison_` 4 v 4 H2AK119ub matrices do not match the current tracks or the raw libraries.**
  - **Dates.** The `addison_` matrices are dated January 8, 2026. The current `H2AK119ub{Ctrl,Mut}N.bw` files are dated January 11, and the `Bullarda__` matrices January 12.
  - **Row order is identical.** The md5 of the coordinate columns matches for state 3 and for state 12 ([results/matrix_row_order.txt](results/matrix_row_order.txt)).
  - **Profiles do not match by name.** Each `addison_` sample's per-segment profile correlates with the same-named current library at Spearman 0.72–0.82. Different current libraries correlate with each other at 0.80–0.99 (median 0.93). Six of eight `addison_` samples correlate best with a differently named current library, and all four "Mut" columns with a control ([identity](results/matrix_identity.tsv), [baseline](logs/matrix_identity_self.log)). So the coverage under those labels is different. Its identity (earlier processing, other libraries or a label mix-up) is unknown.
  - **Scale-free contrasts disagree** ([code/matrix_scale_free.py](code/matrix_scale_free.py), [results](results/matrix_scale_free.tsv)). A per-library constant cancels in these contrasts (log2 mut/ctrl, ±5 kb windows):

    | Source | state 3 / state 12 | state 3 / state 2 |
    |---|---|---|
    | `Bullarda__` 6 v 6 | −0.386 | +0.123 |
    | Raw fragments, 6 v 6 | −0.394 | +0.128 |
    | `addison_` 4 v 4 | **−0.131** | +0.079 |
    | Raw fragments, libraries 1–4 | −0.424 | +0.142 |

    The current-track matrices reproduce the raw libraries. The `addison_` matrices do not, so the depth-scale result cannot simply be carried over to that version.
  - **Search scope.** I found no earlier H2AK119ub Ctrl1–4/Mut1–4 bigWigs on EC2. The search covered filenames `*H2AK119ub*Mut1*.bw` (any date) and `*H2AK119ub*Ctrl1*.bw` (modified after October 2025) under `/data/rs_256`, `/data2/rs_256` and `/media/rs_256`.
  - **The auditor's "4 v 4" (−0.24)** is a subset of the current tracks ([../code/subset_4v4.py](../code/subset_4v4.py)), not a reading of the `addison_` matrix.
  - **If the submitted artwork used the `addison_` matrices:**
    - 1L's lab-scale decrease is −0.09 (window) or −0.04 (centre). Leave-one-out reaches −0.005 (window) and +0.020 (centre).
    - 1I's lab-scale increase is only +0.046 (window), with per-date values +0.32, −0.01 and −0.08 ([results/matrix_scale_addison_s12.tsv](results/matrix_scale_addison_s12.tsv)).
    - Per-date values assume that `addison_` labels map to the same libraries and dates as now, which the profile check calls into question.
  - Which matrix set is in the submitted 1I/1L artwork is therefore consequential. Answering it needs the artwork or the person who made it.

### 2. Depth scale from raw fragments

This route uses no bigWig, no percentile scaling and no lab mask. [code/fragment_share.py](code/fragment_share.py) uses the 12 adult H2AK119ub libraries that Astra realigned from public FASTQs (`work/retained/fragments/SRR37101563–75.parquet`; Bowtie 2.5.4, lab mm10 index). Fragments were kept at MAPQ ≥30 and deduplicated on (chromosome, left end, span), then assigned by midpoint. The share is fragments in the state's autosomal segments (or ±5 kb windows weighted by coverage) divided by the library's autosomal total. [Counts](results/fragment_counts.tsv) · [effects](results/fragment_share_effects.tsv) · [log](logs/fragment_share.log).

| State | Region | 6 v 6 | 4 v 4 (current libraries 1–4) | Without Ctrl3 | Dates negative | By date |
|---|---|---|---|---|---|---|
| S3 (1L) | segments | **+0.020** | +0.023 | +0.021 | 0/4 | +0.013, +0.051, +0.013, +0.014 |
| S3 (1L) | ±5 kb windows | **+0.027** | +0.025 | +0.027 | 0/4 | +0.073, +0.030, +0.001, +0.030 |
| S2 | segments / windows | −0.130 / −0.102 | −0.148 / −0.117 | | 4/4 | |
| S12 (1I) | segments / windows | +0.430 / +0.419 | | | 0/4 | |
| S14 | segments / windows | +0.295 / +0.330 | | | 0/4 | |

- These results do not change with the denominator: all autosomal fragments, fragments outside the three Cre artifact regions, or readable bins only (S3 window +0.026 to +0.027).
- They agree with the auditor's bigWig-share values: S3 +0.021/+0.029; 1I +0.415/+0.417; S2 −0.123/−0.094.
- The auditor's "1/4 dates negative (segments, min −0.013)" is 0/4 on raw fragments (min +0.013). The difference is negligible.
- Caution: two of the four dates are a single pair (1 v 1), so "0/4 dates negative" rests on four small comparisons.

### 3. Scale-free contrasts

A per-library constant cancels when two classes are compared within the same library, so these contrasts hold under every closure: depth, percentile, spike-in or per nucleus. [code/scale_free.py](code/scale_free.py) · [results](results/scale_free.tsv).

| Contrast | log2 mut/ctrl, 6 v 6 | Dates negative |
|---|---|---|
| state 3 / state 2 | +0.146 (segments), +0.128 (windows) | 0/4 |
| state 3 / state 12 | −0.413, −0.394 | 4/4 |
| state 3 / state 14 | −0.283, −0.310 | 3/4, 4/4 |

What the data establish without a per-nucleus scale: H2AK119ub in the bivalent state falls relative to the active states, and rises relative to facultative heterochromatin. Whether its absolute level falls depends on the closure:

| Scale | State 3 log2 mut/ctrl | Source |
|---|---|---|
| Percentile (lab) | −0.22 | 6 v 6 matrix |
| Depth | +0.02 to +0.03 | raw fragments |
| Within-date E. coli carry-over | about +0.25 (95% interval about −0.05 to +0.55) | O1 spike estimate +0.225 added to the depth value |

The E. coli scale is unreliable (O1: duplicate SD 0.38). Only the percentile scale gives a decrease. This confirms the substance of CH-1. Major severity is appropriate: the stated direction crosses zero, and 1L is one of several panels behind the heterochromatin statement (1J, 1K, 1M, 1N).

### Caveat on the auditor's proposed replacement

The auditor proposes using state 2 instead: depth −0.12, 4/4 dates. I reproduce it on raw fragments: −0.130 for segments, −0.102 for windows, 4/4 dates. But O1 found that unmarked ("quiet") chromatin falls by about −0.16 on the same depth scale, and control H3K27me3 domains by −0.16. So state 2's decrease is about the size of the genome-wide fall of non-gaining chromatin. It is not evidence of a heterochromatin-specific loss. If state 2 is quoted, say so.

## CH-2 in detail

- **Ref 39 is MACS2.** Methods line 489 reads "MACS2 (Model-Based Analysis of ChIP-seq) (39)", and lines 128, 246, 299 and 421 use 39 for MACS2. The 1L legend (continued on manuscript page line 680), 2C, 4E, 4F and 4J cite 39 for ChromHMM. 1I cites 40 for ChromHMM and 8 for the data; line 128 cites 8 and 40. No ChromHMM text appears in the Methods. **Confirmed.**
- **No model on EC2.**
  - My filename search (`emissions_15*`, `model_15*`, `*early-and-late*`, `*Gaulton*` and others) found only the Hi-C project's own models.
  - A content search of 48,752 `.bed`/`.txt`/`.tsv` files under the lab roots and repos, for the state-3 line `chr10 3527400 3528000`, found only five copies of the state-3 BED, all with md5 `694f1b4c…` (including `emseq-repo/data/chromatin/bivalent.bed`). There is no full segmentation file.
  - [Hits](results/content_hits.lst); commands are in [logs/inline_commands.log](logs/inline_commands.log). **Confirmed.**
- **15-state palette.** The colours (2 = 0,153,204; 3 = 0,255,255; 12 = 255,255,0; 14 = 102,51,153) match the Hi-C project's own 15-state dense BEDs, and not its 12- or 18-state ones. The palette shows the number of states. It cannot show that the model is Parmar's: any 15-state ChromHMM run would carry it.
- **The Hi-C models are not the source.** I ran a separate check ([results/hic_model_spotcheck.txt](results/hic_model_spotcheck.txt)):
  - No Hi-C 15-state model state holds more than 40% of the 251230 state-3 base pairs. Its best match is E4 in the intersect model at 40%, and E8 in the union model at 25%.
  - Those models cover chr1–19, X and Y only. The 251230 BEDs include unplaced contigs.
  - The Hi-C model files are dated August 2026, after the January 2026 BEDs.
- **Parmar Methods.** The auditor's saved extract reads: "Separate models were generated using data from just the early cerebellum or just the late cerebellum", 15 states, ChromHMM v1.18, IgG control, two replicates. **Confirmed.** "No P12 data in the late model" therefore holds for the published Parmar late model, but not necessarily for the 2023 rounds 1 and 2.
- **The P13 H3K9ac and Cdh1-mutant input.** I did not read the Slack text myself. Disk evidence in `/data/rs_256/workdir/logs/` is consistent with the auditor's caveat:
  - Run 220405 is a P10/P13 control and Cdh1 experiment. Its SUZ12 indexes 1–8 alternate control (odd) and Cdh1 (even), and index 9 is `P10_ctrl_H3K9ac`.
  - By that pattern, index 11 would be P13 control and index 12 P13 Cdh1-mutant H3K9ac. This index argument is the stronger evidence.
  - Weaker: the bowtie2 logs `13ctrlH3K9ac_S77_L003` and `13Cdh1H3K9ac_S78_L003` have modification dates of May 22 and June 9, 2023. These fall close to the first (May 16–26) and second (June 6) ChromHMM rounds. They are not shown to be the 220405 libraries: `10ctrlH3K9ac_S75` has 11,777,998 read pairs and `220405_index_9` has 11,892,998.
  - Together this fits the second-round input ("220405_index_12_P13_ctrl2 / Cdh1_mut") being a P13 Cdh1-mutant library.
  - It matters only if the 251230 export came from round 1 or 2, which remains unknown. Cdh1 is not Bap1, so this would not put Bap1-mutant data into the states.
  - **Confirmed as stated** (disk evidence consistent; Slack text not independently read).

## CH-3 in detail

[code/tss_check.sh](code/tss_check.sh) · [results/tss_check.txt](results/tss_check.txt). The check uses bedtools on the GENCODE vM25 GTF and UCSC `cpgIslandExt`, with state 14 ("active promoter") as a positive control. All 11,901 rows of the 4J matrix (`addison_h3k27ac_state3_bivalent`) are the state-3 segments. No other "bivalent" region set exists among the plotted matrices.

| State 3 unit (n) | Gene TSS, protein coding, ±1 kb | Transcript TSS, protein coding, ±1 kb / ±2.5 kb | Any transcript TSS, ±1 kb / ±2.5 kb | CpG island overlap |
|---|---|---|---|---|
| Segments (11,901) | **2,318 (19.48%)** | 25.1% / 29.9% | 30.9% / 38.0% | 18.7% |
| Merged domains, gap ≤1 kb (10,580) | 20.4% | 25.9% / 29.4% | 31.4% / 37.3% | 20.1% |
| State 14, segments (21,434), for comparison | 51.8% | 63.6% / 74.5% | 67.5% / 78.8% | 49.6% |

Other measures:
- 31.0% of state-3 base pairs lie within ±1 kb of a protein-coding transcript TSS, against 59.2% for state 14.
- Control H3K4me3 consensus peaks cover 12.7% of state-3 base pairs and touch 5.8% of its segments (695/11,901). For state 14 the figures are 69.7% and 54.3%.

State 3 is a minority-promoter state under every definition tried. **Confirmed.**

## Key numbers recomputed independently

| Number | Auditor | Recomputed | Route | Agrees |
|---|---|---|---|---|
| 1L lab scale, 6 v 6, ±5 kb | −0.217 | −0.218 | lab deepTools matrix | yes |
| 1L depth scale, segments / windows | +0.021 / +0.029 | +0.020 / +0.027 | raw fragments | yes |
| 1L 4 v 4 "addison_" lab scale | −0.24 | −0.088 (window), −0.044 (centre) | the `addison_` matrix itself | **no** |
| state 3 / state 12, scale-free, 6 v 6 | (not reported) | −0.386 (current-track matrices), −0.394 (fragments) | two routes | consistent |
| State 3 segments within ±1 kb of a protein-coding gene TSS | 2,318/11,901 (19.5%) | 2,318/11,901 (19.48%) | bedtools window | yes |
| Control H3K27me3 peaks touching state 2 | 92% of 15,198 | 13,941/15,198 (91.7%) | bedtools intersect -u | yes |
| State sizes (chr1–19, X) | S2 141,450 / 106.4 Mb; S3 11,901 / 10.7; S12 28,095 / 15.2; S14 21,434 / 23.6 | identical | awk on BEDs | yes |
| 1I depth scale (state 12) | +0.415 | +0.430 (segments), +0.419 (windows) | raw fragments | yes |
| State 2 depth scale | −0.123 / −0.094 | −0.130 / −0.102 | raw fragments | yes |

## Proposed corrections to the auditor's README and finding text

1. CH-1, ../README.md section 4 and the finding description. Replace "Using only Ctrl1–4 v Mut1–4 (the `addison_` matrices) gives −0.24 lab vs +0.03 depth" with:

   > The current tracks restricted to Ctrl1–4 v Mut1–4 give −0.24 on the lab scale. The `addison_` 4 v 4 matrices (January 8, 2026) are built from different coverage under the same labels. Their identity is unknown, and no matching tracks are on EC2.
   > - For 1L the `addison_` matrix gives −0.09 (±5 kb) and −0.04 (±500 bp). For 1I it gives +0.05.
   > - Their scale-free state 3 / state 12 contrast (−0.13) disagrees with the raw libraries (−0.42).
   > - The depth scale from raw fragments is +0.02 to +0.03 for libraries 1–6 or 1–4.

   Also add an open question: which matrix set (`addison_` or `Bullarda__`) is in the submitted 1I and 1L artwork. The `addison_` version does not reproduce the current data even before any scale choice.

2. CH-1 replacement fix. Add that state 2's depth-scale decrease (−0.13/−0.10) is about the size of the O1 fall of unmarked chromatin (about −0.16). It does not show heterochromatin-specific loss.
3. CH-1 dates. "1/4 dates negative (segments)" becomes 0/4 on raw fragments. Note that two dates are single pairs.
4. CH-2. Add the disk evidence for the P13 H3K9ac inputs: the realignment logs dated May 22 and June 9, 2023, and the index pattern implying that index 12 is P13 Cdh1-mutant. Note that the palette does not by itself distinguish Parmar's model from any other 15-state run, and that the Hi-C 15-state models are excluded by overlap, chromosome set and date.

## Limitations

- The `addison_` track versions are not on disk, so I cannot give a depth-scale value for that exact data version. Its scale-free contrasts disagree with the raw libraries, so the fragment value does not transfer to it.
- The raw fragments were realigned by Astra with a different Bowtie 2 version from the lab's tracks. That is part of their independence, and it also means the two routes are not like for like.
- The P13/Cdh1 inference rests on filename patterns and file dates, not on the Slack screenshot or a run record.
- I did not re-check CH-4 to CH-7 (notes), except the state-2 and Hi-C overlap numbers used above.

## Reproduce

```bash
cd /data2/codex/research/reviews/opus_audit/chromhmm/verify
PY=/data2/codex/work/environments/astra/bin/python; G=/data/rs_256/genomewide_plots
$PY -I code/matrix_scale.py results/matrix_scale.tsv $G/Bullarda__h2ak119ub_state3_bivalent/matrix_Bullarda__h2ak119ub_state3_bivalent.gz $G/addison_h2ak119ub_state3_bivalent/matrix_addison_h2ak119ub_state3_bivalent.gz $G/Bullarda__h2ak119ub_state12_activeenhancer/matrix_Bullarda__h2ak119ub_state12_activeenhancer.gz $G/addison_h3k27ac_state3_bivalent/matrix_addison_h3k27ac_state3_bivalent.gz $G/addison_h3k27ac_state12_activeenhancer/matrix_addison_h3k27ac_state12_activeenhancer.gz $G/bullard_h3k27me3_state12_activeenancer/matrix_bullard_h3k27me3_state12_activeenancer.gz $G/bullard_h3k27me3_state12_activepromotor/matrix_bullard_h3k27me3_state12_activepromotor.gz
$PY -I code/fragment_share.py results
$PY -I code/scale_free.py results/fragment_counts.tsv results/scale_free.tsv
$PY -I code/matrix_identity.py $G/addison_h2ak119ub_state3_bivalent/matrix_addison_h2ak119ub_state3_bivalent.gz $G/Bullarda__h2ak119ub_state3_bivalent/matrix_Bullarda__h2ak119ub_state3_bivalent.gz results/matrix_identity.tsv
bash code/tss_check.sh > results/tss_check.txt
$PY -I code/matrix_scale.py results/matrix_scale_addison_s12.tsv $G/addison_h2ak119ub_state12_activeenhancer/matrix_addison_h2ak119ub_state12_activeenhancer.gz
$PY -I code/matrix_scale.py results/matrix_scale_s2.tsv $G/addison_h2ak119ub_state2_heterochromatin/matrix_addison_h2ak119ub_state2_heterochromatin.gz $G/Bullarda__h2ak119ub_state2_facultativeheterchromatin/matrix_Bullarda__h2ak119ub_state2_facultativeheterchromatin.gz
$PY -I code/matrix_scale_free.py
for m in addison_h2ak119ub_state3_bivalent Bullarda__h2ak119ub_state3_bivalent; do zcat $G/$m/matrix_$m.gz | tail -n +2 | cut -f1-3 | md5sum; done
```

Logs with UTC times and exit codes are in [logs/](logs/). The Hi-C overlap check, filename search and content search were run as inline shell commands, recorded in [logs/inline_commands.log](logs/inline_commands.log). Their outputs are [results/hic_model_spotcheck.txt](results/hic_model_spotcheck.txt) and [results/content_hits.lst](results/content_hits.lst).
