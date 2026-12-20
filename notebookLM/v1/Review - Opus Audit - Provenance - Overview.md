# Review - Opus Audit - Provenance - Overview

# Provenance of the IgG tracks, the Figure 1 limma panels and H2AK119ubLateCtrl3

Read-only search of lab disks and the Ferguson Lab Slack, plus small read-only signal checks. Every command,
search query and log is listed in [commands.md](commands.md). Times are UTC on 2026-12-19 unless stated.

## Short answers

| Question | Answer | Status |
|---|---|---|
| 1a. What are the two IgG tracks? | Cole posted them in reply to Opus as "IgG negative control bigwigs" (`IgGnegCtrl1.bw`, `IgGnegCtrl2.bw`). They are byte-identical to `IgG_aligned_reads_ctrl.bw` and `IgG_aligned_reads_mut.bw`. | **Settled** |
| 1b. Are they from the Bap1 CUT&RUN cohorts? | No. Both tracks existed by 2023-02-02. The earliest Bap1 CUT&RUN collection in the public metadata is 2023-08-15 (P12); the earliest Bap1-named lab log is 230927. Neither track is depleted over the Bap1 floxed interval: ratios are 2.09 and 2.58, against 0.09–0.58 in adult Bap1 mutant H2AK119ub libraries. | **Settled** |
| 1c. Which experiment, age and genotype? | They are most likely from the November 2022 "young CDH1" (Cdh1/Fzr1 mutant) CUT&RUN, so probably juvenile Cdh1-colony libraries. The only IgG pair on record with both a control and a mutant is 221121 index 47 ("young CDH1 ctrl 1 IgG") and index 48 ("mut 1 IgG"). Those mice were P13, from a litter with two male pairs. 221129 index 7 (ctrl IgG, P7 or P18) is the other candidate for the ctrl track. | **Probable** |
| 1c, continued | Tissue, which Cre line the Cdh1 colony used, and which candidate produced each track. | **Unresolved** |
| 2. Code for the 6 v 6 H2AK119ub volcanoes (1G/1J/1M) | For 1J and 1M, Cole wrote: "For 1j and 1m they are derived from all the same 6 replicates of H2AK119ub CUT&RUN data using the method outlined in parmar et a. 2025." He did not mention 1G. The method is limma lmFit/eBayes on log2 percentile-normalized, length-scaled signal per region. No limma/edgeR code for these panels exists in the code file types searched (`.ipynb .Rmd .R .py .qmd`). No limma output table exists among 4,077 csv/tsv/txt files. The lab's April 2026 shell quantitation (`apQuantGenotype.sh`, deepTools computeMatrix on bigWigs) has no H2AK119ub output on disk. The only lab limma notebooks in Slack (Fisch, 2024-11-05) were for the early-versus-late developmental comparison. | **Settled:** replicate set for 1J/1M. **Probable:** method. **Unresolved:** 1G, the notebook, exact input tracks and dates. |
| 3. Genotype of H2AK119ubLateCtrl3 | Cole wrote: "H2AK119ubLateCtrl3 is a cre positive, bap1 intact control." The reads agree on Cre: the Math1-Cre footprint is at mutant level in the H2AK119ub and H3K27me3 libraries from the same "240725 ctrl-1" label, and intermediate in H2A.Z. The reads cannot separate Bap1 +/+ from fl/+. Together with Opus's control-like gained-peak share, they argue against a mislabeled homozygous mutant. | **Settled** by the PI statement. No genotyping sheet was read. |

## 1. The IgG tracks

### Inputs

- `/media/rs_256/anjali_tests/pearson_corr/IgG_aligned_reads_ctrl.bw`: 47,625,824 bytes, mtime 2023-02-02 21:41:08, md5 `a803d4e2…`.
- `/media/rs_256/anjali_tests/pearson_corr/IgG_aligned_reads_mut.bw`: 35,781,865 bytes, mtime 2023-02-02 21:41:11, md5 `84c59a53…`.
- `/media/rs_256/pearson_corr/IgG_aligned_reads_ctrl.bw` is a later copy with the same md5, dated 2023-04-25.
- **There is no `mut` track in `/media/rs_256/pearson_corr/`.** The task text, and Opus's O5 entry, give both tracks under that folder. The `mut` track exists only in `anjali_tests/pearson_corr/`.
- `/media/rs_256/anjali_tests/pearson_corr/IgG_aligned_ctrl.bw` (425,984 bytes, 2023-02-03) is truncated, and pyBigWig cannot open it.
- `/data2/codex/repos/new/igv/IgGnegCtrl1.bw` and `IgGnegCtrl2.bw` arrived on disk at 19:20 UTC today. Their md5 values equal the ctrl and mut tracks respectively ([logs/igg_md5.log](logs/igg_md5.log)).

### Evidence

1. **Cole's reply.** Group DM `C09UUA4MBPD`, 2026-12-19 09:23:26 PST, ts `1797701006.417849`: "Attached some IgG negative control bigwigs." The files were `IgGnegCtrl1.bw` (45.4 MB) and `IgGnegCtrl2.bw` (34.1 MB).
   - In Cole's naming, "Ctrl1/2" means two negative-control libraries. It is not a genotype.
   - He did not state the experiment. Posting them in reply to Opus does not make them controls processed beside the Bap1 preparations.
2. **Track properties.**
   - Both are raw counts in 50 bp bins, with integer values up to 17,950 and 11,998 ([logs/bigwig_summary_igg.log](logs/bigwig_summary_igg.log)).
   - Both use the lab Bowtie2 index's 66 contigs, including chrY, chrM and the random contigs.
   - Signal sums are 1.43×10⁹ for ctrl and 9.53×10⁸ for mut.
   - The plain `bamCoverage` call in the lab's `create_bams.sh` uses RPKM and would give non-integer values. These tracks were therefore made without normalization, by an unrecorded command.
3. **Bap1 floxed interval** ([code/igg_bap1.py](code/igg_bap1.py), [logs/igg_bap1.log](logs/igg_bap1.log)). The interval is chr14:31,254,032-31,256,791 against the flanking Bap1 gene parts (Astra's marker coordinates).
   - Ctrl signal is 2,718 versus 2,251, a ratio of 2.09. Mut signal is 4,532 versus 3,050, a ratio of 2.58.
   - For comparison, adult Bap1 H2AK119ub libraries give 0.77–1.73 in controls and 0.09–0.58 in mutants ([results/bap1_deletion_fragments.tsv](results/bap1_deletion_fragments.tsv)).
   - The "mut" IgG library therefore keeps the floxed exons. It is not from a Bap1 f/f; Math1-Cre cerebellum.
   - Dates settle the same point independently. The tracks existed by 2023-02-02 13:41 PST. The earliest Bap1 CUT&RUN collection in [public_metadata.tsv](../../../investigations/fragments/results/public_metadata.tsv) is 2023-08-15, and the earliest Bap1-named lab Bowtie2 log is a 230927 library.
4. **Lab records.**
   - Slack #genomics-cut-run, 2023-01-31 13:47 PST (ts `1675201648.315219`), lists "221121 index 47 young CDH1 ctrl 1 IgG" and "221121 index 48 young CDH1 mut 1 IgG".
   - Slack #mice-behavior-genotyping, 2022-11-11, gives the 221121 mice: "That one CDH1 litter that was born on Tuesday has 2 male pairs… They will be P13 next monday (November 21st)."
   - Bowtie2 logs in `/data/rs_256/workdir/logs/`:
     - `merged_221121_index_47_young_CDH1_ctrl_1_IgG_S34_L002.bowtie2` is dated 2023-02-06 22:54, four days after the bigWig copy.
     - `221129_index_7_young_CDH1_ctrl_1_IgG_S7_L002.bowtie2` (single lane, 2023-01-12) and `merged_221129_index_7_…` (2023-02-01 05:03, 23,011,291 read pairs) are the other ctrl IgG candidate.
     - No log for index 48 survives.
   - The two merged ctrl IgG candidates are close in depth: 7.77 M concordant pairs for index 7 against 7.46 M for index 47, a 4% difference (overall alignment 9.14 M against 8.99 M). The bamCoverage settings are unknown, so the bigWig totals cannot tell index 7 from index 47.
   - **The timeline does not decide between the candidates.**
     - On 2023-02-02 at 15:18 PST, Leya asked Anjali to run 221121 indices 39–41, which she "didn't see … in the aligned directory".
     - Anjali replied "thought I did those". At 00:11 PST on Feb 3 she reported that "everything from 39-46 seems to have an error due to lack of space". That leaves open that 47–48 had completed by then.
     - The surviving merged logs for 39–47 are dated Feb 3–6, consistent with reruns or first runs.
     - The merged 221129 index 7 log (2023-02-01 05:03 UTC) predates the bigWig.
     - The only documented *mutant* IgG is 221121 index 48. The 221129 design names index 8 as "mut 1 H3K27me3", and the 2022-11-29 messages mention an H3K27me3 positive control in that batch.
   - **221129 age.** On 2022-11-23 Leya offered "a pair that will be P17 on Monday" and a litter "born yesterday so P6 on monday". Cole answered "lets go with the young ones so we can get the IgG in hopefully", and on Nov 29 Leya was "still waiting on the genotypes". The 221129 mice were P7 or P18. The messages fit either.
   - The 2022-05-20 "IgG.bw" that Cole posted as a reference (F03GA9TTWKX, 43.2 MB in Slack's units) has a different size from both tracks (45.4 and 34.1 in the same units). So it is a different file, though not necessarily a different library.
   - No other IgG library with a matching name exists on disk before February 2023 ([results/search_hits/igg_named_files.txt](results/search_hits/igg_named_files.txt)). On 2022-11-22 Cole mentioned an earlier IgG of possibly wrong dilution ("I Am worried that I did the IgG wrrong back then"). A name search cannot exclude an older, differently named IgG.
5. **Use by the lab.**
   - `anjali_tests/pearson_corr/peak_extractor.r` and `file_log.txt` ("PEARSON CORRELATION FILE LOG (H2AK paper)") use only `IgG_aligned_reads_ctrl` beside the normal-development tracks.
   - The `mut` track appears in no script found.
   - Cole, #genomics-cut-run, 2023-05-08: "The IgG signal is mostly at promoters".
6. **Not usable as evidence.**
   - *Sex:* the chrY 0.5–3 Mb signal did not separate known female from known male adult H2AK119ub tracks, so the calibration failed ([logs/sex_check.log](logs/sex_check.log)).
   - *Math1-Cre footprint:* both IgG tracks show 36 and 41× local enrichment at the Atoh1 3′ region ([logs/transgene_screen.log](logs/transgene_screen.log)). That lies within the range of Cre-negative controls for Polycomb-marked tracks (H2AK119ub 19–27, H3K27me3 84–95), and the region is a Polycomb CpG island. The Cre status of the IgG donors is therefore not established. The Cdh1 colony's Cre line in 2022 is not recorded in the messages found; a 2024 message mentions a "Cdh1, nes cre mutant".

### Consequence for Opus's O5

Opus already withdrew the Bap1 assumption and dropped the megabase correlation (r = 0.015) from the report. The evidence here confirms that neither IgG track comes from a Bap1 mouse. For the IgG-shaped background model, the shape probably comes from juvenile (P7–P18) Cdh1-colony libraries, not adult Bap1 preparations. No reported number changes. Severity: **note**. Path correction (mut only in `anjali_tests`): **minor**.

## 2. The 6 v 6 limma volcanoes (Figure 1G/1J/1M)

### What was searched

- **Code files.** 3,375 code files (`.ipynb .Rmd .R .r .py .qmd`, ≤20 MB) under `/media/rs_256`, `/data2/rs_256`, `/data`, `/home/ubuntu` and `/data2/codex/repos`.
  - 32 mention limma, voom, lmFit or eBayes.
  - 42 use edgeR functions, with the methylation repos excluded.
  - All are Hi-C (HOMER PC1, loops, stripes, trans networks), EM-seq or ALLCools documentation. None quantifies CUT&RUN signal in regions.
- **Output tables.** None of 4,077 csv/tsv/txt tables (≤300 MB; the 62 xlsx files were not opened) has a limma `topTable` header (`adj.P.Val`/`AveExpr`) in its first line ([results/search_hits/](results/search_hits/)).

### What Slack shows

- #manuscripts, 2024-11-05 15:18 PST: "limmavoom analysis of early versus late H2AK119ub !!". Attached were "241104 - Fisch - limmaVoom - H3K27ac.csv" and "…H3K27me3.csv".
- #genomics-cut-run, 2024-11-05 17:48 PST: "KAtie Fischs's code for differential analysis of normalized CUT&RUN analysis" (F07V148HQSX, F07VDT0K23T).
- **These notebooks served the developmental comparison** in Parmar et al., not the Bap1 genotype analysis. The [lab_trace](../../../investigations/ub_composition/lab_trace/README.md) correctly says they predate the 2025 libraries. It should add that they are an early-versus-late analysis.
- Cole's answer today (ts `1797701006.417849`): "For 1j and 1m they are derived from all the same 6 replicates of H2AK119ub CUT&RUN data using the method outlined in parmar et a. 2025."

### Parmar et al. 2025 Methods (PMC12500107, open access, fetched by ID)

- "Log2-normalized consensus peak counts were analyzed … using … edgeR and limma. The experimental design was modeled upon time point (~0 + time). The lmFit function in limma followed by the eBayes function was used to fit the design on log2-normalized peak counts per region."
- The main text says "length-scaled abundance of H2Aub … using edgeR and limma, tools that permit the input of normalized data."
- A promoter analysis used "deepTools computeMatrix … limma voom".

### The manuscript Methods

`bap1-paper.md` line 499: "Percentile normalization was applied to the CUT&RUN tracks, to genome-wide aggregate and metagene heatmaps, and to the quantitation of signal within predefined regions using edgeR and limma."

### Lab quantitation machinery found

- `/data2/rs_256/genomewide_plots/apQuant.sh` (2026-04-14) and `apQuantGenotype.sh` (2026-04-17) run `computeMatrix scale-regions` on a directory of bigWigs over a BED file.
- They write a per-region matrix (`--outFileNameMatrix *.tab`).
- Their only outputs on disk are for H2A.Z: `260417_ap_h2az_genotype_quant_{up,down}reg/*.xlsx`, with per-sample region values and no statistics columns.
- No H2AK119ub output from these scripts was found. They are a plausible route to region values, not established as the 1J/1M source.

### Conclusions

- **Settled:** 1J and 1M use the 6 v 6 adult H2AK119ub replicates (PI statement). 1G was not mentioned.
- **Probable:** per-region log2 signal from percentile-normalized data, fitted with limma lmFit/eBayes (Parmar lineage).
- **Unresolved:**
  - whether the inputs were the current `/data/rs_256/genomewide_plots/H2AK119ub{Ctrl,Mut}1-6.bw` (rnorm, regenerated 2026-01-10) or earlier chained versions;
  - the region files;
  - the notebook itself and its date.
- Opus's statement that the aggregate deepTools heatmaps used the rnorm tracks rests on matrix sample labels and is unaffected.
- **Do not upgrade** "1J/1M used the genomewide_plots rnorm tracks" from assumed to established. The Methods sentence above confirms only that percentile-scaled data entered the quantitation.
- Severity: **note**.

## 3. H2AK119ubLateCtrl3 (2024-07-25)

### PI statement

Group DM `C09UUA4MBPD`, 2026-12-19 09:23:26 PST: "H2AK119ubLateCtrl3 is a cre positive, bap1 intact control." I found no genotyping sheet. The 2024-07-23/24 CUT&RUN workbooks exist in #wet-lab but were not read (see [commands.md](commands.md)).

### Library identity

Lab input read pairs from Bowtie2 logs were compared with public spot counts. Lab/public ratios are 0.98–0.99, as in Opus's H3K27me3 table.

| Public name | Lab library | Lab/public reads |
|---|---|---:|
| H2AK119ubLateCtrl3 | `240725-index-1-BAP1-P51-ctrl-1-H2AK119ub` | 49,325,100 / 49,863,000 = 0.989 |
| H2AK119ubLateCtrl4 | `240725-index-3-…-ctrl-2-H2AK119ub` | 45,260,474 / 46,082,773 = 0.982 |
| H3K27me3LateCtrl2 | `240725-index-9-…-ctrl-1-H3K27me3` | per Opus's `me3_identity.tsv` |
| H3K4me3Ctrl2 (public) | `240725-index-15-…-ctrl-2-H3K4me3` | 12,716,065 / 12,866,068 = 0.988; index-13 ctrl-1 gives 0.887 |
| `H2AZ_ctrl_1_late` (lab BAM) | `240725-index-17-…-ctrl-1-H2AZ` | identical Bowtie2 input, 24,796,593 |

### Math1-Cre footprint

The Math1-Cre transgene carries Atoh1 3′ enhancer sequence. Carriers show extra reads at chr6:64,733,500-64,735,000 relative to a local 2 Mb background ([code/fragment_footprint.py](code/fragment_footprint.py), [results/fragment_footprint.tsv](results/fragment_footprint.tsv), [logs/bam_markers_h2az.log](logs/bam_markers_h2az.log)).

| Mark | "240725 ctrl-1" | Other controls | Mutants |
|---|---:|---|---|
| H2AK119ub (fragments, MAPQ≥30 unique) | **150.5** (LateCtrl3) | 18.7–26.9 (5) | 92.8–154.4 (6) |
| H3K27me3 | **938.6** (LateCtrl2) | 91.1–95.2 (3) | 469–755 (4) |
| H2A.Z (lab BAM reads) | **72.6** (ctrl_1) | 30.4–47.4 (4) | 90.3–154.7 (5) |

- The 2024-07-25 "ctrl-2" libraries look Cre-negative. H2AK119ubLateCtrl4 is 26.9. H3K4me3Ctrl2 is 129.0 against 133.3–136.1 in other controls and 156.2–194.6 in mutants, though H3K4me3 separates the groups only weakly.
- Every adult ATAC and H3K27ac control is Cre-negative: ATAC 3.9–7.0 against 17.6–73.7 in mutants; H3K27ac 3.5–7.7 against 15.2–41.6.
- The three ctrl-1 libraries share a nominal label. I infer a single donor from the label, so that part is **probable**.

### Bap1 dose

Floxed interval against flanks ([code/ctrl3_deletion_test.py](code/ctrl3_deletion_test.py), [logs/ctrl3_deletion_test.log](logs/ctrl3_deletion_test.log)):

- **H2AK119ub LateCtrl3:** 11/55 reads in the interval, density ratio 0.43. Pooled other controls give 0.99, mutants 0.19 and a heterozygous model 0.59.
  - P(≤11 | control) = 0.007. P(≥11 | mutant) = 0.019.
  - Between-control spread is wide (0.77–1.73), so these binomial P values are too small.
- **H2A.Z ctrl_1 (same label):** 14/118, ratio 0.23. Controls give 0.21, mutants 0.028, heterozygous model 0.12.
  - P(≥14 | mutant) = 8×10⁻⁹. P(≥14 | het) = 0.02.

Both argue against a homozygous floxed-exon deletion, though neither alone is decisive.

- The H2AK119ub ratio of 0.43 lies inside the mutant range of 0.09–0.58.
- H2A.Z rejects a mutant more strongly, but one H2A.Z control (ctrl_5, below) has 0 reads in the interval against 104 in the flanks, so H2A.Z at this locus is not fully reliable.
- The H2A.Z footprint (72.6) is intermediate rather than at mutant level.
- The main non-PI evidence against a mislabeled mutant is Opus's finding that LateCtrl3 has control-like chromatin shares (gained-peak share 0.086 against 0.083–0.094 in controls and 0.135–0.157 in mutants, [spike README](../../../investigations/ub_composition/spike/README.md)).

The reads disagree on +/+ versus fl/+, so that remains **unresolved** from reads. The PI states "bap1 intact".

Context, not genotype evidence: on 2024-05-16 a #mice-behavior-genotyping message reported that a Math1-Cre breeding female "was a het and not f f". Het breeders producing Cre-positive fl/+ offspring is therefore plausible in this colony.

### Consequences

- **Opus's spike README** ("probably a Cre-positive, Bap1-intact control (confirm with lab records)") is now confirmed by the PI. Severity: **note**.
- **New: H3K27me3LateCtrl2 comes from the same Cre-positive "ctrl-1".**
  - Opus's [other_assays pair table](../../../investigations/ub_composition/other_assays/results/pair_table.tsv) has the 2024-07-25 H3K27me3 pair at domains-minus-quiet −0.457 and active +1.001. These are the most extreme of the four pairs (others −0.293, −0.009, −0.410).
  - The mean over four pairs is −0.292. Dropping this pair gives −0.237, a change of about 19% with no change of sign.
  - Any H3K27me3 control-versus-mutant statement should note that one of four controls is Cre-positive. Severity: **minor** (≈20% change in a mean, direction unchanged). Whether Cre carriage alters chromatin is not tested here.
- The spike README states that "Controls have 0–3 *cre* pairs" for H3K27me3. That came from the pilot pair (2024-01-03). It does not cover the 2024-07-25 control. **Note**.
- **H2A.Z:** the adult H2A.Z control `H2AZ_ctrl_1_late` is Cre-positive. This bears on Astra's H2A.Z analyses. Not quantified. **Note**.
- **New: plotted H3K27me3 track numbers do not follow the public numbers for replicates 1 and 2.**
  - Opus's [p99_other_marks.py](../../../investigations/ub_composition/code/p99_other_marks.py) maps `genomewide_plots/H3K27me3{ctrl,mut}{i}.bw` to public `H3K27me3Late{Ctrl,Mut}{i}`.
  - Two independent checks show that plotted 1 and 2 are swapped in both genotypes:
    - The Math1-Cre footprint: plotted ctrl1 1,046 against public LateCtrl2 939–1,132; plotted ctrl2 84 against public LateCtrl1 91–93.
    - Chr19 10 kb correlation, best match per plotted track ([code/me3_track_identity.py](code/me3_track_identity.py), [results/me3_track_identity.tsv](results/me3_track_identity.tsv), [logs/me3_track_identity.log](logs/me3_track_identity.log)):

      | Plotted | Public match | r |
      |---|---|---:|
      | ctrl1 | LateCtrl2 (2024-07-25) | .921 |
      | ctrl2 | LateCtrl1 (2024-01-03) | .933 |
      | mut1 | LateMut2 (2024-07-25) | .935 |
      | mut2 | LateMut1 (2024-01-03) | .938 |
      | ctrl3, ctrl4, mut3, mut4 | same-numbered public library | .929–.952 |

    - The ctrl2 margin over its runner-up is narrow (.933 against .926). The footprint resolves it.
  - Because both genotypes swap together, the within-date ctrl/mut pairing in [p99_other_marks_offsets.tsv](../../../investigations/ub_composition/results/p99_other_marks_offsets.tsv) is still correct. Only the date labels are exchanged:
    - +0.374 belongs to 2024-07-25, the Cre-positive control pair, not to 2024-01-03.
    - +0.164 belongs to 2024-01-03.
  - The mean offset (+0.236) is unchanged.
  - **Minor:** a label error with no change to any mean. The same numbering assumption was not checked for the plotted H3K27ac tracks beyond the footprint order, which is consistent for mutants.

## Incidental observations (not investigated further)

- **`H2AZ_ctrl_5_late` = `250401_index_11_Bap1_P60_ctrl4_H2AZ`** (same Bowtie2 input, 21,031,424) has 0 reads over the Bap1 floxed interval and 113 in the flanks (all reads; 0 against 104 properly paired MAPQ≥30). The other four controls have 13–19 against 75–197. Its Math1-Cre footprint is control-like (30.4) ([logs/h2az_ctrl5_bap1_check.log](logs/h2az_ctrl5_bap1_check.log)). Unexplained; worth a sample-identity check before using that library.
- **Normal-development tracks.** The normal-development H2AK119ub track `H2AK119ubOldCtrl1.bw` has md5 identical to `pearson_corr/H2AK119ubP94ctrl1.bw` and `H2AK119ubBrain1.bw`. Its Atoh1 footprint is 265 against 26 in OldCtrl2, a within-mark comparison like the adult one. At least one "control" in the 2022–2023 normal-development set probably carries Math1-Cre. Slack (2022-10-12) places the 220831 and 220905 batches, which also contain "ctrl" H2AK119ub libraries, within Cdh1-mutant experiments. The link to specific libraries is unverified.

## What I could not check

- The CUT&RUN preparation workbooks (Nov 2022 and July 2024) and the Fisch notebooks. They are too large to read through the Slack file tool here; file IDs are in [commands.md](commands.md).
- The Cre line and floxed exons of the 2022 Cdh1 colony. Without a record of the floxed exons, a Fzr1 coverage test was not attempted; at this IgG depth it would have little power.
- Which candidate library produced each IgG track. The BAMs and the index-48 log are gone.
- The location or existence of the notebook behind 1G/1J/1M.

## Proposed register entries (for primary Opus; not written to the register)

- **O5 provenance (settled/probable):** IgG tracks = Cole's "IgG negative control bigwigs" (md5-identical). Neither is from the Bap1 cohorts (floxed-interval ratios 2.09 and 2.58). Both predate every Bap1 CUT&RUN collection on record. Probably juvenile Cdh1 colony from November 2022: P13 (221121 index 47/48), or P7/P18 (221129 index 7) for the ctrl track. The `mut` label is Cdh1 genotype at most. Tissue and Cre line are unrecorded.
- **Figure 1J/1M (PI):** same 6 v 6 replicates, Parmar et al. 2025 method (limma lmFit/eBayes on log2 normalized region signal). Notebook and input tracks unresolved. The Fisch notebooks were the early-versus-late analysis.
- **Genotype (PI + reads):** 2024-07-25 "ctrl-1" is Cre-positive and Bap1-intact per the PI. Reads confirm Cre in H2AK119ubLateCtrl3, H3K27me3LateCtrl2 and H2AZ_ctrl_1_late, and argue against homozygous deletion. H3K27me3 domain-minus-quiet mean −0.292 becomes −0.237 without that pair.
- **Track numbering:** plotted `H3K27me3{ctrl,mut}1` are public `Late{Ctrl,Mut}2` (2024-07-25) and plotted 2 are public 1 (2024-01-03). The date labels of the first two H3K27me3 rows in `p99_other_marks_offsets.tsv` should be exchanged; the means are unchanged.
