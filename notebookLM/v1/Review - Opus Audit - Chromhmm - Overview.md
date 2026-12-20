# Review - Opus Audit - Chromhmm - Overview

Source file: research/reviews/opus_audit/chromhmm/README.md
# Where the ChromHMM states in the Bap1 manuscript come from, and what they do to the genotype panels

Unit `chromhmm` of the Opus closing audit (coverage row X4, also B2C/B4D). Written 19:35–20:10 UTC, December 19, 2026, by an Opus delegate. Read-only on all lab files; everything here was written in this folder. All checks came after the manuscript panels had been seen.

## Claim audited

The Bap1 manuscript (`repos/astra-sources/research/bap1-paper.md`) aggregates percentile-normalized adult CUT&RUN tracks over "ChromHMM" states:

| Panel | Track | State file (`/data/rs_256/genomewide_plots/`) | Stated result |
|---|---|---|---|
| 1I | H2AK119ub | `251230-Challana-EmissionState12-activeenhancer.bed` | increase at "strong active enhancers" |
| 1L | H2AK119ub | `251230-Challana-EmissionState3-bivalent.bed` | decrease at "bivalent loci" |
| 2C | H3K27ac | `...EmissionState12-activeenhancer.bed` | generally reduced |
| 4E | H3K27me3 | `...EmissionState12-activeenhancer.bed` | overall increase |
| 4F | H3K27me3 | `...EmissionState12-activepromoter.bed` | overall increase |
| 4J | H3K27ac | `...EmissionState3-bivalent.bed` ("bivalent promoters") | overall increase |

The legend of 1I says the states come from "ChromHMM modeling of CUT&RUN data previously acquired from the adult cerebellum (ref 8)". Ref 8 is Parmar et al. 2025 (PLoS Genet, doi 10.1371/journal.pgen.1011843). The legends of 1L, 2C, 4E, 4F and 4J cite ref 39, which the same manuscript uses for MACS2 (lines 246, 299, 421). The Methods have no ChromHMM section.

## Answers in brief

1. **Model, marks, samples, age, states.** No ChromHMM model file, emission table, binarized input or command for these BEDs exists on EC2 (searched `/data/rs_256`, `/data2/rs_256`, `/media/rs_256`, `/home/ubuntu`, `/data2/codex/repos`; [find output](logs/search_results.txt), [provenance.txt](results/provenance.txt)). The evidence that does exist points to the **late (P94) model of Parmar et al. 2025**:
   - The BED colours are ChromHMM's default palette for a **15-state** model (state 2 = 0,153,204; 3 = 0,255,255; 12 = 255,255,0; 14 = 102,51,153). The 12- and 18-state palettes on this instance differ at these indices.
   - Parmar et al. Methods ([extract](results/parmar_chromhmm_methods.txt)): ChromHMM v1.18, BinarizeBed with IgG as control, two biological replicates per timepoint combined, 15 states, **separate models for early (P12) and late (P94) cerebellum**. Eight marks (H2AK119ub, H3K27me3, H3K4me1, H3K9ac, H3K27ac, H3K4me3, H3K27me1, H3K9me3). Wild-type C57BL/6J from Jackson (S1 Table; BioSample records list C57BL/6J, 94 days).
   - The mark composition of each state, estimated from peak calls (below), matches the rows of Parmar Fig 6F (late) named "strong active enhancer", "bivalent", "facultative heterochromatin" and "active promoter".
   - Lab Slack ([results/slack_provenance.tsv](results/slack_provenance.tsv), read only) shows the models were run outside the lab by the Gaulton lab in three rounds in 2023: May (12/15/18 states), June (second replicates) and August–September ("early-and-late", the published figure). **The first two rounds used one explicitly P13 H3K9ac library, and the second-round H3K9ac file is named "220405_index_12_P13_ctrl2 / Cdh1_mut".** Which round the December 2025 export came from is not recorded. The files are labelled with a lab member's name and the date 251230 (mtime January 7–8, 2026).
   - The four BEDs are one state each, on the 200 bp grid, with no shared bins, and include unplaced contigs (the Hi-C project's own models use chr1–19, X, Y only). Sizes (chr1–19, X): state 2, 141,450 segments, 106.4 Mb (4.04% of the genome); state 3, 11,901, 10.7 Mb (0.41%); state 12, 28,095, 15.2 Mb (0.58%); state 14, 21,434, 23.6 Mb (0.89%). [state_summary.tsv](results/state_summary.tsv)
2. **Overlap with control peaks.** Share of the state's 200 bp bins covered by a peak, fold over the genome-wide share, and share of the peaks touching the state ([state_mark_overlap.tsv](results/state_mark_overlap.tsv); Bap1 adult control consensus peaks from `Func_annotation_v2/subtracted_bedfiles/consensus/Epi/`, wild-type P94 single-replicate peaks from `mariner_hi-c/peaks/{beds,h3k9}/`):

   | State (file label) | Bap1 ctrl H2AK119ub | H3K27ac | H3K27me3 | H3K4me3 | ATAC | RING1B | WT P94 H3K4me1 | WT P94 H3K9ac |
   |---|---|---|---|---|---|---|---|---|
   | 12 "active enhancer" | 0.42 (10x) | 0.39 (19x) | 0.00 | 0.02 | 0.29 (32x) | 0.13 (14x) | 0.91 (17x) | 0.31 (16x) |
   | 14 "active promoter" (file name says 12) | 0.32 (8x) | 0.74 (36x) | 0.00 | 0.71 (67x) | 0.38 (43x) | 0.37 (40x) | 0.44 (8x) | 0.79 (40x) |
   | 2 "facultative heterochromatin" | 0.22 (5x) | 0.00 | 0.29 (16x) | 0.00 | 0.00 | 0.05 (5x) | 0.02 | 0.00 |
   | 3 "bivalent" | 0.66 (16x) | 0.02 (1x) | 0.50 (27x) | 0.13 (12x) | 0.09 (10x) | 0.29 (31x) | 0.63 (12x) | 0.28 (14x) |

   State 12 is a distal H3K4me1/H3K27ac/H3K9ac state with H2AK119ub and no H3K4me3 (1.4% of segments within ±1 kb of a protein-coding TSS). State 14 is promoter-like (51.8% of segments within ±1 kb of a protein-coding TSS, 56.7% of any GENCODE vM25 gene). State 2 contains 92% of control H3K27me3 peaks but only 29% of its bins carry one. **State 3 is H3K4me1 + H3K27me3 + H2AK119ub; H3K4me3 covers 6–13% of its bins and only 19.5% of its segments (22.9% of bins) lie within ±1 kb of a protein-coding TSS.** It is a bivalent-enhancer-like state, not a promoter state ([tss_location.tsv](results/tss_location.tsv)).
3. **No mutant or P12 data in the adult states.** Documentary evidence: Parmar Methods (wild-type only, separate early and late models). Empirical evidence, consistent with that and with adult input:
   - **Age.** Wild-type peaks found at P94 but not P12 fall in the matching state far more often than P12-only peaks: H3K4me1 in state 12, 11.0% of 53,251 late-only peaks vs 0.4% of 32,834 early-only (bin fold 8.8 vs 0.3); H3K27ac in state 12, 48.2% of 4,670 vs 21.8% of 7,244; H3K27me3 in state 2, 86.3% of 6,723 vs 28.8% of 3,099. Bap1-colony controls give the same ordering (H3K27me3 in state 2: adult-only 91.5% of 3,718 vs P12-only 45.7% of 11,589).
   - **Genotype.** Peaks present only in Bap1 mutants do not behave like part of the training data. Mutant-only H3K27ac peaks touch state 12 at 19.8% (of 6,779) vs control-only 52.7% (of 2,977), and are enriched in state 3 instead (bin fold 8.1 vs 1.8). Mutant-only H3K4me3: state 14 60.9% (of 2,431) vs control-only 90.4% (of 208); state 3 fold 56.4 vs 12.3. Adult ATAC gains sit in state 3 (fold 53.5); ATAC losses in state 12 (fold 75.5). The regions that gain active marks in mutants were bivalent/Polycomb-like in the training animals, as expected if the states describe non-mutant chromatin.
   - **Not settled by these tests.** Whether the late inputs were the Parmar P94 wild-type libraries or Bap1-colony controls: wild-type-only H3K27ac and H3K4me3 peaks favour the states more than Bap1-control-only peaks (state 12 fold 30.3 vs 17.3; state 14 hit 94% vs 82%), but H3K27me3 goes the other way (state 2 hit 72% of 3,477 WT-only vs 87% of 1,918 Bap1-control-only) ([source_wt_vs_bap1ctrl.tsv](results/source_wt_vs_bap1ctrl.tsv)). The wild-type peak files are single replicates, so this test is weak. A single P13 H3K9ac input (as in the 2023 first and second rounds) would not be detectable by these tests.
4. **Consequences for genotype comparisons inside the states.**
   - The states were called in other animals (wild-type C57BL/6J, n = 2 pooled per mark, if Parmar's late model), from reads with an IgG control. So they do not select on the compared Bap1 libraries, and neither percentile normalization nor mixed genotype entered the state calls. The cost is a strain and cohort difference from the Bap1 colony, which carries non-B6 blocks.
   - The genotype contrast drawn **inside** the states does use the percentile-normalized tracks (all 18 state matrices list `H2AK119ub/H3K27ac/H3K27me3 Ctrl/Mut` plotting tracks), so it carries the mark offsets found in O1. Recomputed on both scales from Astra's 50 bp repacks of those tracks, over readable autosomal bins, with depth scale = share of the library's readable total ([state_genotype_scale.tsv](results/state_genotype_scale.tsv), [per library](results/state_genotype_library_sums.tsv)):

   | Panel | Mark in state | Lab scale log2 mut/ctrl (segments; ±5 kb deepTools weighting) | Depth scale | Dates with depth effect < 0 |
   |---|---|---|---|---|
   | 1I | H2AK119ub, state 12 | +0.17; +0.17 | +0.42; +0.42 | 0/4 |
   | **1L** | **H2AK119ub, state 3** | **−0.22; −0.22** | **+0.02; +0.03** | 1/4 (segments, min −0.013); 0/4 (windows) |
   | 2C | H3K27ac, state 12 | −0.26; −0.18 | −0.43; −0.36 | 3/3 |
   | 4E | H3K27me3, state 12 | +1.02; +1.07 | +0.81; +0.85 | 0/3 |
   | 4F | H3K27me3, state 14 | +0.93; +0.92 | +0.71; +0.70 | 0/3 |
   | 4J | H3K27ac, state 3 | +0.62; +0.49 | +0.43; +0.29 | 0/3 |
   | (heatmap, no panel) | H2AK119ub, state 2 | −0.37; −0.34 | −0.12; −0.09 | 4/4 |
   | (heatmap, no panel) | H3K27me3, state 2 | +0.02; +0.02 | −0.19; −0.20 | 3/3 |

   **1L is the only cited panel whose direction depends on the scale.** On the lab percentile scale, H2AK119ub falls by about 15% in bivalent state 3. On the depth scale it is flat or slightly higher, and on no collection date does the ±5 kb aggregate fall. Using only Ctrl1–4 v Mut1–4 (the `addison_` matrices) gives −0.24 lab vs +0.03 depth ([4 v 4](results/state_genotype_scale_ub_4v4.tsv)). A second route, summing the bigWigs directly with pyBigWig exact stats over the state 3 segments (no readable-bin mask), gives −0.2224 lab and +0.0209 depth, against −0.2223 and +0.0214 from the h5 repacks ([code](code/verify_1L_bigwig.py), [log](logs/verify_1L_bigwig.log)). Neither scale is per nucleus (O1, O4, O5). So 1L's "reduced H2Aub within bivalent loci" holds only on the percentile scale and cannot be stated as a measured loss. The other five panels keep their direction on both scales; only magnitudes move with the mark offsets (H2AK119ub −0.24, H3K27ac +0.17 to +0.18, H3K27me3 +0.21 in these pooled totals).
   - The state 2 heatmap (141,450 segments) is close to a domain-weighted average: 91.5% of segment centres have another within 5 kb, and the ±5 kb windows merge into 23,637 distinct 10 kb windows ([segment_spacing.tsv](results/segment_spacing.tsv)). Heatmap rows are not independent loci.

## Separate model in the Hi-C project (relevant to "Hi-C anchor classes")

The Hi-C cluster pipeline trained its own models (`/data2/rs_256/hic/cool/mariner_hi-c/cluster/outputs/bap1_late/chromHMM*`): a 12-state 5-mark model and 15/18-state 9-mark models. The inputs were peak BEDs (`BinarizeBed -peaks`), not reads. The run logs (`cluster/logs/chromhmm_9mark_48731723.out`, `...724.out`) show these inputs:

- wild-type P94 single-replicate peaks for H3K27ac, H3K27me3, H3K4me1 and H3K4me3;
- `CTCF.bed` (source not traced);
- Bap1 adult control H2AK119ub (`P51_K119ub_ctrl_intersect.bed`);
- Bap1 control ATAC (`consensus_control.bed`);
- wild-type P94 H3K9ac;
- **wild-type P12 H3K9me3** (an early-age input, documented by Zara as a limitation).

No mutant peaks entered. These models are not the source of the 251230 BEDs. They differ in state numbering, chromosome set and composition. For example, 66–68% of state 2 bins are Quiescent in the Hi-C models ([hic_model_correspondence.tsv](results/hic_model_correspondence.tsv)).

## Limitations

- Mark composition is estimated from peak calls, not from the model's read-level binarization. Single-replicate SEACR peaks underestimate presence (for example, state 2 has only 0.29–0.32 H3K27me3 peak coverage, although its defining emission is H3K27me3). The proxies identify state types; they do not reproduce emission probabilities.
- The Parmar link rests on the citation, the 15-state palette, emission-type agreement with Fig 6F and the age signature. It does not rest on a file-level match. Fig 6F orders rows by H2AK119ub emission and does not print state numbers, so the indices 2, 3, 12, 14 cannot be matched to it.
- The depth scale is a share of each library's readable total and is not a per-nucleus scale. The lab and depth columns bracket two closures. They do not fix the absolute amount.
- The panels show deepTools heatmaps of the same tracks. Panel artwork and the exact matrix used for each panel were not verified. Both the 4 v 4 (`addison_`) and 6 v 6 (`Bullarda__`) H2AK119ub matrices exist, and both are tested above.
- Slack was searched read-only. The August 2023 file list exists only as a screenshot, which I did not open.

## Proposed corrections

1. **Methods (minor, documentation).** Add a ChromHMM paragraph to the Methods: ChromHMM v1.18, 15-state late model of Parmar et al. 2025, wild-type C57BL/6J P94, two pooled replicates per mark, eight marks, IgG control, BinarizeBed, state indices 2/3/12/14 and the 200 bp segment BEDs used. Change the ref 39 citations in the 1L, 2C, 4E, 4F and 4J legends to refs 8 and 40. Ask the lab member who exported the files which Gaulton-lab run they came from. If it was the May or June 2023 round, the H3K9ac input was a P13 library, and one file name also contains "Cdh1 mut".
2. **4J legend (minor).** Replace "ChromHMM-defined bivalent promoters" with "ChromHMM bivalent state (H3K4me1, H3K27me3 and H2AK119ub; 19.5% of 11,901 segments within ±1 kb of a protein-coding TSS)". The H3K27ac increase there holds on both scales (+0.43 depth, +0.62 lab).
3. **1L (major: crosses zero).** Do not state that H2AK119ub is reduced in bivalent loci. Replacement: lab percentile scale −0.22 log2 (6 v 6), depth scale +0.02 (segments) or +0.03 (±5 kb), with 0 of 4 collection dates negative for the ±5 kb aggregate. The reduction depends on the normalization. The facultative-heterochromatin state (state 2) keeps a decrease on both scales (−0.12 depth, 4/4 dates; −0.37 lab) and could support the heterochromatin statement instead, with the same scale caveat as O1.
4. **File naming (note).** `251230-...-EmissionState12-activepromoter.bed` contains state 14. Several heatmap directories also name the bivalent BED "state12".
5. **Magnitudes (note).** If numbers are quoted for 1I, 2C, 4E, 4F or 4J, give both scales from the table above.

## Proposed register entries (for primary Opus to integrate into `memory/hypotheses.md`)

- *CH1, provenance check, completed.* The 251230 state BEDs come from a 15-state model consistent with Parmar et al. 2025's wild-type P94 late model. The adult age signature holds (late-only vs early-only H3K4me1 in state 12: 11.0% vs 0.4%). There is no sign of mutant input (mutant-only active-mark peaks fall in the bivalent state). The model file is not on EC2, and the run round (and so one possible P13 H3K9ac input) is unresolved.
- *CH2, test after outcome.* Is 1L robust to the percentile offset? No. Lab −0.22 vs depth +0.02/+0.03. The other five ChromHMM panels keep their sign.
- *CH3, note.* State 3 is not promoter-centred (19.5% of segments at protein-coding TSS ±1 kb).

## Reproduce

```bash
cd /data2/codex/research/reviews/opus_audit/chromhmm
bash code/provenance.sh results                       # checksums, labels, palettes, Parmar methods text
/data2/codex/work/environments/astra/bin/python -I code/state_overlap.py --out results     # state x peak-set table
/data2/codex/work/environments/astra/bin/python -I code/state_context.py results           # WT vs Bap1-ctrl, Hi-C models, TSS, spacing
/data2/codex/work/environments/astra/bin/python -I code/state_genotype_scale.py results    # lab vs depth scale per state
/data2/codex/work/environments/astra/bin/python -I code/subset_4v4.py results              # 4 v 4 H2AK119ub sensitivity
/data2/codex/work/environments/astra/bin/python -I code/verify_1L_bigwig.py                # independent bigWig route for 1L
```

Logs with UTC start times and exit codes are in [logs/](logs/). The Parmar XML and the Fig 6 image were downloaded from the PMC open-access bucket into `/data2/codex/work/scratch/opus_audit/chromhmm/dl_parmar/`, with md5s in [parmar_chromhmm_methods.txt](results/parmar_chromhmm_methods.txt). Inputs that a script names but this unit does not own: Astra's 50 bp track repacks `/data2/codex/work/retained/signal/adult_{ub,ac,me3}_{ctrl,mut}_all_N.h5`, the Opus readable-bin labels `/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz`, and track dates from `research/investigations/ub_composition/results/p99_other_marks.tsv`.
