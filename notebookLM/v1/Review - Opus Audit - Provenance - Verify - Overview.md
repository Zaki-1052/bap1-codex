# Review - Opus Audit - Provenance - Verify - Overview

# Verification of the provenance audit

Adversarial check of [../README.md](../README.md), the audit of the IgG tracks, the Figure 1J/1M panels and H2AK119ubLateCtrl3. Work ran from 19:44 to 20:16 UTC on 2026-12-19. All lab locations were read-only. Code is in [code/](code/), logs with UTC stamps are in [logs/](logs/) and tables are in [results/](results/). Scratch is in `/data2/codex/work/scratch/opus_audit/provenance_verify/`. It holds the cached FASTQ heads, the cre SAMs and the listing logs. No Slack message was sent. I read one existing message.

## Verdicts on the minor findings

| ID | Auditor's claim | Verdict | Corrected effect |
|---|---|---|---|
| PROV-2 | The IgG `mut` track is not in `/media/rs_256/pearson_corr/` | **Confirmed** | Only the register and task text are wrong. Opus's [igg_background.py](../../../../investigations/ub_composition/code/igg_background.py) failed at that path on its first attempt and then read `anjali_tests/pearson_corr/`. No number changes. |
| PROV-5 | H3K27me3LateCtrl2 is the same Cre-positive "ctrl-1". Dropping its pair moves domain-minus-quiet from −0.292 to −0.237. | **Partly confirmed** | Cre carriage is confirmed by an independent route. The arithmetic is exact. Three parts are incomplete or inferred (see below). |
| PROV-6 | Plotted H3K27me3 tracks 1 and 2 are swapped relative to the public numbering | **Confirmed**, decisively, by a second method | Corrected date labels: 2024-01-03 +0.164, 2024-07-25 +0.374, 2025-04-01 +0.171. The mean stays +0.236. H2AK119ub (12/12) and H3K27ac (10/10) numbering is correct. |

### PROV-5 in detail

- **Cre is in the library itself, not only near Atoh1.**
  - I streamed the first 2,000,000 records per mate from the public FASTQs and aligned each mate locally to P1 *cre* (X03453.1). A hit needed ≥50 aligned bases and AS ≥80 ([v5_cre_reads.sh](code/v5_cre_reads.sh), [counts](results/v5_cre_counts.tsv), [log](logs/v5_cre_reads.log)).
  - Read pairs with a *cre* mate:

    | Library | Pairs with a *cre* mate |
    |---|---:|
    | H3K27me3LateCtrl2 | **211** |
    | Same-date mutant LateMut2 | 186 |
    | LateCtrl1 | 1 |
    | LateCtrl4 | 0 |

  - Hits cover the *cre* gene, with mean AS 194 ([positions](logs/v5_cre_positions.log)).
  - Index bleed cannot give a control more *cre* than the mutant it shares the date with.
  - A first run compared AS as text in awk. I killed it and kept it as invalid ([log](logs/v5_cre_reads_attempt1_awk_string_bug_killed.log)).
- **Footprint.**
  - Under the auditor's definition I reproduce the values exactly: 938.62 for LateCtrl2 and 150.48 for H2AK119ubLateCtrl3 ([v2_footprint.py](code/v2_footprint.py), [table](results/v2_footprint.tsv)).
  - My alternative counts overlapping fragments against all of chr6 outside ±200 kb. It gives smaller absolute values and keeps the same order:

    | Library | Value | Other controls | Mutants |
    |---|---:|---:|---:|
    | H3K27me3LateCtrl2 | 433.8 | 50–65 | 317–424 |
    | H2AK119ubLateCtrl3 | 129.8 | 17–26 | 88–115 |

  - The number depends on the definition. The order does not.
- **"Same animal" is inferred.**
  - Library identity rests on input-read matching: `240725-index-9-BAP1-P51-ctrl-1-H3K27me3` against public spots, 0.993 ([me3_identity.tsv](../../../../investigations/ub_composition/other_assays/results/me3_identity.tsv); I re-opened the Bowtie 2 logs, [list](logs/logs_240725.txt)).
  - The donor link to H2AK119ub index-1 "ctrl-1" rests only on the shared label plus Cre in both. No SNP or other animal-level marker was tested.
- **Size of the effect** ([v4_me3_loo.py](code/v4_me3_loo.py), [log](logs/v4_me3_loo.log)).
  - By pairs, without the Cre-positive pair:

    | Quantity | All 4 pairs | Without it | Change |
    |---|---:|---:|---:|
    | Domain-minus-quiet | −0.292 | −0.237 | −18.8% |
    | Active | +0.641 | +0.521 | |
    | Quiet | +0.055 | +0.019 | |

  - By collection date, the unit the later register uses ([me3_selection_check.tsv](../../../../investigations/ub_composition/results/me3_selection_check.tsv)):

    | Domain set | All 3 dates | Without 2024-07-25 | Change |
    |---|---:|---:|---:|
    | Control-defined domains | −0.320 | −0.251 | −21.4% |
    | P12-defined | −0.335 | −0.272 | |
    | 2022 | −0.319 | −0.261 | |
    | Mutant-defined | −0.172 | −0.094 | −45% |

  - The sign stays negative in every set.
  - **Context the auditor left out:**
    - The shift is within ordinary leave-one-out variation. Dropping 2025-04-01 pair 3 instead gives −0.386.
    - **The pair's extremity comes from the Cre-positive control, not from the mutant** ([v6](code/v6_quiet_share_by_library.py), [log](logs/v6_quiet_share_by_library.log)).
      - LateCtrl2 has the lowest quiet share of the four controls (0.307, against 0.369–0.393) and the highest control-domain share (0.398, against 0.299–0.334).
      - LateMut2 lies inside the mutant range (quiet 0.344, against 0.350–0.419; domain 0.325, against 0.240–0.308).
      - So this one control looks the most H3K27me3-enriched, which widens its pair's contrast.
      - Whether that reflects Cre carriage, IP efficiency or chance is untested. With one Cre-positive library, the question cannot be tested here.
  - **Combined with PROV-6:** the +0.374 lab-scale H3K27me3 offset belongs to this Cre-positive pair. Without it, the offset mean is **+0.167** (+0.164, +0.171), not +0.236. The auditor's "mean unchanged" covers only the relabelling.
- **Severity.** Minor, borderline major on the date unit (−21%). It is a sensitivity analysis, not a defect: Cre-positive controls are a legitimate design choice. It should be reported with its leave-one-out range.

### PROV-6 in detail

- **Why a second method was needed.** The auditor's chr19 whole-signal correlations separated candidates by as little as .007 (plotted ctrl2: .933 against .926). That evidence rested mainly on the footprint.
- **Method.** A plotted track and its public library come from the same fragments, so they share sampling noise. I took log1p depth-normalized 1 kb bins on chr1–10, keeping bins with mean public count ≥5. That left 249,380 bins for H3K27me3, 731,871 for H2AK119ub and 246,180 for H3K27ac. I removed the per-bin mean of same-genotype tracks within each set, which does not use the disputed numbers, and correlated the residuals ([v3_track_identity.py](code/v3_track_identity.py)).
- **Results:**
  - **H3K27me3** ([log](logs/v3_identity_H3K27me3.log)): true pairs r .79–.96. Every other pair ≤ .35. The best matches are plotted ctrl1 → LateCtrl2 (.907), ctrl2 → LateCtrl1 (.937), mut1 → LateMut2 (.787) and mut2 → LateMut1 (.935). Numbers 3 and 4 match their own libraries.
  - **H2AK119ub:** all 12 match their same-numbered libraries (r .90–.95, runner-up ≤ .35) ([log](logs/v3_identity_H2AK119ub.log)).
  - **H3K27ac:** all 10 match (r .87–.96, runner-up ≤ .23) ([log](logs/v3_identity_H3K27ac.log)).
  - This closes the auditor's open point on H3K27ac. The per-date H2AK119ub lab-scale values (−0.299, −0.435, −0.172, −0.200) keep their dates.
- The `code_main` audit unit independently reports the same swap.

## Re-opened evidence for the note-level findings

- **Cole's Slack message, read once.** Group DM `C09UUA4MBPD`, ts `1797701006.417849`, 09:23:26 PST. The quotes match word for word: "For 1j and 1m they are derived from all the same 6 replicates of H2AK119ub CUT&RUN data using the method outlined in parmar et a. 2025. H2AK119ubLateCtrl3 is a cre positive, bap1 intact control." and "Attached some IgG negative control bigwigs." The attachments are `IgGnegCtrl1.bw` (45.4 MB) and `IgGnegCtrl2.bw` (34.1 MB).
- **PROV-1, IgG tracks.**
  - The md5 identity is reproduced ([log](logs/prov2_paths.log)). The ctrl track is `a803d4e2…` in all three locations and the mut track is `84c59a53…`.
  - The floxed-interval ratios are recomputed with per-base `values()`: 2.093 and 2.575 ([v1](code/v1_igg_bap1.py), [log](logs/v1_igg_bap1.log)).
  - **The auditor's comparator range is on a different scale.** Its 0.09–0.58 comes from fragment midpoints. On the bigWig scale, plotted mutants run 0.04–0.75 and Ctrl3 is 0.47, so the scales overlap there.
  - **The conclusion still holds.** The within-IgG mut/ctrl ratio of ratios is 1.23, against about 0.23 expected under deletion.
    - A binomial P ≈ 1×10⁻⁷ uses approximate pair-equivalent counts (about 25 of 42), derived from signal per pair. Treat it as order of magnitude only.
    - The dates carry the "not from the Bap1 cohorts" conclusion independently.
  - **Dates and logs.**
    - Track mtime is 2023-02-02 21:41 UTC. The earliest public Bap1 collection is 2023-08-15, and the earliest BAP1-named log is 230927 ([dates](logs/dates_check.log)).
    - The Bowtie 2 logs show 221121 index 47 (merged, 2023-02-06, 7.46 M concordant pairs) and 221129 index 7 (merged, 2023-02-01, 7.77 M). No 221121 index-48 log exists.
  - **Unverifiable by me:** the 2023-01-31 and 2022-11-11 Slack messages behind the Cdh1, P13 and index 47/48 attribution (not re-opened).
  - **Note for O5 (an observation, not a conclusion).** In the auditor's [rank log](../logs/atoh1_genomewide_rank.log), the IgG tracks are enriched a median 363–370× at the top-500 SUZ12 bins.
    - Those same bins give H3K9me3 1,384–1,642× but H3K27me3 only 73–93×. The set therefore probably includes alignment-artifact hotspots, not only Polycomb CpG islands.
    - The IgG tracks have strong local hotspots alongside O5's near-uniform class shares (0.985 in unmarked chromatin). Their nature was not examined.
- **PROV-3, Figure 1J/1M.**
  - Methods line 499 of `bap1-paper.md` says what the auditor quotes ("quantitation of signal within predefined regions using edgeR and limma").
  - The 4,077 versus 4,139 table counts are consistent: 4,139 includes 62 xlsx files that were not opened.
  - My spot search of the 7 `.Rhistory`, `.Rapp.history` and `.nb.html` files found no `lmFit`, `eBayes` or `topTable` ([log](logs/rhist_search.log)).
  - **Limits of the negative search:** xlsx files, Slack-only notebooks and laptop-only files were not covered.
  - **Unverifiable by me:** the 2024-11-05 Fisch messages (not re-opened).
- **PROV-4.** The PI statement is confirmed, as is Cre in the reads (above).
  - The floxed interval in H2AK119ubLateCtrl3 by fragment overlap (MAPQ ≥30, de-duplicated) is 13 against 45 flank fragments, ratio 0.50. Other controls give 0.79–1.57 and mutants 0.08–0.58. I computed the ratios by hand from the `bap1_del_q30u` and `bap1_flank_q30u` columns of [v2_footprint.tsv](results/v2_footprint.tsv), using lengths 2,759 and 4,782 bp; no log prints them. That matches the auditor's midpoint count of 11 against 44 (0.43).
  - The reads cannot separate +/+ from fl/+.
- **PROV-7.** Reproduced with samtools: H2AZ_ctrl_5_late has 0 reads over the floxed interval against 113 in the flanks (0 against 104 at q30 proper). ctrl_1 has 14 against 104 by q30 proper pairs (14 against 115 by all reads) ([log](logs/prov7_and_truncated.log)).
- **PROV-8.** Not re-checked.
- The truncated `IgG_aligned_ctrl.bw` does fail to open (`bwg->idx is NULL`).

## Key numbers recomputed independently

| Number | Reported | Mine | Method |
|---|---|---|---|
| IgG md5 identity | ctrl = IgGnegCtrl1, mut = IgGnegCtrl2 | Same | md5sum, all 5 files |
| IgG floxed ratio | 2.09, 2.58 | 2.093, 2.575 | `values()` per base instead of `intervals()` |
| Footprint H2AK119ubLateCtrl3 | 150.5 | 150.48 (auditor's definition); 129.8 (mine) | New code; alternative background and overlap counting |
| Footprint H3K27me3LateCtrl2 | 938.6 | 938.62; 433.8 (mine) | As above. Order agrees; the value depends on the definition. |
| *cre* reads, H3K27me3LateCtrl2 | Not measured | 211 pairs per 2 M, against 186 in the mutant and 0–1 in controls | New orthogonal test |
| H3K27me3 domain-minus-quiet | −0.292 → −0.237 | −0.2920 → −0.2372; by date −0.320 → −0.251 | Recomputed from Opus's tables |
| Floxed reads, LateCtrl3 | 11/55, ratio 0.43 | 13/58, ratio 0.50 | Overlap instead of midpoint |
| Earliest Bap1 collection versus IgG mtime | 2023-08-15 versus 2023-02-02 | Same | Metadata and `ls` |

## Proposed register entries (for primary Opus)

- PROV-6 is confirmed by residual identity (r .79–.96 against ≤ .35). Relabel the H3K27me3 lab-scale offsets as 2024-01-03 +0.164, 2024-07-25 +0.374 and 2025-04-01 +0.171. H2AK119ub and H3K27ac numbering is verified.
- PROV-5: one of four adult H3K27me3 controls (2024-07-25) carries *cre*. It is also the most enriched control (lowest quiet share and highest domain share), and the cause is untested. Report domain-minus-quiet as −0.32 over 3 dates, or −0.25 without that date. The leave-one-out range by pair is −0.24 to −0.39, with all signs negative. The H3K27me3 lab-scale offset is +0.17 without that date. The donor's identity with H2AK119ubLateCtrl3 is inferred from the label.
- PROV-2: cite `/media/rs_256/anjali_tests/pearson_corr/IgG_aligned_reads_mut.bw` in O5.

## Commands and process notes

The Python commands below were run from this folder with `/data2/codex/work/environments/astra/bin/python -I`. Tools: bowtie2 2.x, curl and samtools from `mariner_env/bin`.

- `code/v1_igg_bap1.py`. The first run computed whole-chromosome totals with per-base `values()` and was too slow. I killed it (PID 11943), switched the totals to interval sums and reran it ([log](logs/v1_igg_bap1.log)).
- `code/v2_footprint.py` ([log](logs/v2_footprint.log)).
- `code/v3_track_identity.py H3K27me3 | H2AK119ub | H3K27ac`.
- `code/v4_me3_loo.py`.
- `code/v6_quiet_share_by_library.py` ([log](logs/v6_quiet_share_by_library.log)).
- `bash code/v5_cre_reads.sh 2000000`. Attempt 1 used string comparison in awk; I killed it (PIDs 31425, 1021, 1022). Attempt 2 is valid. It fetched only public SRA-source FASTQ heads. The retained scratch includes the 2 M-record FASTQ heads (about 4.1 GB, reproducible) and the *cre* SAMs.
- `samtools view -c` for H2A.Z ctrl_5 and ctrl_1 ([log](logs/prov7_and_truncated.log)).
- Read-only `ls`, `md5sum` and `find` listings ([ls](logs/ls_igg.log), [re-opened logs and Methods](logs/reopen_checks.log)).
- One Slack read of `C09UUA4MBPD` at ts `1797701006.417849`.
