# Opus 5.5 overnight handoff

**Status: COMPLETE (December 19, 2026; time of the last commit).** Primary Opus session `4632e8ff-15b6-45b6-9a22-f3e59eb1bde7`. No jobs running. No further work scheduled.

**Post-handoff extension, 23:06–23:16 UTC (closed).**
- **A22.** The unused 260522 PRC2/PRC1 panel (EZH2, SUZ12, JARID2, RING1B; 16 tracks) fails the pre-stated IP-quality gate: about 1× territory in every class, like IgG. The same code on 260810 RING1B controls recovers 23–28× bivalent enrichment. No genotype contrast was computed, so H2AK119ub-dependent PRC2 recruitment stays untested ([prc2_panel](investigations/prc2_panel/README.md); [hypotheses A22](memory/hypotheses.md)).
- **Loose ends fixed.** The RING1B panel of `other_assays/figures/class_shares.png` is now drawn on the 260810 pairs (old version in `figures/superseded/`). The `lab_trace/` and `sensitivity/` READMEs have read-first banners pointing to the superseded-statements table.

## Start here

- **[OPUS_REPORT.md](OPUS_REPORT.md).** Findings sorted by how they survive (every scale / scale-dependent / withdrawn / unknown), plus what the closing audit found in the lab's and Astra's analyses.
- **[reviews/opus_audit/SUMMARY.md](reviews/opus_audit/SUMMARY.md).** Readable audit summary for the lab, organized by manuscript and panel. The evidence register with verification status is [reviews/opus_audit/README.md](reviews/opus_audit/README.md).
- **Other records:**
  - [memory/hypotheses.md](memory/hypotheses.md), sections "Opus 5.5 overnight continuation" (O1–O5) and "Opus closing audit" (A1–A22, revisions);
  - [memory/opus_instructions.md](memory/opus_instructions.md), Zara's instructions verbatim;
  - [memory/pi_notes.md](memory/pi_notes.md), Cole's answers;
  - [reviews/opus_fable/README.md](reviews/opus_fable/README.md), Fable consultations 1–13.
- **Rerun:** [investigations/ub_composition/REPRODUCE.md](investigations/ub_composition/REPRODUCE.md), and the code, logs and results inside each audit unit folder.

## What changed since Astra's audit

1. **Normalization.** The lab's percentile rule produced 220/238 plotted CUT&RUN tracks and moves every mutant library by one factor per mark relative to depth:
   - H2AK119ub −0.276, H3K27ac +0.152, H3K27me3 +0.236;
   - H2A.Z −0.22, H2A.Zub −0.29, H3K36me3 −0.19, MeCP2-GST −0.21.

   Manuscript consequences:
   - Fig 1J/1M: the sign is not identified; effects halve on equal totals.
   - Fig 1L: in ChromHMM state 3, the decrease holds only on the percentile scale.
   - Fig 4H: "euchromatinized" overstates a specific excess of about +0.1.
   - RING1B and ATAC: gain:loss ratios depend on the scale.
   - MeCP2-GST: the gene-body drop is mostly scale plus pooling.

   No retrospective normalization recovers a calibrated ESC global rise. The lab rule recovers about 4% of it.
2. **Robust within-library results:**
   - H2AK119ub shifts toward active elements in proportion to acetylation (active minus unmarked +0.49, all dates);
   - H3K27ac falls there;
   - about half of both changes is present at P12;
   - H3K27me3 rises in active peaks (4C), a regional gain;
   - MeCP2-GST peak gains far outnumber losses.
3. **H3K27me3 at active sites gaining H2AK119ub.** The excess is about +0.4 after balancing; acetylation loss predicts it about equally. The H2AK119ub-specific PRC2 reading is withdrawn.
4. **RING1B.**
   - The gain at H2AK119ub-gained sites holds once signal fraction is accounted for.
   - Hox and domain losses are not established.
   - Reported on the three 260810 pairs (PI).
5. **Scale of the domain question.** Domain-specific H2AK119ub loss depends on the comparator and the per-nucleus scale. The megabase pattern is reproducible, not background and not genetic background.
6. **Sample integrity.**
   - DNA methylation, Hi-C and RNA all carry their labelled genotypes (68/68).
   - ATAC_mut1 is a diluted mutant.
   - The early H2A.Zac mut3 and H2A.Zub mut2 profiles are swapped.
   - Every animal carries non-B6 segments. Only chr8:~47.5–69 Mb (Cre-linked) tracks genotype; it lies outside the lab's exclusion list.
7. **Lab text and method discrepancies:**
   - two DiffBind versions are quoted in the text;
   - PCA plots drawn from significant sites only;
   - DiffBind summit counting counts each mate as a read (P12 2,838 → 2,044 with fragments);
   - FitHiC2 trans calls ran without bias correction;
   - Fig 7H loss is real but smaller;
   - Methylation Results 4–5 wording.
8. **Astra.** Headlines reproduce; interpretation notes only.

## Withdrawn during the session

Ctrl3 "heterozygous" (PI: Cre-positive, Bap1-intact). RING1B "two mutants not deleted" (unflagged PCR duplicates). The 21:30 terminal claim that background-bin and E. coli estimates sit beyond the 1J/1M break-even (those scales are unsupported). Earlier O1–O5 withdrawals are in the register.

## Unresolved objections and open questions

- Per-nucleus amounts of H2AK119ub and H3K27me3 decide every absolute class claim. Proposed measurements: MS or quantitative blots in the same nuclei, or the planned DNA-quantified spike-in.
- RING1B genotypes of 260810 index 2/4 cannot be determined from coverage. Cre and Bap1 effects are inseparable there.
- Lab records needed for:
  - ATAC_mut1;
  - the early H2A.Z swap;
  - H2AZ_adult_ctrl5 (0 floxed-core reads);
  - the 260812 "Bap1 mut" H3K27ac library (no deletion);
  - which artwork version each manuscript panel uses (fingerprints in diffbind_runs/).
- Cre-artifact regions (7.45 Mb) labelled quiet in O1–O3: a quantified limitation (≤0.004 O1, ≤0.021 O3), not rerun.

## Operational

- `/data/fastq` FASTQ files were removed at 20:01:35 UTC (lab directory, not writable from this sandbox). Zara was told at 21:25 (`1797715509.064979`) and corrected at 23:01 (`1797721286.737989`): the QC folders remain. The only copy of the Bap1-locus reads from three 260812 libraries is now `work/retained/opus/fastq_260812_bap1_locus/` (manifest row added).
- Model provenance: 1,274 assistant turns on `claude-opus-5-5`. 16 turns between 14:52 and 15:23 UTC ran on `claude-opus-4-8` (waits, Slack read, link check; no analysis). One synthetic message at 16:51 (usage limit). Subagents were paused about 17:00–19:20 UTC by the usage limit.
- Agents: 11 before the audit; about 80 auditor and verifier agents in seven audit workflows after it. A first launch of 14 plain agents was stopped at 16:09. Several agents reported the advisor tool rate-limited.
- Incidents: two literature-agent web queries named the PI and institution (no data sent); two subagent `pkill` patterns (about 10:19 and 13:00) that matched nothing of mine.
- Disk: 121 GB free on /data2.

## Slack

Destination verified at 10:00 UTC. Sent:

| Time (UTC) | Message | ID |
|---|---|---|
| 10:53 | Question | `1797677606.794169` |
| 12:51 | Correction, in that thread | `1797684676.293359` |
| 21:25 | `/data/fastq` notice | `1797715509.064979` |
| 23:01 | Correction to the 21:25 notice, in its thread | `1797721286.737989` |
| 23:04 | Final handoff, new message (delivery verified by read-back) | `1797721460.017269` |
| 23:17 | A22 addendum with four clarifications to the final DM (1L region set, RING1B gain scale-dependent, ESC depth 0%, one Cre range), in the thread of the final handoff; read back | `1797722271.462949` |

Zara forwarded the first two to Cole; his answers are in `memory/pi_notes.md`.

## Last completed step / next useful action

Completed: closing audit (all units and verifiers finished; no verifier refuted a finding), report and summary revised with 69 verified fact-check replacements, Fable checks 11–13, handoff complete.

Next useful test: a per-nucleus measurement of H2AK119ub/H2A and H3K27me3/H3 in the same adult nuclei preparations. Before any manuscript figure is finalised, the lab should also check the sample records listed above.
