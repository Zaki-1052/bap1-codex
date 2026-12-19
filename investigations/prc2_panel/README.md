# The 260522 PRC2/PRC1 CUT&RUN panel: an IP-quality gate failure

**Bottom line.** The panel cannot test whether PRC2 components move to sites gaining H2AK119ub. The panel is the 260522 adult Bap1 Math1-Cre cerebellum CUT&RUN: EZH2, SUZ12, JARID2 and RING1B, each two controls and two mutants, 16 libraries.

- **All four antibodies fail the pre-stated gate.** In every library, signal sits at about 1× readable territory in every chromatin class, like the cerebellar IgG.
- **The method is sound.** The same code applied to three good 260810 RING1B control tracks recovers their known enrichment.
- **What it means for the lab.** This agrees with Cole's instruction to use only the 260810 RING1B data, and extends it to the EZH2, SUZ12 and JARID2 tracks from the same run. These 16 tracks should not be used as PRC2 or PRC1 occupancy data. No genotype contrast was computed, so the PRC2 question stays open.

Analysis by Opus 5.5 after the closing audit, 23:06–23:13 UTC, December 19, 2026. This is entry A22 in [hypotheses](../../memory/hypotheses.md).

## Question

The closing audit (A3, [me3_matching](../../reviews/opus_audit/me3_matching/README.md)) found two associations at active sites that gain H2AK119ub. The H3K27me3 gain tracks H2AK119ub gain, and it tracks H3K27ac loss about equally. H3K27me3 alone cannot separate them.

PRC2 occupancy could. JARID2 binds H2AK119ub and recruits PRC2.2, so it is the most direct readout of H2AK119ub-dependent recruitment.

Neither Astra nor Opus had analyzed this panel before.

## Records made before any signal was examined

The predictions were committed at 23:06 UTC (`9d02d8c`). The gate, the amended outcomes and the support rule were committed at 23:10 UTC (`e6bfb72`), after advice from Fable (consultation 12). All are in [hypotheses A22](../../memory/hypotheses.md).

**The gate.** It applies per antibody. Both controls must reach at least 2.0× territory in H3K27me3-only domains and in bivalent bins. The IgG maximum over any class is 1.37×.

**The preparation check.** The 260522 RING1B controls must resemble the 260810 RING1B controls:
- Spearman correlation of at least 0.8 with the 260810 control profile;
- bivalent enrichment of at least 5×.

An antibody that fails the gate is reported as uninformative, and no genotype contrast is computed for it.

## Inputs

**Tracks.** `/media/rs_256/normalization/sorted_260522_index_{29..44}_Bap1Math1_adult_{ctrl,mut}_{1,2}_{EZH2,SUZ12,JARID2,RING1B}_S{71..86}_L001_aligned_reads.bam_norm.bw`:
- lab base tracks, RPKM coverage, duplicates included;
- no BAMs are on disk.

**Sequencing records.**
- Libraries have 8.0–20.6 M read pairs, with about 45% aligned on the hard-masked lab index (`/data2/rs_256/workdir/logs/260522_index_*.bowtie2`).
- FastQC duplication is 16–34% (`/data/fastq/260522_report.html`).

**Genotype.** Floxed-core coverage, pooled by numbered animal, is consistent with the labels:

| Animal | Core / flank reads |
|---|---|
| ctrl_1 | 13/86 |
| ctrl_2 | 11/70 |
| mut_1 | 1/57 |
| mut_2 | 4/69 |

No sample sheet was found, so "one animal split across four antibodies" is an inference from the names.

**Segments.** The me3_matching partition, copied to `/data2/codex/work/retained/opus/me3_matching_segments/`: 2,707,764 segments of readable autosomal 50 bp bins with constant O1 class and DiffBind overlay.

**Positive control.** `/media/rs_256/normalization/sorted_260810_index_{1,3,5}_Bap1Math1_adult_ctrl_RING1B_S{9,11,13}_aligned_reads.bam_norm.bw`. These are the same pipeline and format. Fragment-based class enrichment for the matching libraries is in [other_assays/results/library_enrichment.tsv](../ub_composition/other_assays/results/library_enrichment.tsv).

## Results

[Enrichment per library](results/enrichment.tsv) · [Gate](results/gate.tsv) · [Preparation check](results/prep_check.tsv) · [Log](logs/gate.log)

Enrichment over readable territory:

| Libraries | Domains (H3K27me3 only) | Bivalent | Active | Unmarked intergenic |
|---|---|---|---|---|
| EZH2, 4 libraries | 1.06–1.15 | 1.22–1.59 | 1.22–1.47 | 1.00–1.03 |
| SUZ12, 4 | 1.03–1.13 | 1.23–1.60 | 1.19–1.32 | 1.00–1.05 |
| JARID2, 4 | 1.02–1.06 | 1.16–1.26 | 1.19–1.29 | 1.01–1.04 |
| RING1B 260522, 4 | 1.03–1.66 | 1.13–2.66 | 1.11–1.43 | 1.00–1.06 |
| **Positive control:** RING1B 260810 controls, same code | 7.60–10.39 | 23.25–28.38 | 4.11–4.44 | 0.39–0.52 |
| Reference: RING1B 260810 controls, fragments | 7.2–9.4 | 21.6–26.4 | 4.8–5.2 | 0.37–0.49 |
| Reference: cerebellar IgG (O5) | 0.95–1.37 over all classes | | | 0.985 unmarked |

- **Gate.** Minimum control enrichment is 1.02–1.06 in domains and 1.13–1.23 in bivalent bins. All four antibodies fail.
- **Preparation check.** The 260522 RING1B controls reach bivalent 1.53 and 1.13 (Spearman with the 260810 profile 0.86 and 0.54). The check fails, so the preparation as a whole is treated as failed.
- **No genotype contrast.** None was computed for any antibody. The 260522 RING1B mutant libraries show more enrichment than its controls (bivalent 1.85 and 2.66). With signal this close to background, that is a difference in IP efficiency between libraries, which is why the gate exists. It is not interpreted.

## Interpretation and limits

- **What failed.** At this enrichment, the specific signal is a few percent of each library at most. The tracks are dominated by background.
- **Possible causes.** The data cannot tell apart antibody failure, digestion or input problems, a protocol variant the lab has already set aside, low abundance of these proteins on chromatin in adult granule neurons (EZH2 and JARID2 in particular may be low in postmitotic neurons), a labelling problem, or tracks that are not what their names say.
- **H2AK119ub-dependent PRC2 recruitment stays untested** in these cerebellar data. The A3 conclusion is unchanged: two partly separable associations, H3K27me3 gain with H2AK119ub gain and with H3K27ac loss.
- **What would test it, if the lab wants this question answered.** A PRC2 CUT&RUN (JARID2 and SUZ12 at minimum) with an IgG per genotype and the DNA-quantified spike-in design ([norm_literature/review.md](../../reviews/opus_audit/norm_literature/review.md) §6). Before quantifying, check enrichment over territory in H3K27me3 domains, as here.

## Rerun

```bash
cd /data2/codex/research/investigations/prc2_panel
PY=/data2/codex/work/environments/astra/bin/python
$PY -I code/segment_signal.py list | xargs -P 16 -n 1 $PY -I code/segment_signal.py   # 16 panel tracks
for i in 1 3 5; do echo POS_RING1B_260810_ctrl_idx$i; done | xargs -P 3 -n 1 $PY -I code/segment_signal.py
$PY -I code/segment_signal.py summarize
$PY -I code/gate.py
```

- Per-segment signal is written to `/data2/codex/work/retained/opus/prc2_panel/signal/` (about 22 MB per library).
- The first launch failed because the sandbox provides no POSIX semaphores for `multiprocessing` ([log](logs/segment_signal_attempt1_failed.log)). The script now runs one process per library.
