# Review - Opus Audit - Genotype Sweep DNA Hi-C RNA - Verify - Overview

Source file: research/reviews/opus_audit/genotype_sweep_dna_hic_rna/verify/README.md
# Verification of the genotype sweep (DNA methylation, Hi-C, RNA)

Adversarial verifier for primary Opus's closing audit, December 19, 2026, 20:41–21:10 UTC. Unit under review: [../README.md](../README.md) and [../genotype_dna_hic_rna.tsv](../genotype_dna_hic_rna.tsv). Wherever I could, I recomputed with different code and tools from the auditor's: the tabix CLI and awk instead of pysam, samtools instead of k-mers, STAR's own junction table, a new cre probe set that keeps the FASTQ headers, and a different Hi-C coverage proxy. Scratch: `/data2/codex/work/scratch/opus_audit/genotype_sweep_dna_hic_rna_verify/`.

## Verdict in one paragraph

**The headline holds for the 50 rows I rechecked.** These are 16 evoC pools, 8 deep EM pools, 12 Hi-C replicates and 14 adult RNA libraries; none contradicts its label. I did not recheck the 10 P11/P12 RNA rows, the 4 pilot EM rows or the 4 pilot WGBS rows. The recomputations agree with the auditor:
- **Core and flank counts:** the evoC, deep EM and Hi-C retentions match exactly, or within the range when I used a different Hi-C proxy.
- **evoC Atoh1 ratios:** identical.
- **Hi-C Atoh1 × chr8-insertion contacts:** identical, 168–224 and 626–673 in mutants and 0–1 in controls.
- **STAR 5|13 junctions:** 0 in every adult control and 1–11 in every adult mutant.

**G1 (Ctrl6 expresses Cre) is confirmed as an observation.** The Ctrl6 reads are stranded RNA and carry the same construct context as mutant Math1-Cre transcripts.
- **Surprising magnitude.** Ctrl6 has 17 distinct cre fragments, 0.93 per million pairs. That is 4 to 17 times every labelled mutant (0.06–0.24).
- **Out-of-date premise.** The auditor's framing ("H2AK119ubLateCtrl3 … partly deleted", "possibly Bap1-heterozygous") rests on a reading primary Opus withdrew at 19:30 UTC. Cole's recorded answer is that H2AK119ubLateCtrl3 is "a cre positive, bap1 intact control" ([pi_notes](../../../../memory/pi_notes.md)). That record concerns the CUT&RUN library; its link to RNA Ctrl6 rests only on matching date, sex and birth date.
- **Bap1 state unresolved.** RNA cannot tell intact from heterozygous Bap1 in Ctrl6. P(0 junctions | fl/+;Cre) is 0.06–0.20 depending on the junction detector. Ctrl6's exon retention, 0.67, is the lowest of seven controls.
- **Severity.** Unless the requested sensitivity refit shows that dropping Ctrl6 moves adult RNA estimates materially, G1 is better graded minor. It describes a Cre-positive control in a mostly Cre-negative control group, not a demonstrated mislabel.

G3 and G4 are confirmed, with corrections to their reasoning. G5's adult part is confirmed; its P11/P12 part was not rechecked.

## Recomputed key numbers

| Quantity | Auditor | Verifier | How |
|---|---|---|---|
| evoC core/flank sums, all 16 pools | e.g. mut-F-B2 132/4552, ret 0.2926; pooled mut 0.218 (adult), 0.274 (P12) | identical for all 16 (adult controls 0.861–1.071, mutants 0.185–0.293; P12 0.898–1.170 / 0.218–0.318) | `tabix` + `awk` on the quant exports ([code](code/evoc_recount.sh), [rows](results/evoc_bap1_cpg_rows.tsv), [log](logs/evoc_check.log)) |
| Deep EM retention, 8 pools | ctrl 0.84–1.12, mut 0.15–0.21; mut_F2 0.152 | identical (2592/25809; mut_F2 0.1520) | `awk` on the lab feature tables ([code](code/em_recount.sh), [table](results/em_recount.tsv)) |
| Hi-C retention | ctrl 0.89–1.08, mut 0.17–0.24 | different proxy (cis partners ≥ 50 kb, anywhere on chr14; core bins 31,254–31,256 kb only): ctrl 0.93–1.06, mut 0.17–0.23 | hicstraw, own code ([code](code/hic_check.py), [table](results/hic_check.tsv)) |
| Hi-C Atoh1 × chr8 insertion trans contacts | 0–1 / 168–673 | identical: adult 0,0,0 / 168,224,184; P13 0,1,0 / 626,645,673 | same windows, own code |
| evoC Atoh1 Cre marker | 0.50–0.58 / 1.22–1.58 | identical to 3 decimals | `tabix` ([code](code/evoc_atoh1.sh), [table](results/evoc_atoh1_verify.tsv)) |
| Adult RNA 5\|13 junction, controls / mutants | 0 in all controls; 33 STAR fragments in mutants | STAR SJ.out.tab: 0 in 7/7 controls; mutants 1, 5, 9, 1, 3, 11, 3 (sum 33) | [log](logs/star_sj_lookup.log) |
| Adult RNA exon 6–12 retention | ctrl 0.73–1.44, mut 0.23–0.49 (k-mer) | samtools bedcov: ctrl 0.67–1.34, mut 0.25–0.51; log ratio vs auditor's k-mer r = 0.994 | [code](code/rna_bam_depth.sh), [table](results/rna_bam_depth.tsv), [retention](results/rna_bam_retention.txt) |
| Adult RNA *cre* reads | Ctrl6 40 [28 distinct]; other controls 0; mutants 1–10 | see the G1 table below | own 22-mer probes, full records ([probes](code/cre_probes.py), [stream](code/cre_stream.sh), [reads](code/cre_reads.py)) |

## G1: adult RNA control RNAseqLateCtrl6 expresses Cre (major → minor; partly confirmed)

**What holds.**
- **Counts.** My probe set, all 22-mers of the 1,032 bp cre ORF (ENA X03453.1, 485–1516), finds exactly the auditor's per-mate counts for the libraries I re-streamed: Ctrl6 18 + 22; Ctrl7 0 + 0; Mut6 5 + 3; Mut7 5 + 5. All 14 adult libraries were re-streamed ([status](results/cre_stream_status.tsv), [reads](results/cre_reads_all.tsv), [log](logs/cre_reads.log)). Every per-mate count equals the auditor's except Mut4, where I find 0 + 2 reads (the auditor found 0 + 1).

| Library (flowcell:lane) | reads | read pairs | distinct fragments | per M pairs | R1 anti / R2 sense |
|---|---:|---:|---:|---:|---|
| Ctrl1–5 (22T7VGLT3:3), Ctrl7 (22N3YNLT3:7) | 0 | 0 | 0 | 0 | — |
| **Ctrl6 (22N3YNLT3:7)** | 40 | 22 | **17** | **0.93** | 18/18, 22/22 |
| Mut1, Mut2, Mut3, Mut4, Mut5 (22T7VGLT3:3) | 4, 10, 6, 2, 2 | 2, 6, 4, 2, 1 | 2, 6, 3, 2, 1 | 0.11, 0.24, 0.09, 0.11, 0.06 | Mut1 1 of 2 R1 antisense, 1 of 2 R2 sense; Mut2 5 of 6, 3 of 4; Mut3–5 all as expected |
| Mut6, Mut7 (22N3YNLT3:7) | 8, 10 | 6, 5 | 4, 3 | 0.19, 0.16 | all as expected |

Ctrl6 therefore has 4 to 17 times the cre fragments per million of every labelled mutant. For a Cre-positive control, that is unexpected and unexplained. Possible reasons, none tested: lower transgene expression in Bap1-null granule cells; two transgene copies; or added cre RNA from outside the animal (see item 4).
- **Fragments, not reads.** Ctrl6's 40 reads are 22 read pairs and 17 distinct fragments. At the same depth, Ctrl6 (18.2 M pairs) has about 0.93 distinct fragments per million pairs. The same-lane mutants Mut6 and Mut7 have 0.19 and 0.16.
- **Strand: RNA, not DNA.** In Ctrl6 all 18 R1 reads are antisense to cre and all 22 R2 reads are sense, as expected for a dUTP-stranded mRNA library; DNA would give mixed orientations. Mut3–Mut7 follow the same pattern. Mut1 and Mut2 each have one or two reads in the other orientation, so a small unstranded component exists in some libraries, but none in Ctrl6. Ctrl6's reads come from 16 tiles, so they are not one optical cluster.
- **Same construct as the mutants' transcripts.** Four Ctrl6 reads extend 64–65 nt upstream of the cre ATG. They carry an SV40-type NLS (ATG GCA CCC AAG AAG AAG AGG AAG GTG, M-A-P-K-K-K-R-K-V) and 5′ sequence `…GTCGAGGAGCGCAGCCTTCCAGAAGCAGAGCGCGGCGCC`. Mutant Mut2, sequenced on a different flowcell and run (22T7VGLT3:3), carries the same 5′ context. Three Ctrl6 reads run past the stop into `AATTCTGCAGATATCCAGCACAGTGGCGGCCGCTCGAGTCTAGAG…`. Mut6 (same lane) and Mut4 (the other flowcell) carry the identical 3′ context. Ctrl6's cre transcript therefore has the same structure as the Math1-Cre transcripts in labelled mutants.
- **Same lane.** Ctrl6, Ctrl7, Mut6 and Mut7 (2024-07-25) were sequenced on flowcell 22N3YNLT3 lane 7. The other ten adult libraries were on 22T7VGLT3 lane 3 (FASTQ headers).
- **Linked libraries.** RNA Ctrl6/Ctrl7, H2AK119ub Ctrl3/Ctrl4 and H3K27me3 Ctrl2 are all males, born 2024-06-05 and collected 2024-07-25 (public metadata), as the auditor stated.

**What I add or correct.**
1. **The PI record changes the framing, but it covers the CUT&RUN library only.** The auditor's README calls H2AK119ubLateCtrl3 "Cre-positive and partly deleted" and reads Ctrl6 as possibly fl/+;Cre. Primary Opus withdrew the heterozygous reading at 19:30 UTC after Cole's answer: "H2AK119ubLateCtrl3 is a cre positive, bap1 intact control" ([settle_ctrl3 revision](../../settle_ctrl3/README.md#revision-after-the-pis-answers-1930-utc), [pi_notes](../../../../memory/pi_notes.md)). A Cre-positive littermate control on 2024-07-25 is therefore on record; the manuscript says only "sex matched-littermate controls". RNA Ctrl6 is linked to that animal only by date, sex and birth date. The simplest reading is a Cre-positive control, probably the same animal. That would make the control group heterogeneous (1 of 7 Cre-positive) rather than mislabelled, but this is not proven.
2. **The junction P-value depends on the detector; the conclusion does not.** The auditor's P(0 | fl/+;Cre) = 0.057 uses k-mer counts: mutant odds 56/28 = 2.00, Ctrl6 n(5|6) = 8. STAR's unique junction table gives mutant odds 33/26 = 1.27 and Ctrl6 n(5|6) = 7, hence P = 0.20 ([log](logs/junction_test.log)).
   - **Not mate double-counting.** 5|6 counts barely differ between the methods (28 k-mer reads vs 26 STAR pairs); only 5|13 does (56 vs 33). That pattern points to STAR missing short overhangs on the unannotated 5|13 junction.
   - **More sensitive detector.** The k-mer count is the more sensitive detector, and mixing it with STAR's n gives 0.08 ([log](logs/shared_and_depth.log)). A reasonable range for Ctrl6 is 0.06–0.20.
   - **Conclusion unchanged.** Either way RNA cannot exclude fl/+;Cre for Ctrl6, as the auditor said. fl/fl;Cre stays excluded: P = 1.4 × 10⁻⁴ from STAR junctions alone, plus exon retention. The other adult controls' P-values are detector-dependent in the same way (STAR: 0.03–0.63; k-mer: 0.002–0.24). I do not revise the auditor's list beyond noting this.
   - **P11/P12 not rechecked.** I make no claim about the P11/P12 bound beyond the small mate-counting inflation implied by the adult 5|6 comparison.
3. **Ctrl6's exon retention is suggestive but not decisive.** samtools gives 0.67, the lowest of seven adult controls (others 0.80–1.34) and about the fl/+ expectation of (1 + 0.33)/2. The control log SD is 0.23, so this is about 1.7 SD below intact.
   - **Combined with the junction result** (P 0.06–0.20 under fl/+), the likelihood ratio runs from about even to about 3:1 favouring an intact allele pair. Not decisive.
   - **The presumed same animal's CUT&RUN library** was also the lowest of about 30 controls (0.51). If the libraries share an animal, two lowest-in-group values mildly favour heterozygosity. The PI record says intact.
   - **Report as unresolved**, not as heterozygous.
4. **Lane 7 shows possible molecule-level cross-talk, but it cannot account for Ctrl6.** One Ctrl6 fragment is identical on both mates to one Mut6 fragment (spots SRR37101560.15042308 and SRR37101601.1873568, different tiles; [log](logs/shared_read_mates.log)).
   - **Possibly coincidence.** Identical single reads also recur between libraries on different flowcells (Mut5 and Mut6 share an R1 but not its mate; Mut3 and Mut4 share an R2; [log](logs/shared_and_depth.log)). Read starts are therefore biased, and a coincidence cannot be excluded.
   - **Too small to matter.** Either way, it cannot explain Ctrl6's other 16 distinct fragments, because Mut6 has only 4. Contamination by Mut6 RNA at a level giving four times Mut6's cre would also bring tens of 5|13 junction reads; Ctrl6 has 0.
   - **Index-specific bleed remains open.** Bleed from an unseen high-Cre Math1-Cre library on lane 7 that shares an index with Ctrl6 cannot be excluded from these data. The auditor's "Ctrl7 has none" rules out uniform lane bleed only. Given the DNA evidence of a Cre-positive control on this date, a Cre-positive animal is the simpler explanation.

**Corrected effect.**
- **Observation.** One adult RNA control (1 of 7) contains *cre* mRNA from the Math1-Cre construct, at 4–17 times the per-million level of every labelled mutant. This is most simply a Cre-positive control animal, consistent with the PI's record of a Cre-positive, Bap1-intact control on 2024-07-25; the link to that record is circumstantial.
- **Bap1 state unresolved.** P(0 junctions | fl/+;Cre) is 0.06–0.20, and exon retention is 0.67.
- **Severity.** Minor unless the sensitivity refit without Ctrl6 changes adult RNA estimates materially. It is a heterogeneity in the control group, not a demonstrated mislabel.
- **The auditor's proposed fix stands:** refit adult RNA without Ctrl6 and confirm the genotype in the lab records.

## G3: evoC mut-F-B2 is intermediate and EM of the same mice is not (confirmed, minor)

- **Recount and robustness.** I recomputed 0.2926 exactly. It is not driven by a few CpGs: leaving out one core CpG at a time gives 0.285–0.299, and the per-CpG median is 0.297 (other adult mutant pools 0.189–0.209) ([log](logs/evoc_check.log)).
- **Discrepancy size.** The evoC–EM log difference is 0.656, with SEs 0.124 (evoC) and 0.205 (EM): z = 2.7, not "about 2.8".
- **Some of the gap is the window.** The EM core covers only the rows wholly inside the core, ending at 31,256,538; the evoC core runs to 31,256,791. In evoC, the 3′ end of the core (14 CpGs in exon 12, next to the intron-12 loxP) has higher retention than the rest in three of four mutant pools: 0.218–0.368 vs 0.144–0.259 ([log](logs/evoc_subwindow.log)). Controls in that sub-window span 0.74–1.44, so this is only suggestive. Restricted to the EM span, evoC mut-F-B2 is 0.259, against 0.144–0.238 for the other pools, so it is no longer an outlier. Its log difference from EM falls from 0.66 to 0.53, about a fifth less.
- **Conclusion unchanged.** No relabelling is indicated. One intact mouse (0.48) is excluded in both assays; a fl/+;Cre member is excluded by EM only.

## G4: mouse 3193 (H3K36me2 S8) sits in a recombined pool (confirmed, with a corrected argument)

**Pooling records.** [cohorts/results/adult_evoC.tsv](../../../../investigations/cohorts/results/adult_evoC.tsv) and [deep_EM_evoC.tsv](../../../../investigations/cohorts/results/deep_EM_evoC.tsv) place 3193, 3198 and 3194 in evoC-Bap1-mut-F-B2 and EM mut_F2, with nominal fractions 0.333 each. [k36_to_pools.tsv](../../../../investigations/cohorts/results/k36_to_pools.tsv) links 3193 to `260221 index 21 … mut4 H3K36me2` (submission name ctrl4).

**Correction.** The auditor also argues that a Cre-negative 3193 would lower the Atoh1 marker. A Cre-positive, Bap1-intact control (the PI's Ctrl3 genotype) would not, so Cre positivity no longer separates a mutant from a control. Only Bap1 retention does that. Retention still excludes an intact 3193:
- evoC 0.293: upper limit 0.373 < 0.48.
- EM 0.152: upper limit 0.227 < 0.46 (intact) and < 0.32 (fl/+;Cre at EM ρ = 0.186).

**Assumption.** The conclusion depends on equal DNA contributions within the pool.

## G5: P11/P12 RNA labels and adult detection limits (note; partly verified)

**Adult.** Verified above with samtools and STAR. Junction P-values depend on the detector (G1, item 2); the auditor's statement that RNA cannot exclude fl/+;Cre in several adult controls stands.

**P11/P12.** Not rechecked: the data are public SRA and there are no BAMs on EC2. The labels rest on the auditor's k-mer counts: 5|13 reads are 0 in 5 controls and 8–78 in 5 mutants, and retention is 0.93–1.06 vs 0.26–0.34. In the adult data, 5|6 k-mer reads exceed STAR read pairs by only about 8% (28 vs 26). Mate double-counting should therefore inflate the auditor's "P ≤ 1.3 × 10⁻⁴" only slightly. I have no evidence that it is materially wrong.

## G2 and G6 (notes)

G2's numbers are reproduced: evoC, EM and Hi-C retention, and both Cre markers. Two additional observations:
- **Hi-C trans proxy.** Retention from trans contacts is higher in mutants (0.31–0.48) than from cis contacts (0.17–0.23); controls are 0.88–1.07 either way. All twelve still classify correctly. Possible reasons, untested: random inter-molecular ligation favouring non-recombined nuclei, or noise at 52–149 core contacts.
- **Hi-C off-target window.** A chr8 window 5 Mb from the insertion also has Atoh1-window contacts in mutants only (25–57 vs 0). This fits the transgene's Atoh1 enhancer copy lying on chr8. The auditor's choice of control window, on chr6 2 Mb away, is the appropriate one.

G6 (EM feature-table proxy; pilot WGBS too sparse) was not re-examined beyond the EM recount.

## Limitations of this verification

- P11/P12 RNA, the pilot EM and WGBS rows, the Hi-C batch link, and the auditor's null calibration (φ, τ) were not recomputed. My checks address counts and classifications, not interval widths.
- I did not refit adult RNA differential expression without Ctrl6.
- The construct-context match shows that Ctrl6's cre transcript has the same structure as Math1-Cre mutant transcripts. It cannot show that the transcript came from Ctrl6's own cells rather than an index-specific bleed from another Math1-Cre library on lane 7.

## Proposed register entry (for primary Opus)

**Verification of the genotype sweep.**

*Scope.* Recounts with independent tools reproduce every evoC, EM and Hi-C core/flank sum and both Cre markers (50 rows rechecked). None of these libraries contradicts its label. P11/P12 RNA and the pilot rows were not rechecked.

*Ctrl6.* Adult RNA Ctrl6 carries stranded *cre* mRNA with the Math1-Cre construct's 5′ and 3′ context. It has 17 distinct fragments (0.93 per M pairs), 4 to 17 times every labelled mutant (1–6 fragments, 0.06–0.24 per M). It is most simply a Cre-positive control, consistent with the PI's record of a Cre-positive, Bap1-intact control on 2024-07-25; the link to that animal is unproven. RNA cannot determine its Bap1 state: P(0 junctions | fl/+;Cre) is 0.06–0.20 depending on the junction detector, and exon retention is 0.67. Recommended: refit adult RNA without Ctrl6 as a sensitivity analysis.

*Corrections to the audit:*
- G1 framing: the "partly deleted, possibly heterozygous" premise was withdrawn at 19:30 UTC. Grade minor unless the refit matters.
- G4: the Cre-marker argument is withdrawn; the conclusion rests on retention.
- G3: z = 2.7; about a fifth of the log gap is explained by differing core windows.
- Mut4 *cre* reads: 2, not 1.

## Reproduce

From this folder, `PY=/data2/codex/work/environments/astra/bin/python`, `MPY=/data2/codex/work/environments/mariner_env/bin/python`, `S=/data2/codex/work/scratch/opus_audit/genotype_sweep_dna_hic_rna_verify`:

```bash
$PY code/cre_probes.py results/cre_probes22.txt results/cre_orf.fa
bash code/cre_stream.sh results/cre_probes22.txt $S/cre RNAseqLateCtrl6 RNAseqLateCtrl7 RNAseqLateMut6 RNAseqLateMut7 RNAseqLateCtrl1 RNAseqLateCtrl2 RNAseqLateCtrl3 RNAseqLateCtrl4 RNAseqLateCtrl5 RNAseqLateMut1 RNAseqLateMut2 RNAseqLateMut3 RNAseqLateMut4 RNAseqLateMut5
$PY code/cre_reads.py results/cre_orf.fa results/cre_reads_all.tsv $(for f in $S/cre/*.cre.tsv; do [ -s $f ] && echo $f; done)   # non-empty files only
bash code/evoc_recount.sh results/evoc_bap1_cpg_rows.tsv && $PY code/evoc_check.py results/evoc_bap1_cpg_rows.tsv results/evoc_retention_verify.tsv
$PY code/evoc_subwindow.py results/evoc_bap1_cpg_rows.tsv
bash code/evoc_atoh1.sh > results/evoc_atoh1_verify.tsv
bash code/em_recount.sh > results/em_recount.tsv
OMP_NUM_THREADS=1 $MPY code/hic_check.py results/hic_check.tsv
bash code/rna_bam_depth.sh results/rna_bam_depth.tsv
$PY code/junction_test.py results/star_sj_bap1.tsv   # star_sj_bap1.tsv = logs/star_sj_lookup.log without the comment line
```

The commands with their UTC timestamps are in [logs/](logs/). `rna_bam_depth_attempt1_failed.log` is a first run that put every exon in one class because awk compared exon numbers as strings; the fix is in the script.
