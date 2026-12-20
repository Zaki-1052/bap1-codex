# Review - Opus Audit - Genotype Sweep Chromatin - Overview

Source file: research/reviews/opus_audit/genotype_sweep_chromatin/README.md
# Genotype sweep: do chromatin libraries carry the Bap1 recombination state their labels imply?

Delegate of primary Opus (audit unit `genotype_sweep_chromatin`). Work ran 16:19–16:33 UTC and 19:21–20:15 UTC on December 19, 2026. The session was paused for about 2 h 45 min between those times (no work ran). Inputs read from the lab's read-only trees, outputs only in this folder and `work/scratch/opus_audit/genotype_sweep_chromatin/`. No messages sent.

**Short answer.** I examined 248 chromatin libraries: 240 in the Bap1 Math1-Cre cohort and 8 wild-type normal-development controls.

- **155 carry the Bap1 state their label implies** at the floxed exons, including one 260812 library by cross-cohort comparison.
- **72 are too sparse** at this 2.7 kb locus to classify.
- **Two disagree with their label, with independent Cre-transgene support:**
  - **ATAC_mut1** is labelled mutant but has mostly intact Bap1 and little Cre DNA.
  - **H2AK119ubLateCtrl3** is labelled control but carries Cre and shows borderline partial loss of its Bap1 core (upper bound 1.00), as the primary found. This may be a legitimate fl/+;Cre control genotype rather than a labelling error.
- **One more disagrees at the Bap1 locus alone:** the one **260812 "Bap1 mut" library** I could process (H3K27ac, index 18) shows no deletion in the sequenced tissue against every H3K27ac reference. Its tissue and age are unrecorded, and *cre* reads do not separate labels in that run.
- **Four other libraries disagree only at the Bap1 locus**, without Cre support. One of them (H3K36me3 i38) is a Cre-like mutant with partial recombination, not a mislabel. The rest are best read as chance or unresolved.
- **RING1B.** The primary's conclusion that two RING1B "mutants" show no deletion is **not established per library** once PCR duplicates (41–81% library-wide) and double-counted mates are removed. A pooled suspicion survives, and depends on the flank definition.
- **Antibody swap.** Two early H2A.Z-family mutant libraries carry the other antibody's genome-wide profile (H2A.Zac mut3 ↔ H2A.Zub mut2). The swap is in the lab BAMs and in the lab's plotted genotype bigwigs.
- **Deleted inputs.** All FASTQs in `/data/fastq` disappeared at 20:01:35 UTC. This unit's commands only read those files; the cause is unknown. Nine of the twelve 260812 libraries could not be processed.
- **Robustness.** With counts halved for dispersion (φ = 2), 99 of the 154 count-based "consistent" calls keep their class; the rest become unresolved (35) or flank-dependent (17).

## Question

CUT&RUN, CUT&Tag, ATAC and GST-MeCP2 libraries are genomic DNA. Where Math1-Cre recombined the floxed Bap1 allele, exons 6–12 (and the intron segments between the loxP sites) are gone. Does every chromatin library carry the recombination state that its genotype label implies? Follows [settle_ctrl3](../settle_ctrl3/README.md).

## Inputs

[libraries.tsv](libraries.tsv) ([inventory.py](inventory.py), [log](inventory.log)); raw listings in [inventory_raw/](inventory_raw/README.md). One canonical file per library:

| Source | Libraries | Notes |
|---|---:|---|
| Lab BAMs, counted directly | 135 + 8 WT | ATAC adult 6v6 (indexed `sorted_ATAC*`); H2A.Z / H2A.Zac / H2A.Zub adult 5v5, 6v6, 6v6 (the 34 Astra-matched copies in `investigations/variant/results/bam_metadata.tsv`) and early 4v5 each (`*_early_sorted_2/sorted`); GST-MeCP2 adult 8v8 (250724, 250917, 260404), P13 5v5 (260226), P12 2v2 (260404); RING1B 4v4 (260810, 260430); P12 H2AK119ub, H3K27ac, H3K27me3 4v4 each; Parmar normal-development H2AK119ub (8 wild type, reference only) |
| Public realigned fragment parquets (recounted) | 45 | adult H2AK119ub 6v6, H3K27ac 5v5, H3K27me1 4v4, H3K27me3 4v4, H3K4me3 4v3 |
| Lab bigwigs only (no BAM on EC2) | 57 | H3K36me2 7v5 by file name, H3K36me3 6v6 (260221); CTCF PCI 1v1 and NEB 1v1 (260417); EZH2, SUZ12, JARID2 3v3 each and RING1B 2v2 (260430, 260522); RING1A, DNMT3A, H3K4me3 one mutant each (260430); H3K4me3 controls (260221, 260404) |
| FASTQ only | 12 listed, 3 processed | 260812 "Bap1" and "PRC1" ctrl/mut × H2AK119ub, H3K27ac, H3K27me3 (CJF37). The other nine were deleted from `/data/fastq` mid-run (section 9) |

No H3K36, CTCF, EZH2/SUZ12/JARID2 or DNMT3A BAM exists on EC2, and the trimmed-FASTQ folders named in the BAM headers are empty. The PRC1-inhibition tracks (250806, 250819) and 250716 "brain" libraries are outside the Bap1 cohort and were not classified. The DPA sample sheets point at many BAMs that are no longer on EC2; their public equivalents are the parquets.

## Method

**Windows** (mm10, lab hard-masked reference): core = exon 6 start to exon 12 end of ENSMUST00000022458, chr14:31,254,033–31,256,791. Flank A (the primary's) = 10 kb each side, 31,243,401–31,253,400 and 31,257,401–31,267,400. Bap1 shares a bidirectional promoter with Phf7 at about 31,251,000, inside the left flank, so I added **flank B**, which drops 31,249,001–31,253,400 (promoter and Bap1 exons 1–5). Peaky marks change at that promoter with genotype (for RING1B, 80% of flank-A fragments sit in it).

**Counting** ([count_bam.py](count_bam.py), [count_parquet.py](count_parquet.py)). Read 1 of proper pairs, MAPQ ≥ 30 (mate MAPQ ≥ 30), flags 3844 excluded, |TLEN| 1–2,000, assigned by fragment midpoint. Duplicates are not marked in these BAMs, so the primary count is **fragments collapsed on identical (start, TLEN)**; raw fragments and samtools-style read counts are kept as sensitivities.

**Bigwig-only libraries** ([count_bigwig.py](count_bigwig.py), [calibrate.py](calibrate.py)). Lab `_norm.bw` tracks are 50 bp bins holding integer multiples of one unit, verified to a relative 1e-5. On 99 libraries with both a BAM and a bigwig, the bigwig core/flank-B ratio tracks the BAM ratio: Spearman 0.989, median log2(bigwig/BAM) −0.05, IQR −0.14 to 0.04 ([calibration.tsv](calibration.tsv)). Effective fragments = units / 7.24 for histone marks, or units / 21.3 for Polycomb factors and CTCF (the median units per collapsed fragment of the histone and RING1B validation libraries). The intervals from these effective counts are approximate.

**Retention.** For each library, retention = (core/flank) / (pooled core/flank of the other labelled controls of the same mark × stage × count source). The 95% interval is the exact conditional (Fisher) interval of the 2×2 table, which also carries the reference's uncertainty.

**Rules fixed before the retention results** (I had already looked at raw core and flank counts for some libraries): states from the interval on each flank were deleted (hi < 0.8, lo ≤ 0.45), partial (hi < 0.8, lo > 0.45), intact (lo > 0.45, hi ≥ 0.8) and unresolved. A label flag required both flanks.

**Added after the first results (as advised before them):**
- A mark-calibrated two-reference class, testing the library against pooled controls and against the pooled other mutants of its mark.
- A requirement that a Bap1 disagreement be corroborated by a Cre marker pointing the same way before it is called a mismatch.
- A dispersion sensitivity (counts ÷ 2).

The following are removed from the reference pools, iterated to a fixed point ([analyze.py](analyze.py)): libraries flagged by the threshold rule on both flanks (this includes H2AZ_adult_ctrl5, although I read it as probably chance), corroborated mismatches, and documented label conflicts. Keeping H2AZ_adult_ctrl5 in the H2A.Z adult control pool would lower that reference slightly; no H2A.Z adult verdict depends on it.

**Cre markers.** Two density ratios are compared within mark, using same-batch controls and mutants where the batch has both. The first is the Atoh1 window chr6:64,725,000–64,735,000 against 1 Mb on each side; the Math1-Cre transgene carries Atoh1 enhancer DNA. The second is the chr8 insertion-site window 49,660,000–49,835,000 against 2 Mb on each side. A marker is used only where the labelled control and mutant medians differ ≥ 1.5-fold. The Atoh1 marker separates labels cleanly in most marks (for example H2A.Zub adult, controls 2.4–3.7 vs mutants 10–16; H3K36me3, 7.5–14 vs 33–108). It is uninformative in H3K4me3, early H2A.Z and crosslinked RING1B, because those marks bind the Atoh1 locus. The chr8 marker is mark-dependent and reverses in adult H2A.Z.

**Same animal.** Libraries were grouped where records or metadata suggest one mouse ([animal_groups.tsv](animal_groups.tsv)): H3K36me2/me3 by mouse tag (preparation sheet); the 260430 and 260522 multi-factor sets by label; P12 public libraries by date, sex, label and replicate. Pooling uses a Mantel–Haenszel odds ratio over each library's own 2×2 table.

## Results

### 1. Overall

[genotype_chromatin.tsv](genotype_chromatin.tsv) (one row per library; full columns in [genotype_chromatin_full.tsv](genotype_chromatin_full.tsv); per group in [summary_by_group.tsv](summary_by_group.tsv)). The 248 verdicts:

| Verdict | Libraries |
|---|---:|
| Consistent with label (82 controls, 72 mutants, plus 260812 i13 by cross-cohort comparison) | 155 |
| Unresolved because sparse | 72 |
| Corroborated mismatch | 2 |
| Mismatch at the Bap1 locus by cross-cohort comparison, Cre uninformative (260812 i18) | 1 |
| Bap1-only disagreement | 4 |
| Cre marker against the label, Bap1 unresolved | 3 |
| No same-mark control (DNMT3A, RING1A) | 2 |
| Cross-cohort unresolved (260812 i21) | 1 |
| Wild-type references (2 intact, 6 unresolved, none deleted) | 8 | The core is 2.7 kb, so marks with little signal there (adult H3K27me3, H3K4me3, H3K36me2, the Polycomb-factor bigwigs, RING1B after duplicate collapse) cannot be classified per library.

The recombined-allele fraction among labelled mutants (pooled retention, flank B, [mark_levels.tsv](mark_levels.tsv)) lies between 0.11 and 0.30 in every well-counted mark:

| Mark | Mutant retention (95% CI) | Mark | Mutant retention (95% CI) |
|---|---|---|---|
| H3K36me3 adult (bigwig) | 0.19 (0.15–0.26) | GST-MeCP2 adult / P13 / P12 | 0.18 / 0.22 / 0.15 |
| H2AK119ub adult / P12 | 0.19 / 0.15 | H3K27me1 adult | 0.22 (0.16–0.29) |
| H2A.Zub adult / early | 0.11 / 0.24 | H2A.Zac adult / early | 0.30 / 0.24 |
| H3K27ac adult / P12 | 0.29 / 0.14 | ATAC adult (without ATAC_mut1) | 0.19 (0.11–0.32) |

About 70–90% of Bap1 alleles in labelled-mutant preparations are recombined. That fits granule-neuron-dominated nuclei. Retention varies more between mutants than counting alone predicts in some marks (H3K36me3: 0 to 0.36 across six mice). This probably reflects varying non-granule content of dissections.

### 2. Corroborated label disagreements

**ATAC_mut1 (labelled mutant; 2025-03-10; deepest ATAC library, 89 M reads).**
- Bap1 retention is 0.58 (0.37–0.90) on flank B and 0.55 (0.35–0.83) on flank A, against 0.05–0.37 for the other five ATAC mutants. Against those mutants its odds ratio is 3.09 (1.59–6.14).
- Its Atoh1 marker is 5.4. Same-batch controls give 3.1–4.3 and same-batch mutants 13.0–13.3.
- Independent evidence comes from Astra's pUC19 transgene-junction table ([noncg/results/puc19_summary.tsv](../../../investigations/noncg/results/puc19_summary.tsv)). ATAC_mut1 has 2 junction pairs in 71.8 M (0.03 per M). The other five mutants have 36 in 110.5 M (0.33 per M), and all six controls have 0.
- Its BAM keeps unmapped mates. One of its two loxP-bearing reads is an exact recombined-allele junction (FRT–loxP–intron 12, section 7).
- So the library contains some recombined Bap1 and some Cre DNA, but much less than a fl/fl;Cre cerebellum. The three dose estimates of Cre-carrying or recombined material are about 0.1 from the junctions, about 0.2 from Atoh1 and about 0.5 (0.12–0.78) from Bap1 retention.
- Two explanations fit. One is a mixed or contaminated preparation, mostly from a Cre-negative animal. The other is a Cre-negative animal carrying one germline-recombined Bap1 allele, which predicts retention near 0.5 with no Cre DNA; the low but non-zero Cre signal argues for some admixture. A genuinely recombined fl/fl;Cre animal would carry full Cre dose and is excluded.
- Under the dispersion sensitivity, its class changes from "between" to flank-dependent. The Cre evidence does not depend on that.
- This dilutes one of six ATAC mutants in the adult ATAC comparisons.

**H2AK119ubLateCtrl3 (labelled control; 2024-07-25, male).**
- Retention is 0.51 (0.24–1.00) on flank B and 0.48 (0.23–0.93) on flank A, from collapsed counts.
- Its Atoh1 marker is 38.6. Controls give 14–20 and mutants 24–41.
- The primary's conclusion stands in direction: the library carries Cre and has probably lost part of its Bap1 core, so it is heterozygous-like. A fl/+;Cre control would be a legitimate design choice, so this is a disagreement with the assumed control genotype, not necessarily a labelling error.
- On collapsed counts the upper bound reaches 1.0, so "heterozygous" is compatible but not shown.
- H3K27me3LateCtrl2, from the same date and sex, also has a Cre-like marker (223, against 64–68 in other controls). Its core is too sparse (0 of 2 flank-B fragments). Pooling the two gives 0.50 (0.26–0.97).

### 3. Disagreements at the Bap1 locus without Cre support (probably chance; unresolved)

About 80 labelled controls were tested, so a few intervals excluding 1 are expected by chance. Same-label libraries also scatter beyond binomial in some marks (dispersion 1.5–3.4 in ATAC, P12 H2A.Z, P12 H3K27me3 and bigwig H3K36me3).

- **H2AZ_adult_ctrl5.** 0 core fragments against 33 flank-B and 155 flank-A fragments. No read of any MAPQ covers the core in either BAM copy (72–75 flank-B reads); the same-run control has 13 against 86. The chance of this in an intact library is p ≈ 0.006, about 0.4 expected false flags across the controls tested. Both Cre markers are control-like (Atoh1 18.6 vs batch ctrl 17.4 and mutants 32–34; chr8 1.01 vs controls 0.72–1.02 and mutants 0.35–0.67). Possible explanations are chance, or a Cre-negative heterozygous germline-deleted allele (expected retention 0.5; P(0 of 33) ≈ 0.06). The lab genotype record would settle it.
- **ATAC_ctrl6.** 0.47 (0.19–0.99), control-like Atoh1 2.9. Under dispersion 2 it is unresolved.
- **H2AZ_early_ctrl3.** 3 core fragments against 49 flank-B: 0.29 (0.06–0.97). The Atoh1 marker is uninformative for early H2A.Z.
- **H3K36me3 i38 (mouse 3201, mutant).** Partial: 0.36 (0.22–0.57), above the other five mutants (2.2×). It is Cre-like, so this is a mutant with less recombination, not a mislabel. Under dispersion 2 it sits at the mutant level.

### 4. Cre marker against the label, Bap1 unresolved

- **H3K36me2 index 21 (S8), "ctrl4" in the file name.** It is too sparse at the locus (2 of 46) but has a Cre-like marker (1.81, against 0.61–0.97 in controls). Its mouse (3193, preparation label mut4) also gave H3K36me3 index 44, which is clearly deleted: 0.098 (0.038–0.21). This confirms Astra's reading ([cohorts](../../../investigations/cohorts/README.md)) that S8 is a mutant mislabelled at submission. I excluded it from all references.
- **H3K27me3LateCtrl2.** See section 2.
- **SUZ12_260430_i3 (control).** Atoh1 6.4 sits between the other SUZ12 controls (1.8–2.2) and its own-run mutant (46). This is weak. The 260430 control set pooled over four factors gives intact, 0.93 (0.46–1.86), assuming one animal.

### 5. RING1B: the primary's "two mutants without deletion" is suspected, not established

- **Duplication is library-wide.** RING1B libraries have 41–81% position duplicates across chr14:30–35 Mb, against 8–20% (mean 12%) in GST-MeCP2 and 8–31% (mean 14%) in H2A.Zub adult ([dup_check.tsv](dup_check.tsv)). `settle_ctrl3/pair_odds.py` counted both mates with duplicates kept. My reads-based convention reproduces its odds ratios (p1 1.32 vs 1.31).
- **Collapsed counts are much sparser** ([ring1b_pairs.tsv](ring1b_pairs.tsv)). In the core, i2 has 4 against 51 flank-A and i4 has 2 against 35. Every one of the 8 libraries is unresolved, and no within-run pair excludes either deletion or intactness:

| Pair | Reads, both mates (primary) | Raw read-1 fragments | Collapsed fragments |
|---|---|---|---|
| p1 i1/i2, flank A | 1.32 (0.68–2.58) | 1.30 (0.49–3.47) | 1.74 (0.36–7.14) |
| p2 i3/i4, flank A | 0.89 (0.41–1.82) | 0.85 (0.26–2.39) | 0.65 (0.06–3.63) |
| p3 i5/i6, flank A | 0.23 (0.08–0.55) | 0.23 (0.04–0.81) | 0.29 (0.02–2.12) |
| p4 i9/i10, flank A | 0.29 (0.09–0.79) | 0.29 (0.05–1.23) | 0.23 (0.005–2.51) |

- **Pooled, the suggestion survives weakly** ([ring1b_pooled.tsv](ring1b_pooled.tsv)). On collapsed counts, i2+i4 against the four controls gives 1.17 (0.34–3.48) on flank B and 0.96 (0.31–2.54) on flank A. Mantel–Haenszel over the two pairs gives 1.12 (0.39–3.26). For i6+i10 the figures are 0.22 (0.04–0.77) and MH 0.20 (0.05–0.83). The pooled i2+i4 lower bound (0.31–0.39) only just excludes the 0.15–0.30 fl/fl level of other marks.
- **All four RING1B mutants look Cre-carrying.** Their chr8 insertion-site marker is higher than their same-run control in every pair (1.25–1.76 vs 0.78–1.05). Atoh1 is a RING1B target and uninformative here.
- **Direct contrast, i2+i4 against i6+i10** ([ring1b_direct_contrast.tsv](ring1b_direct_contrast.tsv)). The result depends on the flank definition:

  | Counting | Flank B | Flank A |
  |---|---|---|
  | Collapsed fragments | 5.43 (1.02–35.8) | 2.30 (0.47–14.6) |
  | Raw read-1 fragments | 5.95 (2.11–19.1) | 2.11 (0.78–6.63) |
  | Reads, both mates with duplicates | 6.12 (2.97–13.3) | 2.15 (1.07–4.60) |

- **What keeps the suspicion alive.** Three independent observations point the same way: other_assays found the mut1 and mut2 chromatin shares control-like; all four mutants carry the chr8 Cre marker; and the same-lane 260812 "Bap1 mut" H3K27ac library is intact (section 9).
- **Correction.** "Pairs 1 and 2 exclude the 0.2–0.35 range" should become: "on duplicate-collapsed counts, i2 and i4 cannot be classified individually. Pooled, they sit at the control level (1.17, 0.34–3.48) and above i6+i10 on the promoter-free flank (5.4, 1.0–36) but not on the primary's flank (2.3, 0.5–15). Incomplete recombination in those animals is suspected, not established."
- **What remains possible.** Incomplete recombination in those two animals, a dissection with less granule tissue, or chance. Restating the RING1B genotype contrasts from pairs 3 and 4 only remains reasonable as a sensitivity, not a correction.
- **Linked batch.** The 260810 RING1B libraries were sequenced on the same flowcell lane (23YY2FLT4:4) as the 260812 FASTQs (section 9).

### 6. Same-animal consistency

- **All 12 H3K36 mice agree with their preparation-sheet labels** ([animal_groups.tsv](animal_groups.tsv)). Pooled over H3K36me2 and H3K36me3, the six controls give 0.66–1.37 (all intact) and the six mutants 0.03–0.35 (all deleted). Mouse 3193 (S8) gives 0.13 (0.07–0.26). H3K36me2 alone classifies only 2 of 12, so the call rests on H3K36me3.
- **260430.** The control set (EZH2, SUZ12, JARID2, RING1B) gives intact, 0.93 (0.46–1.86). The mutant set (EZH2, SUZ12, JARID2, RING1A, RING1B, H3K4me3, DNMT3A) gives deleted, 0.15 (0.05–0.50). Every library whose sex could be called is male by chrY. This holds if each set is one animal, which is unverified.
- **260522.** ctrl1 intact, 1.05 (0.49–2.26). ctrl2, mut1 and mut2 are unresolved: 1.00, 0.11 (0.01–0.86) and 0.37 (0.12–1.10). The Atoh1 marker separates every control from every mutant (controls 1.8–4.4, mutants 8.3–36). All are female.
- **P12 (2023-08-15 and 2024-12-06 candidate animals).** The four control groups are intact (0.68–1.28) and the four mutant groups deleted (0.06–0.19).
- **Adult H2A.Z family.** Replicate numbers do not identify animals across antibodies. Male libraries are ctrl3/ctrl5/mut3/mut5 for H2A.Zub but ctrl1/ctrl3/mut3/mut5 for H2A.Zac.

### 7. Allele structure: controls are floxed, and one recombined junction in ATAC_mut1

BAMs that keep unmapped mates (all ATAC, P12, and the first-generation H2A.Z copies) hold 0–3 loxP-bearing reads at Bap1 ([loxp_probe.tsv](loxp_probe.tsv), [loxp_reads.tsv](loxp_reads.tsv), [loxp_classify.py](loxp_classify.py)). Their flanks show the allele structure:

| Site | Configuration |
|---|---|
| Intron 5 floxed | FRT–loxP–attB-like (`…GAAGTTCCTATTCTCTAGAAAGTATAGGAACTTCGTCGAG \| loxP \| GTCGAGATATCTAGACCCAGCTTTCTTGTACAAAGTGG…`) |
| Intron 12 floxed | lac/vector–loxP–genomic intron 12 at 31,256,929–31,256,949 (`…GGCGCAACGCAATTAATG \| loxP \| GGTCTGAGCTCGCCATCAG…`) |
| Recombined (Δ) junction | FRT–loxP–intron 12 |

This looks like a KOMP/EUCOMM-style conditional allele.

- **Controls.** Floxed-site reads appear in controls (ATAC ctrl5; H2A.Z, H2A.Zac and H2A.Zub adult controls; H2A.Zub early controls). No Δ junction appears in any control. So at least these controls carry the floxed allele, not wild type. This says nothing about Cre: almost no clear mutant has a Δ-junction read either (ATAC mut2–6 have none), so their absence in controls is uninformative. The controls' Cre status rests on the Atoh1 marker.
- **ATAC_mut1** has one Δ junction read and one intact intron-5 site.
- **Limits.** The counts are far too small to classify libraries. They also cannot recover reads where both mates contain loxP, because those are not placed by position.

### 8. Early H2A.Z-family antibody swap (identity, not genotype)

- **Bap1-locus profile.** At the Bap1 locus, H2AZac_early_mut3 has an H2A.Zub-like promoter share and H2AZub_early_mut2 has an H2A.Zac-like share.
- **chr19 TSS fraction.** Genome-wide, H2AZac_early_mut3 has 0.088, against 0.23–0.35 for the other H2A.Zac early libraries and 0.085–0.14 for H2A.Zub. H2AZub_early_mut2 has 0.287 ([identity_check.tsv](identity_check.tsv)).
- **Profile correlation.** Spearman correlation of 5 kb chr19 profiles with leave-one-out mark centroids ([identity_corr.tsv](identity_corr.tsv)) matches every other library to its own mark (24/24). H2AZac_early_mut3 correlates 0.945 with H2A.Zub and 0.860 with H2A.Zac. H2AZub_early_mut2 correlates 0.953 with H2A.Zac and 0.877 with H2A.Zub.
- **Sex fits the swap.** Each file's chrY level fits a male of the antibody it resembles (0.45 against H2A.Zub males 0.44–0.47; 0.18 against H2A.Zac males 0.12–0.30).
- **Where it appears.** The pattern is present in the first-generation BAMs, the `_2` copies, and the lab's early genotype bigwigs in `/data2/rs_256/genomewide_plots/H2Az_early_genotype_bws/` that Astra used (TSS fraction 0.087 and 0.285; [identity_tracks.tsv](identity_tracks.tsv)).
- **Genotype is unaffected.** Against their apparent mark's controls, both libraries are deleted mutants: 0.26 (0.11–0.56) and 0.16 (0.02–0.65) ([swap_retention.tsv](swap_retention.tsv)).
- **Consequence.** The lab's early H2A.Zac 4v4 genotype set contains an H2A.Zub library as mutant 3, and the early H2A.Zub set contains an H2A.Zac library as mutant 2.
- **Sex by replicate (unverified animal identity).** Early H2A.Z and H2A.Zub mutants 1–5 read M, M, F, F, M by chrY. Early H2A.Zac reads M, F, M, F, M. A simple exchange of the two suspect files would not restore concordance. If replicate numbers track animals in this early series (controls read M, F, F, F in all three marks), H2A.Zac mut2 is also out of order. Recommendation: exchange or drop the suspect files and ask the lab; animal identity is unverified.

### 9. 260812 FASTQs (CJF37; tissue and age unrecorded)

Stage 1 aligns every pair, both lanes, with Bowtie 2 `--local` to a mini-reference ([build_mini_index.py](build_mini_index.py), [fastq_prefilter.sh](fastq_prefilter.sh)): Bap1 ± 22 kb, chrY 0.7–1.4 Mb and P1 *cre*. Stage 2 trims adapters from the hits, counts *cre* pairs, and realigns end-to-end to the full lab index with the lab's options, counting by the BAM rules ([fastq_realign.py](fastq_realign.py), [fastq_counts.tsv](fastq_counts.tsv)). A k-mer `grep -F` prefilter was tried first ([fastq_kmers.py](fastq_kmers.py)) and abandoned: 10 MB/s against about 190 k pairs/s for Bowtie 2. These libraries were sequenced on flowcell 23YY2FLT4 lane 4, the same lane as the 260810 RING1B libraries.

**Inputs deleted mid-run.** Stage 1 finished for H2AK119ub i13 (Bap1 ctrl), H3K27ac i18 (Bap1 mut) and H3K27me3 i21 (Bap1 ctrl). All 48 260812 FASTQs (and the other FASTQs) were listed in `/data/fastq` at 16:21 UTC. At 20:01:35 UTC the directory mtime changed, and only 11 entries (QC reports and folders) remain. This unit's commands only read these files (igzip -dc); the cause is unknown. i21 finished from open file handles and is complete: 46.22M pairs, against about 46.3M expected from its R1 file sizes at the 13.5–13.6M pairs per GB seen in i13 and i18. The other nine (Bap1 i22, i25, i26 and all six PRC1) failed with "missing" ([fastq_prefilter.log](fastq_prefilter.log)). A depth-3 search of `/data/rs_256`, `/data2/rs_256`, `/media/rs_256` and `/home/ubuntu` found no copies. The P12 public-run FASTQs in the same folder are gone too; their BAMs remain. Note also that [inputs.tsv](../../../manifests/inputs.tsv) gives the 260812 path as `/data2/rs_256/fastq/`, which does not exist; the files were in `/data/fastq/`.

**The only local remnants now** are under `/data2/codex/work/scratch/opus_audit/genotype_sweep_chromatin/` (1.8 GB). Primary Opus should retain them:
- `fastq/{H2AK119ub_260812_i13_Bap1_ctrl,H3K27ac_260812_i18_Bap1_mut,H3K27me3_260812_i21_Bap1_ctrl}/`, holding `mini.sam`, `hits_R1.fq`, `hits_R2.fq` and `full.bam`. These are the pairs touching Bap1 ± 22 kb, chrY 0.7–1.4 Mb or *cre*.
- `test_R1.fq` and `test_R2.fq`: the first 2M pairs of i13, lane 4.
- `mini/` (the index).

**Results for the three processed libraries** ([fastq_counts.tsv](fastq_counts.tsv), [fastq_compare.tsv](fastq_compare.tsv), [fastq_compare.py](fastq_compare.py), [finalize.py](finalize.py)).

| Library | *cre* pairs per 10M | Core / flank B (collapsed) | vs adult same-mark controls | vs adult same-mark mutants | Verdict |
|---|---:|---|---|---|---|
| H2AK119ub i13, Bap1 ctrl | 27.0 | 38 / 208 | 1.13 (0.73–1.72) | 5.99 (3.13–12.0) | consistent |
| H3K27ac i18, **Bap1 mut** | 14.6 | 51 / 196 | **1.77 (1.08–2.92)** | **6.12 (3.22–12.3)** | **Bap1 intact** |
| H3K27me3 i21, Bap1 ctrl | 43.3 | 16 / 155 | 0.56 (0.18–2.12) | 3.41 (0.49–147) | unresolved |

- **H3K27ac i18 has no deletion.** Against P12 H3K27ac it gives 1.93 (1.25–2.97) vs controls and 13.4 (5.6–38.8) vs mutants.
- **The *cre* reads cannot genotype these libraries.** They occur in all three, controls included. These libraries shared flowcell 23YY2FLT4 lane 4 with the 260810 RING1B libraries, three of which are labelled Cre-carrying mutants. Index bleed could therefore supply *cre* reads, and H3K27ac yields few *cre* reads even in true mutants (about 20 per 10M in the spike pilot).
- **All three are male** (chrY 0.7–1.4 Mb: 590–839 fragments).
- **Two readings remain.** Either the 260812 "Bap1 mut" animal was not recombined, or the tissue is not one where Math1-Cre recombines (the manifest records neither tissue nor age).
- **Possible link to RING1B.** With the RING1B i2/i4 result on the same lane (section 5), this is worth asking the lab about. Whether the CJF37 animals are the same as the 260810 RING1B animals is unknown.

## Limitations

- **Locus coverage.** The core is 2.7 kb. Many libraries carry fewer than 10 core fragments, and per-library intervals are wide. Absence of a flag is not confirmation for sparse libraries.
- **Bigwig counts are approximate.** Effective counts use a fixed conversion factor and an assumed duplicate rate. Polycomb-factor bigwigs used the conservative RING1B factor.
- **The Cre markers are indirect.** The Atoh1 window measures transgene-borne Atoh1 enhancer DNA plus the mark's binding at Atoh1. The chr8 marker is mark-dependent. Neither identifies Bap1 genotype; together with Bap1 retention they separate "Cre-negative" from "fl/+ with Cre".
- **Dispersion.** Same-label libraries scatter beyond binomial in some groups. The φ = 2 sensitivity removes the class assignment of ATAC_mut1 and H2AK119ubLateCtrl3 by Bap1 alone; their Cre evidence remains.
- **Animal groupings are unverified.** Only the H3K36 tags come from records; the 260430, 260522 and P12 groupings assume one animal per label and replicate.
- **Unknown floxed-allele details.** Exact loxP coordinates were not documented. Some intron sequence flanking the core is also deleted, so the core-only window is conservative.
- **Parquet halving.** The primary's lab-BAM-derived parquets for P12 and RING1B hold only read-1-leftmost pairs (TLEN > 0), about half of the fragments (my comparison: 0.44–0.64 of raw BAM fragments in these windows). This is already diagnosed in [rederive_offsets_background](../rederive_offsets_background/README.md). It widens the primary's P12 intervals. For example, H3K27me3EarlyCtrl2 moves from 0.205 (0.054–0.549) to 0.57 (0.24–1.25) on full collapsed counts, consistent with intact.

## Proposed corrections and register entries

1. **settle_ctrl3, RING1B paragraph (major).** Replace "two of the four RING1B mutant libraries show no Bap1 deletion … pairs 1 and 2 exclude the 0.2–0.35 range" with the collapsed-count result in section 5:
   - per library, unresolved;
   - pooled i2+i4 at 1.17 (0.34–3.48);
   - against i6+i10, 5.4 (1.0–36) on flank B but 2.3 (0.5–15) on flank A;
   - all four Cre-carrying by the chr8 marker.

   It is suspected, not established. Restating RING1B results from pairs 3–4 only (the ring1b_propagation unit) should be presented as a sensitivity, not a correction.
2. **settle_ctrl3, Ctrl3 (minor).** Keep "Cre-carrying". The partial loss is borderline: collapsed-count retention 0.51 (0.24–1.00). "Probably heterozygous" should read "consistent with a fl/+;Cre control (possibly a legitimate control genotype)".
3. **settle_ctrl3, P12 numbers (minor).** P12 retentions from the TLEN > 0 half-parquets should be replaced by full BAM counts. H3K27me3EarlyCtrl2 is not a low outlier.
4. **New (major): ATAC_mut1** is not a typical fl/fl;Cre library (section 2). Report adult ATAC genotype contrasts with and without it. Ask the lab for its genotype and preparation record.
5. **New (major): early H2A.Zac mut3 ↔ H2A.Zub mut2 profile swap** (section 8). Early H2A.Zac and H2A.Zub genotype analyses should be repeated with the two files exchanged or dropped. The sex-by-replicate pattern suggests H2A.Zac mut2 may also be out of order, and animal identity is unverified. Ask the lab whether these libraries were swapped at indexing or upload.
6. **New (note): H3K36me2 S8** is confirmed as a mutant by its own mouse's H3K36me3 library (0.098), supporting Astra's six-pair sensitivity.
7. **New (note): H2AZ_adult_ctrl5** has no core DNA but control-like Cre markers. It is unresolved and probably chance; ask the lab genotype record.
8. **New (note): controls carry the floxed allele** (loxP reads in ATAC, adult H2A.Z-family and early H2A.Zub controls). Their Cre-negative status rests on the Atoh1 marker, not on the loxP reads. The floxed allele has FRT–loxP–attB in intron 5 and vector–loxP in intron 12.
9. **New (minor): 260812 (CJF37) "Bap1 mut" H3K27ac (index 18) shows no deletion in the sequenced tissue** (1.77, 1.08–2.92, against adult H3K27ac controls; section 9). No reported result uses this set. Do not use it as a genotype contrast until the lab confirms the animals and tissue.
10. **New (operational): `/data/fastq` was emptied at 20:01:35 UTC** (not by this unit's commands; cause unknown). The 260812 FASTQs and the P12 public-run FASTQs are no longer on EC2; the scratch remnants listed in section 9 are the only local copies of the 260812 Bap1-locus reads. `manifests/inputs.tsv` row "Bap1 and PRC1" also gives a wrong path (`/data2/rs_256/fastq/`). Primary Opus should record the availability change and ask Zara whether the deletion was intended.

Questions for the lab:
- The genotype and preparation records behind ATAC_mut1 (2025-03-10), H2AZ late ctrl5, RING1B 260810 indexes 2 and 4, and H2AK119ubLateCtrl3 / H3K27me3LateCtrl2 (2024-07-25).
- Whether H2AZac early mut3 and H2AZub early mut2 were swapped.
- The tissue, age and animals of the 260812 (CJF37) libraries, and whether they share animals with the 260810 RING1B run.
- Whether the 260812 FASTQs were deliberately removed from `/data/fastq` at 20:01 UTC on December 19, and where they now are.

## Proposed entry for `memory/hypotheses.md`

> **O-audit genotype sweep (chromatin), December 19, 16:19–20:15 UTC.**
> - **Question and prediction.** Does every chromatin library carry the Bap1 floxed-exon state implied by its label? Prediction made before counting: labelled mutants show retention of about 0.15–0.4 and controls about 1.
> - **Test.** Duplicate-collapsed fragment counts in exons 6–12 against two flank definitions, with exact intervals, in 248 libraries (BAM, public parquet, calibrated bigwig, realigned FASTQ subset). A mismatch needed both flanks and an independent Cre marker (Atoh1 / chr8 / pUC19).
> - **Result.** 155 consistent (99 of 154 count-based calls robust to φ = 2), 72 too sparse. Two corroborated disagreements: ATAC_mut1 (mutant label, mostly intact and low Cre) and H2AK119ubLateCtrl3 (Cre-positive control, borderline partial loss). The 260812 Bap1-mut H3K27ac library is intact by cross-cohort comparison. All 12 H3K36 mice match their preparation labels, and S8 is a mutant.
> - **Revision.** settle_ctrl3's RING1B "no deletion in mut1/mut2" is not established after duplicate collapse (pooled i2+i4 1.17, 0.34–3.48).
> - **Incidental.** Early H2A.Zac mut3 ↔ H2A.Zub mut2 antibody-profile swap. `/data/fastq` emptied at 20:01 UTC.
> - **Conclusion.** The labels are reliable for most marks. Two specific libraries need lab records. RING1B and 260812 need the lab's genotype records.
> - **Evidence.** [README](reviews/opus_audit/genotype_sweep_chromatin/README.md), [genotype_chromatin.tsv](reviews/opus_audit/genotype_sweep_chromatin/genotype_chromatin.tsv).

## Reproduce

```bash
cd /data2/codex/research/reviews/opus_audit/genotype_sweep_chromatin
PY=/data2/codex/work/environments/astra/bin/python
$PY inventory.py && $PY count_bam.py && $PY count_parquet.py && $PY count_bigwig.py && $PY calibrate.py
$PY build_mini_index.py   # then bowtie2-build (see the script header)
# Stage 1 can no longer be rerun: the 260812 FASTQs were removed from /data/fastq at 20:01 UTC.
# Stage 2 reruns from the retained scratch files: $PY fastq_realign.py <library>  (3 libraries)
# bash run_fastq_prefilter.sh   # original stage-1 driver, for reference
$PY analyze.py && $PY fastq_compare.py && $PY finalize.py && $PY summarize.py
$PY dup_check.py && $PY ring1b_pooled.py && $PY identity_check.py && $PY identity_corr.py && $PY identity_tracks.py
$PY swap_retention.py && $PY loxp_probe.py && $PY loxp_classify.py
```

Logs: `*.log` beside each script (UTC timestamps; the first count_bam run failed because the sandbox has no writable `/dev/shm` for process pools, and the first count_bigwig run stopped on an absolute quantization tolerance and was rerun with a relative one). Software: Python 3.12 (astra env: pysam, pyBigWig, pandas, scipy 1.x, statsmodels), Bowtie 2 2.5.4 and samtools 1.22 (mariner_env); lab BAMs were made with Bowtie 2 2.4.2.
