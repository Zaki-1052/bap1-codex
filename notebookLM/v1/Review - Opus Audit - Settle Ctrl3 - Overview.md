# Review - Opus Audit - Settle Ctrl3 - Overview

Source file: research/reviews/opus_audit/settle_ctrl3/README.md
# Genotype check from the Bap1 floxed exons: Ctrl3 and the RING1B mutants

> **Read first (19:58 UTC revision).** Both conclusions in the first part of this page were later withdrawn: Ctrl3 is accepted as the Cre-positive, Bap1-intact control the PI described (one low value among about 30 controls), and the RING1B "two mutants not deleted" call came from read counts inflated by unflagged PCR duplicates (deduplicated, no RING1B library can be classified). See the two revision sections at the end. The H2AK119ub, H3K27ac, H3K27me1 and P12 retention values used deduplicated fragment files and stand.


Primary Opus, 16:13–16:18 UTC, December 19, 2026. A settle item from the [audit plan](../README.md). The question was asked because H2AK119ubLateCtrl3 carries Cre transgene reads at mutant levels ([spike/](../../../investigations/ub_composition/spike/README.md)). The RING1B result was not expected.

## Method

CUT&RUN fragments are genomic DNA. In cells where Math1-Cre has recombined the floxed Bap1 allele, the DNA between the loxP sites in introns 5 and 12 is gone. I counted MAPQ≥30 fragments (midpoints) in the certainly deleted core, exon 6 start to exon 12 end of ENSMUST00000022458 (chr14:31,254,033–31,256,791; 2,705 readable bp in the lab's hard-masked mm10). I compared them with 10 kb of Bap1 flank on each side (15,433 readable bp). Retention is a library's core/flank odds divided by the pooled odds of the other control libraries of the same mark.

- [bap1_floxed_coverage.py](bap1_floxed_coverage.py) → [bap1_floxed_coverage.tsv](bap1_floxed_coverage.tsv) ([log](bap1_floxed_coverage.log)): every library with a fragment parquet (adult and P12 public libraries, P12 and RING1B from lab BAMs, adult H3K27me3).
- [ring1b_bam_bap1_counts.tsv](ring1b_bam_bap1_counts.tsv): the same windows counted in the full lab RING1B BAMs (`samtools view -c -q 30 -F 3844`, both mates).
- [retention.py](retention.py) → [retention.tsv](retention.tsv) ([log](retention.log)): per-library retention with exact 95% intervals.
- [pair_odds.py](pair_odds.py) → [pair_odds.tsv](pair_odds.tsv) ([log](pair_odds.log)): within-pair odds ratios with conditional-MLE intervals.
- [cre_marker.py](cre_marker.py) → [cre_marker.tsv](cre_marker.tsv) ([log](cre_marker.log)): fragment density at the lab's Cre-artifact windows (Atoh1 locus; chr8 insertion site) against 1–2 Mb of surrounding DNA. These marks also bind the Atoh1 locus, so the marker is only comparable within one mark.

## Results

**The method works.** Pooled retention in labelled mutants is 0.18 for adult H2AK119ub (17 core / 857 flank fragments), 0.23 for H3K27me1, 0.37 for adult H3K27ac, 0.24 for P12 H2AK119ub and 0.19 for P12 H3K27ac. About 65–80% of Bap1 alleles in these preparations are recombined, as expected when most nuclei are granule neurons. Every one of the 10 H2AK119ub, 4 H3K27me1 and 8 P12 H2AK119ub/H3K27ac mutant libraries has a retention point estimate below 0.45. The adult H3K27me3 and H3K4me3 libraries have too few core fragments to classify, and H3K27acLateMut5 (0.71, interval 0.28–1.49) is ambiguous.

**H2AK119ubLateCtrl3 is probably heterozygous for the recombined allele.** Its retention is 0.51 (exact interval 0.28–0.85; odds ratio against the other five controls 0.51, interval 0.27–0.90). That excludes an intact Bap1 (1.0) and lies above the pooled mutants (0.18). It fits one recombined allele, expected about 1 − r/2 ≈ 0.6. Its Atoh1-locus marker is 38.6, against 14–20 in the other controls and 24–41 in mutants. The most likely genotype is Bap1 fl/+ (or fl/−) with Math1-Cre, used as a control. Its chromatin class shares look like a control's ([spike/](../../../investigations/ub_composition/spike/README.md)). The same-date H3K27me3LateCtrl2 (2024-07-25, male) also has a mutant-level Cre marker (222.7 vs 64–68 in other controls) and may come from the same animal. Genotype records are needed to confirm.

**Two of the four RING1B "mutant" libraries show no Bap1 deletion.**

| Pair (as in [library_enrichment.tsv](../../../investigations/ub_composition/other_assays/results/library_enrichment.tsv)) | Mutant BAM | Odds ratio mut/ctrl, core vs flank (95% CI) |
|---|---|---:|
| p1: 260810 idx1 vs idx2 (Ring1Bmut1) | `sorted_260810_index_2_Bap1Math1_adult_mut_RING1B_S10` | 1.31 (0.67–2.56) |
| p2: idx3 vs idx4 (Ring1Bmut2) | `sorted_260810_index_4_Bap1Math1_adult_mut_RING1B_S12` | 0.85 (0.39–1.75) |
| p3: idx5 vs idx6 (Ring1Bmut3) | `sorted_260810_index_6_Bap1Math1_adult_mut_RING1B_S14` | 0.23 (0.08–0.56) |
| p4: 260430 idx9 vs idx10 (Ring1Bmut4) | `sorted_260430_index_10_Bap1Math1_adult_mut_RING1B_S40_L002` | 0.29 (0.09–0.79) |

For comparison, the same-date H2AK119ub mutants Mut3+Mut4 against Ctrl4 give 0.23 (0.09–0.55). Within pairs the control and mutant libraries have nearly the same enrichment, so differences in IP strength do not explain the contrast. Pairs 1 and 2 exclude the 0.2–0.35 range of a recombined fl/fl sample.

This explains an observation already in the record. The [other_assays report](../../../investigations/ub_composition/other_assays/README.md) found the RING1B genotype difference "carried by two of four mutant libraries (mut3 and the single 260430 mutant); mut1 and mut2 sit inside the control range". Those two are the libraries without a detectable deletion. Ring1Bmut1 and Ring1Bmut2 have higher chr8 insertion-site signal than their controls (1.74 and 1.59 against 0.76 and 0.78), so they may carry Cre. Possible explanations are a genotyping or labelling error, a heterozygous or wild-type Bap1 animal with Cre, or tissue in which Math1-Cre had not recombined. The data cannot choose among them; the lab's records can.

## Consequences

- **Opus RING1B numbers** (domains −0.42 compartment-matched; Hox −0.66 raw and −0.34 scaled; ub-up +0.40; ub-down −0.20) average two deleted and two undeleted mutants. They should be restated from pairs 3 and 4, with pairs 1 and 2 shown separately.
- **Lab and Astra RING1B results** need the same check, wherever these libraries enter: Figure S2 (Ring1B depletion at heterochromatic loci), the RING1B DiffBind calls, and Astra's RING1B-gain analyses ([ring_dna](../../../investigations/ring_dna/README.md), [valleys](../../../investigations/valleys/README.md), [acquisition](../../../investigations/acquisition/README.md)). Propagation is assigned to audit wave 2.
- **H2AK119ub Ctrl3.** A heterozygous Cre-positive control is a standard design choice, but the other controls appear to be Cre-negative. Any analysis that treats Ctrl3 as a fully intact control is unaffected in direction and slightly diluted in size. The [spike](../../../investigations/ub_composition/spike/README.md) estimate without that pair was +0.217 against +0.225.

## Question for the lab

What are the recorded Bap1 and Cre genotypes of the animals behind `260810_index_2` and `260810_index_4` (RING1B "mut") and behind H2AK119ubLateCtrl3 / H3K27me3LateCtrl2 (2024-07-25)?

## Revision after the PI's answers (19:30 UTC)

Cole's answers, relayed by Zara, are in [memory/pi_notes.md](../../../memory/pi_notes.md).

- **Ctrl3.** Cole: "H2AK119ubLateCtrl3 is a cre positive, bap1 intact control." The Cre marker agrees. Its core retention of 0.51 (0.28–0.85) is the lowest of about 30 control libraries tested here, and one value at that level among 30 is not enough to overrule the record. **The "probably heterozygous" reading above is withdrawn.** Ctrl3 is treated as a Cre-positive, Bap1-intact control, and S1 in the register is closed.
- **RING1B.** Cole: "the ring1b from 260810 are good (3 control-mutant pairs) and can be used, ignore all the other ring1b data." This conflicts with the genomic data. In 260810, the mutant libraries `index_2` and `index_4` keep the floxed Bap1 exon 6–12 DNA, and `index_6` does not. The 260430 mutant, which Cole says to ignore, does not keep it. A ratio of genomic DNA cannot be produced by a weak IP. Reported to Zara at about 19:30 UTC, pending the wave-2 verifier.

## Correction: the RING1B result is withdrawn (19:58 UTC)

The RING1B deletion call (S2) was wrong. The lab RING1B BAMs keep PCR duplicates unflagged, so `samtools view -F 3844` removed nothing. Read counts over the Bap1 locus arrive in clumps of identical reads, for example 8, 10, 12 and 14 reads in single 500 bp windows ([locus_scan/](locus_scan/)). The binomial intervals in [pair_odds.tsv](pair_odds.tsv) treated each read as independent, so they were far too narrow. The audit of delegated code (`code_delegates_2`) prompted the recheck: all four RING1B mutants, including the two called "not deleted", show the same mutant-like RING1B gain at H2AK119ub-gained sites.

Recounted as deduplicated full-pair fragments ([ring1b_dedup.py](ring1b_dedup.py) → [ring1b_dedup_pair_odds.tsv](ring1b_dedup_pair_odds.tsv), [log](ring1b_dedup.log)): 288 read-1 records collapse to 44 unique fragments in one library.

| Pair | Mutant / control odds ratio (95% CI) |
|---|---:|
| p1 | 1.73 (0.36–7.1) |
| p2 | 0.65 (0.06–3.6) |
| p3 | 0.29 (0.03–2.1) |
| p4 | 0.23 (0.00–2.5) |
| Pooled | 0.67 (0.27–1.55) |

**These data cannot determine the Bap1 genotype of any RING1B library.** The chromatin pattern supports the mutant labels, and Cole's record stands. The H2AK119ub, H3K27ac, H3K27me1 and P12 retention values above came from deduplicated fragment files and are unaffected. The wave-2 `ring1b_propagation` and `genotype_sweep_*` units were already counting deduplicated fragments with overdispersed intervals.
