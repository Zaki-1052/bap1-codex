# Review - Opus Audit - Genotype Sweep DNA Hi-C RNA - Overview

Source file: research/reviews/opus_audit/genotype_sweep_dna_hic_rna/README.md
# Do the DNA methylation pools, Hi-C replicates and RNA libraries carry the Bap1 recombination their labels imply?

Delegate of primary Opus, closing audit, December 19, 2026. Work ran 16:20–16:33 and 19:21–20:40 UTC (the session was paused 16:33–19:21; background jobs finished during the pause). Extends the CUT&RUN check in [settle_ctrl3](../settle_ctrl3/README.md) to the other genomic assays. Per-library table: [genotype_dna_hic_rna.tsv](genotype_dna_hic_rna.tsv) (68 rows).

## Answer

**No library is discordant with its label on Bap1 recombination.** All 16 evoC pools, 8 deep EM-seq pools, 12 Hi-C replicates and 24 nuclear RNA libraries carry the state their label implies (DNA intervals null-calibrated; RNA intervals from the between-control spread). Every classifiable mutant shows the deletion (DNA) or the exon 5→13 recombined transcript (RNA); no control does. Pilot WGBS (all four rows) is too shallow to classify.

**One new problem: adult RNA control `RNAseqLateCtrl6` expresses Cre.** It has 40 reads (28 distinct sequences) of the P1 *cre* coding sequence. The six other adult controls have 0, and the seven adult mutants have 1–10 reads (1–8 distinct; 6 and 8 distinct in the two mutants of the same collection date). RNA excludes a mislabelled fl/fl;Cre mutant (0 exon 5→13 reads against about 16 expected at mutant odds; exon retention lower bound 0.43, above the mutant level of about 0.35) but cannot tell fl/+;Cre from +/+;Cre. It shares the 2024-07-25 collection date, sex and birth date with H2AK119ubLateCtrl3, which primary Opus found Cre-positive and partly deleted, and with H3K27me3LateCtrl2, which has a mutant-level Atoh1 Cre marker and may be the same animal. On that date exactly one of the two controls is Cre-positive in both RNA (Ctrl6 yes, Ctrl7 no) and H2AK119ub (Ctrl3 yes, Ctrl4 no), which supports a shared animal without proving it. The simplest reading is one Cre-positive control animal used across assays: the CUT&RUN library shows partial deletion (retention 0.51, interval 0.28–0.85), and the RNA library shows no recombined transcript (0 junction reads; probability 0.06 if fl/+;Cre). The two are compatible with a fl/+;Math1-Cre animal at P > 0.05, but this check cannot link the libraries to one animal. The lab's genotype records for the 2024-07-25 controls decide it. It affects the adult RNA contrast as one control of seven.

Calls in the table (68 rows): consistent 61; consistent with limited precision 3 (adult RNA mutants Mut1, Mut2 and Mut7 exclude intact Bap1 but cannot exclude a fl/+;Cre animal); sparse 4 (all pilot WGBS rows); discordant 0. One row carries a flag: RNAseqLateCtrl6, Cre-positive control. Zero *cre* reads in the other adult controls is weak evidence per library (two mutants have only 1–2), and the junction test cannot exclude fl/+;Cre for adult RNA Ctrl1, Ctrl2 and Ctrl3 (P = 0.24, 0.12, 0.06).

| Assay (stage) | Libraries | Labelled controls: core retention | Labelled mutants: retention | Independent evidence |
|---|---|---|---|---|
| evoC CG pools (adult) | 4 + 4 pools, 24 mice | 0.86–1.07 | 0.19–0.29 (pooled 0.22) | Atoh1-window Cre marker 0.56–0.58 vs 1.49–1.58 |
| evoC CG pools (P12) | 4 + 4 pools, 24 mice | 0.90–1.17 | 0.22–0.32 (pooled 0.27) | Cre marker 0.50–0.52 vs 1.22–1.28 |
| Deep EM-seq (adult) | 4 + 4 pools, same 24 mice as adult evoC | 0.84–1.12 | 0.15–0.21 (pooled 0.19) | none on EC2 (see methods) |
| Hi-C 1 kb (adult, 250402) | 3 + 3 | 0.89–1.08 | 0.17–0.23 (pooled 0.21) | Atoh1 × chr8-insertion trans contacts: 0 vs 168–224 |
| Hi-C 1 kb (P13, 250831) | 3 + 3 | 0.96–1.03 | 0.20–0.24 (pooled 0.22) | 0–1 vs 626–673 |
| Pilot EM-seq, single mice | 3139, 3200 vs 3201, 3391 | 0.77, 1.30 | 0.13, 0.05 | — |
| Pilot WGBS, single mice | same four | 13 and 4 core calls | 3 and 0 core calls | too sparse |
| Nuclear RNA (adult) | 7 + 7 | 0.73–1.44 | 0.23–0.49 | 5→13 junction reads 0 in all controls, 1–22 in each mutant; *cre* reads 0 in six controls, **40 in Ctrl6** (28 distinct), 1–10 in mutants |
| Nuclear RNA (P11/P12) | 5 + 5 | 0.93–1.06 | 0.26–0.34 | 5→13 junction reads 0 in all controls, 8–78 in each mutant |

Retention = a library's Bap1 core/flank ratio over the pooled ratio of the other labelled controls of the same assay and stage. Intact = 1; recombined mutant tissue ≈ 0.2–0.3, because most but not all nuclei are recombined granule neurons.

## What the pool arithmetic can and cannot detect

With ρ ≈ 0.22 for a recombined pool of three mice: one intact mouse in a mutant pool gives (2ρ+1)/3 ≈ 0.48; one fl/+;Cre mouse in a mutant pool ≈ 0.35; one fully deleted mouse in a control pool (2+ρ)/3 ≈ 0.74; one fl/+;Cre mouse in a control pool ≈ 0.87.

- **Every DNA mutant pool excludes one intact mouse** (all evoC and EM upper limits ≤ 0.42; P12 threshold 0.52).
- **Every control pool excludes a recombined pool.** By deletion alone two control pools cannot exclude one deleted mouse (evoC adult ctrl-F-B2 0.86 [0.72, 1.03]; EM ctrl_F1 0.84 [0.68, 1.04]), and a fl/+;Cre mouse is undetectable in any control pool. Neither dip recurs in the other assay of the same mice (EM ctrl_F2 1.03; evoC ctrl-F 1.02), so both look like noise.
- **The evoC Cre marker closes the control gap.** One Cre carrier among three would move a control pool from about 0.57 to about 0.90 (adult) or 0.51 to 0.75 (P12). Observed control pools: 0.555–0.584 and 0.497–0.523. No Cre carrier is in any evoC control pool, and hence none in the deep EM control pools (same mice). In evoC, every core CpG (38/38) is observed in every control pool and 33–38 in mutant pools.

## The intermediate DNA pool: adult evoC mut-F-B2 (mice 3193, 3198, 3194)

evoC gives 0.293 [0.229, 0.373], above the other adult mutant pools (0.185–0.218). It excludes one intact mouse (0.48) but not one fl/+;Cre mouse (0.35). The same three mice in deep EM-seq (mut_F2) give 0.152 [0.102, 0.227], the lowest EM mutant pool, which excludes both. The evoC Atoh1 marker for mut-F-B2 (1.560) equals the other adult mutant pools (1.494–1.577), so all three mice carry Cre. The two assays differ by a log ratio of 0.66 (about 2.8 calibrated SE), more than any other same-mouse pair (≤ 0.19). Whether evoC and EM used the same pooled DNA is not recorded here. The evidence favours three fl/fl;Cre mice with a noisy evoC estimate.

**Consequence for an open record question.** Mouse 3193 is the female attached to H3K36me2 index 21 (S8), labelled mut4 at preparation and ctrl4 at submission ([cohorts README](../../../investigations/cohorts/README.md#a-name-changed-between-preparation-and-sequencing)). A Bap1-intact 3193 would put this pool at ≥ 0.48 in both assays; a Cre-negative 3193 would also lower its Atoh1 marker to about 1.23. Neither happens. This supports Astra's reading that S8 is a mutant and the submission label is the error. It is evidence about the animal, assuming the DNA pooling records are right; it does not identify the CUT&RUN library itself.

## Hi-C

Contact ends at 1 kb, with partners 25 kb–10 Mb away on chr14, give core retention 0.17–0.24 in all six mutants and 0.89–1.08 in all six controls (268–269 null loci per stage). The Cre evidence is direct: trans contacts between the Atoh1 window (chr6:64.715–64.745 Mb) and the Math1-Cre insertion window (chr8:49.56–49.94 Mb, 5 kb bins) number 168–224 (adult) and 626–673 (P13) in every mutant and 0–1 in every control. A control window 2 Mb away on chr6 gives 0–1 in all twelve. This is the transgene junction. Atoh1-window cis coverage alone does not separate genotypes in Hi-C. **The replicate folders match the batches exactly**: the three replicates' Bap1-block contact ends and chr14 totals sum to the values in `repos/hic/250402/*_merged.hic` (adult) and `repos/hic/250831/*_merged.hic` (P13), to the read ([batch_link.tsv](results/hic/batch_link.tsv)). Each replicate is presumably one male animal (labels M1–M3); not checked against records.

## Nuclear RNA

**Adult.** Astra's [bap1_exon_junctions.py](../../../investigations/rna/bap1_exon_junctions.py), rerun unchanged on the 14 STAR BAMs, reproduces her table exactly ([output](results/rna_bam_adult/bap1_deletion_per_library.tsv)). The BAM-free k-mer method agrees: log floxed/other ratio Pearson r = 0.994 across the 14 libraries, largest difference 0.12 log; 5→13 junction reads 0 in every control by both methods, 56 k-mer reads vs 33 STAR fragments in mutants (k-mer counts include both mates and reads with 8–17 base overhangs on the unannotated junction) ([log](logs/rna_kmer_vs_bam.log)). Exon retention relative to other controls: controls 0.73–1.44, mutants 0.23–0.49. Between-animal variation in RNA is large (control log SD 0.23), so exon retention cannot separate a fl/+;Cre animal from intact or recombined animals in Mut1, Mut2, Mut7 and in four controls.

The junction test is sharper for controls. In mutants the 5|13 : 5|6 read odds are 2.00 (adult) and 2.20 (P12). With the DNA-measured recombined fraction r (adult 0.78, P12 0.73; an assumption across cohorts), a fl/+;Cre animal would give odds 0.36 (adult) or 0.47 (P12). Probability of zero 5|13 reads if fl/+;Cre: adult controls Ctrl1 0.24, Ctrl2 0.12, Ctrl3 0.06, Ctrl4 0.04, Ctrl5 0.002, Ctrl6 0.06, Ctrl7 0.005; P11/P12 controls ≤ 1.3 × 10⁻⁴ each. So P11/P12 controls are not heterozygous; four adult controls (1, 2, 3, 6) cannot be excluded by RNA.

***cre* transcripts.** I counted reads with a P1 *cre* 25-mer (ENA X03453.1, the sequence the spike analysis used; k-mers touching its loxP site removed, because the floxed Bap1 allele carries loxP in controls too) in the 14 adult FASTQs ([cre_rna_adult.sh](code/cre_rna_adult.sh)). Reads per library (both mates; distinct sequences in brackets): Ctrl1–Ctrl5 and Ctrl7 0; **Ctrl6 40 [28]**; Mut1 4 [4], Mut2 10 [10], Mut3 6 [6], Mut4 1 [1], Mut5 2 [2], Mut6 8 [6], Mut7 10 [8] ([counts](results/rna/cre_rna_counts.tsv), [distinct](results/rna/cre_rna_distinct.tsv), [Ctrl6 reads](results/rna/cre_reads_ctrl6/)). Every mutant has at least one, so Math1-Cre is still transcribed at a low level in adult cerebellum. Ctrl6 has about three times the highest mutant count. Because mutants can have only 1–2 reads, zero reads in a single control is weak evidence that it lacks Cre. The Ctrl6 reads cover the *cre* coding sequence (positions 485–1476 of X03453.1) with read 1 antisense and read 2 sense, as expected for a stranded (ISR) library of *cre* mRNA. The same-date control Ctrl7 has none, so lane bleed from the same-date mutants does not explain them.

**P11/P12.** All 10 libraries by the k-mer method (8 public original FASTQs from the SRA bucket, byte counts and gzip CRC (zcat exit 0) verified; Mut2 and Mut4 from SRA archives, spot counts 78,560,438 and 26,213,705 match the run metadata). Controls 0.93–1.06 relative retention with 0 junction reads; mutants 0.26–0.34 with 8–78 junction reads each. *cre* was not counted in P11/P12 RNA (it would need the FASTQs streamed again).

## Methods

Windows (mm10, 0-based half-open; identical to settle_ctrl3): core = exon 6 start to exon 12 end of ENSMUST00000022458, [31,254,032, 31,256,791); flank = [31,243,400, 31,253,400) and [31,257,400, 31,267,400). The gaps contain the loxP-bearing introns 5 and 12. Bap1 lies outside the chr14 FIX-patch spans (24.65–24.76 and 26.63–26.91 Mb) that empty some evoC regions ([evoc_support](../../../investigations/evoc_support/README.md)); 38 reference CpGs in the core, 339 in the flanks.

- **evoC** ([evoc_retention.py](code/evoc_retention.py)): summed `num_total` over CpG rows of the per-CpG Tabix exports (adult `repos/quant_CG_adult`, P12 `repos/bigwig/quant_CG`; both strands merged).
- **Hi-C** ([hic_retention.py](code/hic_retention.py)): `.hic` replicate maps in `/data2/rs_256/hic/GENOVA/hic/{adult_reps,P13_reps}`, 1 kb observed/NONE via hicstraw 1.3.1 (mariner_env). Core = bins 31,254,000–31,257,000 (last 209 bp are intron 12); flank = 10 bins each side; gap bins dropped. Contact ends count only when the partner is outside the 25 kb block and within 10 Mb. The MAPQ filter used to build these files is not recorded.
- **Deep EM-seq** ([em_wgbs_retention.py](code/em_wgbs_retention.py)): the per-pool genome-wide methylKit files are on Expanse only; a bounded search of `/data`, `/data2/rs_256`, `/media/rs_256` and `/home/ubuntu` (depth 6) found no EM methylKit or BAM files ([log](logs/em_file_search.log)). The finest per-pool coverage on EC2 is the lab's feature table `repos/emseq-repo/results/02b_features/<pool>_feature_mch.tsv` (CH-site coverage summed over exon and intron intervals; `scripts/02b_mch_aggregate_features.R`). Core = 12 Exon/Intron rows wholly in the core (31,254,032–31,256,538). Flank = 4 rows left of intron 5 and 4 right of intron 12, within the gene rather than ±10 kb. Rows overlapping [31,253,575, 31,257,289) were dropped. The 211,420-CpG strand panel was not used. The Atoh1 transgene enhancer lies outside the gene features, so EM has no Cre marker (Atoh1-exon coverage did not separate genotypes).
- **Pilot EM-seq**: only the lab's non-CG BigWigs (`repos/sdsc/noncg_bigwigs/bigwigs/emseq/`) exist on EC2, so depth = −ln(1 − observed CH positions / eligible CH positions in unmasked mm10). **Pilot WGBS**: Bismark `.cov.gz` methylated + unmethylated calls. Pilot thresholds use ρ = 0.218 (adult evoC pooled mutant), because the pilot EM depth proxy compresses the mutant value (its own pooled mutant retention is 0.09 from two mice).
- **Calibration** ([common.py](code/common.py)): counts summed over cytosines or contact partners are not independent reads, so binomial intervals would be far too narrow. The identical statistic was computed at random autosomal loci with the same geometry: evoC 1,490–1,491 loci with 19–76 core CpGs; Hi-C 268–269 N-free loci with every bin covered; EM 789 positions inside other genes; pilots 1,475–1,476 loci. The squared log retention at null loci was regressed on its Poisson term, E[log²] = φV + τ², and the Bap1 interval is log ρ ± 1.96√(φV + τ²). Fitted φ (τ): evoC adult 1.37 (0.063), P12 3.02 (0); Hi-C adult 1.12 (0.039), P13 0.96 (0.041); deep EM 94 (0); pilot EM 27 (0.28); pilot WGBS 1.16 (0.51). Null medians of log retention were within ±0.03 for every library, so no bias correction was applied.
- **Cre markers** ([cre_marker_dna_hic.py](code/cre_marker_dna_hic.py)): evoC per-CpG coverage in the lab's Atoh1 window chr6:64,725,000–64,735,000 over 1 Mb on each side; Hi-C trans contacts as above.
- **RNA k-mers** ([rna_kmers.py](code/rna_kmers.py)): 6,204 25-mers of vM10 ENSMUST00000022458.10 exons and of the 4|5, 5|6, 12|13, 13|14 and recombination-specific 5|13 junctions (≥ 8 bases each side; no junction k-mer occurs in the Bap1 genomic sequence ±20 kb). FASTQs were streamed through `grep -F` ([rna_stream.sh](code/rna_stream.sh), [rna_sra_stream.sh](code/rna_sra_stream.sh)), counted with [classify_rna_hits.py](code/classify_rna_hits.py) and summarised with [rna_summary.py](code/rna_summary.py). Interval: control between-library log SD plus a counting term. ENA HTTPS failed mid-transfer for Mut2 and Mut4 ([status files](logs/rna_status/)). The script recorded curl exit 0 for those truncated transfers, so its exit-code capture is unreliable; the byte-count check caught them, and the SRA archives were used instead. Every accepted stream has a byte count (S3) or spot count (SRA) equal to the expected value.
- **Calls** ([assemble.py](code/assemble.py)): consistent, consistent_low_precision, sparse, or discordant, from the interval against intact (1), ρ, and the one-bad-mouse thresholds above. **The sparse rule was revised after a first pass**: an interval-width rule (> 10-fold) marked the two pilot EM mutants sparse although their intervals exclude intact. The rule then marked a row sparse only when it had < 10 core units or its interval contained both 1 and ρ. After the advisor review, the count threshold was raised to 20 so that pilot WGBS ctrl_3139 (13 core calls, interval 0.29–6.9) is not called consistent on one shallow library. No evoC, EM, Hi-C or RNA row is near either threshold (smallest: 69 Hi-C contact ends, 26 approximate RNA reads; pilot EM uses depth units).

## Limitations

- Retention is a tissue-level fraction. It cannot tell a heterozygous animal from a homozygous animal with less recombination, and in a pool it cannot say which mouse is unusual.
- Pool arithmetic assumes equal DNA contributions (records give 33.3% nominal each for adult batch 2) and that every mutant animal has the pooled recombination fraction.
- The EM flank is within the gene (2.6 kb), so EM intervals are wider and the EM null uses other genes.
- The RNA junction test borrows the recombined fraction from DNA pools of other animals.
- Hi-C libraries were not linked to animals. Libraries sharing the 2024-07-25 date (H2AK119ub Ctrl3/Ctrl4/Mut3/Mut4, RNA Ctrl6/Ctrl7/Mut6/Mut7, H3K27me3 Ctrl2/Mut2, H3K4me3 Ctrl2/Mut1; all males born 2024-06-05) may share animals; nothing here proves it.
- Pilot WGBS is too shallow to classify (core calls 13, 4, 3, 0). The pilot mice are classified by pilot EM and, as pool members, by evoC and deep EM.

## Proposed register entry (for primary Opus)

**Genotype sweep of DNA methylation, Hi-C and RNA libraries.** Question: do the evoC, EM-seq, pilot, Hi-C and RNA libraries carry the Bap1 recombination their labels imply? Prior: the CUT&RUN check found a Cre-positive, partly deleted H2AK119ub Ctrl3 and two undeleted RING1B "mutants". Test: Bap1 exon 6–12 core vs flank coverage with null calibration; Cre markers (evoC Atoh1 coverage, Hi-C transgene trans contacts, RNA *cre* reads); RNA exon 5→13 junction reads. Result: all 16 evoC pools, 8 deep EM pools, 12 Hi-C replicates and 24 RNA libraries match their labels on Bap1 recombination; no Cre carrier in any evoC/EM control pool or Hi-C control. Adult RNA control Ctrl6 (2024-07-25) expresses *cre* (40 reads, 28 distinct; mutants 1–10); RNA excludes fl/fl;Cre but not fl/+;Cre (zero junction reads, P = 0.06) or +/+;Cre. Zero *cre* reads is weak evidence for the other adult controls, and the junction test leaves fl/+;Cre open for adult Ctrl1–3. Conclusion: the DNA methylation and Hi-C genotype contrasts rest on correctly labelled material. The adult RNA contrast includes one Cre-positive control (1/7), matching the 2024-07-25 CUT&RUN control already flagged. Its effect on adult RNA estimates is not quantified here; Astra's leave-one-out refits of selected candidate genes ([reviews/rna](../../rna/README.md)) drop each library in turn, but not genome-wide. Side result: mouse 3193 (H3K36me2 S8) is Cre-positive and in a recombined pool, supporting the mutant assignment.

## Reproduce

From this folder, with `PY=/data2/codex/work/environments/astra/bin/python`, `MPY=/data2/codex/work/environments/mariner_env/bin/python`, `S=/data2/codex/work/scratch/opus_audit/genotype_sweep_dna_hic_rna`:

```bash
$PY code/evoc_retention.py --out results/evoc --n-null 1500
OMP_NUM_THREADS=1 $MPY code/hic_retention.py --out results/hic --n-null 300
OMP_NUM_THREADS=1 $MPY code/hic_batch_link.py
$PY code/em_wgbs_retention.py --out results/em_wgbs --n-null 1500
$PY code/cre_marker_dna_hic.py --out results/cre_marker --part evoc
OMP_NUM_THREADS=1 $MPY code/cre_marker_dna_hic.py --out results/cre_marker --part hic
$PY code/rna_kmers.py --gtf /data2/rs_256/rnaseq/mouse/gencode.vM10.annotation.gtf --fasta /data2/codex/work/reference_data/mm10.fa --out results/rna_kmers
$PY code/cre_kmers.py results/rna_kmers/cre_kmers.txt
bash code/rna_stream.sh results/rna_stream_inputs.tsv results/rna_kmers/bap1_kmers.txt $S/rna_hits
bash code/rna_sra_stream.sh results/rna_kmers/bap1_kmers.txt $S/rna_hits $S/sra RNAseqEarlyMut4:SRR37101590 RNAseqEarlyMut2:SRR37101592
bash code/cre_rna_adult.sh results/rna_kmers/cre_kmers.txt $S/cre_rna
$PY code/classify_rna_hits.py --hits $S/rna_hits --kmers results/rna_kmers --inputs results/rna_stream_inputs.tsv --out results/rna
cp $S/cre_rna/cre_counts.tsv results/rna/cre_rna_counts.tsv   # distinct counts: sort -u per .cre.txt (logs/cre_rna_distinct.log -> results/rna/cre_rna_distinct.tsv)
cp /data2/codex/research/investigations/rna/tables/public_rnaseq_biology.tsv results/rna_bam_adult/
$PY /data2/codex/research/investigations/rna/bap1_exon_junctions.py /data2/rs_256/rnaseq/mouse results/rna_bam_adult
$PY code/rna_summary.py --kmer results/rna/rna_kmer_per_library.tsv --bam results/rna_bam_adult/bap1_deletion_per_library.tsv --out results/rna/rna_retention.tsv
$PY code/assemble.py
```

Logs with UTC start and end times are in [logs/](logs/); provisional runs made before EarlyMut2 finished are kept as `*_provisional.log`. The grep-selected read files (about 1 MB) and the two SRA archives (6 GB) are scratch under `$S`; the archives can be deleted.
