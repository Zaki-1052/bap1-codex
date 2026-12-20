# Review - Opus Audit - Snp Blocks - Overview

# Strain background of the adult Bap1 Math1-Cre animals (unit snp_blocks)

Delegate of primary Opus, closing audit, written 2026-12-19 UTC. Every number below comes from
[results/](results/), produced by the scripts in [code/](code/). UTC-stamped logs are in [logs/](logs/).
Summary numbers not printed by another script are produced by [code/stats.py](code/stats.py) into
[results/readme_stats.txt](results/readme_stats.txt) ([log](logs/stats.log)).

## Question

Do the adult Bap1 Math1-Cre cerebellum animals carry segregating non-C57BL/6J genomic blocks? Is any block
associated with genotype, which would make it a possible confounder of mutant-versus-control comparisons?

## Answer in brief

1. **Every library carries non-B6 segments that segregate in the colony.** Confirmed by SNP genotyping
   at known strain sites.
   - **Extent.** 42–122 Mb non-B6 per full-depth colony library (median 69 Mb, about 3% of autosomes;
     median 4 Mb homozygous). 20–172 Mb in the about 1 M-pair subsampled libraries.
   - **Donor.** Matches to classical strains change every few Mb (CBA/J, FVB/NJ, DBA/2J, 129S1, NOD,
     BALB/c, AKR, C3H, 129P2...). The donor is a strain outside the 13-strain panel, or several donors.
     **Donor identity is unresolved.**
   - **Not artifacts.** In homozygous blocks a median 97% of reads carry the best strain's allele. In
     heterozygous blocks the median is 41%. Off-donor alleles stay at a median 0.45%.
   - **B6N admixture.** The colony is also a C57BL/6J;C57BL/6N mixture: about half of the alleles at
     C57BL/6NJ-private sites are ALT.
2. **Only the Math1-Cre-linked interval on chr8 is genotype-associated.** This is expected, since every
   mutant carries Cre. The informative part is the interval's extent.
   - **Unit:** 50 distinct genotype-labelled animals (25 mutant, 25 control) after genetic fingerprinting.
   - **Tightly linked core: chr8:49–69 Mb.** For example, 22/25 mutant versus 1/25 control animals carry
     a non-B6 haplotype at chr8:57 and 61 Mb (Fisher p = 1.1e-9).
   - **Loosely linked flanks: chr8:32–44 and 69–72.** About 23–25/25 mutants versus 10–11/25 controls.
   - **Unmeasured gap.** Windows 44–48 Mb have almost no informative sites. Their status is not measured
     and is presumably carried in mutants, which are heterozygous on both sides.
   - **No other region passes** a family-wise permutation threshold (2,474 windows, 1,000 label
     permutations).
   - **Bap1 locus (chr14:30–32 Mb).** No animal carries a classical-strain haplotype: 12 ALT reads out of
     38,435 at 874 129-informative sites.
   - The one control carrier in the core is the Cre-positive control (H2AK119ubLateCtrl3 = RNAseqLateCtrl6).
   - **Genotype is separable from the haplotype in part of the interval.** Three RING1B mutants
     (Ring1Bmut1–3) are B6 from 50 Mb onward, so in 3–5 of 25 mutants genotype and haplotype differ at
     50–69 Mb. The break just distal to the lab's insertion coordinates supports those coordinates.
3. **Both genotypes carry the C57BL/6N allele around Bap1.** At 5 C57BL/6NJ-private sites in
   chr14:28–35 Mb (51 colony reads):
   - Mutants: 23/23 reads ALT (17 libraries). Controls: 26/28 (14 libraries). WT developmental
     libraries: 1/21.
   - This fits a floxed Bap1 allele made in C57BL/6N ES cells and carried by controls as well.
   - loxP reads joined to Bap1 flanking sequence in two Cre-negative ATAC controls agree.
   - With floxed controls, no Bap1-linked genotype block is expected, and none is found.
4. **The lab's Cre exclusion list covers the loosely linked part of chr8, not the core.**
   `cre_artifact_blacklist.bed` lists chr8:30–43 ("Math1cre_haplotype_block") and the 175 kb insertion
   site (49.66–49.835). Of the two, only chr8:30–43 lies outside the core, and it segregates in about
   40% of controls. The core, chr8:49–69 apart from the insertion site, is not listed.
5. **Most of ATACmut1's DNA lacks the Cre-linked chromosome.**
   - The haplotype sits at minor-component level across chr8:49–69, including window 49 next to the
     insertion (alt 0.04 against 0.43 in the other ATAC mutants). Every other Cre-positive library,
     including the RING1B recombinants and the Cre-positive control, is het at 49 Mb.
   - Cre reads are at 19% of the other mutants' level per unmapped read, and 30% per autosomal read.
   - 4.5% of its well-covered windows have intermediate allele fractions, against ≤1.8% in every other
     full-depth library.
   - Its chromatin profile is nevertheless shifted toward the mutants. Across 384 of Astra's ATAC genotype
     contrasts it sits at a median 0.78 (IQR 0.50–1.19) of the way from controls to the other mutants.
     The same-date deep control ATACctrl1 sits at 0.10 on the same scale.
   - The two lines of evidence do not reconcile; composition is unresolved.
   - Dropping ATACmut1 changes Astra's contrasts by a median 3.7% (IQR −3.1% to +9.1%). Lab DiffBind ATAC
     was not recomputed.
6. **Other observations.**
   - The 2024-01-03 ub/ac/me3 trios are one control and one mutant animal.
   - The four 2024-07-25 ub libraries are the same four animals as four adult RNA libraries.
   - The four "developmental WT" (DevWT) libraries carry 131–182 Mb non-B6, so they are not pure B6J.
   - The H3K27me1 libraries contain about 1–3% DNA from a non-B6 mouse, balanced across genotypes.
   - The haplotype does not drive the H2AK119ub megabase map, the Hox results or the chemosensory-cluster
     results.
   - In the chr8 core, RNA DE genes are not significantly enriched (adult 11/84 vs 1,532/17,995,
     p = 0.17). The strongest gene, Galnt7, is not mutant-like in the one carrier control.

## Inputs (absolute paths)

- **Mouse Genomes Project REL-1505 (GRCm38)** strain-specific SNP VCFs, md5-verified
  (https://ftp.ebi.ac.uk/pub/databases/mousegenomes/REL-1505-SNPs_Indels/strain_specific_vcfs/;
  [log](logs/download_vcfs_v2.log)). Strains: 129S1_SvImJ, 129P2_OlaHsd, 129S5SvEvBrd, C57BL_6NJ,
  C57BL_10J, FVB_NJ, BALB_cJ, DBA_2J, CBA_J, C3H_HeJ, A_J, AKR_J, NOD_ShiLtJ. Stored at
  `/data2/codex/work/scratch/opus_audit/snp_blocks/vcf/` (2.2 GB).
- **References.** Full UCSC mm10 `/data2/codex/work/reference_data/mm10_full/mm10.fa` (REF check). The
  lab's hard-masked Bowtie 2/STAR FASTA `/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa` (site filter).
- **62 BAMs** ([results/libraries.tsv](results/libraries.tsv): path, depth class, metadata):
  - **24 subsampled.** About 1 M read pairs each, re-aligned by Opus's spike pipeline to full mm10:
    12 adult H2AK119ub, 8 H3K27me1, 2 H3K27ac, 2 H3K27me3,
    `/data2/codex/work/scratch/opus/spike/bam/*.mouse_sub.bam`. These are the only base-level reads for
    adult ub/ac/me3/me1 on EC2. Astra's realignments kept only fragment positions. Lab FASTQs were not
    re-downloaded.
  - **38 full-depth lab BAMs**, aligned to the hard-masked mm10:
    - 12 adult ATAC: `/data/rs_256/atac_workdir/aligned.aug10/251126_ATAC_adult*/sorted_ATAC*.bam`
    - 8 adult RING1B: `/data2/rs_256/workdir/aligned.aug10/sorted/sorted_26{0810,0430}_*RING1B*.bam`
    - 14 adult nuclear RNA (STAR): `/data2/rs_256/rnaseq/mouse/aligned/RNAseqLate*_Aligned.sortedByCoord.out.bam`
    - 4 developmental-series WT H2AK119ub ("late"):
      `/data/rs_256/workdir/aligned.aug10/H2AK119ub_dev/sorted_H2AK119ub_ctrl_{1..4}_late_aligned_reads.bam`
- **Metadata.** `/data2/codex/research/investigations/fragments/results/public_metadata.tsv`. Cre counts for
  subsampled libraries: `/data2/codex/research/investigations/ub_composition/spike/results/expansion/vector_local_mates.tsv`.
- **Impact inputs.**
  - Adult RNA `/data2/codex/research/investigations/rna/tables/salmon_adult_adjusted_genes.tsv` and
    `salmon_adult_adjusted_normalized_counts.tsv`.
  - P12 RNA `.../p12_early_modality_genes.tsv`; Bap1 exons and deletion `.../bap1_exon_coverage.tsv`,
    `.../bap1_deletion_per_library.tsv`.
  - Adult ub DiffBind full peaks `/data2/codex/repos/early-modality/data/PI/adult/K119ub_fullpeak_{up,down,invariant}.bed`.
  - Astra's per-library ATAC values `/data2/codex/research/investigations/fragments/results/ATAC_ratios.tsv.gz`.
  - Red-team blocks and map `/data2/codex/research/reviews/opus_redteam/results/{haplotype_blocks_by_library.tsv,claim3_mb_table.tsv.gz}`.
  - Lab list `/data2/codex/repos/mariner_hi-c/tads/cre_artifact_blacklist.bed`.

## Method

1. **Sites** ([build_sites.py](code/build_sites.py), [log](logs/build_sites.log)).
   - Per strain: FILTER PASS, sample FI=1, GT 1/1, biallelic SNPs on chr1–19 and X. The union is
     12,905,385 sites; 20,449 multi-allelic sites were dropped.
   - REF matches the full mm10 at every site (0 disagreements).
   - Excluded:
     - 5,867,307 sites (45%) that are N in the lab's masked reference, for all libraries alike.
     - 9,687 sites ALT in both C57BL/6NJ and C57BL/10J (probable B6J reference errors).
2. **Allele counts** ([count_alleles.py](code/count_alleles.py), [run_counts.sh](code/run_counts.sh),
   per-library logs in [logs/counts/](logs/counts/)).
   - Filters: proper pairs, MAPQ ≥ 30, base quality ≥ 20, no secondary/supplementary/QC-fail/duplicate
     flags.
   - Duplicate fragments collapsed; read-2 positions inside read 1's span skipped.
   - The read base is compared with REF and ALT, so the alignment reference does not enter the call.
   - Per-site counts: `/data2/codex/work/scratch/opus_audit/snp_blocks/counts/<lib>.npz`. The site table
     is `sites.npz` there ([sha256](results/sites.npz.sha256)).
3. **Dosage and blocks** ([call_blocks.py](code/call_blocks.py), [log](logs/call_blocks.log)).
   - 1 Mb windows, per-site depth capped at 10.
   - Dosage d ∈ {0, 1, 2} comes from a donor-agnostic likelihood on sites where k ≥ 6 of the 11
     classical panel strains are ALT: p_alt = ε + (1 − 2ε)·(d/2)·(k/11). ε is estimated per library from
     B6-called windows.
   - Per-chromosome Viterbi with a 40-nat switch penalty.
   - Donor label = best single-strain het/hom or two-strain het hypothesis within the called dosage
     class. C57BL/6NJ and C57BL/10J are not modelled as donors (B6N is handled in step 6).
   - Outputs: [windows.tsv.gz](results/windows.tsv.gz), [blocks.tsv](results/blocks.tsv), heatmap
     [pdf](figures/dosage_heatmap.pdf)/[png](figures/dosage_heatmap.png).
4. **Animals and tests** ([animals.py](code/animals.py), [log](logs/animals.log)).
   - A window counts as measured only with ≥ 10 capped reads at the k ≥ 6 sites. Viterbi carry-over
     through site-poor windows is never used as data.
   - Identity linking uses confidently called windows: |het − B6| > 20 log-likelihood units, and for
     non-B6 calls |hom − het| > 20. Libraries are linked when they share ≥ 20 non-B6 windows, ≤ 3 windows
     disagree (≤ 10% of the non-B6 windows), and metadata are compatible.
   - Result: 62 libraries → 54 putative animals (25 control, 25 mutant, 4 DevWT;
     [animals.tsv](results/animals.tsv), [pairwise_concordance.tsv](results/pairwise_concordance.tsv)).
   - Of 11 genetic matches, none crosses genotype labels. The metadata rule could never merge across
     genotype, but none was even proposed genetically. One match crosses collection dates and was not
     merged: H2AK119ubLateMut3 with H3K27me1LateMut4, close relatives.
   - Per window: Fisher's exact test of carrier versus genotype over animals. Family-wise error by 1,000
     genotype-label permutations of the minimum p (5% quantile 0.0014;
     [permutation_min_p.tsv](results/permutation_min_p.tsv)).
   - Animals are relatives (littermates, shared parents), so label exchangeability and hence the
     permutation p are approximate.
5. **Summaries** ([summarize.py](code/summarize.py), [impact.py](code/impact.py), [ase_check.py](code/ase_check.py),
   [b6n_check.py](code/b6n_check.py), [stats.py](code/stats.py)).
   - **ATAC Cre, loxP and FRT reads** ([flox_cre_check.py](code/flox_cre_check.py)): only the ATAC BAMs
     keep unmapped reads.
   - **Bap1 floxed-segment ATAC coverage** ([bap1_atac_coverage.sh](code/bap1_atac_coverage.sh)).
   - **ATACmut1 checks** ([atacmut1_checks.py](code/atacmut1_checks.py)).
   - **idxstats** ([sex_idxstats.sh](code/sex_idxstats.sh)).
6. **Choices made or changed after seeing results, disclosed.** Earlier outputs were overwritten; the
   current files reflect the final choices.
   - Block calling: single-strain then two-strain hypotheses, then the k ≥ 6 dosage model. The switch
     penalty was raised from 15 to 40 nats after test runs on two ATAC libraries showed one-window noise
     calls.
   - The linking rule was tightened, then relaxed: LINK 0.02 → 0.07 → 0.10 plus metadata compatibility.
     The 0.02 version chained unrelated relatives.
   - The measurement mask moved from ≥ 20 reads at all sites to ≥ 10 reads at shared sites (after review),
     which removed the imputed chr8:44–48 windows.
   - The "core" definition (≥ 80% of mutants, ≤ 2 controls, ≥ 10 animals per genotype; span 49–69) is
     post hoc.

## Results

### 1. Non-B6 blocks exist in every library (confirmed)

- **Extent.** Full-depth colony libraries: 42–122 Mb non-B6 (median 69; n = 34). Subsampled: 20–172 Mb
  (median 76; n = 24; the noisiest are the contaminated me1 libraries). DevWT: 131–182 Mb
  ([nonB6_extent_by_library.tsv](results/nonB6_extent_by_library.tsv)). No window is non-B6 in every
  library.
- **Red-team comparison.** Of the red team's 349 mismatch-rate blocks in the same subsampled libraries,
  342 could be scored. 318 have ≥ 50% of their windows non-B6 here; at red-team O/E > 20 the mean
  non-B6 share is 0.93 ([redteam_block_comparison.tsv](results/redteam_block_comparison.tsv)). The red
  team's "chr8 30–43 in all mutants and 8/11 controls" is reproduced
  ([focus_chr8_chr14.tsv](results/focus_chr8_chr14.tsv)).
- **Donor.** 699 autosomal library-blocks, median 4 Mb. The read share of the best donor within a block
  has median 0.60. Block counts by best donor: CBA/J 100, FVB/NJ 89, DBA/2J 73, 129S1 73, NOD 68,
  BALB/c 62, AKR 56, C3H 47, 129P2 36. No single panel strain fits; 129 occurs but does not dominate.
  Plausible donors outside the panel include SJL and Swiss outbred stock. **Unresolved.**
- **Allele fractions.** Homozygous blocks with ≥ 500 donor-site reads (n = 88): median 0.974 ALT
  (10th–90th percentile 0.78–0.999). Heterozygous blocks (n = 397): 0.41 (0.29–0.48). Off-donor ALT
  median 0.0045 ([readme_stats.txt](results/readme_stats.txt)).

### 2. Genotype association: only the chr8 Math1-Cre-linked interval

Animals with measured windows, from [window_genotype_tests.tsv.gz](results/window_genotype_tests.tsv.gz):

| chr8 window (Mb) | mutant carriers / animals | control carriers / animals | Fisher p | perm FWER |
|---|---|---|---|---|
| 30 | 3/20 | 6/20 | 0.45 | 1 |
| 34–36 | 24/25 | 11/25 | 1.0e-4 | 0.005 |
| 40 | 24/25 | 10/25 | 3.4e-5 | 0.003 |
| 44–48 | not measured (0–3 informative sites per Mb) | | | |
| 49 | 17/18 | 1/14 | 5.4e-7 | ≤ 0.001 |
| 57, 61 | 22/25 | 1/25 | 1.1e-9 | ≤ 0.001 |
| 64 | 21/25 | 1/25 | 7.2e-9 | ≤ 0.001 |
| 68 | 20/25 | 1/25 | 4.0e-8 | ≤ 0.001 |
| 69–71 | 25/25 | 11/25 | 9.5e-6 | ≤ 0.001 |
| 72 | 0/25 | 0/25 | 1 | 1 |

- **Windows with FWER < 0.05:** chr8:32–44, 49–52 and 54–72 (33 windows). There are none elsewhere,
  including chr14 ([genotype_associated_intervals.tsv](results/genotype_associated_intervals.tsv)).
- **Linkage pattern.** Mutant carrier frequency falls from 17/18 at 49 Mb to 20/25 at 68 Mb, as expected
  from recombination away from a Cre insertion near 49.7 Mb.
- **The single control carrier in the core** is H2AK119ubLateCtrl3 = RNAseqLateCtrl6. It is the
  Cre-positive control: 230 Cre read pairs in the spike screen.
- **Mutants without the haplotype in the core** ([animal_dosage.tsv.gz](results/animal_dosage.tsv.gz)):
  - At 49 Mb, ATACmut1 (section 4); 7 mutant animals are unmeasured there.
  - At 50–68 Mb, the three 2026-08 RING1B mutants (Ring1Bmut1–3). They are het at 49 Mb and B6 from
    50 Mb, which looks like a shared recombinant chromosome with a break just distal to the lab's
    insertion coordinates. Their Cre status cannot be checked directly, because their BAMs keep no
    unmapped reads. Dosage strings: [readme_stats.txt](results/readme_stats.txt).
  - At 64–68 Mb, also H3K27me1LateMut4.
  - At 68 Mb, also ATACmut1.
- **chr8:32–44 and 69–71** are also carried by 10–11/25 controls. 2–6 mutants are homozygous at 32–43.
  The flanks segregate on non-Cre chromosomes too.
- **Per-assay chance imbalances outside chr8.** These are library-level, small cohorts, not associated
  across animals ([cohort_imbalance_runs.tsv](results/cohort_imbalance_runs.tsv)). They matter only for
  genotype contrasts inside those regions.
  - ATAC, more non-B6 in controls: chr7:93–97, 102–106, 125–129. ATAC, more in mutants: chr8:22–27;
    chr9:78–81, 91–97.
  - RING1B, more in controls: chr5:106–142, in pieces.
  - H3K27me1, more in controls: chr7:83–115.
  - ub, more in controls: chr6:73–76.

### 3. Bap1 locus: no classical-strain haplotype, and B6N in both genotypes

- **129 power check** ([bap1_power_by_library.tsv](results/bap1_power_by_library.tsv)). chr14:30–32 Mb
  has 874 usable 129-informative sites. Per library: median 642 reads, minimum 28 (H3K27me3LateCtrl1).
  In total 12 ALT of 38,435 reads, so no animal carries 129 or another classical haplotype at Bap1.
- **B6N-private sites** in chr14:28–35 Mb ([b6n_sites_near_bap1.tsv](results/b6n_sites_near_bap1.tsv)):
  - Mutants: 23/23 reads ALT; all 17 libraries with reads all-ALT.
  - Controls: 26/28 ALT; 12/14 libraries all-ALT. The two REF reads come from H2AK119ubLateCtrl2 and
    the Cre-positive control RNAseqLateCtrl6, one read each.
  - DevWT: 1/21.
  - Genome-wide the colony is about 0.5 ALT at these sites (below), so the Bap1 neighbourhood is
    enriched for B6N in both genotypes.
  - Reading: the floxed Bap1 allele probably originates from C57BL/6N ES cells (for example
    EUCOMM/KOMP JM8), and controls carry it.
- **loxP reads.** Reads joining loxP to Bap1 flanking sequence occur in ATACctrl5 (1) and ATACctrl6 (4),
  both Cre-negative controls. These controls carry a floxed allele, so a fl/fl Cre-negative control
  design is likely and no Bap1-linked genotype block is expected
  ([flox_cre_atac.tsv](results/flox_cre_atac.tsv)). The number of informative reads is small; per-animal
  fl/fl versus fl/+ is not determined.

### 4. ATACmut1: most of its DNA lacks the Cre-linked chromosome; chromatin is shifted toward mutants

| indicator | ATACmut1 | other ATAC mutants | ATAC controls |
|---|---|---|---|
| Cre-linked haplotype alt fraction, chr8:49–52 / 54–58 / 58–62 / 64–69 | 0.043 / 0.061 / 0.050 / 0.061 | 0.43 / 0.33 / 0.38 / 0.36 | 0 |
| ratio to other mutants | 0.10 / 0.18 / 0.13 / 0.17 | 1 | 0 |
| Cre reads per M autosomal | 1.60 | 3.70–6.04 (median 5.30) | 0–0.08 |
| Cre reads per M unmapped | 2.62 | 7.7–14.6 (median 13.9) | 0–0.16 |
| windows with intermediate alt fraction (0.03–0.25) | 74/1,630 (4.5%) | 0.3–1.3% | 0.7–1.8% |
| Bap1 floxed-segment / flank ATAC reads | 0.066 | 0.013–0.042 | 0.052–0.266 |
| position in Astra's 384 genotype-responsive ATAC contrasts (0 = control mean, 1 = other mutants) | median 0.78 (IQR 0.50–1.19, range −2.1 to 2.7) | 1 | ATACctrl1 (other 5 controls = 0): median 0.10 (IQR −0.30 to 0.64) |

Sources: [atacmut1_indicators.tsv](results/atacmut1_indicators.tsv), [intermediate_fraction_by_library.tsv](results/intermediate_fraction_by_library.tsv),
[flox_cre_atac.tsv](results/flox_cre_atac.tsv), [bap1_atac_coverage.tsv](results/bap1_atac_coverage.tsv),
[atacmut1_sensitivity.tsv](results/atacmut1_sensitivity.tsv), [atacmut1_summary.txt](results/atacmut1_summary.txt).

- **Genetics.** The Cre-linked haplotype is at minor-component level in every core sub-interval,
  including window 49, where every other Cre-positive library is het. Cre reads are 19–30% of mutant
  level. Intermediate allele fractions are three times the maximum of any other full-depth library.
  Most of the DNA therefore lacks the Cre-linked chromosome.
- **Chromatin.** The ATAC profile is shifted toward the mutants: median position 0.78, against 0.10 for
  the same-date deep control ATACctrl1. The per-contrast spread is wide, and the 384 contrasts are not
  independent. Floxed-segment coverage lies inside the control range (ATACctrl6 0.052), so it does not
  discriminate.
- **These do not reconcile** under a simple majority-control mixture. Composition is unresolved; the lab
  should check how this library was made.
- **Effect on Astra's per-library ATAC contrasts:** without ATACmut1 (5 v 6), the 384 contrasts with a
  clear genotype effect change by a median +3.7% (IQR −3.1% to +9.1%). For the Frank late/early
  proper-pair core ratio, the delta goes from −0.267 to −0.261. Lab DiffBind ATAC results were not
  recomputed.
- An NNLS decomposition onto other libraries could not identify contributors, because relatives share
  blocks ([atac_mixture_nnls.tsv](results/atac_mixture_nnls.tsv)). This was inconclusive and not used.

### 5. Cross-assay animal identity (observation)

- **2024-01-03 trios.** H2AK119ubLateCtrl2 = H3K27acLateCtrl1 = H3K27me3LateCtrl1, and
  H2AK119ubLateMut2 = H3K27acLateMut1 = H3K27me3LateMut1. 1–3 discordant windows of 38–56 non-B6
  windows ([pairwise_concordance.tsv](results/pairwise_concordance.tsv)).
- **2024-07-25.** H2AK119ubLateCtrl3 = RNAseqLateCtrl6, Ctrl4 = RNAseqLateCtrl7, Mut3 = RNAseqLateMut6,
  Mut4 = RNAseqLateMut7. 2–3 discordant windows, all in windows that also disagree between assays in
  other pairs: chr1:88, chr12:12, chr4:57, chr7:52.
- **Distinct same-date animals.** ub Mut3 and Mut4 differ at chr18:13–14 and chr9:78–94.
- **RNAseqLateCtrl6 / H2AK119ubLateCtrl3 is the Cre-positive control.** Its Bap1 floxed/other exon
  depth ratio (Astra's table) is 0.90, against 1.03–1.60 in the other six controls and 0.32–0.64 in
  mutants. It has no 5→13 junction reads and one REF read at a B6N site near Bap1. A Bap1 fl/+;Cre+ or
  +/+;Cre+ genotype is possible. The lab's genotype records should decide.

### 6. Background: B6J;B6N mixture, DevWT not pure B6J, me1 contamination

- **B6N admixture** ([b6n_private_sites_by_library.tsv](results/b6n_private_sites_by_library.tsv)).
  At 1,124 usable C57BL/6NJ-private sites the alt fraction is 0.543 in controls (29 libraries) and 0.508
  in mutants (29). Mann-Whitney p = 0.054 over libraries, not animals. DevWT: 0.121.
  - Per chromosome, alt fraction varies 0.36–0.79, so B6N blocks segregate.
  - chr8:40–70 is lower in mutants (0.36 vs 0.67), where one copy is the classical Cre-linked haplotype.
  - B6N/B6J functional variants (Nnt, Crb1^rd8, Cyfip2...) could not be called here.
- **DevWT libraries** carry 131–182 Mb of classical-strain haplotypes, so they are not a strain-neutral B6J
  reference.
- **H3K27me1 libraries carry foreign mouse DNA.** In B6-state windows, alt at shared non-B6 sites is
  0.85–2.8% in all eight H3K27me1 libraries, against 0.02–0.14% in every other library (ATACmut1 0.23%;
  [background_by_library.tsv](results/background_by_library.tsv)).
  - The excess is spread across the genome.
  - The non-REF/non-ALT base rate is normal (0.013–0.034%), so the source is non-B6 mouse DNA at roughly
    1–6%.
  - It is balanced across genotypes: minor for share analyses, not a confounder.

### 7. What the haplotype does and does not explain

- **H2AK119ub megabase map (Opus O3).** Mutant-minus-control dosage among the 12 ub libraries versus the
  pooled 1 Mb map: Spearman ρ = −0.026, p = 0.29, over 1,649 measured Mb. The 34 Mb with |Δdose| ≥ 0.5
  have map means −0.168 (mutants more non-B6) and −0.155 (controls more), against a map SD of 0.30
  ([ub_map_vs_dosage.tsv](results/ub_map_vs_dosage.tsv)). This confirms red-team RT5.
- **Hox clusters** (chr6:52, chr11:96, chr15:102–103, chr2:74) are B6 in every measured animal
  ([gene_family_windows.tsv](results/gene_family_windows.tsv)).
- **Chemosensory clusters** are B6 in nearly all animals. Segregating windows show no genotype
  association:
  - Vmn2r chr7:85: 9/21 vs 14/22 animals, p = 0.23. chr7:86: 5/17 vs 10/18, p = 0.18.
  - Vmn2r chr5:108–109: p = 0.28–0.52.
- **RNA in the chr8 core span 49–69 Mb**
  ([rna_de_enrichment_in_interval.tsv](results/rna_de_enrichment_in_interval.tsv), [genes](results/genes_in_interval_core.tsv)):
  - Adult DE at padj < 0.05: 11/84 inside vs 1,532/17,995 outside (OR 1.62, p = 0.17; 8 down, 3 up).
    The full associated interval gives 19/234 (OR 0.95).
  - P12: 6/43 vs 1,512/14,454, p = 0.45.
  - Strongest calls: adult Galnt7 (−0.73 log2, padj 1e-14) with four antisense/clone transcripts at
    the same locus, Gpm6a (+0.44) and Sap30. P12: Galntl6 (−1.49, padj 6e-24) and 4930555F03Rik
    (−1.14, padj 5e-19). 4930555F03Rik spans chr8:49.37–49.52, about 140 kb from the lab's insertion
    coordinates. It is not changed in adults (−0.16, padj 0.80). P12 has no carrier control.
    Lists: [adult](results/de_genes_in_interval_adult_core.tsv), [P12](results/de_genes_in_interval_p12_core.tsv).
- **Cis checks** ([ase_chr8_core.tsv](results/ase_chr8_core.tsv), [44–69 version](results/ase_chr8_core_44_69.tsv),
  [carrier_control_expression_chr8.tsv](results/carrier_control_expression_chr8.tsv)):
  - **Allelic balance, span-wide.** At 226 donor-allele sites in 49–69, RNA alt in the 7 carrier mutants
    is 0.498 (1,548 reads), against 0.382 in carrier DNA.
  - **Per gene.** Only 3 of the 11 adult core DE genes have ≥ 20 RNA reads at donor sites: Gpm6a 0.62
    from 39 reads, Tll1 0.46, Cpe 0.50. None deviates (p ≥ 0.15).
  - **Extended to 44–69** (including the unmeasured windows), two non-DE adult genes deviate. Dctd:
    RNA 0.20 vs DNA 0.53, 25 reads, p = 0.004; Dctd is DE at P12. Rwdd4a: 0.29, p = 0.03.
  - **Carrier control.** RNAseqLateCtrl6, the only one (also Cre-positive), is inside the non-carrier
    control range for Galnt7 (357 vs 323–488), Sap30, Tll1, Cpe and RP23-383A10.1/.3/.7. It is
    mutant-like for RP24-258B3.3 (268 vs 135–229) and RP23-383A10.9 (61 vs 97–143).
  - Reading: the haplotype, or the Cre insertion, may contribute to a few chr8 DE calls; the strongest
    adult call is not reproduced by carrying the haplotype. The evidence is weak (n = 1 carrier control).
- **Adult H2AK119ub DiffBind peaks in the full interval** ([ub_diffbind_peaks_in_interval.tsv](results/ub_diffbind_peaks_in_interval.tsv)).
  Up peaks: 6.8 per Mb inside, 6.7 outside. Down: 0.6 vs 2.0. Invariant: 4.4 vs 7.8. Lower mappability
  of the mutant-carried allele would predict excess down calls, which are absent. The interval is
  peak-poor overall.

## Findings by severity (for primary Opus)

- **Minor (locus-level caution; quantified null on the outputs tested).** In 20–22 of 25 mutants, genotype
  goes with the non-B6 haplotype on chr8 from about 44 to 69 Mb, against 1 of 25 controls.
  - The lab's exclusion list covers chr8:30–43 and the 175 kb insertion site, but not 44–49.66 or
    49.835–69.
  - Genotype effects on individual genes, peaks or loops in this interval are confounded with strain
    background and with the Cre transgene.
  - The tested outputs show no measurable effect: RNA DE enrichment OR 1.62 (p = 0.17), no DiffBind peak
    excess, ub map ρ = −0.03.
- **Minor (sample anomaly; impact quantified).** Most of ATACmut1's DNA lacks the Cre-linked chromosome,
  yet its chromatin is shifted toward the mutants. Dropping it changes Astra's per-library ATAC contrasts
  by a median 3.7%. Lab DiffBind ATAC not recomputed.
- **Minor.** H3K27me1 libraries carry about 1–6% foreign mouse DNA, balanced across genotypes.
- **Note.** The colony background is a C57BL/6J;C57BL/6N mixture with segregating classical-strain blocks
  (red-team RT7 confirmed; donor still unidentified).
- **Note.** The DevWT libraries are not pure B6J.
- **Note.** Cross-assay animal identities as listed in section 5.

## What could not be checked

- **Full-depth adult ub/ac/me3/me1 BAMs** are not on EC2. About 1 M-pair subsamples were used: adequate
  for Mb-scale blocks (the three-antibody trios agree), not for short segments.
- **Hard-masked reference.** 45% of SNP sites are N in the lab reference and were excluded everywhere.
  chr8:44–48 Mb has almost no remaining informative sites.
- **Donor identity.** SJL, Swiss outbred and other likely contributors are absent from the panel. B6N is
  resolved only coarsely: 1,124 usable private sites genome-wide, 7 near Bap1.
- **Not analysed (time).** P12 libraries, adult GST-MeCP2, H2A.Z family and CTCF/DNMT3A pilots.
- **ATACmut1.** Composition is unresolved and lab DiffBind ATAC was not rerun.
- **Genotype records.** Per-animal records (Cre status, Bap1 fl/fl vs fl/+ vs +/+) are unavailable.
  RING1B sex is unknown.

## Proposed register entries and corrections

1. **hypotheses.md.** "SNP genotyping at MGP REL-1505 sites (62 libraries, 50 genotype-labelled animals):
   one genotype-associated non-B6 interval, chr8:32–72 Mb. It is tightly Cre-linked from 49 to 69 Mb
   (for example 22/25 mutant vs 1/25 control animals at 57 Mb). There is no association elsewhere and no
   classical-strain haplotype at Bap1; the B6N allele surrounds Bap1 in both genotypes. Supported."
2. **Exclusions.** Extend the Cre-associated exclusion for genotype contrasts to chr8:44–72 Mb. At
   minimum, flag chr8:44–69 results as haplotype- and Cre-confounded. The 30–43 entry segregates in
   controls and is not the tightly linked part.
3. **ATACmut1.** Flag it: most of its DNA lacks the Cre-linked chromosome, while its chromatin is
   shifted toward the mutants. Report a 5 v 6 ATAC sensitivity (median effect 3.7% on Astra's
   contrasts), and ask the lab how the library was made.
4. **Sample correspondence.** Record the cross-assay identities in section 5. The 2024-07-25 ub and RNA
   libraries are the same four animals.
5. **Reference libraries.** Do not use the DevWT libraries as a pure-B6J reference. Note the about
   1–3% foreign DNA in the H3K27me1 libraries.
6. **Records.** Ask the lab for genotype records for H2AK119ubLateCtrl3/RNAseqLateCtrl6 (Cre-positive
   control) and for the source strain of the Math1-Cre line, to name the donor.

## Rerun commands

```bash
P=/data2/codex/work/environments/astra/bin/python; R=/data2/codex/research/reviews/opus_audit/snp_blocks
W=/data2/codex/work/scratch/opus_audit/snp_blocks; cd $R; export MPLCONFIGDIR=$W/mpl
bash code/download_vcfs.sh                                     # 13 VCFs, md5-checked
$P -I code/build_sites.py $W/vcf $W/sites.npz                  # ~17 min, 9 GB RAM
$P -I code/make_libraries.py results/libraries.tsv
NPROC=6 bash code/run_counts.sh                                 # ~36 min with 6 workers on a loaded host
$P -I code/call_blocks.py $W/sites.npz results/libraries.tsv $W/counts results
$P -I code/animals.py results/libraries.tsv results/windows.tsv.gz results     # 1,000 permutations
$P -I code/b6n_check.py $W/sites.npz results/libraries.tsv $W/counts results
$P -I code/summarize.py results figures
$P -I code/flox_cre_check.py results/libraries.tsv results/flox_cre_atac.tsv
bash code/sex_idxstats.sh results/libraries.tsv > results/sex_idxstats.tsv
bash code/bap1_atac_coverage.sh results/libraries.tsv > results/bap1_atac_coverage.tsv
$P -I code/impact.py results
$P -I code/ase_check.py $W/sites.npz $W/counts results; $P -I code/ase_check.py $W/sites.npz $W/counts results 44 69
$P -I code/stats.py $W/sites.npz $W/counts results              # also adds Cre per M autosomal to flox_cre_atac.tsv
$P -I code/atacmut1_checks.py results
$P -I code/mixture_atacmut1.py results/windows.tsv.gz results/atac_mixture_nnls.tsv
```
