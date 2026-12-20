# Review - Opus Audit - Ring1b Propagation - Overview

Source file: research/reviews/opus_audit/ring1b_propagation/README.md
# RING1B propagation: who uses the adult RING1B libraries, and does excluding Ring1Bmut1/mut2 change anything?

Delegate unit of the Opus closing audit, December 19, 2026, 16:19–20:25 UTC. Written for primary Opus. Lab, Astra and Opus files were read only. Outputs are in this folder and in `work/scratch/opus_audit/ring1b_propagation/`.

## Bottom line

1. **The premise is weaker than stated.** The claim that Ring1Bmut1 and Ring1Bmut2 are not Bap1-deleted rests on comparing each with its own control. Ring1Bctrl1 is the lowest of the four controls at the floxed core: 0.46 (0.21–0.95) against the other three. Against ctrl2+ctrl3+ctrl4, mut1 is 0.60 (0.28–1.21), mut2 0.72 (0.24–1.75) and the pool 0.64 (0.34–1.16). Against the quiet-chromatin background the pool is 0.55 (0.29–0.98). Both libraries lie between intact and fully recombined. One recombined allele (about 0.6) fits best. Full recombination (0.20–0.35) is not excluded on the background reference.
2. **Both libraries carry the mutant RING1B response in every held-out test, at least as strongly as the deleted mut3.** Their Bap1 genotype is **unresolved**. These libraries cannot separate a Bap1 effect from an effect shared by all Cre carriers.
3. **What separates {mut1, mut2} from {mut3, mut4} is library signal fraction.** In an eight-library model, the two groups of mutants differ at 4,936 of 17,175 peaks with library-size factors and at 194 with peak-based (RLE) factors. Signal fraction matches the deletion call exactly: R_quiet 1.04 and 0.91 against 0.59 and 0.70. That is 2 v 2, with p4 from another prep. Two readings remain open:
   - **(A)** mut1 and mut2 are Bap1-deficient. Low signal fraction is then unrelated to genotype, and the raw class losses are noise.
   - **(B)** mut1 and mut2 are heterozygous or intact. Low signal fraction then tracks deletion, and the site-level response common to all four is linked to Cre or to Bap1 dose. That would be unexpected, because the heterozygous-like H2AK119ubLateCtrl3 had control-like chromatin.
4. **Opus's RING1B class effects.**
   - Pooled raw values (Hox −0.66, H3K27me3-only −0.31, compartment-matched domains-minus-quiet −0.42) mix the two pair groups: −0.08 in p1–p2 against −0.77 in p3–p4 for the compartment contrast. They are not interpretable as one genotype effect under either reading.
   - Scaled Hox (−0.34) is identical in both groups and lies inside the control-versus-control range (±0.37).
   - The RING1B gain at H2AK119ub-gain sites survives (+0.40 scaled; 4/4 pairs above the null maximum of 0.19).
   - Scaled ub-down (−0.20) is borderline (null ±0.19).
5. **Lab and Astra RING1B site sets are robust to which pairs define them.** Calls made from p1+p2 alone replicate in p3 and p4 (79–90% same direction), and calls from p3+p4 replicate in p1 and p2 (96–100%). The DNA conclusions do not depend on the RING1B call:
   - Astra's 484 dual-gain sites: −2.10 in the 374 supported by the deleted pairs, −2.25 in the other 110.
   - Early-only RING1B gains: −15.11 supported, −11.73 unsupported.
   - Unmatched KR-minus-Ac separation: −16.5 to −17.4 across RING1B definitions; −14.8 with H3K4me3 alone.
6. **The lab's gain/loss balance depends on normalization.** The 3 v 3 call is 789 up / 1,061 down with library-size factors and about 1,923 up / 1,112 down under RLE. Neither scale is per nucleus. Hi-C Figure 7B (784 gained / 1,039 lost) uses the same 3 v 3 design.

## Inputs

- **Lab BAMs:** `/data2/rs_256/workdir/aligned.aug10/sorted/sorted_260810_index_{1..6}_*RING1B*` and `sorted_260430_index_{9,10}_*RING1B*`. These hold proper pairs only.
- **Lab DiffBind:**
  - Sample sheets `/data2/rs_256/workdir/DPA/samplesheets/Ring1B_instance_3rep.csv` (260810, 3 v 3) and `Ring1B_instance.csv` (4 v 4).
  - Script `/data2/rs_256/workdir/DPA/ap_ml_diffbind.R`.
  - Outputs `/data2/rs_256/workdir/DPA/fin_forfigures/260929_adult_Ring1B_3rep/` and `260929_adult_Ring1B/`.
- **Fragments:**
  - Astra's polycomb parquets `work/retained/polycomb/bam_fragments/Ring1B{ctrl,mut}{1..4}.parquet`: all proper pairs, duplicates retained. Ring1B{ctrl,mut}N is pair pN; p1 is 260810 index 1/2, p2 3/4, p3 5/6, p4 260430 9/10, as in `investigations/ub_composition/other_assays/results/library_enrichment.tsv`.
  - The 250 bp bins `work/retained/acquisition/reads/Ring1B*_lab.parquet`.
- **Premise:** [../settle_ctrl3/](../settle_ctrl3/README.md).
- **Astra tables:**
  - `investigations/ring_dna/results/{anchors,peak_estimates,group_summits}.tsv.gz`;
  - `work/retained/ring_dna/properties.parquet`;
  - `investigations/valleys/results/fate_assignments.parquet`;
  - `investigations/acquisition/results/{windows.parquet,counts_base.tsv}`;
  - `investigations/polycomb/results/ring_site_support.tsv.gz`.
- **Opus tables:**
  - `investigations/ub_composition/other_assays/results/{library_shares,territory_shares,hox_library_shares,library_enrichment}.tsv`;
  - `investigations/ub_composition/compartment/counts_ring1b.tsv.gz`.
- **Software:**
  - the lab conda env `/home/ubuntu/miniconda3/envs/diffbind` (DiffBind 3.16.0, DESeq2 1.46.0, R 4.4.2), used via `conda run`, unmodified;
  - Python `work/environments/astra`.

## 1. Consumers of the adult RING1B libraries

| Consumer | RING1B input | Libraries | Headline that depends on it |
|---|---|---|---|
| BAP1 manuscript: Figure S2A/B tracks, S2C/S2E heatmaps; text lines 60, 130, 215–219, 499 | rnorm tracks; deepTools matrices | **Submitted art unknown.** The only matching matrices (`/data2/rs_256/genomewide_plots/Challana/outputs/Ring1B_{K119ub,K27me3}_{up,down}/`, May 27, 2026; labels `Ring1B_ctrl` and `Ring1B_mut`) use bigWigs symlinked to **260430 index 9/10 (p4) only**. The link is by label and symlink; no command line was found. They predate the 260810 libraries. | "Loci that lost H2Aub also lost Ring1B (S2C)"; Hox Ring1B reduction (S2A) |
| Lab DiffBind `260929_adult_Ring1B_3rep` | BAM counts | p1–p3 (3 v 3) | 789 gained / 1,061 lost of 17,175. Used by Astra. |
| Lab DiffBind `260929_adult_Ring1B` | BAM counts | p1–p4 (4 v 4, no prep term) | 112 gained / 42 lost of 17,528. No downstream use found. |
| Lab Hi-C paper Figure 7 (`/data2/rs_256/hic/cool/paper/Figure7_ring1b/`) | DiffBind (`scripts/ring1b_samplesheet.csv`); bigWigs `RING1B_{WT,KO}_merged.bw` and the Challana p4 links | **p1–p3 (S9–S14)**; Challana links = p4 | 7A PCA; 7B 1,039 lost / 784 gained of 16,881; 7G/H ΔRing1B; RING1B⁺ anchors for 7E/F/H |
| Astra `code/core/regions.py` → `results/core/ring.tsv.gz` | 3rep call | p1–p3 | All RING1B gain/loss labels below |
| Astra `code/core/track_catalog.py` → `measure.py` (`ring` signals) | rnorm tracks | p1–p3 | RING1B covariates in contacts, asymmetry, specificity, valleys (`near_adult_ring_d`) |
| Astra `ring_dna/` | 3rep call; raw counts (`ring_counts.py`) | p1–p3; p4 as "earlier batch" | 484 dual gains −2.14; acetylated 100 (+7.67) vs 384 (−4.69); 756 RING1B-gain summits −4.52 |
| Astra `valleys/` | 3rep call (R_gain) | p1–p3; p4 | 143–145 early-only RING1B gains, −14.27 [−16.71, −11.82] |
| Astra `polycomb/ring.md` | 3rep call; raw 3 v 3 counts; p4 | p1–p3; p4 | 19/54 new H3K27me3 sites vs 75/4,698 |
| Astra `acquisition/` → `regulatory_dna/`, `direction/`, `em_strands/`, `evoc_strands/`, `kinetics/`, `state_mixture/`, `local_rna/` | `flag_ring` = pooled 3 v 3 fragment log₂ ratio > 0.5 with ≥ 10 fragments in the central kilobase; `ring_extra` = p4 (`repeat` sensitivity) | p1–p3 | "Higher H3K4me3 and RING1B" group: 13.22-point matched separation; 2,070/3,259 |
| Astra `dyads/`, `sequence/`, `progression/`, `nanopore/`, `counts/`, `masking/` | `ring_gain`/`ring_tested` as strata or exclusions | p1–p3 | No RING1B-specific headline found |
| Opus `ub_composition/other_assays/` | class shares | p1–p4 | Hox −0.66 raw / −0.34 scaled; ub-up +0.40; ub-down −0.20; domains −0.05 scaled |
| Opus `ub_composition/code/compartment_axis.py` | Opus parquets `work/retained/opus/fragments/RING1B_*` | p1–p4 | Compartment-matched domains-minus-quiet −0.42 |

A text search of `/data2/codex/repos` found no other code using these data ([log](logs/repos_ring1b_grep.log)). It excluded data-file extensions. Hits were manuscript copies, notes and a HOMER motif label.

A third adult RING1B experiment exists: prep 260522, index 41–44 (ctrl_1, mut_1, ctrl_2, mut_2). It is present only as bigWigs in `/media/rs_256/normalization/` and is unused. Its controls differ fourfold at the Bap1 core ([table](results/bigwig_bap1_core_ratio.tsv)), so I did not classify it.

## 2. Lab DiffBind call: reproduction and pair-level support

**Reproduction.** I reran the lab 3rep analysis in the lab environment ([code](code/diffbind_recall.R), [log](logs/diffbind_recall.log)). All 17,175 rows matched, with Fold and FDR identical to within 5 × 10⁻¹⁵: 789 up, 1,061 down.

**Design.** The settings are DiffBind defaults:
- consensus of peaks in at least two samples;
- `summits=TRUE`, which keeps full peaks;
- mm10 blacklist (382 of 17,558 removed);
- library-size factors on full library reads;
- MAPQ ≥ 15;
- DESeq2 with `fitType="local"`.

DESeq2 on DiffBind's own counts reproduces 789/1,061 only with the local fit; the parametric fit gives 593/494. DiffBind's per-peak "Reads" count both mates, about 2 × fragments ([log](logs/inspect_counts.log)). Fragment counts give 781/1,007.

**Refits** on the same peaks, all eight libraries, DESeq2 local fit, fragment counts ([code](code/refits.R), [counts](results/diffbind/deseq2_refit_counts.tsv), [log](logs/refits.log)):

| Design | Library size: up / down | RLE: up / down |
|---|---:|---:|
| 3 v 3 labelled (lab design) | 781 / 1,007 | 1,923 / 1,112 |
| All 8, prep + labelled genotype | 766 / 1,858 | 1,895 / 1,261 |
| p3 + p4 paired (2 v 2 across preps) | 141 / 1,892 | 126 / 192 |
| p1 + p2 paired | 1,264 / 807 | 1,443 / 527 |
| All 8, deleted mutants vs controls | 323 / 6,214 | 938 / 1,013 |
| All 8, undeleted mutants vs controls | 1,814 / 968 | 1,897 / 1,058 |
| All 8, deleted vs undeleted mutants | 22 / 4,914 | 66 / 128 |

**Recall of the lab call from deleted pairs only** (2 v 2 across preps, underpowered; [table](results/ring1b_refit_call_counts.tsv)):
- library-size factors: 130/789 gains and 481/1,061 losses;
- RLE: 87 and 94.

**Per-pair support** uses the within-pair log₂ ratio, centered on uncalled peaks of similar control concentration ([table](results/ring1b_calls_pair_support.tsv)):
- p1 and p2 agree with 99–100% of gains and losses; p3 with 98% of gains and 92% of losses. These pairs defined the call.
- The held-out p4 agrees with 76.4% of gains (mean +0.87) and 72.5% of losses (mean −0.55).
- Seven calls lie in Cre windows: 3 gains, including the top gain at chr8:49.67 Mb, and 4 losses.

**Non-circular replication** ([code](code/heldout.py), [table](results/heldout_replication.tsv)). About 48–50% of uncalled peaks agree by chance.

| Calls from | RLE calls | Same direction in held-out pairs (duplicates kept; collapsed) |
|---|---:|---|
| p3 + p4 | 126 up, 192 down | p1: up 96.0% (100%), down 98.4% (96.4%); p2: up 100% (100%), down 96.4% (96.9%) |
| p1 + p2 | 1,443 up, 527 down | p3: up 87.2% (90.4%), down 83.9% (88.4%); p4: up 79.1% (82.3%), down 82.7% (85.6%) |

## 3. Floxed core and phenotype of Ring1Bmut1/mut2

### Floxed core

Sources: [vs ctrl2–4](results/retention_vs_other_controls.tsv), [pooled](results/pooled_deletion_test.tsv), [background reference](results/deletion_background_reference.tsv), [overdispersion](results/deletion_retention_overdispersed.tsv).

**Reference choice.** Within pair p1, mut1 reads 1.30 against the flank. That value rests on ctrl1, which is itself 0.46 (0.21–0.95) against ctrl2–4 and has no Cre-insertion signal (0.76; settle_ctrl3). If ctrl1 were a heterozygote, the p1 ratio would be uninformative. With these counts the controls vary more than binomially (φ = 2.37).

**Against ctrl2+ctrl3+ctrl4** (fragments with duplicates):

| Libraries | Flank reference | Background reference |
|---|---|---|
| mut1 | 0.60 (0.28–1.21) | 0.58 (0.27–1.14) |
| mut2 | 0.72 (0.24–1.75) | 0.50 (0.17–1.18) |
| mut1 + mut2 | 0.64 (0.34–1.16) | 0.55 (0.29–0.98) |
| mut3 + mut4 | 0.30 (0.10–0.72) | 0.24 (0.09–0.58) |

With duplicates collapsed, mut1 + mut2 is 0.69 (0.21–1.96).

**Why the reference matters.** The Bap1 core sits near background density (0.2–1.1 × genome; quiet chromatin 0.4–0.8). The flanks carry RING1B signal (0.95–2.0 ×), and that signal moves in mutants ([log](logs/core_enrichment.log)). Mut2's flank density fell to 0.53 of its control's. That is why its flank-based within-pair value (0.85) exceeds its background-based value (0.45).

**Junction reads.** A direct junction-read test was not possible: all eight BAMs have 0 non-proper and 0 junction-like pairs at Bap1 ([log](logs/junction_and_headers.log)).

### Phenotype

All tests use log₂ ratios centered within control-concentration deciles over 17,175 peaks ([code](code/genotype_axis.py), [log](logs/genotype_axis.log), [duplicate-collapsed](results/dedup_axis_tests.tsv), [without chr8 and chrX](logs/genotype_axis_auto_no_chr8.log)).

| Test | ctrl1 | ctrl2 | ctrl3 | mut1 | mut2 | mut3 |
|---|---:|---:|---:|---:|---:|---:|
| Correlation of the library's deviation from the 260810 mean with the held-out p4 axis | −0.26 | −0.26 | −0.22 | **+0.29** | **+0.22** | +0.11 |
| Same, duplicates collapsed | −0.28 | −0.31 | −0.29 | +0.34 | +0.27 | +0.18 |

**Correlation with p4.**
- p1 +0.34, p2 +0.28, p3 +0.20.
- Within-label nulls: ctrl–ctrl −0.03 to +0.02; mut2 − mut1 −0.08; mut3 − mut1 −0.13.

**Independent loci.** These are the 5,308 RING1B peaks whose summit lies in an adult H2AK119ub DiffBind gain; the H2AK119ub libraries come from other animals. Mean centered RING1B log₂ ratio:
- p1 +0.24, p2 +0.28, p3 +0.15, p4 +0.14;
- nulls −0.03 to +0.02.

**Reading.** The core counts place mut1 and mut2 between intact and fully recombined. The chromatin response is that of the mutants. Lab genotype records should decide (see readings A and B above).

## 4. Opus RING1B class effects by pair

Sources: [code](code/opus_pairs.py), [all contrasts and nulls](results/opus_pair_contrasts.tsv), [summary](results/opus_pair_summary.tsv), [compartment-matched](results/compartment_matched_by_pair_wide.tsv). Pair order is p1, p2 and p3, p4. The null is three ctrl–ctrl pairings within 260810. They are not independent: each control appears twice.

| Quantity (Opus value) | p1, p2 | p3, p4 | Mean p1–p2 / p3–p4 | ctrl–ctrl null (max abs) |
|---|---|---|---|---|
| R_quiet | 1.04, 0.91 | 0.59, 0.70 | 0.97 / 0.65 | 0.80–1.21 |
| Hox raw (−0.66) | −0.07, −0.69 | −1.29, −0.58 | −0.38 / −0.93 | 0.63 |
| Hox scaled (−0.34) | −0.12, −0.57 | −0.59, −0.10 | **−0.34 / −0.34** | 0.37 |
| ub-up scaled (+0.40) | +0.31, +0.53 | +0.41, +0.34 | +0.42 / +0.38 | 0.19 |
| ub-down scaled (−0.20) | −0.04, −0.29 | −0.39, −0.09 | −0.17 / −0.24 | 0.19 |
| H3K27me3-only scaled (−0.05) | +0.10, −0.13 | −0.23, +0.05 | −0.01 / −0.09 | 0.17 |
| H3K27me3-only raw (−0.31) | +0.14, −0.24 | −0.80, −0.34 | −0.05 / −0.57 | 0.39 |
| Domains − quiet, compartment-matched (−0.42) | +0.23, −0.38 | −1.16, −0.39 | −0.08 / −0.77 | not computed |
| Active − quiet, compartment-matched (−0.50) | −0.10, −0.27 | −0.99, −0.64 | −0.19 / −0.82 | not computed |

Hox enrichment in 260810:
- ctrl 39.3, **60.8**, 40.2;
- mut1 37.5, mut2 37.6;
- mut3 16.5; mut4 14.7 (p4).

The p2 Hox loss reflects the outlying ctrl2. Mut1 and mut2 equal ctrl1 and ctrl3.

The lab's p4 heatmap matrices ([table](results/challana_matrix_ratios.tsv)) show log₂ mut/ctrl of −0.44 at 1,632 H2AK119ub-down regions and +0.12 at 10,068 H2AK119ub-up regions. Both are on the percentile-normalized track scale. For p4 the share-scale values are raw −0.51 and scaled −0.09 at ub-down, and raw −0.08 and scaled +0.34 at ub-up. The heatmap therefore reflects the raw-share deficit.

## 5. Astra's RING1B-dependent numbers under deleted-pair support

"Deleted support" means the centered ratio is in the call's direction in both p3 and p4. p3 helped define the call; p4 did not.

- **Lab call.** 593/789 gains and 716/1,061 losses have deleted support; p1–p2 support covers 778 and 1,055.
- **ring_dna, H2AK119ub-gain summits** ([table](results/ring_dna_sets_by_support.tsv)):
  - all 484: −2.14 (Astra's value, reproduced);
  - 374 supported: −2.10;
  - 110 unsupported: −2.25;
  - 281 strict (> 0.5 in both pairs): −1.99;
  - 4,419 below cutoff: +2.54;
  - acetylation split, supported subset: 83 at +7.91 and 291 at −4.96, against the original 100 at +7.67 and 384 at −4.69.
- **ring_dna, RING1B-centred summits:**
  - 756 gains: −4.52, of which 571 supported at −4.57 and 185 unsupported at −4.35;
  - 1,008 losses: +1.12, of which 680 supported at +1.16.
- **valleys, early-only RING1B gains** (held-out interaction, cut 30, mean of four splits; [table](results/valleys_sets_by_support.tsv), [reproduction check](logs/valleys_repro_check.log)):
  - all: −14.27 (n 143–145, reproduced);
  - supported: −15.11 (n ≈ 108);
  - unsupported: −11.73 (n ≈ 36);
  - strict: −15.99 (n ≈ 88);
  - the early-only fraction stays 0.19.
- **polycomb** ([table](results/polycomb_sites_by_support.tsv)): 19/19 RING1B gains at the 54 new H3K27me3 sites have deleted support (18 strict). Among the other sites, 58 of 75 do.
- **KR windows** ([code](code/windows_ring.py), [log](logs/windows_ring.log), [table](results/kr_membership_effects_screen_mean.tsv)). Astra's `ring_d` and `flag_ring` are reproduced exactly, as is the 2,070/3,259 count. Per-pair window log₂ ratios correlate only 0.04–0.11 between pairs. Means over four screens:

| RING1B criterion in KR | KR windows | Jaccard with original | Unmatched KR − Ac | KR mean T: retained / dropped / added |
|---|---:|---:|---:|---|
| Original (p1–p3) | 3,096 | 1 | −17.10 | −10.34 |
| p3 + p4 | 1,988 | 0.32 | −17.14 | −12.48 / −8.92 / −7.06 |
| p3 + p4, rank-matched | 3,042 | 0.37 | −16.48 | −12.08 / −8.35 / −6.91 |
| p1 + p2 | 3,274 | 0.62 | −17.44 | −11.09 / −7.51 / −9.28 |
| None (H3K4me3 only) | 9,395 | 0.33 | −14.79 | – |

Membership changes, but the DNA separation does not. I did not rerun Astra's calibrated 13.22-point match.

## Limitations

- No genotype records were available. Sex and age of the RING1B animals are unknown. The within-label nulls are near zero and the results hold without chr8 and chrX.
- Centering on uncalled peaks removes a smooth signal-fraction trend. Neither shares nor DESeq2 scales are per-nucleus quantities.
- Section 5 re-averages Astra's stored per-site DNA estimates. It does not rerun Astra's matching or intervals.
- The ctrl–ctrl null has three non-independent pairings.
- The submitted Figure S2 version is unverified.

## Proposed corrections and register entries

1. **settle_ctrl3.** Replace "restate from pairs 3 and 4" with: "Against ctrl2–4, Ring1Bmut1/mut2 retain 0.60/0.72 of the floxed core (pool 0.64, 0.34–1.16), between intact and recombined; the within-pair 'no deletion' read depends on ctrl1 (itself 0.46). Both carry the mutant RING1B response in held-out tests. Do not drop them unless lab records show they are not Bap1 fl/fl;Cre. Genotype unresolved." Severity: major.
2. **OPUS_REPORT RING1B rows.** Report raw Hox, domain and compartment-matched contrasts separately for p1–p2 and p3–p4 (for example, −0.08 vs −0.77), and drop the pooled values as genotype effects. State that scaled Hox (−0.34) is within the control range (±0.37) and scaled ub-down (−0.20) is borderline. Keep ub-up (+0.40 scaled; +0.11 to +0.28 at independent H2AK119ub-gain peaks). Severity: major.
3. **Manuscript Figure S2C/S2A.** The only matrices found use p4. Their −0.44 at ub-down sites matches p4's raw share (−0.51); after signal-fraction scaling p4 gives −0.09. Ask which libraries and normalization made the submitted panels. Severity: major if confirmed.
4. **Lab RING1B DiffBind and Hi-C Figure 7B.** Give gains and losses under RLE beside library-size factors (about 1,923 / 1,112 against 789 / 1,061 for 3 v 3). Neither scale is per nucleus. DiffBind `summits=TRUE` counted both mates. Severity: major for the "lost > gained" framing; minor for Astra's labels.
5. **Astra KR label.** The RING1B part of "higher H3K4me3 and RING1B" rests on noisy window ratios (between-pair r ≤ 0.11). The DNA result is unchanged with other RING1B definitions (−16.5 to −17.4) or none (−14.8). Severity: minor.
6. **Ask the lab.** What are the recorded Bap1 and Cre genotypes behind 260810_index_1, _2 and _4? Are BAMs for RING1B 260522 index 41–44 available as an independent replicate?

## Reproduce

```bash
cd /data2/codex/research/reviews/opus_audit/ring1b_propagation
P=/data2/codex/work/environments/astra/bin/python
E="conda run --no-capture-output --prefix /home/ubuntu/miniconda3/envs/diffbind"
$P code/opus_pairs.py; $P code/deletion_dedup.py; $P code/bigwig_deletion.py
$E Rscript code/diffbind_recall.R results/diffbind 4   # reproduction + eight-library counts (RDS in work/scratch)
$E Rscript code/inspect_counts.R; $E Rscript code/refits.R results/diffbind
$P code/peaks_pairs.py; $P code/genotype_axis.py; $P code/genotype_axis.py auto_no_chr8
$P code/heldout.py; $P code/background_reference.py; $P code/retention_vs_other_controls.py
$P code/core_enrichment.py; $P code/valleys_repro_check.py; $P code/windows_ring.py; $P code/challana_matrices.py
bash code/junction_and_headers.sh
```

Failed and superseded attempts are listed in [superseded/README.md](superseded/README.md):
- attempt 1 truncated normalized scores;
- attempt 2 used wrong column names;
- attempt 3 used the parametric fit, which is now disabled in `diffbind_recall.R`.

[logs/peaks_pairs_prelim.log](logs/peaks_pairs_prelim.log) ran before the refits existed.
