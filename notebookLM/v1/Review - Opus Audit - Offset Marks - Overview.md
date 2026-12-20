# Review - Opus Audit - Offset Marks - Overview

# Audit unit `offset_marks`: which tracks carry the lab's percentile scale, and by how much

Delegate of primary Opus, closing audit. Written 2026-12-19 (UTC). All paths are absolute or relative to this folder.

## Question

Which lab signal tracks were made by the 99th-percentile ("rnorm") rule, and by how much does each mark's
mutant/control total differ from the read-depth scale?

## Answer in brief

1. **The rule is the norm, not the exception.** Every plotted CUT&RUN set in `chromatin_tracks.tsv` was percentile-scaled, except the adult ATAC tracks and the two P12 H3K4me3 reference tracks. That covers P12, P13 and adult GST-MeCP2, H3K36me2/3, RING1B, CTCF, the adult and early H2A.Z family, and P12 H2AK119ub/H3K27ac/H3K27me3. The 9 extra groups in `/media/rs_256/normalization` (EZH2, SUZ12, JARID2 and RING1B at 260430 and at 260522, plus a control-only pAG H3K4me3 pair) were too.
   - Run membership differs from the manifest sets in two places, and in a third the run spans two dates:
     - all 16 adult GST tracks from batches 250724, 250917 and 260404 form one run (p99 9.58). The sdsc `MeCP2Ctrl/Mut.bw` proxies are exactly the means of its 8 control and 8 mutant tracks, including the 260404 pair.
     - the manifest's CTCF set splits into two runs, one per preparation pair;
     - P12 H3K27ac, H3K27me3 and H2AK119ub each form one 8-track run across both collection dates.
2. **Opus's numbers reproduce.**
   - The p99 values are 8.49 (H2AK119ub), 33.71 (H3K27ac) and 25.08 (H3K27me3).
   - The date-paired offsets are −0.276, +0.236 and +0.010 (ATAC).
   - The H3K27ac offset is **+0.152**, not +0.155. Opus's script summed float32 values; this is a minor reproduced defect (F1).
   - Adult H3K27me3 plotted tracks 1 and 2 are public libraries 2 and 1, in both genotypes (F2). The per-date labels of two H3K27me3 offsets are therefore swapped. The mean is unchanged, and per-date values move by at most 0.0053 from Opus's.
3. **The base track is depth-normalized, and nearly all of each offset is percentile scaling.**
   - The input to every percentile run is a bamCoverage RPKM track (integer read counts per 50 bp bin divided by N'/1e6 × 0.05). The exception is adult H2AK119ub, whose last run had 8 of 12 chained inputs.
   - Over readable autosomes, the mutant/control ratio of the RPKM base totals is within ±0.045 log2 in every multi-replicate set. The plotted offset is therefore almost entirely the percentile term.
4. **Offsets beyond the three marks are as large as the H2AK119ub one** (offset = log2 mean mutant / mean control of track totals over readable autosomes; equal-total depth scale = 0):
   - adult H2A.Z −0.22 pooled (−0.27 run-paired);
   - adult H2A.Zub −0.29 (6v6), with all 6 mutants below all 6 controls;
   - H3K36me3 −0.19;
   - adult GST −0.21 for the 16-track run (−0.13 without the 260404 pair);
   - P12 H2AK119ub −0.17;
   - P12 H3K27me3 +0.28/+0.30.

   Several large single numbers rest on one pair or one library:
   - GST 260404 −0.76 (1v1);
   - CTCF −0.45 and −0.31 (1v1 each);
   - early H2A.Zac +0.46, driven by one library (median-based −0.00).

## Inputs (read-only)

- Track manifest: `/data2/codex/research/manifests/chromatin_tracks.tsv` (194 tracks). Plotted tracks in `/data/rs_256/genomewide_plots/`, `/data2/rs_256/genomewide_plots/…`, `/media/rs_256/normalization/`, `/data2/codex/repos/{early-tp,sdsc/bigwigs}`.
- Base (pre-rnorm) tracks: `/media/rs_256/normalization/<stem>.bam_norm.bw`. For the adult H2AK119ub last run the inputs are `/media/rs_256/normalization/H2AK119ub{Ctrl,Mut}N.bw`.
- Lab scripts: `/media/rs_256/normalization/master_files/*.r`, including `backup_backupnormalization.r` (= `repos/mariner_hi-c/lab/pipeline-scripts/media_normalization/backup_backupnormalization.r`), `normalization.r` (260810 RING1B list) and `backup_normalization.r` (260522 RING1B list). The core rule is identical in every variant. Only the sample list or argument handling differs.
- Mask: `/media/rs_256/normalization/master_files/manual.mask.ultimate.bed` (158 intervals).
- Readable bins: `/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa`, the lab's hard-masked Bowtie 2 reference. A bin is readable when it has ≥25 of 50 bases non-N ([readable_bins.py](code/readable_bins.py)). It agrees with Opus's `labels_50bp.npz` (`lab<7`) except 21, 12 and 2 bins on chr1, chr7 and chr19 (assembly gaps), and changes no offset at the 4th decimal ([mask_sensitivity.tsv](results/mask_sensitivity.tsv)).
- Pairing dates: `/data2/codex/research/investigations/fragments/results/public_metadata.tsv` for adult ub/ac/me3/ATAC. Flowcell runs for adult H2A.Z family: `/data2/codex/research/investigations/variant/results/bam_metadata.tsv`.
- BAMs for the depth check: `/data2/rs_256/workdir/aligned.aug10/sorted/sorted_260810_index_{1,2,6}_*RING1B*.bam` and `.../250917_index_{1,2}_*GST-MeCP2*.bam`.
- Fragments for the H3K27me3 numbering check:
  - `/data2/codex/work/retained/opus/fragments_me3_adult/SRR3710154{3,4,5,6,7,8}.parquet` and `SRR37101550.parquet`;
  - `/data2/codex/work/retained/polycomb/fragments/SRR37101551.parquet`.

## Method

- **Lab rule, reimplemented exactly** ([audit_sets.py](code/audit_sets.py)):
  - 50 bp bins on chr1–19 and chrX. Every interval start was asserted to be 50 bp aligned.
  - Drop bins that are zero in every track of the run.
  - Drop mask bins with the lab's own conversion: 0-based bins `s//50 … e//50` inclusive.
  - Take `quantile(x, .99)` (R type 7 = numpy linear) per track. The exact order statistic is recovered with a counted floor, and the floor is asserted.
- **Identity test.**
  - A run's outputs share p99 = z[1] up to 2-decimal rounding. Identity means equality at 2 decimals; every genuine run here agrees exactly.
  - The test depends on run membership, because the zero-bin union changes. For example, two tracks from the adult H2AK119ub 12-track run give 9.04 vs 8.82 when tested as a pair. Alternative memberships were therefore tested when a set failed ([build_joint_sets.py](code/build_joint_sets.py)).
  - Two membership-independent signatures were checked on chr19 for every track ([signature_checks.py](code/signature_checks.py)):
    - rnorm outputs lie on the 0.01 grid (`round(score/nf, 2)`);
    - RPKM tracks are integer multiples of their smallest value.
  - When a base exists, `(rnorm/base) × p99(base)` must be the same z_ref for every track in a run (`implied_z_ref` in p99.tsv).
- **Totals and offsets** ([summarize.py](code/summarize.py), [finalize.py](code/finalize.py)):
  - T = 50 × sum of bin values over readable autosomal bins. Variants: non-N weighted (max difference 0.0005 log2), all autosomal bins (0.003), and manual mask excluded (≤0.027; the largest differences are the single pairs H3K27me1 proxy and GST 260404).
  - Offset = log2(mean T_mut / mean T_ctrl). This is Opus's definition. On the share (depth) scale every library has the same total, so this is the difference from the depth scale.
  - Offsets are computed per collection date or run where known, as the mean over batches ("paired_mean"), and pooled. Median-based and leave-one-out ranges are also given.
  - For sets with base tracks, the same offset on the base layer is the RPKM residual. `percentile_term` = plotted − base.
- **Depth check** ([depth_check.py](code/depth_check.py)): on chr19 for 5 libraries, compare base values with read counts from the BAM, and infer N' from the base track's smallest value.
- **Copies**: an md5 check of every same-size `.bw` under `/data/rs_256`, `/data2/rs_256`, `/media/rs_256` and `/data2/codex/repos` ([md5_copies.py](code/md5_copies.py), inventory [bw_inventory.tsv](results/bw_inventory.tsv)). Proxy files without exact copies were matched by constant per-bin ratio ([proxy_identity.py](code/proxy_identity.py)).

## Results

### 1. Which sets follow the rule ([p99.tsv](p99.tsv), [summary_by_set.tsv](results/summary_by_set.tsv))

| Set (n ctrl v mut) | p99 per track | Status |
|---|---|---|
| adult H2AK119ub (6v6) | 8.49 | applied (one 12-track run; last run's inputs chained, 8/12 already rnorm) |
| adult H3K27ac (5v5) | 33.71 | applied |
| adult H3K27me3 (4v4) | 25.08 | applied |
| adult ATAC (6v6) | 12.35–20.36 | **not applied**; RPKM-like values (integer multiples) |
| P12 H3K27ac / H3K27me3 / H2AK119ub (4v4 each) | 20.23 / 31.49 / 10.37 | applied, one run across 230815 (`_rnorm_rnorm`, chained) and 241206 |
| P12 GST 260404 (2v2) | 7.44 | applied |
| P13 GST 260226 (5v5) | 9.77 | applied |
| adult GST 250724 + 250917 + 260404 (8v8) | 9.58 under the 16-track union | **applied in one 16-track run**. On each batch alone, p99 is unequal (10.32–11.06 for 250724; 10.18/10.29 for 260404). implied z_ref is 9.57–9.60 for all 16. The reference is 250917 mut5 (rnorm/base 1.0000). P12+adult 260404 as a run was tested and rejected. |
| adult CTCF NEB (1v1), PCI (1v1) | 8.07; 7.49 | applied, **one run per preparation pair** (both controls have rnorm/base ≈ 1) |
| adult H3K36me2 / H3K36me3 (6v6) | 11.14 / 9.96 | applied |
| adult RING1B 260810 (3v3) | 26.24 | applied (reference ctrl index_1, rnorm/base 1.0003) |
| adult H2A.Z / H2A.Zac / H2A.Zub | 22.26 / 38.24 / 10.07 | applied |
| early H2A.Z / H2A.Zac / H2A.Zub (4v4) | 9.62 / 17.35 / 9.99 | applied |
| extra 260430: EZH2, SUZ12, JARID2, RING1B (1v1 each) | 18.56, 12.44, 13.33, 22.18 | applied |
| extra 260522: EZH2, SUZ12, JARID2, RING1B (2v2 each) | 13.45, 11.63, 14.28, 12.22 | applied |
| extra pAG H3K4me3 new/old (ctrl only) | 104.95 | applied |
| P12 H3K4me3 references (ctrl only) | 77.91, 93.56 | **not applied**; RPKM-like |
| adult H3K27me1, H3K4me3 proxies (1v1, sdsc) | 18.55/19.23; 163.98/165.66 | rnorm outputs (0.01 grid) of an unidentified run; not testable as a pair |

Signatures (chr19):
- 220 of 238 plotted tracks lie on the 0.01 grid.
- The 12 ATAC and 2 P12 H3K4me3 tracks are RPKM-like.
- The 4 sdsc H3K36me3/MeCP2 proxies are averages (below).
- 152 of 160 base tracks are RPKM-like. The other 8 lie on the 0.01 grid. They are the adult H2AK119ub Ctrl1–4 and Mut1–4 inputs, which are earlier rnorm outputs, matching Opus's lab trace ([signatures.tsv](results/signatures.tsv), [proxy_totals.log](logs/proxy_totals.log)).

The 7 sub-folders of `/media/rs_256/normalization` hold tissue development sets and a human cell-line project. None is a Bap1 ctrl/mut set ([subfolder_check.log](logs/subfolder_check.log)). The 12 `noRx`/`PRC1inhibit` top-level tracks are a treatment contrast and were not audited. The skip reason for every unaudited top-level rnorm file is in [build_sets.log](logs/build_sets.log).

### 2. Offsets relative to the depth scale ([offsets.tsv](offsets.tsv))

log2 mean mutant / mean control of track totals over readable autosomes. "base" is the RPKM residual, and the percentile term is plotted − base.

| Set | Pooled | Per batch / run | Median-based | Leave-one-out range | Base (RPKM) | Percentile term |
|---|---:|---|---:|---|---:|---:|
| adult H2AK119ub | −0.249 | 2023-09-27 −0.299 (1v1); 2024-01-03 −0.435 (1v1); 2024-07-25 −0.172; 2025-05-14 −0.200; **mean −0.276** | −0.235 | −0.280 to −0.216 | chained (n/a) | n/a |
| adult H3K27ac | +0.204 | 2024-01-03 −0.046 (1v1); 2024-08-12 +0.341; 2025-04-01 +0.161; **mean +0.152** | +0.168 | +0.101 to +0.270 | no base | – |
| adult H3K27me3 | +0.215 | 2024-01-03 +0.159 (1v1); 2024-07-25 +0.379 (1v1); 2025-04-01 +0.172; **mean +0.236** | +0.124 | +0.128 to +0.268 | no base | – |
| adult ATAC | +0.011 | +0.025 / −0.005; mean +0.010 | +0.027 | −0.005 to +0.031 | (not rnorm) | – |
| P12 H2AK119ub | −0.170 | 230815 −0.071; 241206 −0.280; mean −0.175 | −0.164 | −0.242 to −0.109 | no base | – |
| P12 H3K27me3 | +0.282 | 230815 +0.155; 241206 +0.452; mean +0.304 | +0.291 | +0.176 to +0.426 | no base | – |
| P12 H3K27ac | +0.076 | +0.099 / +0.052; mean +0.075 | +0.008 | +0.007 to +0.114 | no base | – |
| P12 GST | +0.022 | (2v2) | +0.022 | −0.021 to +0.067 | +0.005 | +0.018 |
| P13 GST | +0.053 | (5v5) | +0.082 | +0.040 to +0.074 | −0.003 | +0.056 |
| adult GST, 16-track run | −0.211 | 250724 −0.065 (2v2); 250917 −0.145 (5v5); 260404 −0.759 (1v1); mean −0.323; primary (without 260404) −0.127 | −0.216 | −0.278 to −0.154 | −0.007 | −0.204 |
| adult CTCF | NEB −0.449, PCI −0.305 (1v1 each) | | | | 0.003 / 0.000 | −0.452 / −0.305 |
| adult H3K36me2 | −0.049 (primary 5v5 −0.054) | | −0.049 | −0.062 to −0.037 | +0.013 | −0.062 |
| adult H3K36me3 | −0.192 | | −0.224 | −0.243 to −0.153 | +0.013 | −0.205 |
| adult RING1B | +0.096 | | −0.064 | −0.084 to +0.206 | −0.007 | +0.103 |
| adult H2A.Z | −0.221 | runs −0.504 (1v1), −0.160, −0.139; mean −0.268 | −0.258 | −0.292 to −0.135 | +0.024 | −0.245 |
| adult H2A.Zac | −0.038 | runs −0.069, −0.021; mean −0.045 | −0.061 | −0.111 to +0.035 | +0.004 | −0.042 |
| adult H2A.Zub | −0.285 | runs −0.323, −0.267; mean −0.295 | −0.286 | −0.301 to −0.271 | +0.039 | −0.325 |
| early H2A.Z | +0.070 | | +0.226 | −0.053 to +0.328 | −0.045 | +0.115 |
| early H2A.Zac | +0.461 | | **−0.003** | −0.170 to +0.659 | −0.008 | +0.469 |
| early H2A.Zub | −0.247 | | −0.139 | −0.430 to −0.019 | −0.027 | −0.220 |
| adult H3K27me1 proxy (1v1) | +0.214 | | | | no base | – |
| adult H3K4me3 proxy (1v1) | −0.014 | | | | no base | – |
| extra 260430 EZH2/SUZ12/JARID2/RING1B (1v1) | −0.169 / −0.413 / −0.184 / +0.116 | | | | ≤0.017 | −0.186 / −0.419 / −0.184 / +0.102 |
| extra 260522 EZH2/SUZ12/JARID2/RING1B (2v2) | −0.003 / +0.056 / +0.112 / +0.053 | | | | ≤0.018 | −0.009 / +0.062 / +0.094 / +0.048 |

Per-library values relative to the control mean (log2) show where a mean is driven by one library:
- early H2A.Zac: mut_3 is +1.51; the other mutants are −0.08 to −0.22. Without mut_3 the offset is about −0.17.
- early H2A.Zub: mut_2 is −1.28.
- adult RING1B: mut3 (index_6) has rnorm/base 1.335.
- adult H2A.Zub: all six mutants (−0.21 to −0.36) fall below all six controls (−0.06 to +0.06).
- adult H2AK119ub: five of six mutants lie below every control. Mut1 is −0.15 and Ctrl4 −0.16.

Code: [finalize.py](code/finalize.py). Per-track totals are the `T_read` column of [p99.tsv](p99.tsv).

### 3. The base track is RPKM, and the rnorm track is base / nf (step 3)

[depth_check.log](logs/depth_check.log). Attempt 1 is in [depth_check_attempt1.log](logs/depth_check_attempt1.log); it compared against the filtered BAM's N.

| Library | N' from base v_min | Integer-multiple fraction | N' / N(BAM on disk) | r(implied counts, BAM counts), chr19 | rnorm/base (median; total) |
|---|---:|---:|---:|---:|---|
| RING1B 260810 ctrl idx1 | 47,257,863 | 0.9989 | 1.112 | 0.9976 | 1.0003; 1.0001 (run reference) |
| RING1B 260810 mut idx2 | 52,301,393 | 0.9949 | 1.118 | 0.9975 | 0.9273; 0.9272 |
| RING1B 260810 mut idx6 | 25,432,802 | 1.0000 | 1.064 | 0.9977 | 1.3352; 1.3349 |
| GST 250917 ctrl1 | 18,963,098 | 0.9999 | 1.126 | 0.9941 | 1.0088; 1.0089 |
| GST 250917 mut1 | 20,770,071 | 1.0000 | 1.146 | 0.9921 | 0.8308; 0.8298 |

- The base tracks are integer read counts per 50 bp bin × 1e6/(N' × 0.05), which is RPKM.
- N' is not circular. On chr19 the filtered BAM keeps 0.897 of the counts implied by N' for RING1B ctrl idx1, and genome-wide N(BAM)/N' is 0.899. The other libraries agree within about 1–2% (0.899/0.894, 0.936/0.940, 0.885/0.888, 0.866/0.873). The base is therefore RPKM against the mapped total of the BAM before proper-pair filtering.
- N' is 6–15% larger than the mapped-read count of the BAMs now on disk. Those BAMs were later filtered to proper pairs (`@PG samtools view -f 3 -F 4 -F 8`; BAM mtime 29 Sep after the 24 Sep bigwig). That is why a direct N check against them is off by that factor.
- The rnorm/base ratio is constant per bin (0.1–99.9th percentile within 0.5%) for every based track ([sets/*.ratio.tsv](results/sets/)).
- The ratios match the lab rule's 1/nf. `implied_z_ref` is constant within each run, for example 26.235–26.250 for RING1B and 9.57–9.60 for the 16 GST tracks.
- The track-total offset therefore splits exactly into the RPKM residual plus the percentile term. Example, RING1B ctrl idx1 vs mut idx6: base −0.082 + log2(1.3349/1.0001) +0.417 = +0.335, which equals the rnorm total ratio.
- For P12 ac/me3/ub and adult ac/me3 no base exists on EC2, so their offsets cannot be split. For these sets, a single-factor relation to depth (an RPKM-like input) is assumed, not shown. In every set that could be split, the RPKM residual is ≤0.045 in absolute value (single pair GST 260404: −0.071).

### 4. Byte-identical copies and proxy files

All 269 same-size pairs are byte-identical ([md5_copies.tsv](results/md5_copies.tsv)). Notable ones:

- **Adult H2AK119ub**: the plotted `/data/rs_256/genomewide_plots/H2AK119ub{Ctrl,Mut}N.bw` = `/media/rs_256/normalization/*_rnorm.bw` = the `-ab` copies. Several last-run inputs are identical to their outputs (nf = 1). This reconfirms Opus's lab trace.
- **sdsc / peaks/bws / hic/ref_bigwigs proxies**:
  - `H2AK119ubCtrl.bw` = adult Ctrl4 (2024-07-25) and `H2AK119ubMut.bw` = Mut2 (2024-01-03). This is a **cross-date pair**; lab-scale offset −0.153.
  - `H3K27acCtrl.bw` = adult ac Ctrl1. `H3K27acMut.bw` = Mut1 × 0.9724 (a different 2-decimal run; pair offset −0.087).
  - `H3K27me3Mut.bw` = plotted me3 mut2 × 0.9832. `H3K27me3Ctrl.bw` matches no plotted replicate (r ≤ 0.82).
  - `ATACctrl/mut.bw` = ATACctrl2 × 0.5986 and ATACmut2 × 0.6209, on the 0.01 grid. From the grid signature and the constant factors, these ATAC proxies were probably percentile-scaled in a run the plotted ATAC tracks did not get. The run itself was not found.
  - `H3K36me3Ctrl/Mut.bw` are the means of the 6 rnorm replicates per genotype: they lie on the 0.01/6 grid and their totals equal the replicate means to 1e-6 ([proxy_totals.log](logs/proxy_totals.log)). Offset −0.192.
  - `MeCP2Ctrl/Mut.bw` (= `/media/rs_256/normalization/MeCP2{Ctrl,Mut}.bw` content) are the means of the 8 control and 8 mutant adult GST tracks of the 16-track run, including the 260404 pair that the manifest excludes from DiffBind. They lie on the 0.01/8 grid and their totals equal the means to 1e-6 (offset −0.211).
  - `/data2/rs_256/hic/ref_bigwigs/H2Az{Ctrl,Mut}.bw` = H2A.Z late ctrl_1 × 1.2474 and mut_1 × 1.2137 (offset −0.543).
  - Evidence: [proxy_identity.tsv](results/proxy_identity.tsv), [average_grid.log](logs/average_grid.log), [offsets_proxy.tsv](results/offsets_proxy.tsv).
- **Naming hazard**: `/data2/codex/repos/loop-class/heatmaps/H2AK119ub{Ctrl,Mut}{1-4}.bw` are the **P12** H2AK119ub tracks under adult-style names.
- Other copies:
  - `hic/ref_bigwigs/P12_*_{ctrl,mut}.bw` are P12 replicate tracks (ac rep1, me3 rep2, ub ctrl rep2 / mut rep2).
  - H2A.Z-family copies sit in several `Milo/` and `milo/` folders.
  - The K36me3 copies in `repos/sdsc/{bigwigs/,}h3k36me3/`.

## Reproduced defects (quantified)

- **F1 (minor).** `research/investigations/ub_composition/code/p99_other_marks.py` sums float32 bins (`M[:, rd].sum(axis=1)` on a float32 matrix).
  - On the adult H3K27ac replicate-1 pair this shifts the totals by −0.23% (Ctrl1) and +0.11% (Mut1), i.e. +0.0049 log2 ([float32_check.log](logs/float32_check.log)).
  - Corrected H3K27ac date-paired offset: **+0.152** (−0.047, +0.341, +0.161), not +0.155 (−0.042, +0.345, +0.162).
  - OPUS_REPORT.md line 14 ("+0.16 (−0.04 to +0.35)") should read +0.15 (−0.05 to +0.34), and line 110 "+0.155" should read +0.152. H2AK119ub and H3K27me3 change by ≤0.005.
- **F2 (minor).** Adult H3K27me3 plotted tracks `H3K27me3{ctrl,mut}1` are public `H3K27me3Late{Ctrl,Mut}2` (2024-07-25), and tracks 2 are public 1 (2024-01-03), in both genotypes.
  - Evidence: chr17/18/19 with centring within genotype. Best r is 0.43–0.61 (mut3 0.30–0.35, matching its expected library), against a second best of ≤0.17 ([numbering logs](logs/)).
  - In `ub_composition/results/p99_other_marks_offsets.tsv` the H3K27me3 rows for 2024-01-03 (+0.374) and 2024-07-25 (+0.164) are swapped. Corrected: 2024-01-03 +0.159 and 2024-07-25 +0.379.
  - Pairs stay same-date, so the mean +0.236 is unchanged.
  - Any use of `chromatin_tracks.tsv` adult_me3 replicate numbers as public numbers (or vice versa) pairs the wrong libraries. Numbering for adult ub (Opus), ac and ATAC (Astra) is the identity.
- **F3 (minor, wording).** OPUS_REPORT.md line 132: "H3K27me3 and H3K27ac … offsets of about +0.16 and +0.24". The values are attached in reverse order. H3K27me3 is +0.24 (pooled +0.22) and H3K27ac +0.15 (pooled +0.20).

## Observations (not defects in Opus's numbers)

- **O-A (note; changes no reported number, but bears on how the lab's figures for other marks are read).** The genotype-dependent percentile offset is not specific to H2AK119ub/H3K27ac/H3K27me3.
  - Offsets of −0.19 to −0.33 apply to adult H2A.Z and H2A.Zub, H3K36me3 and adult GST (16-track run). P12 H2AK119ub (−0.17) and P12 H3K27me3 (+0.28) are affected too. In every multi-replicate set the RPKM residual is ≤0.045, so these are percentile terms.
  - Any comparison of absolute plotted signal between genotypes in these marks (metaplots, heatmaps, region quantitation from `_rnorm` tracks) carries the offset in every class, as Opus showed for H2AK119ub.
  - Calls from DiffBind on BAMs are unaffected.
- **O-B (note).** Run memberships differ from the manifest's batches. GST 250724, 250917 and 260404 were scaled together (one reference, 250917 mut5). CTCF was scaled per preparation pair.
- **O-C (note).** Single-pair or single-library-driven offsets should not be read as mark-level results:
  - GST 260404 −0.759 (1v1);
  - CTCF −0.449 and −0.305;
  - SUZ12 260430 −0.413;
  - early H2A.Zac +0.461 (median-based −0.003);
  - RING1B +0.096 (median-based −0.064).

## Could not check

- The run membership and inputs of the adult H3K27ac/H3K27me3 plotted tracks. They have no base on EC2, so their offsets cannot be split into percentile and depth parts.
- The same for the P12 ac/me3/ub tracks.
- The provenance runs of the adult H3K27me1 and H3K4me3 proxies, the sdsc H3K27me3Ctrl proxy and the ATAC proxies.
- The cumulative factor for the 8 chained adult H2AK119ub inputs (as Opus found).
- Whether the published figure panels used these exact files. The md5 checks establish file identity on EC2 only.
- The 12 treatment-contrast tracks (noRx/PRC1 inhibitor) were not audited.

## Proposed register entries (for primary Opus to integrate)

- O1-audit-a: Percentile scaling generalizes. All plotted CUT&RUN sets except adult ATAC and the P12 H3K4me3 references follow the 99th-percentile rule. Genotype offsets of the track totals vs equal-depth totals: adult H2A.Z −0.22 (run-paired −0.27), H2A.Zub −0.29, H3K36me3 −0.19, H3K36me2 −0.05, GST 16-track run −0.21, RING1B +0.10 (median −0.06), P12 ub −0.17, P12 me3 +0.28, P12 ac +0.08. The RPKM residual is ≤0.045 where measurable. Evidence: this folder.
- O1-audit-b: Correct the H3K27ac offset to +0.152 (float32 summation). Correct the H3K27me3 per-date labels (plotted 1↔2 = public 2↔1).

## Rerun

```
cd /data2/codex/research/reviews/opus_audit/offset_marks
PY=/data2/codex/work/environments/astra/bin/python
$PY code/readable_bins.py /data2/codex/work/scratch/opus_audit/offset_marks/readable_50bp.npz
$PY code/build_sets.py results/sets.tsv
bash code/run_all_sets.sh                       # ~45 min, 3 single-thread workers
$PY code/build_joint_sets.py results/sets.tsv results/sets_joint.tsv
$PY code/audit_sets.py --sets results/sets_joint.tsv --readable <npz> --outdir results/sets_joint gst_adult_all16 gst_260404_all6 ctcf_NEB ctcf_PCI
$PY code/build_proxy_sets.py results/sets_proxy.tsv
$PY code/audit_sets.py --sets results/sets_proxy.tsv --readable <npz> --outdir results/sets_proxy proxy_ub proxy_ac proxy_me3 proxy_k36me3 proxy_mecp2 proxy_atac proxy_k27me1 proxy_k4 proxy_z
$PY code/summarize.py results/sets results/sets.tsv results/p99_own.tsv results/offsets_own.tsv
$PY code/summarize.py results/sets_joint results/sets_joint.tsv results/p99_joint.tsv results/offsets_joint.tsv
$PY code/summarize.py results/sets_proxy results/sets_proxy.tsv results/p99_proxy.tsv results/offsets_proxy.tsv
$PY code/signature_checks.py results/signatures.tsv results/sets.tsv results/sets_proxy.tsv
$PY code/finalize.py                            # writes p99.tsv, offsets.tsv, results/summary_by_set.tsv
$PY code/depth_check.py <bam> <base.bw> <rnorm.bw> chr19 <label>
$PY code/numbering_check.py results/me3_numbering_chr19_withingenotype.tsv chr19 genotype
$PY code/md5_copies.py results/bw_inventory.tsv results/sets.tsv results/md5_copies.tsv
$PY code/proxy_identity.py results/proxy_identity.tsv
$PY code/average_grid.py <sdsc proxies>
$PY code/proxy_totals.py                        # proxy means vs replicate sets; grid base tracks
$PY code/float32_check.py
```

Each step's actual command line and UTC timestamps are in `logs/`.

Superseded files:
- `results/superseded/` holds the adult H3K27me3 result and set table from before the numbering fix. They differ only in the date labels of pairs 1 and 2.
- `code/superseded/summary_table.py` was replaced by `finalize.py`.
- `code/__pycache__` was created by an import.

Rule disclosure: one shell command included `rm -f results/summary_table_unused` (a file that did not exist), so nothing was removed. No other deletion was made. Superseded files were moved, not deleted.
