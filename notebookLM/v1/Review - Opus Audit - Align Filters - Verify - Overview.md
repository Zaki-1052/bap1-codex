# Review - Opus Audit - Align Filters - Verify - Overview

Source file: research/reviews/opus_audit/align_filters/verify/README.md
# Verification of unit `align_filters` (lab alignment filters)

Adversarial verifier of the [`align_filters` audit](../README.md), delegate of primary Opus. Work ran 21:48–22:55 UTC on December 19, 2026.
I wrote only in this folder and in `work/scratch/opus_audit/align_filters_verify/`. I sent no messages and edited no shared file. I killed only process IDs I had started (the serial dedup loop 27497, and 31403/31418, a MACS2 job launched with the wrong fraction; both logged).

## Bottom line

**The three major findings survive.** I tested them with real DiffBind 3.16.0 on the lab BAMs, not with the auditor's emulation. Each variant ran only after the unchanged settings reproduced the archived run exactly.

**AF-1 is confirmed.** DiffBind counts reads at MAPQ≥15 and keeps duplicates. Peak calls and tracks are unfiltered.

**AF-2 is confirmed exactly, and its scope is wider than reported.** `summits=TRUE` counts each mate as a read.
- **Replacement call counts.** P12 H2AK119ub with fragment counting gives **2,044 calls (1,884 up / 160 down)**, not 2,838. The auditor's emulation gave 2,042. RING1B gives **1,788**, against 1,787 emulated.
- **The parity scan undercounts read-counted runs.** Real-DiffBind probes show that three tables the auditor called "pairs" or "unclear" are read-counted, each at 100% of sites:
  - `261012_Milo_K119ub_ctrl_dev`, the developmental H2AK119ub table used by `histone_overlap`;
  - `261011_Milo_H2AK119ub_ctrl_dev`;
  - `260401_Milo_H2AzUb_mut_developmental`.
- **Corrected tally:** 13 of 31 tables are read-counted (5 verified), against the auditor's 4.

**AF-3 is confirmed; the summary sentence overstates it.**
- Duplicate rates are 42–81%, from three independent sources.
- They are PCR duplicates: background duplicate rates (0.40–0.80) are almost as high as in peaks.
- Lab-mode DiffBind on pair-aware deduplicated BAMs gives **1,310 calls (637 / 673)** instead of 1,850, which is −29%, not "roughly halved".
- Fragment counting plus deduplication gives 1,013 (550 / 463), which is −45%.

**AF-5 is partly confirmed. The instability is real and larger than reported, but the depth narrative is wrong.**
- The MeCP2-GST broad-peak count is a **non-monotone step function of depth**.
- 90% subsamples of the lab BAM lose 26% of peaks (two seeds). An 85% subsample gains 42%.
- On the auditor's BEDPE input, the count runs 55,408 → 50,884 → 45,079 → 88,727 → 78,063 → 66,888 at 100, 97, 93, 89.65, 85 and 80% depth.
- **What the step is.** Below the step, about 35,000 weak peaks appear (q between 0.05 and 0.1) in every run.
- **What the MAPQ filter adds.** The auditor's MAPQ≥10 (+94%) and random-removal (+60%) runs both lie below the step. At matched depth, MAPQ≥10 still has more peaks than random removal: 107,316 against 88,385 and 88,727. So a part of the response is specific to the MAPQ filter, but "peak count follows depth" is wrong.

**Other findings.**
- AF-4 is confirmed exactly (BAM facts; the call delta was not recomputed).
- AF-6 is confirmed with real DiffBind: MAPQ 0 gives 3,093 calls.
- AF-7: the numbers reproduce, but the genotype wording needs correcting.
  - The +3.25 date is driven by two controls that do not carry the haplotype.
  - The date with two carrier controls, including the Cre-positive Ctrl3, is about 0.

## Approach

I did not rerun the auditor's emulation scripts.

- **Real DiffBind harness**, [db_harness.R](code/db_harness.R).
  - It runs the lab's `DPA/diffbind.R` sequence with DiffBind 3.16.0 and DESeq2 1.46.0 from the unmodified lab env `/home/ubuntu/miniconda3/envs/diffbind`, serially and on one thread: `dba(sheet)`, then `dba.count`, `dba.contrast(DBA_CONDITION, minMembers=2)`, `dba.analyze` and `dba.report(th=1)`.
  - It changes one setting at a time: `summits`, `mapQCth`, or a folder of replacement BAMs.
- **Count-mode probe**, [count_mode_probe.R](code/count_mode_probe.R). Two BAMs of a run are counted by real DiffBind over the run's own sites. The probe asks whether lab-normalized counts divided by probe raw counts give one constant at every site.
- **Lab-side records**: DiffBind source, the lab's own MACS2 logs, `integrated.step2.sh`, BAM headers and `idxstats`.
- **My own re-implementations**:
  - a parity scan written without reading the auditor's;
  - in-peak and out-of-peak duplicate rates;
  - the chr8 block recount;
  - pair-aware deduplicated BAMs (`samtools collate | fixmate -m | sort | markdup -r`);
  - MACS2 reruns on the lab BAM with my own seeds.
- **Small computations** are in one logged script, [inline_checks.sh](code/inline_checks.sh) ([log](logs/inline_checks.log)).

## Results by finding

### AF-1 (major). DiffBind counts are MAPQ≥15; peaks and tracks are unfiltered. **Confirmed.**

**Source** ([dump](results/diffbind_internal_src.txt), [log](logs/dump_diffbind_source.log)):
- `pv.check` sets `config$mapQCth <- 15` when unset.
- `dba.count(mapQCth = DBA$config$mapQCth, bRemoveDuplicates = FALSE)` passes it as `minMappingQuality` on both counting paths.

**Lab scripts.** None of the 8 `DPA/*.R` scripts sets `mapQCth`, `bRemoveDuplicates` or `config`. In `aligned.aug10/integrated.step2.sh`:
- line 58 filters only `-f 3 -F 4 -F 8`;
- every MACS2 call (lines 115–197) has no MAPQ option.

**Gate runs at `mapQCth=15`** ([P12](logs/harness_p12_sumTRUE_q15.log), [RING1B](logs/harness_ring1b_sumTRUE_q15.log), [comparison](logs/compare_reports.log)). Both reproduce the archive exactly: identical rows, calls and signs, Spearman(Fold) = 1.0000.

| Run | Rows | Calls (up / down) |
|---|---:|---|
| P12 H2AK119ub `250823` | 39,337 | 2,838 (2,568 / 270) |
| RING1B 3-pair | 17,175 | 1,850 (789 / 1,061) |

- **Specificity of the gate.** At `mapQCth=0` the P12 run gives 39,490 rows and 3,093 calls, which do not match.
- **Probes at the default.** Three more runs match exactly in probes at the default threshold (AF-2).
- **S47 library size.** `samtools view -c -q 15 -F 2308` halved gives 6,619,185, equal to the auditor's DiffBind library size at minQC 15 ([log](logs/af4_s48_checks.log)).
- **Scope.** Verified for two complete runs and three probed runs. Other runs inherit the result only if they used these scripts under DiffBind 3.x defaults.

### AF-2 (major). `summits=TRUE` counts each mate. **Confirmed; scope wider than reported.**

**Source.** In `pv.counts`, `if (summits != -1) { if (bLowMem == TRUE) { bLowMem <- bRecentered ...` switches off `summarizeOverlaps` on the `summits=TRUE` pass. DiffBind's internal per-read counter is used instead; the log prints `...bam125`. `diffbind.R`, `ap_ml_diffbind.R` and `ap_ml_diffbind_peaklist.R` use `summits=TRUE`.

**Real replacements** ([P12 log](logs/harness_p12_sumFALSE_q15.log), [RING1B log](logs/harness_ring1b_sumFALSE_q15.log), [comparison](logs/compare_reports.log)). Same sheet and consensus, `summits=FALSE`:

| Run | Lab (read-counted) | Real `summits=FALSE` | Auditor's emulation |
|---|---|---|---|
| P12 H2AK119ub | 2,838 (2,568 / 270) | **2,044 (1,884 / 160)**, −28.0%. Every call is a lab call; Jaccard 0.720; 0 sign disagreements | 2,042 (1,883 / 159), Jaccard 0.720 |
| RING1B 3-pair | 1,850 (789 / 1,061) | **1,788 (781 / 1,007)**, Jaccard 0.951 | 1,787 (781 / 1,006) |

- **Library sizes** are exactly half under pair counting: P12 ctrl1 13,363,027 against 26,726,054.
- **What else changes.** `summits=FALSE` also switches to `summarizeOverlaps` overlap rules. The auditor's doubled-fragment emulation (2,828, Jaccard 0.974 with the lab) shows that the counting unit, not the overlap rule, accounts for almost all of the difference.
- **Downstream.** The lab's `P12_DPA/fullpeak_summits/P12_H2AK119ub_fullpeak_{up,down}.bed` have 2,567 / 270 rows. That matches this run, so the 2,540 masked P12 gains in S1F (`reviews/paper_supplement`) come from the read-counted counts.

**Parity re-implementation** ([code](code/parity_check.py), [table](results/parity_check.tsv), [log](logs/parity_check.log)). My recovered even-count fractions agree with the auditor's to three decimals (0.852, 0.881, 0.499).

- **The pair band is narrow.** Every pair-counted table lies at 0.484–0.525 (18 tables), whatever its width.
- **Read counting can sit much lower.** Odd counts come only from fragments straddling a site edge, so parity falls toward 0.5 as depth per site rises.
- **Probes on the low end** ([261012](logs/probe261012_sumTRUE.log), [261011](logs/probe261011_sumTRUE.log), [260401](logs/probe260401ub_sumTRUE.log)). Real `dba.count(summits=TRUE)` on two BAMs reproduces the lab columns at 100% of sites in each case:

  | Table | Sites | Parity | Auditor's class |
  |---|---:|---:|---|
  | `261012_Milo_K119ub_ctrl_dev` | 40,830 | 0.737 | unclear |
  | `261011_Milo_H2AK119ub_ctrl_dev` | 17,877 | 0.599 | pairs |
  | `260401_Milo_H2AzUb_mut_developmental` | 12,761 | 0.598 | pairs |

- **Corrected tally (31 tables).** 18 pair-counted (0.484–0.525). 13 read-counted (0.598–0.892):
  - 5 verified by real DiffBind: `250823` and RING1B 3-pair by the gate, and the three probes above;
  - 8 inferred from parity: `260929_adult_Ring1B`, `260221_H3K36me2_nosummits` and six H2A.Z Milo/peaklist tables.

  The auditor's tally was 4 / 20 / 7.
- **Open question on `261008` resolved.** That table's 6 calls come from 401 bp windows (`width_frac_401` = 1.000) counted as pairs by the `summits=200` recount. The difference is width, as `diffbind_runs` §3 found, and it says nothing about counting unit.
- **Prior observation.** `diffbind_runs` §3 first noted that the `summits=TRUE` pass counts "each mate as a 125 bp read". Its approximate refit (1,619 against 1,045) did not reproduce DiffBind. AF-2 adds the mechanism in the source and the exact replacement numbers.

### AF-3 (major). RING1B calls depend on PCR duplicates. **Confirmed; "roughly halved" overstated.**

**Duplicate fractions**, three independent sources ([inline log](logs/inline_checks.log), [markdup stats](results/markdup/)):

| Source | Fraction removed, 260810 index 1–6 |
|---|---|
| `samtools markdup -r` (records removed) | 41.6, 76.3, 65.3, 71.0, 80.3, 57.0% |
| Lab MACS2 "Redundant rate" | 0.42, 0.77, 0.66, 0.72, 0.81, 0.58 |
| Auditor | 42–81% |

- `markdup` estimated library sizes are 4.7–17.8 M molecules.
- The within-pair difference reaches 0.35 (index_1 against index_2).
- Mutant/control library-size log2 ratio shifts after deduplication, per pair: −1.35, −0.27 and +1.16. The auditor gave −1.37 to +1.18.

**PCR, not saturation** ([code](code/dup_in_out_peaks.py), [table](results/ring1b_dup_in_out_peaks_chr19.tsv)). On chr19, using each library's own SEACR peaks:

| | ctrl1 | mut1 | ctrl2 | mut2 | ctrl3 | mut3 |
|---|---:|---:|---:|---:|---:|---:|
| Duplicate fraction outside peaks | 0.40 | 0.76 | 0.64 | 0.71 | 0.80 | 0.58 |
| Duplicate fraction inside peaks | 0.47 | 0.79 | 0.69 | 0.74 | 0.83 | 0.61 |

Background fragments are too sparse to collide by chance at these rates, so the libraries have low complexity throughout.

**Lab-mode DiffBind on deduplicated BAMs** ([TRUE](logs/harness_ring1b_sumTRUE_q15_dedup.log), [FALSE](logs/harness_ring1b_sumFALSE_q15_dedup.log), [comparison](logs/compare_reports.log)):

| Counting | Calls (up / down) | Change against 1,850 | Jaccard with lab | Auditor |
|---|---|---|---:|---|
| Reads (lab mode), deduplicated | **1,310 (637 / 673)** | −29%; down −37% | 0.575 | Q15D read-level 1,280 (631 / 649); range 1,121–1,297 |
| Fragments, deduplicated | **1,013 (550 / 463)** | −45% | 0.494 | 849–1,017 |

- No shared call changes sign.
- Pooled 3 v 3, including the two undeleted mutants (settle_ctrl3). Per-pair effects were not re-tested.

### AF-4 (minor). S48mut1 BAM unfiltered. **Confirmed (BAM facts); 8,193 not recomputed.**

Script [af4_s48_checks.sh](code/af4_s48_checks.sh), [log](logs/af4_s48_checks.log).

- S48 has **21,217,205** unmapped records and 15,788,575 mapped; S47 has 0 unmapped.
- The S48 `@PG` chain lacks the `samtools view -bh -f 3 -F 4 -F 8` step that S47 has.
- MAPQ≥15 reads halved: **7,146,834** with any pairing against **6,255,877** for proper pairs (+14.2%).
- I did not rerun the 14-BAM run. "8,193 against 8,248" rests on the auditor's emulation, which is exact for the archived run.

### AF-5 (minor). MeCP2-GST broad peaks unstable. **Partly confirmed.**

**Configuration confirmed.**
- The lab MACS2 log gives the command: `-f BAMPE --broad --broad-cutoff 0.1 -B --SPMR --keep-dup all` on `dup.marked/`.
- The lab files are 9-column broadPeak: 56,636 and 62,422 peaks, or 56,493 and 62,281 on chr1–19, X and Y.
- My BAMPE F0 on the lab BAM gives 56,702.
- 67% (S1) and 57% (S2) of lab peaks have −log10 q < 2, where the cutoff is 1.0.

**Depth responses.** Broad peaks on chr1–19, X and Y. λ_bg is fragments × d / 1.87e9.

| Input | Fraction kept | λ_bg | Peaks | Log |
|---|---:|---:|---:|---|
| Lab BAM (BAMPE) | 1.00 | 0.752 | 56,702 | [log](logs/macs2_depth_check.log) |
| | 0.90 (seeds 7, 11) | 0.677 | 42,163 / 42,087 | [log](logs/macs2_depth_check.log) |
| | 0.85 (seed 7) | 0.640 | 80,644 | [log](logs/macs2_depth_check_R85.log) |
| Auditor's F0 BEDPE (read-only) | 1.00 | 0.725 | 55,408 | [scan](logs/macs2_depth_scan.log) |
| | 0.97 | 0.703 | 50,884 | |
| | 0.93 | 0.674 | 45,079 | |
| | 0.8965 | 0.650 | 88,727 | [replay](logs/macs2_bedpe_replay.log) |
| | 0.85 | 0.616 | 78,063 | |
| | 0.80 | 0.580 | 66,888 | |
| Auditor's own runs (replayed exactly) | R10 | 0.650 | 88,385 | [replay](logs/macs2_bedpe_replay.log) |
| | F0 | 0.725 | 55,408 | |

**What the step is** ([summary](logs/macs2_peak_strength.log)). Weak peaks (−log10 q < 1.3) number:
- 2,860–4,024 in the five runs above the step (λ ≥ 0.674);
- 33,105–40,821 in the five runs just below it (λ 0.616–0.654: R10, Q10, the 89.65% and both 85% subsamples);
- 26,204 at 80% depth.

The step is a block of roughly 30,000–37,000 marginal peaks crossing the q = 0.1 cutoff once λ_bg falls below about 0.65–0.67.

**What the MAPQ filter adds.**
- The auditor's Q10 has 7,192,684 fragments and λ 0.654, so it also lies below the step.
- At matched depth Q10 has 107,316 peaks against 88,385 and 88,727 for random removal. At q ≤ 0.05 it has 66,495 against 48,854.
- So about 19,000 extra peaks (+21%) are specific to removing low-MAPQ reads. The other two-thirds of Q10's +94% is the step.

**Reading.**
- The auditor's "random removal reproduces two-thirds of the response" holds at that one depth.
- "Peak count follows depth" is wrong: 3–10% less depth moves the count anywhere from −26% to +60%.
- The recommendation, to treat MeCP2-GST peak counts and overlaps as threshold-dependent, stands more strongly.
- Not re-tested: the deduplication effect (−61–66% peaks). Deduplication removes only 14–17% of MeCP2 fragments (lab MACS2 redundant rate 0.14 and 0.17), so that loss is probably specific to duplicate stacks at peaks.

### AF-6 (minor). P12 calls move through the library-size denominator. **Confirmed with real DiffBind.**

- Real `mapQCth=0` gives **3,093 calls (2,851 / 242)**, Jaccard 0.894 with the lab ([log](logs/harness_p12_sumTRUE_q0.log)). The auditor emulated 3,102.
- From DiffBind's own library sizes ([script](code/libsize_from_harness.py), [log](logs/libsize_from_harness.log)), reads failing MAPQ≥15, pooled, are **6.84% of control and 5.68% of mutant reads**.
  - By replicate: controls 6.05, 6.72, 7.89, 7.02%; mutants 5.60, 5.64, 5.72, 5.95%. Every control is above every mutant.
- The mutant/control library-size ratio shifts by **−0.0178 log2**. Calls change by +283 up and −28 down, as a denominator shift predicts.
- Not re-tested: MAPQ 30 and deduplication.

### AF-7 (minor). chr8 30–43 Mb. **Partly confirmed: numbers reproduce; the genotype wording needs correcting.**

**MeCP2 block calls** ([inline log](logs/inline_checks.log)): 133 sites, 44 calls, 43 up. Genome-wide, 8,248/36,804 = 22.4% of sites are called.

**Per-date low-MAPQ ratio** ([code](code/chr8_block.py), [per library](results/chr8_block_per_library.tsv), [by date](results/chr8_block_by_date.tsv)). Mutant/control log2 ratio of MAPQ<30 fragments in the block:

| Normalization | 2023-09-27 | 2024-01-03 | 2024-07-25 | 2025-05-14 |
|---|---:|---:|---:|---:|
| Within each library's low-MAPQ fragments (auditor's) | +0.83 | +1.09 | +0.13 | +3.24 |
| Of all fragments | +0.68 | +0.87 | −0.09 | +3.02 |
| Auditor | +0.83 | +1.10 | +0.14 | +3.25 |

**The decisive per-library column.** The fraction of block fragments with MAPQ<30 is:
- Ctrl5 and Ctrl6: 0.85% and 0.91%, below their genome-wide 4.9–5.3%;
- Ctrl1–Ctrl4: 4.5–7.1%;
- mutants: 5.7–6.4%, and 11.9% for Mut2.

This independently matches the red team's mismatch scan (`reviews/opus_redteam` README line 104). There, chr8 30–43 O/E is 14–46 in all mutants and near 1 only in ub Ctrl5, ub Ctrl6 and H3K27me1 Ctrl3.

**Reading.**
- The +3.25 date reflects two non-carrier controls.
- The date with two carrier controls (2024-07-25, including Cre+ Ctrl3) is about 0.
- Two dates with carrier controls stay positive (+0.68 to +1.09). That may reflect haplotype dosage; Mut2's 11.9% suggests two copies. Dosage is not genotyped.
- So low-MAPQ loss in the block tracks the non-B6 haplotype, not genotype as such.
- The MeCP2 block calls are 43/44 up under every MAPQ setting, so they are a background-strain confound, not a filter effect.
- **Unchanged.** The recommendation to mask the block in genotype contrasts stands.

### Notes not verified

- AF-8: the 0.026 class deltas and r = 0.998.
- AF-9: the >500 bp extrapolation.
- AF-10: the parquet MAPQ column.

## Limitations

- **Harness scope.** It uses the lab sheets and DiffBind's own consensus. It reproduces two archived runs exactly; other runs may differ in script or version.
- **Deduplication method.** `samtools markdup -r` is pair- and orientation-aware. Picard on the lab's `dup.marked/` BAMs (absent on EC2) could differ slightly.
- **Unverified tables.** Eight read-counted classifications rest on parity alone.
- **MACS2.** One library (S1ctrl1). The step's location is specific to it and to this MACS2 version (2.2.9.1). The mechanism (discrete pileup p-scores crossing the q-value cutoff) is inferred from the q-value mass, not traced in code.
- **chr8 carrier calls.** Inferred from low-MAPQ fractions and the red team's mismatch scan, without variant calling.

## Proposed corrections and register entries for primary Opus

1. **AF-2 replacement.** P12 H2AK119ub `250823` with fragment counting (real DiffBind, `summits=FALSE`) gives 2,044 calls (1,884 / 160), against 2,838 (2,568 / 270). RING1B gives 1,788 against 1,850. The S1F 2,540 masked P12 gains come from the read-counted run.
2. **AF-2 tally.** Replace "4 read / 20 pair / 7 unclear" with:
   > 18 pair-counted (parity 0.484–0.525) and 13 read-counted (0.598–0.892). Five read-counted runs are verified by real DiffBind: `250823`, RING1B 3-pair, `261012_Milo_K119ub_ctrl_dev`, `261011_Milo_H2AK119ub_ctrl_dev` and `260401_Milo_H2AzUb_mut_developmental`.

   Flag `261012` to `histone_overlap` users. Credit `diffbind_runs` §3. Close the `261008` question: width, not counting.
3. **AF-3 wording.** Replace "roughly halved" with:
   > −29% (1,310; down 673 instead of 1,061) with lab read counting on deduplicated BAMs; −45% (1,013) with fragment counting plus deduplication. Duplicates are PCR (background rate 0.40–0.80).
4. **AF-5 wording.** Replace the depth narrative with:
   > The broad-peak count is a non-monotone step function of depth. 90% subsamples of the lab BAM give −26% and 85% gives +42%. About 35,000 marginal peaks cross q = 0.1 below λ_bg ≈ 0.65. At matched depth, MAPQ≥10 adds about 19,000 peaks (+21%) beyond random removal.
5. **AF-7 wording.** Replace "MAPQ filtering removes mutant reads selectively" with:
   > Low-MAPQ reads in the block track the non-B6 haplotype. Two 2025-05-14 controls lack it (0.9% low-MAPQ, against 4.5–7.1% in other controls and 5.7–11.9% in mutants; the red-team mismatch scan agrees). The carrier-control date (2024-07-25, Cre+ Ctrl3) is about 0, and two dates stay positive.
6. **Register.** AF2 (all lab DiffBind runs count fragments) is rejected, more broadly than stated: 13/31 tables are read-counted. Add AF8:
   > MeCP2-GST broad-peak counts respond monotonically to depth.

   Rejected: step response.

## Reproduce

```bash
V=/data2/codex/research/reviews/opus_audit/align_filters/verify; S=/data2/codex/work/scratch/opus_audit/align_filters_verify
RS=/home/ubuntu/miniconda3/envs/diffbind/bin/Rscript; PY=/data2/codex/work/environments/astra/bin/python; SS=/data2/rs_256/workdir/DPA/samplesheets
bash $V/code/dump_diffbind_source.sh $V/results
cd $S/harness   # ~5 min (summits=TRUE) or ~15 min (summits=FALSE) each, serial, one thread
OMP_NUM_THREADS=1 $RS $V/code/db_harness.R $SS/P12_K119ubsamples_instance.csv TRUE 15 p12_sumTRUE_q15      # gate: 2,838
OMP_NUM_THREADS=1 $RS $V/code/db_harness.R $SS/P12_K119ubsamples_instance.csv FALSE 15 p12_sumFALSE_q15    # 2,044
OMP_NUM_THREADS=1 $RS $V/code/db_harness.R $SS/P12_K119ubsamples_instance.csv TRUE 0 p12_sumTRUE_q0        # 3,093
OMP_NUM_THREADS=1 $RS $V/code/db_harness.R $SS/Ring1B_instance_3rep.csv TRUE 15 ring1b_sumTRUE_q15         # gate: 1,850
OMP_NUM_THREADS=1 $RS $V/code/db_harness.R $SS/Ring1B_instance_3rep.csv FALSE 15 ring1b_sumFALSE_q15       # 1,788
bash $V/code/run_ring1b_dedup_lane.sh "1 2 3 4 5 6"                                                        # markdup -r copies -> $S/ring1b_dedup
OMP_NUM_THREADS=1 $RS $V/code/db_harness.R $SS/Ring1B_instance_3rep.csv TRUE 15 ring1b_sumTRUE_q15_dedup $S/ring1b_dedup    # 1,310
OMP_NUM_THREADS=1 $RS $V/code/db_harness.R $SS/Ring1B_instance_3rep.csv FALSE 15 ring1b_sumFALSE_q15_dedup $S/ring1b_dedup  # 1,013
$PY -I $V/code/compare_reports.py <lab *_diffbind_results.txt> NAME=<harness *_report.tsv.gz> ...
$PY -I $V/code/libsize_from_harness.py $V/logs/harness_p12_sumTRUE_q15.log $V/logs/harness_p12_sumTRUE_q0.log
# count-mode probes (see logs/probe*.log for the exact BAM arguments)
$RS $V/code/count_mode_probe.R <run>_normalized_counts.csv TRUE <out> <col1>=<bam1> <col2>=<bam2>
$PY -I $V/code/parity_check.py $V/results/parity_check.tsv
bash $V/code/af4_s48_checks.sh; bash $V/code/inline_checks.sh
$PY -I $V/code/dup_in_out_peaks.py $SS/Ring1B_instance_3rep.csv chr19 $V/results/ring1b_dup_in_out_peaks_chr19.tsv
$PY -I $V/code/chr8_block.py $V/../code/libraries.tsv $V/results/chr8_block
bash $V/code/macs2_depth_check.sh F0; bash $V/code/macs2_depth_check.sh R90s7 7; bash $V/code/macs2_depth_check.sh R90s11 11; bash $V/code/macs2_depth_check.sh R85s7 7 85
bash $V/code/macs2_bedpe_replay.sh; bash $V/code/macs2_depth_scan.sh 0.97 0.93 0.85 0.80; bash $V/code/macs2_peak_strength.sh
```

**Inputs.**
- `chr8_block.py` uses the auditor's `code/libraries.tsv` only as a library-to-SRR map.
- The MACS2 replay and scan read the auditor's BEDPE files in `work/scratch/opus_audit/align_filters/recall/` read-only, to isolate the route difference.

**Large files.** Deduplicated RING1B BAMs (about 3.7 GB), MACS2 outputs and harness raw counts stay in scratch and can be regenerated. Harness reports and normalization records are copied to [results/harness/](results/harness/).
