# Review - Opus Audit - Seacr Adult - Verify - Overview

# Verification of unit `seacr_adult` (W3-01, adult SEACR fragment class)

Adversarial verifier for primary Opus's closing audit. Written 2026-12-19, 20:00–20:35 UTC. Read only on lab data. Files written only here and in `work/scratch/opus_audit/seacr_adult_verify/`.

## Verdict in brief

**The auditor's conclusion holds.** All 30 adult per-library SEACR files in the DiffBind sheets (12 H2AK119ub, 10 H3K27ac, 8 H3K27me3) were called on all proper-pair fragments, with duplicates kept and without a MAPQ filter. MAPQ≥30 was tested in all 30 files and MAPQ≥1, ≥2 and ≥10 in three.

I reached this independently of the auditor:
- with my own code and my own peaks;
- with a within-genotype library map built from read counts, with no pileups;
- with two observables the auditor did not use.

The variant name `seacr.aug12.all.frag` and the SEACR mode `0.01 non stringent` come from reading the lab script; they were not tested.

| Finding | Auditor severity | Verdict | Change |
|---|---|---|---|
| SA1, all-fragment and duplicate-kept calls | note | **confirmed** | The scope of its "effect" sentence needs a qualifier (below). |
| SA2, 2025-04-01 run about 1% high; MAPQ≥30 not separable in that run | note | **partly confirmed** | The observation and its explanation hold, and the H3K27ac half is now directly verified. **The caveat is refuted:** a stratified column-5 test separates "no MAPQ filter" from "MAPQ≥30" in that run too, 1,898 of 1,899 peaks. |
| SA3, lab-file-to-public-run map (including H2AK119ubLateCtrl3 = `240725-index-1`) | note | **confirmed** | Reproduced 30/30. Within each genotype the map uses only lab Bowtie 2 input pairs against public spots; genotype comes from pileup identity against all same-mark libraries. The 240725 H2AK119ub controls also pass a 2×2 pileup swap. |

No finding is critical, major or minor, so formally nothing needed refuting. I tested all three anyway; none warrants an upgrade.

## What I did

Every script writes its own UTC-stamped log under `logs/`. Commands are in [logs/commands.txt](logs/commands.txt).

1. **[readcount_identity.py](readcount_identity.py)** maps lab files to public runs within a genotype, without any pileup.
   - Inputs per lab library: input and concordant pairs from the lab Bowtie 2 log (`/data/rs_256/workdir/logs/<lab>.bowtie2`), and public spots from `public_metadata.tsv`.
   - Genotype is taken from the sheet. The read counts only resolve replicates within a genotype. Genotype itself is established by the pileup identity against all same-mark libraries of both genotypes (30/30 below).
   - The rule is elimination. Trimming can only remove pairs, so a run with lab input / spots above 1 is impossible. The script accepts the single same-date, same-genotype run with a ratio in (0.95, 1].
   - Ten files are the only same-genotype file on their date. For them the counts only confirm consistency (ratios 0.983–0.994). The other 20 sit in within-genotype pairs, and their alternatives are either above 1 or at 0.53–0.91, with one exception.
   - The exception is H3K27ac P63mut1. Against LateMut3 its ratio is 0.9495. It is resolved because P63mut2 against LateMut2 is 1.0385, which is impossible, so P63mut2 must be LateMut3.
   - The script also compares realigned proper pairs (`*_complete.json` records) with lab concordant pairs. That second fingerprint is weaker: the run closest to 1 is the right one in only 28/30 files. In H2AK119ub P60mut1 (1.0027 against 1.0035) and H3K27me3 P60ctrl2 (1.0059 against 1.0080), the closest run is from the other genotype. It is used only to measure the realignment excess, not for identity.
   - [Results](results/readcount_identity.tsv) · [log](logs/readcount_identity.log). The [first attempt](logs/readcount_identity_attempt1.log) did not restrict genotype and left 7/30 ambiguous.
2. **[pileup_verify.py](pileup_verify.py)** is a separate implementation.
   - Pileups come from whole-chromosome difference arrays (`bincount` of starts minus ends, then cumulative sum). The auditor used a per-peak event sweep.
   - On chr11 and chr19 it scores **every** peak of every file (608–2,539 per file), not a 500-peak sample. It computes five variants: all/dedup/<120 bp/<120 bp dedup/MAPQ≥30.
   - **Column 5** is compared with the maximum over the column-6 region. Open-ended regions use the first base. They come from the SEACR 1.1 merge-step awk (`coord=t[1]"-"}u[2]`), where the first base carries the maximum.
   - **Column 4 (AUC)** is compared with the summed pileup over single-block peaks. SEACR 1.1 sums only threshold-passing blocks, so equality is possible only for single blocks.
     - In practice exact equality is rare. A smoke test gave 9/529 on chr19, typically off by a few units, because re-trimming shifts some fragment ends by a few bases.
     - The median ratio is used instead (interquartile range about 0.9995–1.003 on that test).
   - **Edge test:** zero pileup just outside both peak ends and nonzero pileup throughout.
   - All autosomes are then scored, every peak (600,984 in total), for all-fragment vs MAPQ≥30, using a second algorithm (`point_max`: binary-search coverage at the region start and at fragment starts inside it). The script stops unless both algorithms give identical values on every chr11/chr19 peak; they did.
   - For four files, H2AK119ub P56ctrl and P51ctrl1, H3K27ac P60ctrl1 (the auditor's lowest, 284) and H3K27me3 P60mut2 (dedup 116), it recomputes the auditor's exact 500 sampled peaks.
   - Fragments: `work/retained/fragments/` for H2AK119ub and H3K27ac, `work/retained/opus/fragments_me3_adult/` for H3K27me3 (all eight present and MD5-identical to `retained/polycomb/fragments/`).
   - [Log](logs/pileup_verify.log) · results `identity_chr11_19.tsv`, `identity_best.tsv`, `variants_chr11_19.tsv`, `mapq_autosomes.tsv`, `replicate_*.tsv`, `peaks_chr11_19.tsv.gz` under [results/](results/).
3. **[rederive_auditor_tables.py](rederive_auditor_tables.py)** re-derives the auditor's ranges from its per-peak table rather than its summary ([log](logs/rederive_auditor_tables.log)).
4. **[sheet_versions.py](sheet_versions.py)** checks whether other adult sample sheets name per-library peak files the auditor did not test ([log](logs/sheet_versions.log)).
5. **[summarize.py](summarize.py)** produces every number below ([log](logs/summarize.log)).
6. Source reading:
   - `aligned.aug10/integrated.step2.sh`: all SEACR branches use `0.01 non stringent`. The all-fragment branch runs MACS2 on `dup.marked/` with `--keep-dup all`, without `--SPMR` for the SEACR pileup.
   - `/home/ubuntu/cutruntools/SEACR_1.1.sh`, which defines columns 4–6.
   - `integrated.sh` lines 62–63: Bowtie 2 writes SAM, then `samtools view -bS` with no `-q`.

## Results

**Exact replication.** On the auditor's own 500 sampled peaks in the four files, my code gives identical per-peak values for all five variants: 10,000/10,000 ([summary](results/replicate_summary.tsv)). The auditor's reported ranges re-derive exactly from its per-peak table.

**New peaks, chr11 + chr19, every peak.** Ranges over the 30 files, each scored against its read-count-mapped library:

| Variant | col 5 exact | within ±10% | median col5/pileup | median col4/sum (single-block) | edge + contiguous |
|---|---:|---:|---:|---:|---:|
| all fragments, duplicates kept | **56.9–91.0%** | **98.8–99.9%** | **1.000** | **0.992–1.000** | 74.3–85.5% |
| all fragments, deduplicated | 0–22.8% | 0–64.6% | 1.077–2.098 | 1.060–1.906 | 74.3–85.5% |
| <120 bp, duplicates kept | 0–0.4% (0–8 peaks) | 0–2.1% | 2.71–37.0 | ≥3.77 | 0–0.2% |
| <120 bp, deduplicated | 0 | 0 | 3.60–44.0 | ≥4.56 | 0–0.2% |
| MAPQ≥30 (not a lab variant) | 56.2–89.0% | 97.2–99.2% | 1.000 | 0.993–1.005 | 73.4–83.9% |

- **Column 4 independently excludes deduplication**, including in the low-duplicate 2025-04-01 H3K27me3 libraries. There the deduplicated column-5 maximum comes closest (median 1.077–1.125), but the dedup AUC ratio is 1.060–1.090, against 0.992–0.995 for all fragments.
- **The edge test excludes <120 bp without using signal height.** About 80% of peaks are single nonzero runs whose ends sit at zero pileup for all fragments, against 0–0.2% for <120 bp. It cannot separate dup from dedup, which share the same support, so column 4 does that.
- The all-fragment col4/sum is 0.992–0.995 in the eight 2025-04-01 files and 0.9997–1.0003 elsewhere, matching the realignment excess below.
- The auditor's "<120 bp matches 0/500 in every file" holds for its sample. On the larger population a few peaks match by coincidence: 0–8 per file, at most 0.4%.

**MAPQ (SA2), all autosomes.** I took peaks where fragments with MAPQ<30 make up at least 20% of the all-fragment maximum ([table](results/mapq_autosomes.tsv)).
- **2025-04-01 run:** 1,898 of 1,899 peaks have column 5 closer to the unfiltered pileup and 0 closer to MAPQ≥30. Median col5/all is 1.000; median col5/q30 is 3.75–6.81.
- **Other runs:** 7,226 of 7,238 closer to unfiltered, 7 closer to MAPQ≥30.
- Over all peaks, MAPQ≥30 gives fewer exact matches in 30/30 files. The auditor's 500-peak sample gave 6/8 in the 2025-04-01 run.
- A MAPQ≥30 filter would also never have produced peaks made mostly of low-MAPQ fragments. They exist, and their column 5 equals the unfiltered pileup.
- **Lower cutoffs** were checked in three libraries: H3K27ac P60ctrl1 and H3K27me3 P60mut2 from 2025-04-01, and H2AK119ub P51ctrl1. [mapq_thresholds.py](mapq_thresholds.py) · [table](results/mapq_thresholds.tsv). For each cutoff the stratum is peaks where fragments below the cutoff make up at least 20% of the maximum.

  | Cutoff | Peaks in stratum | Closer to unfiltered | Closer to cutoff |
  |---|---:|---:|---:|
  | MAPQ≥1 | 44 | 44 | 0 |
  | MAPQ≥2 | 520 | 518 | 2 |
  | MAPQ≥10 | 822 | 822 | 0 |
  | MAPQ≥30 | 975 | 975 | 0 |

  The MAPQ≥1 stratum is small. MAPQ values come from the realignment (Bowtie 2.5.4), not the lab's 2.4.2.

**Realignment excess (SA2 explanation).** Realigned proper pairs divided by lab concordant pairs (Bowtie 2 logs), compared with the all-autosome mean (pileup − col5)/col5:

| Run | Proper-pair ratio | Pileup mean difference |
|---|---:|---:|
| 2025-04-01 (4 H3K27ac + 4 H3K27me3) | +0.77% to +0.84% | +0.77% to +0.88% |
| 2025-05-14 (H2AK119ub) | +0.29% to +0.35% | +0.20% to +0.29% |
| other runs | −0.15% to −0.26% | −0.24% to −0.09% |

The three levels track each other. The four 2025-04-01 H3K27ac libraries, whose logs the auditor did not compare, show the same excess (+0.81% to +0.84% proper, +0.90% to +0.92% input). Concordant pairs are the right comparison, not input pairs. In the 2024-07-25 H3K27me3 libraries realigned input pairs are up to 2.3% lower, yet concordant pairs are only 0.2–0.3% lower and the pileups about 0.1–0.2% lower.

**Identity (SA3).**
- **Read counts alone** give a unique same-date, same-genotype run for 30/30 files. All 30 equal the auditor's assignment, with lab input / spots 0.978–0.995.
- **The 240725 H2AK119ub controls:**
  - `240725-index-1` (P51ctrl1, 49,325,100 lab input pairs) gives 0.9892 against LateCtrl3 and 1.0704 against LateCtrl4, which is impossible.
  - `240725-index-3` gives 0.9822 against LateCtrl4 and 0.9077 against LateCtrl3.
- **2×2 pileup swap on chr11+chr19:**
  - index-1 against LateCtrl3: exact 1,672/1,870, SD 0.025; against LateCtrl4: 45/1,870, SD 0.838.
  - index-3 against LateCtrl4: 1,718/1,963, SD 0.033; against LateCtrl3: 34/1,963, SD 0.762.
- **H2AK119ubLateCtrl3 (Cre-positive, Bap1-intact) is lab `240725-index-1-BAP1-P51-ctrl-1-H2AK119ub_S1_L007`, sheet ID `P51ctrl1`.**
- Pileup identity on the new peaks agrees with the read-count map 30/30. Assigned SD is 0.021–0.044 and the runner-up is worse by 0.358–0.760.

**Other sheets.** Among the adult sheets matching `{K119ub,K27ac,K27me3}samples*.csv` in `DPA/samplesheets/`:
- `K119ubsamples_instance_v3.csv` names a subset (8/8) of the files already tested.
- The five `*peaksonly*`/`*peakonly*` sheets have no `Peaks` column. They supply BAMs; the peak set is given separately.

None of these sheets names an untested per-library SEACR file. Sheets outside that name pattern were not checked.

## Limitations and qualifications

- **The scope of SA1's "effect" is not verified here.** The auditor's sentence says the check "confirms the peak universes behind Figs 1–4, S1–S7, Hi-C 1C/2E and Astra's full-peak sets" come from all-fragment calls. That depends on which consensus or full-peak BEDs were built from these 30 files and used in each figure, which is W3-02. Proposed wording: "the 30 per-library adult SEACR files named in the DiffBind sheets are all-fragment, duplicate-kept calls; whether each figure's peak universe derives from them is tested under W3-02."
- Both the auditor and I depend on the same realigned fragments. No lab-side adult pileup or BAM is on EC2 (`seacr.aug12.all.frag/` holds only reprocessed P12 files). The lab Bowtie 2 logs supply the only lab-side numbers; they agree.
- chrX is untested: the fragments are autosomal.
- MAPQ≥30 was tested in all 30 files. MAPQ≥1, ≥2 and ≥10 were tested in three files, and the MAPQ≥1 stratum held 44 peaks. No lab script applies any MAPQ filter.
- The variant directory (`seacr.aug12.all.frag`) and the SEACR settings (`0.01 non stringent`, no IgG) come from reading `integrated.step2.sh`. The test establishes the fragment class of the pileup behind column 5, not which directory or command produced it.
- The P12 code calibration (297/300, 296/300) was not recomputed. My own replication used the auditor's adult peaks instead.

## Small corrections to the auditor's text (note level)

1. SA2: delete "in this run alone, 'no MAPQ filter' and 'MAPQ>=30' are not separable by column 5". Replace with: "a stratified test separates them: among 2025-04-01 peaks with ≥20% MAPQ<30 fragments at the maximum, 1,898/1,899 match the unfiltered pileup (median col5/q30 3.75–6.81)". Also replace "inferred for H3K27ac" with the measured realigned/lab concordant ratio of +0.81% to +0.84%.
2. README: `integrated.sh` line 62 does not pipe "straight to BAM". Bowtie 2 writes SAM, and line 63 converts it with `samtools view -bS`. Neither line has a MAPQ filter, so the conclusion is unchanged.
3. README: SRR37101551 is now present in `retained/opus/fragments_me3_adult/` too, MD5-identical, so it is not "only" in `retained/polycomb/fragments/`.
4. "<120 bp 0/500 in every file" should read "0/500 in the sample; 0–8 per file, ≤0.4%, over all chr11+chr19 peaks".
5. The proposed register entry for SA1 should carry the scope qualifier above.

## Rerun

From this folder, in order:

```
/data2/codex/work/environments/astra/bin/python -I readcount_identity.py > logs/readcount_identity.log 2>&1
OMP_NUM_THREADS=3 /data2/codex/work/environments/astra/bin/python -I pileup_verify.py > logs/pileup_verify.log 2>&1   # ~17 min, <6 GB
/data2/codex/work/environments/astra/bin/python -I rederive_auditor_tables.py > logs/rederive_auditor_tables.log 2>&1
/data2/codex/work/environments/astra/bin/python -I sheet_versions.py > logs/sheet_versions.log 2>&1
/data2/codex/work/environments/astra/bin/python -I summarize.py > logs/summarize.log 2>&1
OMP_NUM_THREADS=3 /data2/codex/work/environments/astra/bin/python -I mapq_thresholds.py > logs/mapq_thresholds.log 2>&1   # optional, ~20 s
```
