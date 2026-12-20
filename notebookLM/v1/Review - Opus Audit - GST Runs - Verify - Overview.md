# Review - Opus Audit - GST Runs - Verify - Overview

Source file: research/reviews/opus_audit/gst_runs/verify/README.md
# Adversarial verification of unit gst_runs (W3-08)

Verifier for primary Opus's closing audit. Run 20:45–21:27 UTC, December 19, 2026. There were two advisor consultations, one on the plan and one on the draft, and their corrections are applied: bracketed G4 slopes, G6 scale wording, the named gate gene, the refit-gap wording and the mapping corroboration. Only lab result files, lab BAMs, lab sample sheets and Astra's gene tables were read. The auditor's intermediates were used in one place, and it is marked. All code, logs and tables are in this folder. Scratch is in `work/scratch/opus_audit/gst_runs_verify/`.

**Bottom line.** All four substantive findings stand. Two need narrower wording.
- **G2:** confirmed, with a correction to the mechanism behind the ratio change.
- **G3:** confirmed, with a sharper statement of how much of the drop comes from the universe.
- **G4:** confirmed, including B = 0 and C = 6,958 / 1,033 calls by an independent DESeq2. Its sign-agreement baselines are inflated by a peak-strength trend, but the direction survives a strength-adjusted test.
- **G6:** confirmed, and strengthened. Read counting shows the on-disk unfiltered BAM is the version that produced the exported S48mut1 counts. A drop-one comparator shows that losing S48mut1 costs about as much as losing any other library.

## What was claimed

The auditor ([README](../README.md)) reported:
- **G1:** the Feb and Aug adult tables come from the same 14 libraries.
- **G2:** no call changes sign; 35% of Feb calls are untested in Aug; the up:down ratio moves from 6.4:1 to 3.7:1.
- **G3:** Astra's §74/local ORs reproduce, and shrink by about a fifth on the Aug table, mostly because of the smaller universe.
- **G4:** age is aliased with run, except in 260404; the adult-higher direction replicates within 260404; call counts are not age-only estimates.
- **G6:** the S48mut1 BAM is not proper-pair filtered, and dropping it keeps 7,201 of 8,248 calls.

## Verdicts

| ID | Auditor severity | Verdict | One-line reason |
|---|---|---|---|
| G2 | minor | **confirmed** (mechanism refined) | All counts reproduce from the raw tables. The dropped Feb calls carry the same up:down ratio as the kept ones (6.56 vs 6.22). The fall to 3.7:1 comes from Aug-only down calls, not from the count filter. |
| G3 | minor | **confirmed** | Gate and Aug local counts reproduce exactly with independent code. An annotation-free overlap rule gives the same shrinkage. The universe explains 57% of the log-OR drop for the local estimate and 62–96% for the other three. By the rubric's >20% rule this is borderline major if the Aug table becomes the reference. |
| G4 | major | **confirmed** (supporting statistics need strength-matched baselines) | Reproduced with independent code: lab counts, the W-on-D slopes, replication fractions and the 260404 column→BAM mapping (by read counting). An independent DESeq2 gives B = 0 / 0 and C = 6,958 / 1,033 calls, gated on exact M0 reproduction. Partialling peak strength leaves slopes of 0.45–0.80 (ctrl) and 0.62–0.93 (mut) across three proxies, all above the partialled nulls (≤ 0.19 / 0.46). The auditor's sign-agreement baselines (46.6%, 80.5%) are not strength-matched. Matched baselines are 64–88% (ctrl) and 84–98% (mut). The suggestion that S48mut1 noise explains the contrast C asymmetry is not supported. |
| G6 | minor | **confirmed** (strengthened) | Header and flagstat reproduce. With the "both mates mapped" rule the unfiltered BAM reproduces the exported counts (94.7% exact in Aug, 99.0% in the age table; 96.0%/97.7% for the filtered calibration library). Proper-pair counting does not (57%/85%). Drop-one refit: 7,186/8,248 retained, none reversed. Dropping each other library keeps 87.8–95.1%, so S48mut1 is at the low edge, not an outlier. |
| G1, G5 | note | not re-verified in full | The Aug sample sheet `DPA/samplesheets/MeCP2_adult_Fall2025.csv` (Aug 6 17:51) lists exactly the 14 libraries, which supports G1 for Aug. Feb library identity remains inferred. |

## Part 1. G2: Feb versus Aug overlap and signs

[code](code/v_g2_overlap.py) · [log](logs/v_g2_overlap.log) · [BH sub-claim](code/v_g2_bh.py), [log](logs/v_g2_bh.log). Read straight from `MeCP2_annotated.txt` and `260806_..._diffbind_results.txt`. Overlap means ≥1 bp, using bioframe, with and without 1 bp padding.

- Calls: Feb 7,686 up / 1,200 down (6.41:1), autosomes 7,571 / 1,195. Aug 6,483 / 1,765 (3.67:1), autosomes 6,418 / 1,757. All match.
- Feb autosomal calls with no overlapping Aug region: **3,071 / 8,766** with padding (3,072 without). Up 2,665 (35.2%), down 406 (34.0%). Matches.
- Overlapping pairs both called: 5,535. **Opposite sign: 0.** Aug calls with an opposite-sign Feb call: 0 up, 0 down. Matches.
- Aug calls tested in Feb but without a same-sign Feb call: up 1,605, down 1,028. Matches.
- BH re-applied to the Feb p-values of the 36,534 Feb windows inside Aug regions: Aug-up with a Feb call goes 4,803 → 5,403 and Aug-down 726 → 1,074. The auditor reports 4,802 → 5,402; same within one region.
- **Refinement.** Feb calls inside Aug regions are up:down 4,906/789 (6.22:1); dropped calls are 2,665/406 (6.56:1). The count filter therefore does not change the ratio. The move to 3.7:1 comes from Aug-only calls, which are disproportionately down: 1,031 of 1,757 Aug down calls (58.7%) have no same-sign Feb call, against 1,615 of 6,418 up calls (25.2%). That points to wider regions and a smaller BH universe gaining power for losses. "Definition-dependent" is accurate; the juxtaposition with "35% untested" in the finding should not be read as the cause.

## Part 2. G3: corrected §74/local on the Aug table

[code](code/v_g3_local.py) · [log](logs/v_g3_local.log) · [table](results/v_g3_local.tsv). The universe is Astra's 15,348 eligible genes joined to `gene_equivalence.tsv.gz` (restored exclusive ends, `new_joint`, `mc_delta`). Peaks on chr1–19 overlapping the Cre or merged artifact blacklists are removed. The Aug SYMBOL comes from the auditor's ChIPseeker annotation (`results/aug_table_chipseeker_annotated.tsv.gz`), the only annotation of that table. That is the one auditor intermediate used here. The overlap rule below does not need it.

| Rule, table | Joint/gain | Joint/rest | OR (Woolf 95%) | 5mCG contrast | 5hmCG contrast |
|---|---|---|---|---|---|
| Assigned + overlap (Astra), Feb | 298/574 | 4,397/13,988 | 2.355 [1.99, 2.78] | +1.893 | −0.091 |
| Assigned + overlap, Aug | **290/588** | **2,408/6,920** | **1.823** [1.54, 2.16] | **+1.577** | +0.038 |
| Assigned + overlap, Feb restricted to the Aug universe | 288/554 | 2,380/6,852 | 2.034 | +1.726 | −0.055 |
| Overlap only (no annotation), Feb | 325/643 | 4,410/14,087 | 2.243 [1.91, 2.63] | +1.769 | +0.004 |
| Overlap only, Aug | 320/663 | 2,747/7,795 | 1.714 [1.46, 2.01] | +1.420 | +0.136 |
| Overlap only, Feb restricted to the Aug universe | 318/623 | 2,725/7,750 | 1.923 | +1.592 | +0.061 |

- The gate reproduces Astra's 298/574 vs 4,397/13,989 except for one comparison gene, 13,988 against 13,989. The gene is **Slx1b** ([code](code/v_g3_gate_diff.py), [log](logs/v_g3_gate_diff.log)). Its only Feb peak starts at 126,695,784, exactly the gene's restored exclusive end. Astra's closed rule (`peak.start <= gene_end`) includes it; my half-open overlap does not. It is a non-gain gene without a joint call, the terminal-base case Astra describes, and it does not move the OR at three decimals.
- The Aug local counts, OR and 5mCG contrast reproduce the auditor exactly.
- An annotation-free overlap rule gives the same pattern (2.24 → 1.71, restricted Feb 1.92). The shrinkage therefore does not depend on ChIPseeker version or on the assignment rule.
- **How much is universe?** On the log-OR scale, restricting Feb to the Aug universe accounts for 57% of the Feb→Aug drop under both rules for the local crude estimate. From the auditor's reported counts it accounts for 81% (nearest), 62% (any) and 96% (stratified). "Mostly universe" holds, though for the headline local OR only narrowly.
- The nearest and any-gain Aug numbers (240/501 vs 3,528/8,862; 729/1,474 vs 3,039/7,889) and the stratified Aug estimate (270/548 vs 2,329/6,523, 1.89) were **not independently recomputed**. The nearest and any-gain ORs (1.390, 1.562) were checked arithmetically from the stated counts.
- **Severity.** Astra's numbers are correct as computed. The Aug values are a sensitivity analysis on the same libraries. Three of four ORs move 20–23%, so by the rubric this is **borderline major** if the lab adopts the Aug table as the reference. Otherwise it is minor. The direction is robust under both rules and both tables.

## Part 3. G4: age contrasts and run

[code](code/v_g4_age.py) · [log](logs/v_g4_age.log) · [slopes](results/v_g4_slopes.tsv) · [strength deciles](results/v_g4_strength_deciles.tsv) · [nulls](results/v_g4_nulls.tsv) · [partialled nulls](code/v_g4_partial_nulls.py), [log](logs/v_g4_partial_nulls.log), [table](results/v_g4_partial_nulls.tsv) · [young-higher](logs/v_g4_younghigher.log) · [BAM mapping](code/v_bam_counts.py), [log](logs/v_bam_counts.log).

**Reproduced from the lab files (independent code):**
- Lab calls at FDR < .05: ctrl **13,752** (adult-higher 10,930, young-higher 2,822), mut **33,763** (23,117 / 10,646). Lab Fold has the sign of Conc_young − Conc_adult at every call (97.0% / 97.9% of all rows), so Fold is young minus adult.
- Raw counts = normalized / factor are integral to within 6 × 10⁻¹² in all 30 columns.
- **Column mapping, checked by read counting** (no sample sheet exists for these tables). Over 150 regions, adult_ctrl6 matches `260404_index_21` exactly in 95.3% of regions (all other 260404 BAMs ≤ 10%; log-ratio SD 0.12 vs ≥ 0.95). adult_mut6 matches `260404_index_22` in 97.3% (SD 0.04 vs ≥ 0.93). Mapping confirmed.
- The name-based mapping of the other 28 columns is corroborated by DiffBind factor × idxstats mapped reads being constant: CV 0.78% (ctrl) and 0.49% (mut) over all 15 columns ([log](logs/v_libsize_product.log)). This discriminates mainly where depths differ. For example, assigning adult_ctrl6 to index_17 would put its product 25% off.
- W (260404 adult vs P12) on D (250917 adult vs 260226 P13), regions with mean over all 15 ≥ 10, pseudocount 1: slope **0.918**, r 0.709 (ctrl); **0.992**, r 0.846 (mut). D > 1: W > 0 at **6,223/6,488** (ctrl), **13,018/13,033** (mut). D > 2: 2,116/2,120 and 6,150/6,150. Young-higher D < −1: 726/849 and 228/342. Unpartialled 60 within-run nulls: slopes −0.192..0.236 (ctrl), −0.351..0.484 (mut). All match the auditor.
- Robustness: pseudocount 0.5 or 5 changes the slopes by ≤ 0.03. Filtering on D libraries only gives 0.86 / 1.07, and on the P90 pair only 0.77 / 0.99. Without any count filter the slopes are 0.20 (ctrl) and 0.79 (mut), dominated by near-zero regions.

**Adversarial test: is the replication a shared peak-strength trend?** Under full-library-size normalization, a library-level difference in how reads concentrate in strong peaks makes any adult-vs-young log ratio rise with peak strength. D and W would then correlate with no region-specific age effect. The control data show such a trend. Within 260404, mean W runs from −0.75 (weakest P90-strength decile) to +2.04 (strongest). In deciles 1–4 the W-on-D slope is about 0 (−0.06 to +0.06); in deciles 7–10 it is 0.61–0.70. I removed strength-decile means of W and D before the slope and applied the same treatment to all 60 nulls:

| Genotype | Strength proxy | Raw slope | Partial slope (r) | Null partial slopes | D>1: W>0 | Strength-matched baseline |
|---|---|---|---|---|---|---|
| ctrl | P90 pair (adult libraries; biased toward removing adult-specific signal) | 0.918 | 0.448 (0.355) | −0.12..0.18 | 95.9% | 88.4% |
| ctrl | all 15 mut libraries at the overlapping window (other animals, 8 adult / 7 young) | 0.925 | **0.797** (0.632) | −0.17..0.19 | 96.1% | 64.1% |
| ctrl | 7 young mut libraries | 0.925 | 0.740 (0.596) | −0.20..0.14 | 96.1% | 70.9% |
| mut | P90 pair | 0.992 | 0.616 (0.523) | −0.19..0.24 | 99.9% | 97.9% |
| mut | all 15 ctrl libraries | 0.981 | **0.934** (0.818) | −0.34..0.46 | 99.9% | 83.9% |
| mut | 7 young ctrl libraries | 0.981 | 0.925 (0.763) | −0.21..0.30 | 99.9% | 89.7% |

- **The direction claim survives.** Under every proxy the partial slope exceeds the largest partialled null. The proxies bracket the effect: 0.45–0.80 (ctrl) and 0.62–0.93 (mut). The P90 proxy over-adjusts, because adult libraries carry adult-specific signal. The other-genotype proxy probably under-adjusts: other animals, overlap-matched, only 27,377/34,009 and 24,890/32,735 regions matched, so noisier.
- **The supporting statistics are overstated.** The auditor compares 95.9% / 99.9% with unconditional baselines of 46.6% / 80.5%. Strength-matched baselines are 64–88% (ctrl) and 84–98% (mut). For young-higher regions they are 74.4% (ctrl, observed 85.5%) and 49.0% (mut, observed 66.7%). Much of the apparent sign replication, especially in mutants, is the strength trend. The slope comparison against partialled nulls is the defensible evidence.
- "Adult is more" at strong regions comes with "adult is less" at weak regions within 260404 for controls. Under full-library-size normalization the age contrast is partly a redistribution of reads toward strong sites. This supports the auditor's "global shift" caveat. It does not separate biology (mCH accumulation with age) from library enrichment.
- **A noisier P90 mutant pair as the cause of the contrast C asymmetry is not supported by pair noise.** The auditor suggested S48mut1 noise might explain 6,958 (ctrl) versus 1,033 (mut) calls between 250917 and P90. The log-ratio SD of P90_mut1 vs P90_mut2 is 0.916, lower than P90ctrl1 vs P90ctrl2 (1.003), at regions with mean ≥ 10. Descriptively, C has median −0.27 (ctrl) and −0.29 (mut), SD 0.84 vs 0.67, and correlation with D −0.48 / −0.44.

## Part 4. G4: contrasts B and C (independent DESeq2)

[code](code/v_age_contrasts.R) · [log](logs/v_age_contrasts.log). I wrote my own DESeq2 1.46.0 call from raw counts recovered in v_g4_age.py: size factors fixed at 1/factor, fitType local, Wald, default `results()`. It uses the same method as DiffBind but is a separate implementation from the auditor's `age_run.R`.

| Model | Ctrl calls (first / second group higher) | Mut calls | Auditor |
|---|---|---|---|
| Gate M0 `~age`, 15 libraries | 13,752 (adult 10,930 / young 2,822), **0** label mismatches with lab | 33,767 (23,117 / 10,650), 4 mismatches with the lab's 33,763 | identical |
| B: 260226 P13 (5) vs 260404 P12 (2) | **0** | **0** | 0 / 0 |
| C: 250917 adult (5) vs 250724 P90 (2) | **6,958** (250917 180 / P90 6,778) | **1,033** (3 / 1,030) | 6,958 / 1,033 |

- The age contrast's young side agrees across runs: P13 and P12 libraries from two runs, one day apart in age, give no calls. The adult side does not agree.
- 5,152 of the 6,958 control C calls (P90-higher) are lab adult-higher age calls. In mutants it is 982 of 1,033.
- So about half of the lab's 10,930 control adult-higher calls sit where the two adult runs themselves differ. The control age count depends heavily on including the P90 run. This supports "counts not separable from run".

## Part 5. G6: the S48mut1 BAM

[headers and flagstat](logs/v_g6_headers.log) · [counting rules](code/v_s48_rules.py), [log](logs/v_s48_rules.log) · [library-size scale](code/v_libsize_product.py), [log](logs/v_libsize_product.log), [idxstats](logs/v_libsize.log) · [drop-one refit](code/v_aug_refit.R), [log](logs/v_aug_refit.log), [table](results/v_aug_drop_one.tsv).

- **Header:** 29 of 30 GST BAMs record `samtools view -bh -f 3 -F 4 -F 8`; `250724_index_42` records only bowtie2 → `view -bS` → sort. Confirmed.
- **Flagstat (index_42):** 37,005,780 records, 15,788,575 mapped, 13,876,378 properly paired, 14,382,758 with mate mapped, 1,405,817 singletons. idxstats: 21,217,205 unmapped records also kept. index_44: 15,678,644, all properly paired. Confirmed.
- **Counts (new evidence).** Over 300 random regions with exported raw count ≥ 3, counted with pysam:
  - Calibration on the filtered index_44: 96.0% exact (Aug) and 97.7% (age table) under every rule.
  - Unfiltered index_42, proper pairs only: 57.0% and 84.7% exact, sums 5–7% low.
  - Unfiltered index_42, "both mates mapped" (any pairing, singletons excluded, as GenomicAlignments pairs reads): **94.7%** and **99.0%** exact, sums within 0.7%.
  - So the on-disk unfiltered BAM produced the exported S48mut1 counts in both the Aug and age tables. Improperly paired reads entered the counts; singletons did not.
- **Scale.** DiffBind factor × idxstats mapped reads is constant to CV 0.5–0.8% across the other libraries in each table. With its 15,788,575 mapped reads (including singletons), S48mut1 sits at −1.41% (Aug) and −1.24% (age). That is just below the lowest other library (−1.15% and −0.98%), so the mapped-read scale fits to about 1%. The proper-pair scale misses by 13%. "Equals the mapped reads" is right to about 1%, not exactly.
- **Refit.** Independent DESeq2 1.46.0 (`DESeq()`, `~geno`, size factors 1/factor, fitType local) reproduces **all 8,248** Aug calls with 0 label mismatches. Dropping S48mut1: 7,349 calls, **7,186** retained same sign (87.1%), 0 reversed. The auditor reports 7,366 and 7,201, a 0.2% difference. Their script rescales size factors to mean 1 and calls `estimateDispersions` + `nbinomWaldTest` directly. `DESeq()` also replaces outliers in groups of ≥ 7 libraries. The cause of the 17-call gap is not established.
- **Comparator the auditor lacked.** Dropping each of the other 13 libraries keeps 87.8–95.1% (S2mut1 87.8%, S50mut2 89.2%, median about 92%). S48mut1 is lowest but not an outlier, so "about what one fewer replicate costs" is supported.
- Side observation: adding run as a covariate (`~run + geno`) raises Aug calls to 10,177, so run variance currently dilutes the genotype test.
- Whether the **Feb** table (Feb 9) used this BAM cannot be established from the files. All GST BAMs on disk carry June mtimes and index_42 was rewritten June 17. I did not test it.

## Number checks (recomputed independently)

| Quantity | Reported | Recomputed | How |
|---|---|---|---|
| Lab age calls ctrl / mut | 13,752 (10,930/2,822); 33,763 (23,117/10,646) | same | FDR < .05 and sign of Fold in the lab result files |
| Feb autosomal calls untested in Aug | 3,071 / 8,766 | 3,071 / 8,766 (3,072 unpadded) | bioframe overlap of the raw tables |
| Opposite-sign calls Feb vs Aug | 0 | 0 of 5,535 overlapping called pairs | same |
| Up:down Feb / Aug | 7,686/1,200; 6,483/1,765 | same | same |
| Aug local GST | 290/588 vs 2,408/6,920, OR 1.82, 5mCG +1.58 | 290/588 vs 2,408/6,920, OR 1.823, +1.577 | own assignment-plus-overlap code on Astra's gene table |
| Feb local gate | 298/574 vs 4,397/13,989 | 298/574 vs 4,397/13,988 (one gene, Slx1b, touches at the exclusive end) | same |
| W on D slope, r | 0.92, 0.71; 0.99, 0.85 | 0.918, 0.709; 0.992, 0.846 | own code from the normalized counts |
| Adult-higher D>1 replication | 6,223/6,488; 13,018/13,033 | same | same |
| Aug calls without S48mut1 | 7,366; 7,201 retained; 0 reversed | 7,349; 7,186; 0 | independent DESeq2 refit (gate 8,248 exact) |
| Age contrasts B and C, ctrl / mut | B 0 / 0; C 6,958 / 1,033 | B 0 / 0; C 6,958 (180/6,778) / 1,033 (3/1,030) | independent DESeq2 from recovered raw counts (gate M0 13,752 exact; 33,767) |
| Within-260404 partial slope after removing strength deciles | not reported (raw 0.92 / 0.99) | ctrl 0.448–0.797, mut 0.616–0.934 across three proxies (partialled null max 0.177–0.194 / 0.242–0.464) | own code; proxies: P90 pair, all other-genotype libraries, young other-genotype libraries |
| S48 flagstat | 37.0 M, 15.79 M mapped, 13.88 M proper, 1.41 M singletons | 37,005,780; 15,788,575; 13,876,378; 1,405,817 | samtools flagstat |

## Proposed corrections to the auditor's findings

1. **G2.** Add: "The dropped Feb calls have the same up:down ratio as the retained ones (6.6 vs 6.2). The move to 3.7:1 comes from Aug-only calls, 59% of Aug down calls against 25% of up calls."
2. **G3.** Keep the numbers. Replace "most of the shrinkage comes from the smaller tested universe" with: "the smaller tested universe accounts for 57% of the log-OR drop for the local estimate and 62–96% for the others. The remainder comes from region geometry." Record that an annotation-free overlap rule gives 2.24 → 1.71. Severity is minor as a sensitivity analysis and borderline major if the Aug table becomes the reference.
3. **G4.**
   - Replace the sign-agreement baselines with strength-matched ones: "95.9% vs 64–88% (ctrl), 99.9% vs 84–98% (mut)".
   - Cite the strength-partialled slopes as the evidence for direction: 0.45–0.80 (ctrl) and 0.62–0.93 (mut) across proxies, against partialled null maxima of at most 0.19 (ctrl) and 0.46 (mut).
   - Add that within 260404 the control age ratio is negative at weak regions and positive at strong ones, so "adult is more" is partly redistribution under full-library-size normalization.
   - Remove the suggestion that S48mut1 noise explains the contrast C asymmetry; the P90 mutant pair is less noisy than the control pair.
4. **G6.** Upgrade "lacks the filter" to "the unfiltered BAM is the version that produced the exported counts in the Aug and age tables (improper pairs included; singletons excluded from counts but included in the library-size scale)". Add the drop-one comparator (87.8–95.1% retained for the other libraries). The question for the lab narrows to whether Feb used the same file and whether a rerun on a filtered BAM is wanted.

Proposed register entry for primary Opus: *gst_runs verification.* G2, G3 and G6 reproduce from raw lab files with independent code. G4 direction holds after partialling peak strength (partial slopes 0.45–0.80 ctrl, 0.62–0.93 mut, all above partialled nulls), but sign-agreement baselines must be strength-matched. B = 0 and C = 6,958 / 1,033 calls reproduce. The on-disk unfiltered S48mut1 BAM is confirmed as the source of the exported counts. [verify](README.md).

## Limitations

- My local-GST check reuses Astra's gene universe and DNA calls. For Aug it reuses the auditor's ChIPseeker SYMBOLs, though the annotation-free rule does not. Nearest and any-gain §74 Aug numbers were checked arithmetically only.
- The strength-partial test uses deciles of one proxy at a time. A proxy from the same genotype's young libraries (most neutral to an adult-specific effect) was not tried because those libraries are part of W and D.
- The Woolf intervals assume independent genes, unlike Astra's chromosome-deletion intervals.
- I did not re-verify the Feb library identity (G1) or the ChIPseeker agreement (G5).

## Rerun

```bash
cd /data2/codex/research/reviews/opus_audit/gst_runs/verify
PY=/data2/codex/work/environments/astra/bin/python; export MPLCONFIGDIR=/data2/codex/work/scratch/opus_audit/gst_runs_verify
$PY -I code/v_g2_overlap.py; $PY -I code/v_g2_bh.py
$PY -I code/v_g4_age.py            # also writes raw counts to scratch (needed by v_age_contrasts.R)
$PY -I code/v_g4_partial_nulls.py; $PY -I code/v_g4_younghigher.py
$PY -I code/v_bam_counts.py; $PY -I code/v_s48_rules.py
# idxstats for logs/v_libsize.log: samtools idxstats per GST BAM (command in the log header), then
$PY -I code/v_libsize_product.py
$PY -I code/v_g3_local.py; $PY -I code/v_g3_gate_diff.py
conda run --prefix /home/ubuntu/miniconda3/envs/diffbind Rscript code/v_aug_refit.R
for g in ctrl mut; do conda run --prefix /home/ubuntu/miniconda3/envs/diffbind Rscript code/v_age_contrasts.R $g; done
```
