# Review - Opus Audit - Chipseeker - Verify - Overview

Source file: reviews/opus_audit/chipseeker/verify/README.md
# Verification of unit chipseeker (W3-10): ChIPseeker annotation panels 1D, 2D, 3C, S3D, S6D

Adversarial verifier for primary Opus, written 2026-12-19 from 20:19 to 20:40 UTC. I was read-only on all lab files and on the auditor's folder. My code, logs and results are in this folder. Scratch is in `/data2/codex/work/scratch/opus_audit/chipseeker_verify/`. The stronger-reviewer advisor was rate-limited and could not be consulted.

## Bottom line

**Every number I recomputed matches the auditor's to the stated precision.** I checked 12 key quantities. The four graded findings stand factually. I contest one severity:

| Finding | Auditor severity | Verdict | Change |
|---|---|---|---|
| W3-10a, 1D promoters | minor | **confirmed** | none; I add the down-versus-up contrast to the fix |
| W3-10b, S6D ATAC promoters | major | **partly confirmed** | facts robust; severity should be **minor**, because the sentence's own comparison (up against down) holds by a wide margin |
| W3-10c, 3C H3K27me3 | minor | **confirmed, strengthened** | the cross-age "quite differently" claim is weaker than the auditor says |
| W3-10d, ±1 kb promoter window | minor | **confirmed** | stronger evidence from the ChIPseeker source code |

I did not grade W3-10e or W3-10f (both notes). Spot checks agree with them: 4,494 flagged ATAC rows; adult H3K27ac distal losses +18.9 [17.2, 20.5]; P12 H3K27ac promoter share, up minus down, +1.7 [−1.2, 4.6].

## How I checked

My checks were independent of the auditor's statistics code (`stats.py`, `claims.py`, `tv.py`), which I did not read before writing my own.

1. [extract_workbooks.py](code/extract_workbooks.py) reads the Output sheet of the seven lab workbooks ([log](logs/extract_workbooks.log)).
   - The sha256 of each workbook matches the auditor's inventory.
   - Up and Down sheet counts equal FDR < 0.05 split by the sign of Fold.
   - Fold = Conc_mut − Conc_ctrl, so positive means higher in mutants.
2. [verify_stats.py](code/verify_stats.py) builds my own classes and categories from the lab's own `annotation` column ([log](logs/verify_stats.log); [contrasts](results/contrasts_verify.tsv), [counts](results/counts_coarse.tsv), [window checks](results/window_checks.tsv)).
   - Chromosomes: chr1–19 and chrX.
   - Promoter; exon/UTR; intron; distal = Distal Intergenic + Downstream.
   - Intervals: leave-one-chromosome-out jackknife.
3. [verify_extra.py](code/verify_extra.py) ([log](logs/verify_extra.log), [table](results/extra_checks.tsv)) checks four things:
   - the signed promoter-window bounds;
   - ±3 kb promoter counts computed from `distanceToTSS`;
   - width-adjusted odds ratios, from a chromosome-clustered logistic model;
   - S6D with flagged ATAC rows dropped, plus cross-age total-variation (TV) distances.
4. [verify_tss3k.py](code/verify_tss3k.py) ([log](logs/verify_tss3k.log)) gives the ±3 kb sensitivity for 1D and 3C.
5. [rerun_chipseeker.R](code/rerun_chipseeker.R) ([log](logs/rerun_chipseeker.log), [spot check](results/chipseeker_spotcheck.tsv), [generation A counts](results/genA_v2_promoter_counts.tsv)) is a fresh ChIPseeker 1.42.1 run with TxDb knownGene 3.10.0, used read-only from `mariner_env`:
   - two random samples of 3,000 rows, seed 20261219;
   - the full generation A adult H2AK119ub v2 table at ±1 kb.

Every command and its UTC time is in [logs/commands.txt](logs/commands.txt).

**What agreement shows, and what it does not.** I used the same class rule (FDR < 0.05 and the sign of Fold) and the same chromosome jackknife as the auditor. Agreement therefore shows that the arithmetic and the implementation are right. It does not test whether those choices are robust. The intervals count peaks clustered by chromosome; they are not animal-level uncertainty.

## Findings

### W3-10a (1D, "promoters were more commonly depleted of H2Aub"): confirmed, minor

Adult H2AK119ub, generation B, lab summit windows, ±1 kb. Totals: 16,710 up, 5,086 down and 19,557 unchanged.

| Quantity | Recomputed | Auditor |
|---|---|---|
| P(down \| promoter) against P(down \| other) | 1,177/8,131 (14.5%) against 3,909/33,222 (11.8%) | same |
| log OR for a loss at promoters | 0.238 [0.147, 0.330] | 0.24 [0.15, 0.33] |
| Promoter share: down / unchanged / up | 23.1% / 21.4% / 16.5% | same |
| Down − unchanged, promoter | +1.70 [0.18, 3.21] | +1.7 [0.2, 3.2] |
| Up − unchanged, promoter | −4.93 [−6.74, −3.12] | −4.9 [−6.7, −3.1] |
| Down − up, promoter | +6.63 [4.39, 8.86] | +6.6 [4.4, 8.9] |
| Up − unchanged, distal | +10.64 [8.18, 13.11] | +10.6 [8.2, 13.1] |
| Down − unchanged, exon/UTR | +4.42 [2.79, 6.04] | +4.4 [2.8, 6.0] |
| Mean Fold at promoters | +0.134 [0.075, 0.193] | same |
| Promoter peaks, up against down | 2,760 against 1,177 | same |
| ±3 kb log OR for a loss | 0.372 [0.280, 0.463] | 0.37 |
| ±3 kb down − unchanged, promoter | +4.41 [2.64, 6.18] | +4.4 [2.6, 6.2] |
| Width-adjusted OR, down against unchanged | 0.958 [0.880, 1.043] | 0.96 [0.88, 1.04] |
| Width-adjusted OR, up against unchanged | 0.72 [0.64, 0.81] | 0.72 [0.64, 0.81] |
| Generation A v2, fresh ChIPseeker | log OR 0.423; promoter up 1,127 against down 440; down 440/1,627 (27.0%) against unchanged 6,496/28,947 (22.4%) | 0.42; 1,127/440; 27.0% against 22.4% |

**Attempts to refute.**

1. *Does a promoter-depletion claim hold against the tested background?* Yes, as a relative statement:
   - against all other peaks: log OR > 0 in both generations and at both windows;
   - against unchanged peaks alone: unadjusted OR 1.10 [1.01, 1.20].
2. *Is "null after width adjustment" decisive?* No.
   - Losses are wider (median full peak 2,634 bp against 2,301 bp), and full-peak width is itself a property of Polycomb-type peaks.
   - Conditioning on width may remove part of the phenomenon, so I treat it as a sensitivity check, not a refutation.
3. *The "literal reading fails" point (2,760 up against 1,177 down)* rests on DiffBind's library-size scale, as the auditor says. On the lab's percentile scale (mutant H2AK119ub −0.28 log2), the mean promoter Fold would probably be negative. That makes the literal-reading argument weaker than the relative one, but it does not change the verdict.

**Proposed fix.** The auditor's text is accurate. I suggest adding the down-against-up comparison, because that is probably what the sentence meant:

> Losses were more often at promoters than gains (23.1% against 16.5%).

### W3-10b (S6D, "regions with increased accessibility were more likely to fall within promoters"): partly confirmed; severity should be minor

Adult ATAC: 9,262 up, 4,159 down and 62,214 unchanged.

| Quantity | Recomputed | Auditor |
|---|---|---|
| Promoter share: up / unchanged / down | 24.10% / 28.92% / 9.98% (2,232 / 17,991 / 415) | same |
| Up − unchanged, promoter | −4.82 [−6.51, −3.13] | −4.8 [−6.5, −3.1] |
| log OR for a gain at promoters | −0.189 [−0.278, −0.101] | −0.19 [−0.28, −0.10] |
| Up − unchanged, distal | +5.95 [4.54, 7.35] | +5.9 [4.5, 7.3] |
| Mean Fold: promoter / distal / exon-UTR / intron | +0.140 / +0.129 / +0.100 / +0.092 | promoter +0.140 [0.130, 0.151] |
| Promoter peaks with Fold < 0 | 19.99% of 20,638 | 20.0% |
| Dropping the 4,494 merged or off-centre windows | up 22.9%, unchanged 28.1%; difference −5.21 [−6.88, −3.54] | 22.9% against 28.1% |
| ±3 kb, up − unchanged | −5.30 [−6.99, −3.62] | not reported as a contrast |
| Width-adjusted OR, up against unchanged | 0.77 [0.70, 0.84] | log OR −0.26 (full peaks) |

**The factual content is confirmed and robust.** Measured against unchanged peaks, significant gains are less often at promoters. This holds:
- at both promoter windows;
- after dropping the flagged windows;
- after adjusting for width.

**Why I contest "major".**
- **The sentence's own comparison holds.** The sentence contrasts gains with losses ("whereas regions with decreased accessibility…"). Up minus down at promoters is +14.12 [12.39, 15.85], about three times the size of the reversal against unchanged peaks.
- **The second clause holds against every comparator.** Losses are more intronic than unchanged peaks (+6.9) and more distal (+10.2).
- **The reversal needs a particular reading.** It appears only if "more likely" means enrichment relative to all or unchanged peaks.
- **The panel content is unknown.** No artwork was found, so I cannot tell whether S6D shows invariant bars. The legend says "different classes".
- **The mean Fold agrees with the sentence.** Promoters have the highest mean Fold, so the direction of the change at promoters matches what the sentence says.

The issue is wording, not a reversed headline: **minor**. It would merit "major" only if the drawn panel shows an invariant bar beside an up bar that is visibly lower, since the text would then contradict the figure.

The auditor's proposed replacement text is accurate. Keep it.

### W3-10c (3C, H3K27me3): confirmed and strengthened, minor

| Quantity | Recomputed | Auditor |
|---|---|---|
| Adult TV, down against unchanged (four categories) | 0.092 [0.053, 0.131] | 0.092 [0.053, 0.131] |
| Adult TV, up against unchanged | 0.048 [0.025, 0.071] | 0.048 [0.025, 0.071] |
| P12 TV, down against unchanged | 0.206 [0.185, 0.228] | 0.206 [0.185, 0.228] |
| Adult intron, down − unchanged | +9.20 [5.31, 13.08] | +9.2 [5.3, 13.1] |
| Adult promoter, down − unchanged | −5.70 [−7.60, −3.79] | −5.7 [−7.6, −3.8] |
| ±3 kb: adult TV and intron excess | 0.096 [0.056, 0.135]; +9.55 [5.55, 13.54] | robust |
| Gains, promoter share P12 to adult | 31.30% to 13.82%; −17.47 [−20.80, −14.15] | −17.5 [−20.8, −14.1] |
| Losses, promoter share P12 to adult | 4.35% to 11.98%; +7.62 [6.15, 9.09] | +7.6 [6.2, 9.1] |

**New check: cross-age TV with a paired chromosome jackknife.** I compared each class across ages:
- adult losses against P12 losses: **0.081 [0.064, 0.098]**;
- adult gains against P12 gains: 0.199 [0.163, 0.235];
- adult unchanged against P12 unchanged: 0.057 [0.041, 0.073].

The text makes two claims about adult losses:
- they "became similarly distributed to invariant regions";
- they "were distributed quite differently from those in the early cerebellum".

By the same yardstick, adult losses differ *less* from P12 losses (0.081) than from adult invariant peaks (0.092). Part of the cross-age difference is also a shift in the background, because unchanged peaks moved too (0.057).

The two sentences therefore cannot both be right as written. The cross-age statement holds clearly for gains (0.199) and only modestly for losses.

**Proposed fix.** Keep the auditor's 3C wording. Add:

> Across ages, the gains changed composition markedly (TV 0.20; promoter share 31% to 14%). The losses changed less (TV 0.08), mainly through their promoter share (4% to 12%).

The cross-age comparisons use different peak universes and different animals.

### W3-10d (±1 kb promoter window): confirmed, minor

The installed ChIPseeker 1.42.1 `getGenomicAnnotation` labels a row "Promoter" when the nearest-feature `distanceToTSS` lies within `tssRegion`. It gives that label top priority. It splits the label into "Promoter (<=1kb)", "(1-2kb)" and so on only when max|tssRegion| ≥ 2 kb.

In all seven workbooks the evidence points to a window of exactly ±1 kb ([window_checks.tsv](results/window_checks.tsv), [extra_checks.tsv](results/extra_checks.tsv)):
- The only promoter label is the unsplit "Promoter", so the window was below 2 kb.
- Promoter rows have `distanceToTSS` between −1000 and +1000. The extremes are −1000/+1000, or −998/−997/−999 and 999 in some workbooks.
- No non-promoter row has |d| ≤ 1000.
- Non-promoter rows with 1000 < |d| ≤ 1100 number 108–370 per workbook.

**Independent confirmations.**
- In all seven workbooks, the count of rows with |d| ≤ 3000 equals the auditor's ±3 kb ChIPseeker promoter count exactly (adult H2AK119ub 11,387; adult ATAC 26,170).
- A fresh ChIPseeker run reproduces the full annotation string, including exon and intron numbers, for 3,000/3,000 sampled rows in each of adult H2AK119ub and adult ATAC at ±1 kb.
- At ±3 kb, top-level agreement is 2,754/3,000 (91.8%) and 2,787/3,000 (92.9%), consistent with the auditor's 92–93%.

**A point to add.** The Methods name ChIPseeker "v.1.4" with TxDb knownGene 3.10. Version 1.4 is a 2015 release that predates that TxDb version by years. "1.4" is probably a truncation of 1.40 or 1.42. The Methods should give the exact version together with `tssRegion = c(-1000, 1000)`.

As the auditor states, this is proven for the workbooks. For the drawn panels it is inferred.

## Limitations

- **No artwork or plotting script.** Neither the auditor nor I examined panel artwork or a plotting script. All verdicts compare the text with the workbook annotation shares.
- **Class membership depends on DiffBind's normalization.** In ATAC, mean Fold is positive in every category (+0.09 to +0.14), which suggests a global offset. A different scale would move peaks between classes. Only the category rankings by mean Fold are free of the offset. I did not refit DiffBind.
- **Generation A was checked only for 1D.** I checked adult H2AK119ub v2. I did not re-annotate generation A for the other marks, nor the midpoint and full-peak geometries.
- **Advisor unavailable.** The stronger-reviewer advisor was rate-limited, so I had no second review of these verdicts.

## Proposed register entries

- **W3-10a: confirmed.** Add the down-against-up promoter contrast to the replacement text: 23.1% against 16.5%, +6.6 [4.4, 8.9].
- **W3-10b: downgrade to minor.** The facts are confirmed: −4.8 [−6.5, −3.1] against unchanged peaks; −5.2 after dropping flagged windows; −5.3 at ±3 kb. The sentence's up-against-down comparison holds at +14.1 [12.4, 15.8].
- **W3-10c: confirmed, with a new sub-point.** Cross-age TV for losses is 0.081 [0.064, 0.098], smaller than the adult down-against-invariant TV of 0.092. "Quite differently" holds for gains (0.199), not clearly for losses.
- **W3-10d: confirmed.** The evidence is the unsplit "Promoter" label plus the |d| boundary in all seven workbooks. Also fix the version string "v.1.4".
