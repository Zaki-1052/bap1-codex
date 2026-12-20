# Review - Opus Audit - Astra Trans - Verify - Overview

Source file: research/reviews/opus_audit/astra_trans/verify/README.md
# Verification of the astra_trans audit (enhancer-dense trans contact preference)

Adversarial verifier for primary Opus, December 19, 2026, 20:05–20:30 UTC. I wrote only in this folder and in `work/scratch/opus_audit/astra_trans_verify/`. I edited no shared record and sent no messages.

## Verdict in brief

* **Numbers.** My own implementation reproduces every headline number to the printed precision, using my own mask, windows and pixel pass. That covers the balanced contrasts, the raw P13 contrast, the bin support, the adult ctrl M1 raw example, the gene-dense and cross contrasts, and the uniform-reference adult effect.
* **AT2 (minor): confirmed.** The raw-count P13 interval at 100 kb includes zero, and `trans.md` reports the raw check only for adults. Nuance: on raw counts all three P13 mutants still rank below all three controls. The allocation fraction is 2/20, the minimum attainable, as on balanced counts. The interval includes zero because of the Welch t interval with 2.7 df.
* **AT3 (minor): confirmed, with a refinement of the scenario numbers.** I confirmed the confounding of age with coverage-inferred sex and with library trans fraction, using statistics different from the auditor's.
  * The auditor's dilution arithmetic (s = 1 − t_adult/t_P13) does not match its own stated assumption, that the true trans fraction is equal at both ages. In that form the random contacts displace cis contacts.
  * The form that does match the assumption (the odds form) gives +27%/+32% on the auditor's trans-fraction definition and +24%/+30% on all-autosomal trans fraction, instead of +31%/+35%.
  * The genotype-by-age interaction includes zero under every scenario: at most +4.6% [−4.4, +14.5].
* **Added by me (exploratory).** Within each age, preference falls as library trans fraction rises in both panels (8 of 8 slopes negative). The slopes have 3 residual df, and 4 of the 8 intervals include zero. The auditor's log already gave the enhancer coefficients; I add the gene panel, the intervals and a comparison with the slope pure dilution predicts (35–67% of it). Calibrating on those slopes gives a developmental strengthening of about +35% to +45%. This is a sensitivity illustration only, not an estimate.

## Independence and its limits

Before computing anything I had read the auditor's README and `investigations/nuclear/trans.md`. Both contain the target numbers. During orientation I also printed the auditor's `logs/windows.log`. That log gives the window counts (195 enhancer, 261 gene), the blacklist hit counts, the source workbook paths and the blacklist file paths. I used the two blacklist files the auditor named (`mm10_merged_blacklist.bed`, `cre_artifact_blacklist.bed`).

I built everything else from the Methods text of `trans.md`:
* the mask rule;
* the window parsing from the Zhao et al. source workbooks;
* the pixel accumulation, in one chunked `h5py` pass per library, without the cooler library;
* the expectations;
* the Welch statistics.

My first mask attempt gave 19,606 bins and 350/388 enhancer bins with no tuning ([mask log](logs/mask.log)). I checksummed all outputs at 20:17:19 UTC ([freeze log](logs/freeze.log)). Only after that did I open:
* the auditor's `dilution.py` and `sex_check.py` and their logs;
* Astra's `lab100_effects.tsv.gz`, with the extraction saved in [astra_lab100_rows.log](logs/astra_lab100_rows.log).

I never opened Astra's `contact_effects.py` or `network.py`, or the auditor's `counts.py`, `effects.py` and scratch arrays. Every input is the same lab Hi-C data, so this checks the calculation, not the biology.

After the freeze I corrected the docstring of `dilution.py` only; the change is logged in the freeze log. I also added `tf_slopes.py`, `calibrate.py` and `scenario_check.py`. No analysis run failed. Two of my progress-monitoring commands failed on a `tail` syntax error. One of them had first run past its shell timeout and been moved to the background. Neither touched the analysis.

## Inputs

* **Coolers.** The 12 files `/data2/rs_256/hic/cool/cooltools/mark_saddle/dev_comparison/data/replicate_validation/coolers/100kb/{P13,adult}/{ctrl,mut}_M{1,2,3}.100kb.cool`. The bin tables are identical across files (asserted). The weights are multiplicative (`divisive_weights` False, asserted).
* **Windows.** Zhao et al. 2026: enhancer-dense from `MOESM4` sheet "Fig. 4e" (195 windows); gene-dense from `MOESM5` sheet "Extended Data Fig. 7e" (261). In both sheets the left and right coordinate blocks were asserted equal.

## Method (verifier implementation)

**Mask.** A bin is kept if it is autosomal, a full 100 kb, and has a finite weight within fivefold of that library's autosomal median weight. The mask is the intersection across all 12 libraries, minus any bin overlapping either blacklist by 1 bp or more. That gives 23,261 bins before the blacklist and **19,606** after it.

**Panel weights.** f_i is the fraction of bin i covered by the merged windows.

**Per library, for raw and balanced counts (count·w_i·w_j).** I accumulated R[i,b], T[a,b] and O over valid trans pixels. Then:
* M = Σ_{a≠b} (Σ_{i∈a} f_i R_i^b)(Σ_{j∈b} f_j R_j^a)/T_ab;
* U = Σ_{a≠b} F_a F_b T_ab/(n_a n_b);
* preference = O/M.

Assertions:
* the pixel table is upper-triangular;
* T has no entries below the diagonal before symmetrization;
* the row marginals recover T to a relative tolerance of 1e-9.

**Statistics.** One log2 value per library; Welch–Satterthwaite t intervals; all 20 within-age allocations.

**Code.**
* [accumulate.py](code/accumulate.py) and [stats.py](code/stats.py): main pass and contrasts.
* [dilution.py](code/dilution.py): dilution scenario.
* [tf_slopes.py](code/tf_slopes.py), [calibrate.py](code/calibrate.py) and [scenario_check.py](code/scenario_check.py): within-age slopes and scenario uncertainty, written after the freeze.

## Recomputed numbers

| Quantity | Claimed (auditor and `trans.md`) | Verifier | Agrees |
|---|---|---|---|
| Common mask; enhancer support | 19,606 bins; 350/388, 18.355/20.475 Mb | 19,606; 350/388; 18.3550/20.4750 Mb | yes |
| Gene-dense support; shared usable bins | 238/261, 23.8/26.1 Mb; 0 | 238/261, 23.80/26.10 Mb; 0 | yes |
| Adult ctrl M1 raw O, U, M | 46,009.57; 7,192.34; 19,732.36 | 46,009.57; 7,192.343; 19,732.357 | yes |
| P13 mut vs ctrl, balanced | −6.42% [−11.99, −0.50] | −6.4207% [−11.988, −0.502]; df 3.50; 2/20 | yes |
| Adult mut vs ctrl, balanced | −6.62% [−10.24, −2.86] | −6.6237% [−10.239, −2.863]; df 2.72; 2/20 | yes |
| Controls, adult vs P13 | +54.47% [+45.29, +64.23] | +54.470% [+45.290, +64.230] | yes |
| Mutants, adult vs P13 | +54.13% [+47.60, +60.96] | +54.135% [+47.603, +60.956] | yes |
| Interaction | −0.22% [−6.05, +5.98] | −0.217% [−6.050, +5.978] | yes |
| P13 mut vs ctrl, raw | −6.22% [−15.32, +3.87] | −6.218% [−15.323, +3.866]; df 2.68; 2/20 | yes |
| Adult mut vs ctrl, raw | −6.06% [−11.09, −0.74] | −6.055% [−11.090, −0.735] | yes |
| P13 balanced, without P13_mut_M3 | −7.22% | −7.215% [−13.55, −0.42] | yes |
| Gene-dense self, P13 / adult | +7.84% [−0.60, +17.00] / +2.99% [−0.44, +6.54] | +7.842% [−0.597, +16.999] / +2.994% [−0.437, +6.544] | yes |
| Enhancer × gene, P13 / adult / interaction | −6.43% / −3.52% / +3.11% [+0.94, +5.33] | −6.429% / −3.517% / +3.111% [+0.940, +5.330] | yes |
| Uniform reference, adult, balanced | −9.77% (`trans.md`) | −9.768% | yes |
| Trans fraction (valid masked trans / all contacts) | P13 0.145–0.181, adult 0.103–0.120; means 0.167/0.162 and 0.112/0.112 | P13 0.1447–0.1808, adult 0.1031–0.1195; means 0.1669/0.1619 and 0.1115/0.1118 | yes |

Astra's `lab100_effects.tsv.gz` contains the raw P13 row: −6.2179% [−15.323, +3.866], allocation fraction 0.1 ([log](logs/astra_lab100_rows.log)).

Sources: [library values](results/library_values.tsv) · [contrasts](results/contrasts.tsv) · [stats log](logs/stats.log) · accumulation logs for [P13](logs/accumulate_P13.log) and [adult](logs/accumulate_adult.log).

## Findings checked

### AT2 (minor): the raw P13 interval includes zero, and the text gives the raw check only for adults. **Confirmed.**

* The raw P13 estimate and interval reproduce: −6.22% [−15.32, +3.87].
* The 100 kb paragraph of `trans.md` (line 30) gives raw counts only for adults. The 25 kb paragraph (line 66) states that its raw intervals include zero at both ages, adult included (−6.50% [−13.09, +0.60]).
* The ranking stays complete on raw counts. Raw preferences are 1.567, 1.460 and 1.430 in controls and 1.362, 1.400 and 1.416 in mutants, so the allocation fraction is 2/20 as on balanced counts. The interval is wide because the raw controls are more spread and Welch df is 2.68.
* Minor is the right severity. Balanced maps are the intended primary scale, the point estimate is stable, and the issue is how strongly the P13 result is stated.

### AT3 (minor): the developmental +54% is confounded with sex and trans fraction as well as batch. **Confirmed; scenario numbers refined.**

**Sex** ([library values](results/library_values.tsv); statistics different from the auditor's):

| Libraries | chrY-touching contacts per million (cis and trans) | chrX median per-bin coverage / autosomal median |
|---|---|---|
| Adult, 6/6 | 987–1,130 | 0.385–0.414 |
| P13_mut_M3 | 848 | 0.334 |
| Other five P13 | 27–51 | 0.574–0.700 |

* Within P13, the inferred females have 1.7–2.1 times the X coverage of the inferred male.
* The auditor's cis-only chrY rates give the same classification: 333–414 per million in adults, 254 in P13_mut_M3, and 1.1–3.5 in the other P13 libraries.
* `repos/mariner_hi-c/loops-stats.md` says sex is "not recorded in analysis configs" and is held in lab records that are not on EC2, so this remains an inference.
* P13_mut_M3 does not stand out among the P13 mutants (balanced preference 1.437, 1.477, 1.494).

**Trans fraction.** P13 is higher than adult under all three denominators. Genotypes are balanced within each age.

| Denominator | P13 | Adult |
|---|---|---|
| All autosomal trans / autosomal (cis + trans) | 0.208–0.259 | 0.148–0.170 |
| Masked trans / masked total | 0.198–0.250 | 0.140–0.163 |
| Masked trans / all contacts (the auditor's) | 0.145–0.181 | 0.103–0.120 |

**Dilution scenario.** The scenario assumes no random ligation in adults, an equal true trans fraction at both ages, and that all extra P13 trans is random ligation with preference 1. In every variant below, p_true = 1 + (p_obs − 1)/(1 − s), where s is the random share of P13 trans contacts. The two variants compute s differently:

* **Share form (the auditor's): s = 1 − t0/t.** Real trans stays at t0 of the whole library, so the random contacts displace cis contacts. Real contacts then have a trans fraction t0/(1 − t + t0), which is larger than t0. That does not match the stated assumption.
* **Odds form: s = (t − t0)/(t(1 − t0)).** Random contacts are added on top of unchanged real cis and trans, and real contacts keep trans fraction t0. This form matches the assumption.

Values are per library, with Welch intervals, from [scenario_interactions.tsv](results/scenario_interactions.tsv) and [scenario log](logs/scenario_check.log):

| Trans fraction | Form | Controls | Mutants | Interaction (ratio) | P13 genotype effect | Gene-dense, ctrl / mut |
|---|---|---|---|---|---|---|
| Observed | — | +54.47% | +54.13% | −0.22% [−6.05, +5.98] | −6.42% | −3.5% / −7.9% |
| Masked/total | share | +31.1% | +35.0% | +2.96% [−4.63, +11.15] | −9.31% | −26.7% / −28.9% |
| Masked/total | odds | +27.2% | +31.7% | +3.59% [−5.39, +13.41] | −9.86% | −30.1% / −32.0% |
| All autosomal | share | +30.3% | +34.7% | +3.43% [−3.38, +10.72] | −9.72% | −27.4% / −29.2% |
| All autosomal | odds | +24.0% | +29.7% | +4.61% [−4.42, +14.49] | −10.74% | −32.8% / −33.8% |

* The auditor's +30.8%/+34.8% apply the share form to group geometric means. My +31.1%/+35.0% apply it to each library. That order of operations is the only difference.
* Under the assumption as stated, the extreme scenario gives +24% to +27% (controls) and +30% to +32% (mutants).
* No scenario interaction excludes zero. The P13 genotype offset grows under every scenario, because P13 mutants have a slightly lower trans fraction.
* The auditor's point stands that the implied gene-dense decline of 27–34% makes the scenario extreme.

**Within-age slopes** ([intervals](results/tf_slope_intervals.tsv); exploratory, n = 6, 3 residual df). The table gives log2 preference per unit of masked/total trans fraction, with a genotype term:

| Age | Enhancer slope [95%] | Gene-dense slope [95%] | Share of pure-dilution prediction |
|---|---|---|---|
| P13 | −1.79 [−4.94, +1.36] | −3.00 [−5.65, −0.35] | 60% and 52% |
| Adult | −3.07 [−6.02, −0.12] | −2.88 [−6.62, +0.85] | 41% and 35% |

* All-autosomal trans fraction gives the same pattern, with shares of 38–67% ([tf_slopes.tsv](results/tf_slopes.tsv)).
* All eight slopes are negative; four of the eight intervals include zero. The auditor's `dilution.log` already reports the enhancer coefficients −1.789 and −3.07. My additions are the gene panel, the intervals and the comparison with the dilution-predicted slope.
* Calibration, a sensitivity illustration only: shift each P13 library to its genotype's adult trans fraction using these slopes ([calibrated_development.tsv](results/calibrated_development.tsv)). Enhancer strengthening becomes +35% to +45% in both genotypes, with interaction +0.4% to +1.4% (all intervals include zero). The gene-dense decline becomes 14–18%.
* Because the P13 enhancer slope interval includes zero, these slopes do not establish how much of the trans-fraction gap is technical.

### Notes (AT1, AT4, AT5)

* **AT1 (exact reproduction).** Confirmed for every number in the table above.
* **AT4 (gene-dense and cross contrasts).** The numbers are confirmed. They are in Astra's effects table but not in `trans.md`. The enhancer × gene cross-preference also falls, so "involving enhancer-dense windows" is accurate.
* **AT5 (masks, windows, labels).** Partly checked: I confirmed the primary mask and the window support. I did not rerun the alternative masks, the 177-window set, the Cre-chimera or floxed-span genotype checks, or the depth diagnostics.

## Limitations

* The same 12 libraries (3 per group) as Astra and the auditor. This verifies arithmetic and definitions, not biological replication.
* Sex is inferred from coverage.
* The scenarios assume random-ligation contacts have preference 1 under the conditional benchmark, that the benchmark is roughly additive over mixtures, and that all random contacts are trans. In reality a few percent of random genome-wide pairs fall in cis. None of these assumptions was tested.
* I did not test the variant that excludes panel–panel contacts from the marginals.
* The per-library arrays (224 MB) are in `/data2/codex/work/scratch/opus_audit/astra_trans_verify/acc/`. `accumulate.py` regenerates them from the coolers.

## Proposed changes to the auditor's corrections (for primary Opus)

1. **AT2.** Keep the auditor's sentence and add: "On raw counts all three P13 mutants still rank below all three controls (allocation fraction 2/20, the minimum attainable)."
2. **AT3.** Replace "an extreme random-ligation scenario gives about +31% and +35%" with: "An extreme random-ligation scenario, in which all extra P13 trans contacts are random and the true trans fraction is equal at both ages, lowers the strengthening to +24% to +27% (controls) and +30% to +32% (mutants). The genotype-by-age interaction still includes zero (at most +4.6% [−4.4, +14.5]). The scenario would also require gene-dense preference to fall by 30–34% with age." Keep the auditor's description of the confounds by sex, batch and trans fraction.
3. **Register line.** "Verifier (Opus astra_trans/verify, Dec 19 20:30 UTC): an independent h5py implementation reproduces all lab100 enhancer-dense contrasts, raw P13 −6.22% [−15.32, +3.87] and support 19,606/350/18.355 Mb. Coverage-inferred sex (adult 6/6 male, P13 5/6 female) is confirmed by chrY and chrX coverage. Developmental strengthening is +24% to +32% under an extreme random-ligation scenario and +54% observed. Interactions include zero in every variant. Within-age preference–trans-fraction slopes are all negative but imprecise (3 df)."

## Reproduce

```bash
cd /data2/codex/research/reviews/opus_audit/astra_trans/verify
P=/data2/codex/work/environments/astra/bin/python
S=/data2/codex/work/scratch/opus_audit/astra_trans_verify/acc
export OMP_NUM_THREADS=1
$P -I code/accumulate.py $S                                   # mask and panel weights only
$P -I code/accumulate.py $S P13/ctrl_M1 P13/ctrl_M2 P13/ctrl_M3 P13/mut_M1 P13/mut_M2 P13/mut_M3
$P -I code/accumulate.py $S adult/ctrl_M1 adult/ctrl_M2 adult/ctrl_M3 adult/mut_M1 adult/mut_M2 adult/mut_M3
$P -I code/stats.py $S results
$P -I code/dilution.py results
$P -I code/tf_slopes.py results
$P -I code/calibrate.py results
$P -I code/scenario_check.py results
```

Each library takes about one minute on one thread.
