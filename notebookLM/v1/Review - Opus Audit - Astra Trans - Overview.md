# Review - Opus Audit - Astra Trans - Overview

Source file: research/reviews/opus_audit/astra_trans/README.md
# Audit: Astra's trans contact preference among enhancer-dense windows (unit astra_trans)

Opus audit delegate, December 19, 2026 (19:32–20:10 UTC). Written for primary Opus. No shared record was edited.

## Verdict

**All four headline numbers reproduce exactly.** I wrote an independent implementation that reads the cooler HDF5 directly. I saved its outputs ([freeze log](logs/freeze.log), 19:56:58 UTC) before opening Astra's `contact_effects.py` or its result tables. I never opened `network.py`.

The implementation reproduces every number in the claim to the printed precision. I made 2,484 per-library comparisons with Astra's `lab100_enrichment.tsv.gz`:
* preference, uniform and supply on both count scales, and O, U and M on raw counts;
* four panel pairs;
* all 20 chromosome-omission versions for the enhancer panel.

They agree to within 4.5 × 10⁻¹⁰ relative difference. That tolerance comes from the `%.10g` rounding in my own output table.

**Limits on independence.** I read `trans.md` first. It states the estimand and also contains the target numbers. I chose the blacklist files from Astra's shared helper (`research/code/core/common.py`), and I built the mask from the description in `trans.md`. Independence therefore covers the pixel counting, the expectations and the statistics. It does not cover the definition of the mask.

The genotype offset survives each check I ran on the estimand, mask, window definition, depth and labels. The P13 genotype effect has the weakest support of the four numbers. Its 100 kb interval on raw counts includes zero. The 100 kb paragraph of `trans.md` gives the raw-count check only for adults; the 25 kb section does report raw intervals that include zero at both ages.

The magnitude of the developmental strengthening (+54%) is confounded with three things: Hi-C batch, which the text already notes; sex (inferred from coverage), which it does not mention; and library trans fraction. The equality of the control and mutant trajectories is not affected by these confounds.

## Claim audited

From `memory/hypotheses.md` (16:40 UTC entry) and [`investigations/nuclear/trans.md`](../../../investigations/nuclear/trans.md): in the 12 lab 100 kb maps, "lower enhancer-dense self-preference conditional on trans partner totals by 6.42% at P13 and 6.62% in adults. Normal developmental strengthening appears very similar, +54.47% in controls versus +54.13% in mutants."

## Inputs

| Input | Path | Identity check |
|---|---|---|
| 12 per-animal 100 kb coolers | `/data2/rs_256/hic/cool/cooltools/mark_saddle/dev_comparison/data/replicate_validation/coolers/100kb/{P13,adult}/{ctrl,mut}_M{1,2,3}.100kb.cool` | Coarsened from `/data2/rs_256/hic/cool/adult_reps/*.5000.raw.cool` and `P13/reps/*_merged.5000.cool` by `coarsen_balance_reps.py`. Pixel totals equal the 5 kb sources for all 12 libraries. `weight` is identical to `KR` (ICE, multiplicative, `cis_only=False`, `ignore_diags=2`, `mad_max=5`). Sizes and mtimes are in [library_meta.json](results/library_meta.json). |
| Depth diagnostics | `.../replicate_validation/diagnostics/WT{2,3}_downsampled_to_WT1.100kb.cool` | Lab-made adult ctrl M2 and M3 maps, downsampled to M1 depth. |
| Enhancer-dense windows | Zhao et al. 2026 source workbook `41556_2026_2043_MOESM4_ESM.xlsx`, sheet "Fig. 4e" (sha256 74410c19…) | 195 windows, all 105 kb and autosomal. Left and right coordinate blocks are identical. GEO metadata state mm10. |
| Gene-dense windows | `MOESM5`, "Extended Data Fig. 7e" | 261 windows of 100 kb (66 contiguous blocks). |
| Lab domains | `/data2/rs_256/hic/cool/exploratory/megaenhancer_report/results/enh_domains_mega.bed` | sha256 1873006e…, the same file Astra pinned. |
| Masks | `repos/mariner_hi-c/abc/reference/mm10_merged_blacklist.bed` (3,581 intervals, 240 Mb), `repos/mariner_hi-c/tads/cre_artifact_blacklist.bed`, ENCODE `mm10-blacklist.v2.bed` | Hashes are in [windows.log](logs/windows.log). |

## What I computed

For bins i and j on different autosomes a and b, with counts C (raw, or ICE-balanced c·wᵢ·wⱼ), f is the fraction of each 100 kb bin covered by the union of panel windows:

* O = Σ C·fᵢ·fⱼ over ordered trans pairs.
* M = Σ_{a≠b} (Σ_{i∈a} fᵢ Rᵢᵇ)(Σ_{j∈b} fⱼ Rⱼᵃ)/T_ab, where Rᵢᵇ is bin i's trans total with valid bins on chromosome b. This expectation preserves each bin's trans total with each partner chromosome.
* U, a uniform expectation within each chromosome pair.
* A global-marginal alternative, Eᵢⱼ = RᵢRⱼ/S, which does not condition on chromosome pairs.

Preference is O/M. I took one log2 value per library and fitted Welch–Satterthwaite t intervals with 3 libraries per group. The interaction is a four-group contrast. I also enumerated all 20 within-age genotype allocations.

* Mask, built from the stated description: autosomal full-length bins with finite weight within fivefold of each library's autosomal median, intersected across the 12 libraries (23,261 bins), then excluding bins that overlap the merged blacklist or the Cre regions. This gives **19,606 bins**, the same as Astra's.
* Enhancer panel: all 195 windows give **388 touched bins, 350 usable, 18.355 of 20.475 Mb**. Gene-dense panel: 238 of 261 bins, 23.8 of 26.1 Mb. All match `trans.md`.
* The pixel reader was cross-checked against `cooler.Cooler.matrix` (lab `cooler` env) on 5 chromosome pairs in two libraries, for block totals, row marginals and O. The worst relative difference was 2.2 × 10⁻¹⁵ ([log](logs/verify_cooler.log)).

## Results

### Reproduction (balanced, primary mask, 195 windows)

| Contrast | Geometric mean before → after | Audit | Astra (trans.md) |
|---|---|---|---|
| P13 mutant vs control | 1.570 → 1.469 | −6.42% [−11.99, −0.50] | −6.42% [−11.99, −0.50] |
| Adult mutant vs control | 2.425 → 2.264 | −6.62% [−10.24, −2.86] | −6.62% [−10.24, −2.86] |
| Controls, adult vs P13 | 1.570 → 2.425 | +54.47% [+45.29, +64.23] | +54.47% [+45.29, +64.23] |
| Mutants, adult vs P13 | 1.469 → 2.264 | +54.13% [+47.60, +60.96] | +54.13% [+47.60, +60.96] |
| Interaction | — | −0.22% [−6.05, +5.98] | −0.22% [−6.05, +5.98] |

* The adult control M1 raw example also matches: O 46,009.57, U 7,192.34, M 19,732.36, preference 2.332, uniform 6.397.
* The within-age allocation fraction is 2/20 = 0.10 at both ages, the smallest possible.

Sources: [contrasts](results/contrasts.tsv) · [per-library quantities](results/library_quantities.tsv) · [comparison with Astra](results/compare_astra_libraries.tsv) and its [log](logs/compare_astra.log).

### Sensitivity of the genotype offset (P13 / adult, % change, 95% interval)

| Variant | P13 | Adult |
|---|---|---|
| ENCODE v2 + Cre mask (19,716 bins) | −6.44 [−12.03, −0.49] | −6.66 [−10.29, −2.89] |
| Cre mask only (23,135 bins; all 388 enhancer bins) | −6.84 [−12.37, −0.96] | −6.76 [−10.61, −2.75] |
| 177 windows not touching the blacklist | −6.50 [−12.16, −0.47] | −6.78 [−10.51, −2.89] |
| Global-marginal expectation instead of per-chromosome-pair | −6.67 [−12.48, −0.47] | −7.53 [−11.55, −3.33] |
| **Raw counts** | **−6.22 [−15.32, +3.87]** | −6.06 [−11.09, −0.74] |
| Lab's 171 domains | −5.24 [−10.93, +0.81] | −5.50 [−9.87, −0.92] |
| Leave one library out (range of point estimates) | −7.62 to −4.87 | −7.61 to −6.01 |
| Leave one chromosome out (range) | −6.69 to −6.21 | −6.99 to −6.29 |
| Adjusted for library trans fraction (exploratory OLS, 3 residual df) | −6.99 | −6.55 |

**Developmental change (controls / mutants, adult vs P13), same variants.** The intervals are in [contrasts.tsv](results/contrasts.tsv).

| Variant | Controls | Mutants |
|---|---|---|
| Primary | +54.47% | +54.13% |
| ENCODE v2 + Cre mask | +54.69% | +54.32% |
| Cre mask only | +59.15% | +59.29% |
| 177 clean windows | +54.43% | +53.97% |
| Global-marginal expectation | +59.15% | +57.68% |
| Raw counts | +52.75% | +53.02% |
| Lab domains | +47.79% | +47.39% |

The interaction stays between −0.92% and +0.17% in these variants.

* **Depth.** Adult ctrl M2 and M3 downsampled to M1 depth change preference from 2.3739 to 2.3727 and from 2.4450 to 2.4442 (under 0.06%).
* **Genotype labels.** All six mutant Hi-C libraries carry Math1-Cre chimeric contacts: 120–135 adult and 461–492 P13 pairs between the Atoh1 enhancer bins (chr6:64.725–64.735 Mb) and the insertion site (chr8:49.66–49.835 Mb). All six controls have 0.
* **Bap1 deletion.** Two 5 kb bins overlap the floxed exons 6–12. Their mean relative coverage separates the genotypes within each age:

  | Age | Mutants | Controls |
  |---|---|---|
  | Adult | 0.62–0.63 | 0.75–0.86 |
  | P13 | 0.68–0.79 | 0.82–1.02 |

  The first bin alone also separates them (mutants 0.80–0.92, controls 1.01–1.19). The second bin alone does not: adult ctrl_M1 and mut_M2 tie at 0.446 ([log](logs/bap1_hic_genotype.log)). The labels are consistent with the records. The Cre chimeras show Cre carriage, not Bap1 deletion itself; the coverage over the floxed span is the evidence for deletion. No control carries Cre.

Sources: [leave-one-out](results/leave_one_library_out.tsv) · [chromosome omission](results/chromosome_omission.tsv) · [library quality](results/library_quality.tsv).

### Context that `trans.md` does not report (present in Astra's own effects table)

* **Gene-dense self-preference does not fall.** P13 +7.84% [−0.60, +17.00]; adult +2.99% [−0.44, +6.54].
* **Gene-dense self-preference does not strengthen with age.** Controls −3.55% [−8.91, +2.13].
* **Enhancer-to-gene cross-preference falls.** P13 −6.43% [−8.60, −4.20]; adult −3.52% [−4.49, −2.53]. The developmental interaction is +3.11% [+0.94, +5.33].
* The enhancer and gene panels share no usable bins.

The offset is therefore not a uniform loss of A–A trans clustering. It concerns contacts that involve enhancer-dense windows.

### Confounds of the developmental contrast

* **Sex (new, inferred from coverage, not confirmed in records).** I found no record of Hi-C animal sex in the Hi-C methods or in `memory/pi_notes.md`. From cis chrX coverage and chrY contacts ([log](logs/sex_check.log)), all six adult libraries are male (chrY 333–414 contacts per million; X/chr19 per-bin ratio 0.40–0.44). Five of six P13 libraries are female (chrY 1–3.5 per million; X ratio 0.63–0.78). P13_mut_M3 is male. Age is therefore confounded with sex as well as with Hi-C batch. Dropping P13_mut_M3 gives a P13 genotype effect of −7.22%, so the sex imbalance does not create the P13 offset.
* **Library trans fraction.** The fraction of contacts that are valid autosomal trans is 0.145–0.181 at P13 and 0.103–0.120 in adults. Genotypes are balanced within age (P13 0.167 vs 0.162; adult 0.112 vs 0.112).
* **Dilution scenario (not a bound).** Assume adult libraries have no random-ligation trans contacts, that the true trans fraction is the same at both ages, and that all the extra P13 trans is random ligation with preference 1. The enhancer-dense strengthening would then fall from +54.5% to +30.8% in controls and from +54.1% to +34.8% in mutants ([log](logs/dilution.log)). The direction and the near-equality of the two genotypes survive.
* The same scenario implies that gene-dense self-preference falls by 26.9% (controls) and 29.1% (mutants) with age, against −3.5% and −7.9% observed. The scenario is therefore extreme. The truth probably lies between it and the observed values. The +54% magnitude is still not a clean biological estimate, because age, batch, sex and trans fraction cannot be separated.

## Limitations

* There are three libraries per group. Welch intervals with 2.6–3.5 df are model-based. The allocation test cannot go below 0.10.
* The reproduction shares Astra's inputs. It verifies the calculation, the masks and the windows. It cannot add biological replication.
* The preference estimand conditions on per-bin, per-chromosome trans totals. Those totals include contacts with the panel windows themselves (350 of 19,606 bins). I did not compute a version that excludes them.
* I did not test whether trans-fraction differences between P13 and adult libraries are technical or biological. The bound above assumes the extreme technical case.
* Per-library intermediate arrays (about 150 MB) remain in `work/scratch/opus_audit/astra_trans/counts/` and are not in the research record.

## Proposed corrections and register entries (for primary Opus to apply)

1. **minor.** In the 100 kb paragraph of `trans.md`, after "The adult preference result also holds for raw contacts (−6.06% [−11.09, −0.74])", add: "At P13 the raw-count estimate is −6.22% [−15.32, +3.87]; the interval includes zero." The P13 effect should be described as resting on balanced maps and n = 3, with the minimum allocation fraction of 0.10.
2. **minor.** Qualify "+54.47% vs +54.13%" as a comparison between Hi-C series that also differ in sex (inferred from coverage) and in trans fraction:
   * sex: adult 6/6 male; P13 5/6 female, with P13_mut_M3 the only male;
   * trans fraction: P13 0.145–0.181 vs adult 0.103–0.120.

   Under an extreme random-ligation scenario the strengthening is +31% (controls) and +35% (mutants). That same scenario would require gene-dense preference to fall by about 27%. "A uniform delay of this specific process is poorly supported" stays reasonable as a statement about the equal genotype trajectories. It is not a statement about absolute developmental magnitude.
3. **note.** Report the gene-dense self-preference results next to the enhancer result: P13 +7.84% [−0.60, +17.00]; adult +2.99% [−0.44, +6.54]; no developmental strengthening. Also report the enhancer–gene cross-preference: −6.43% and −3.52%, interaction +3.11% [+0.94, +5.33]. The Bap1 offset concerns contacts involving enhancer-dense windows, not all A–A trans clustering.
4. **note.** The window definition is as documented: all 195 windows, with the bin mask removing blacklisted bins. `enh_merged.tsv`, which lists the 177 blacklist-clean windows, is not the set behind `lab100`. Using it changes the estimates by at most 0.16 points.
5. **note (checked).** Hi-C genotype labels are consistent with the coverage over the floxed span: the two-bin mean separates genotypes within each age. The Cre-transgene chimeras occur in 6/6 mutants and 0/6 controls, so the Hi-C controls do not carry Cre.

Proposed `hypotheses.md` line: "Audit (Opus astra_trans, Dec 19 20:10 UTC): 100 kb enhancer-dense trans preference contrasts reproduced exactly by an independent implementation. The offset is robust to mask, windows, expectation model and depth. The P13 raw-count interval includes zero. The developmental contrast is confounded with batch, coverage-inferred sex (adult 6/6 male, P13 5/6 female) and trans fraction; under an extreme random-ligation scenario it is about +31% and +35% rather than +54%. [README](../reviews/opus_audit/astra_trans/README.md)."

## Reproduce

```bash
cd /data2/codex/research/reviews/opus_audit/astra_trans
P=/data2/codex/work/environments/astra/bin/python
S=/data2/codex/work/scratch/opus_audit/astra_trans/counts
$P -I code/windows.py results
# one invocation per library subset (multiprocessing is unavailable: /dev/shm is read-only)
$P -I code/counts.py results/windows.tsv $S 3 <comma-separated library names>   # see logs/counts_part*.log
$P -I code/effects.py $S results
conda run --prefix /home/ubuntu/miniconda3/envs/cooler python -I code/verify_cooler.py $S
conda run --prefix /home/ubuntu/miniconda3/envs/cooler python -I code/bap1_hic_genotype.py
$P -I code/sex_check.py; $P -I code/dilution.py; $P -I code/compare_astra.py
```

Failed attempts are kept: [Pool on read-only /dev/shm](logs/counts_attempt1_failed_pool.log) and [cooler import on read-only /dev/shm](logs/verify_cooler_attempt1_failed_shm.log). Neither affected any number.
