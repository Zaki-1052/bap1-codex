# Review - Opus Audit - Factcheck - Verify - Overview

Source file: research/reviews/opus_audit/factcheck/verify/README.md
# Adversarial verification of the factcheck unit

Delegate of primary Opus (Opus 5.5 subagent), December 19, 2026, 19:30–19:45 UTC. I wrote only in this folder and in `work/scratch/opus_audit/factcheck_verify/`, which stayed unused. I sent no messages, ran no web queries and started no background processes.

## Question

The factcheck auditor ([../README.md](../README.md)) reported one major and eight minor defects (FC1–FC9) in `OPUS_REPORT.md` and its companion records. Do they survive an attempt to refute them? I also recomputed six of its key numbers by my own route.

## Inputs (read only)

- Documents:
  - `/data2/codex/research/OPUS_REPORT.md`, md5 48178eef…, the same as the auditor's frozen copy. Line numbers refer to it.
  - `/data2/codex/research/investigations/ub_composition/README.md` (5f1544c4…, unchanged) and `REPRODUCE.md` (62774124…, unchanged).
  - `/data2/codex/research/OPUS_HANDOFF.md` and `/data2/codex/research/memory/hypotheses.md`, both changed since the freeze by audit additions.
  - `/data2/codex/research/reviews/opus_fable/README.md` and `/data2/codex/research/literature/opus_novelty.md`.
- Count tables written by the delegates. **Every recomputation below starts from these tables, not from fragment files.**
  - `.../ub_composition/other_assays/results/counts_H3K27me3_{P12,adult}_pairs.tsv`
  - `.../ub_composition/sensitivity/results/counts/lab_SRR*.tsv.gz` and `territory.tsv`
  - `.../temporal_order/results/{peak_counts.tsv.gz,libraries.tsv,element_effects.tsv.gz}`
- Result tables: `.../ub_composition/results/{hox_snr_check,igg_class_shares,igg_background_sweep,counts_H2AK119ubLate_territory}.tsv`, `.../lab_trace/results/date_effects.tsv`, `.../other_assays/results/key_numbers.tsv` and `.../esc_control/results/pair_effects.tsv`.
- Metadata: `/data2/codex/research/investigations/fragments/results/public_metadata.tsv` (collection date, sex, age and birth date).
- Other sources:
  - `/data2/codex/research/investigations/polycomb/README.md` and `/data2/codex/research/manifests/*.tsv`;
  - the git history of `/data2/codex/research` (d125803 to 9f8c747);
  - the literature agent's full-text copies in `/data2/codex/work/scratch/claude-1000/.../scratchpad/lit/`.

## Method

Each check is a script in [code/](code/) with its command and UTC log in [logs/](logs/). Run them from this folder with `/data2/codex/work/environments/astra/bin/python -B`.

| Script | Checks | Output |
|---|---|---|
| [v_fc1_p12_me3.py](code/v_fc1_p12_me3.py) | FC1: class shares by pair from raw unique counts, and control enrichment over territory | [v_fc1_p12_me3.tsv](v_fc1_p12_me3.tsv), [log](logs/v_fc1_p12_me3.log) |
| [v_fc2_panelB.py](code/v_fc2_panelB.py) | FC2: own decoding of the bin codes, the panel B set against the unmarked-only set, and the composition of control fragments | [effects](v_fc2_panelB_effects.tsv), [composition](v_fc2_panelB_composition.tsv), [log](logs/v_fc2_panelB.log) |
| [v_fc3_panelD.py](code/v_fc3_panelD.py) | FC3: own replica of panel D, three variants, and per-ub-date curves under each level split | [variants](v_fc3_panelD.tsv), [by date](v_fc3_panelD_by_date.tsv), [log](logs/v_fc3_panelD.log) |
| [v_fc4_rounding.py](code/v_fc4_rounding.py) | FC4 and FC8: each source value read or recomputed | [v_fc4_rounding.tsv](v_fc4_rounding.tsv), [log](logs/v_fc4_rounding.log) |
| [v_process_checks.py](code/v_process_checks.py) | FC5, FC6, FC7, FC9: advice-log rows, register withdrawals, `[F]` tags and XML copies, git diff, delegated folders, polycomb counts, IgG sweep bound, README and manifest lines | [log](logs/v_process_checks.log) |
| [v_links_counts.py](code/v_links_counts.py) | Own link check and recount of factcheck.tsv | [log](logs/v_links_counts.log) |

Every run, including reruns, is in the same log.
- Only the first `v_fc4_rounding.py` run gave wrong output. It selected both `share_rnorm` and `lab_rnorm` rows, and it looked for the ESC mark under the wrong label (the table uses `tri`). I fixed and reran it, then extended it with a depth-plus-offset route.
- The other reruns added checks and did not fix errors:
  - `v_fc1` added an enrichment block;
  - `v_fc3` added slope lines;
  - `v_process_checks` evaluated the sweep up to the mutant bound.

## Verdicts

| ID | Auditor severity | Verdict | Corrected effect, if different |
|---|---|---|---|
| FC1 | major | **confirmed** | Same numbers. Even 2024-12-06 is only partly weak-IP-like (see below). |
| FC2 | minor | **confirmed** | Same numbers. Only the report's sentence is false; the figure footnote is literally correct. |
| FC3 | minor | **partly confirmed** | The wording defect is real. The ≤0.04 shift is mostly date heterogeneity, not shared animals. The fully held-out curve is +0.066 → +0.443, against +0.076 → +0.456 published. The slope (decile 10 − decile 1) is 0.376 against 0.380. |
| FC4 | minor | **partly confirmed** | Six double-roundings are confirmed. −0.79 is not a slip: depth plus per-date offset gives −0.788, while lab_trace's track route gives −0.783. The report mixes routes, since its +0.44 matches neither +0.43 (depth plus offset) nor +0.45 (tracks). Every difference is ≤0.01. |
| FC5 | minor | **confirmed** | — |
| FC6 | minor | **confirmed** | — |
| FC7 | minor | **confirmed, refined** | The admissible bound comes from the mutant (b ≤ 0.608), not the control (0.66). The range tops out near +1.71, not "above +1". |
| FC8 | minor | **partly confirmed** | The numbers are right. The report's argument holds under both calibration variants. Only the word "flat" depends on the variant. |
| FC9 | minor | **confirmed** | The 12:51 Slack correction rests on the advice log only. |

### FC1. P12 H3K27me3 "weak-IP pattern; every bound class falls" (report l.101)

I recomputed every share from `n_*` unique counts over the seven readable classes, as log2 mutant/control within each numbered pair. The results match the auditor to three decimals.

| Pair | quiet | other ub | active | bivalent | H3K27me3-only | four bound classes summed |
|---|---:|---:|---:|---:|---:|---:|
| 2023-08-15_p1 | +0.031 | +0.129 | +0.115 | +0.012 | −0.166 | −0.063 |
| 2023-08-15_p2 | −0.010 | +0.216 | +0.231 | +0.162 | −0.114 | −0.001 |
| 2024-12-06_p3 | +0.423 | +0.213 | +0.255 | −0.501 | −0.629 | −0.370 |
| 2024-12-06_p4 | +0.342 | +0.168 | +0.318 | −0.211 | −0.448 | −0.259 |

- The sentence is false under either reading of "bound class":
  - If it means all four control-peak classes, "other ub" and "active" rise in 4/4 pairs.
  - If it means only H3K27me3-defined classes, bivalent rises in both 2023 pairs.
- The quiet +0.20 is a pooled mean. It comes entirely from 2024-12-06; the 2023 pairs are +0.03 and −0.01.
- I also tested whether the 2024-12-06 pattern is a pure weak-IP pattern. In control libraries, active sites sit at 1.1–1.3× territory and other control ub peaks at 1.5–1.7×. A uniformly weaker mutant IP would pull both toward 1, so their shares would fall. Instead they rise in all four pairs, including 2024-12-06 (+0.21/+0.17 and +0.26/+0.32). The 2024-12-06 controls are also the more enriched ones: H3K27me3-only domains are 12–13× territory, against 7–9× in 2023.
- The weak-IP signature is therefore confined to one date, and even there it covers only the strongly enriched H3K27me3 classes and quiet chromatin.
- The scaled Hox value (−0.27, 4/4) is unaffected.
- "Major" fits because the error changes an interpretation, though only in a figure caption, not a headline.

### FC2. Panel B (report l.90, l.65, l.113)

**Set definition.** The report says "beyond 5 kb the bins are unmarked chromatin". I decoded the bin codes myself (code = lab + 8·(ovl + 4·(dac + 12·(tierN + 6·tierT)))) and took the class rules from `composition.py`.
- The plotted set is lab ∉ {bivalent, me3_only, unreadable} and ovl ∉ {up, down}.
- Distance is measured only to control H3K27ac peaks.
- So bins more than 5 kb from H3K27ac can still be:
  - "flank": within 5 kb of a control ub, ATAC, H3K4me3 or H3K27me3 peak;
  - "active": an ATAC or H3K4me3 peak;
  - "ub_other".

**Composition, pooling the six control libraries.**
- In the 5–100 kb strata, 35.1–42.1% of control fragments in the panel B set are not unmarked without a DiffBind overlay, across both gene sets.
- Beyond 500 kb this is 11.4% (intergenic) and 21.2% (genic).
- Quiet bins inside DiffBind invariant peaks are under 1%, so the choice of definition does not matter.

**Plotted versus quoted values.** My per-date values match `distance_date_effects.tsv` to 8×10⁻¹⁷.
- Panel B intergenic reads +0.317 (5–10 kb) and −0.235 (>500 kb).
- The text quotes the unmarked-only profile: +0.364 and −0.285. The −0.285 should be written −0.28 (FC4).
- The shape of the gradient is the same in both sets.

**What is false.** The figure footnote ("Bins outside control H3K27me3 and DiffBind ub peaks") is literally accurate. The false statement is the report's "Beyond 5 kb the bins are unmarked chromatin". The `figure_main.py` docstring line "B. Quiet chromatin share change" repeats it in code, not in the rendered figure.

### FC3. Panel D shares a collection date (report l.25)

My replica of the published curve matches `figure_panelD.tsv` to 8×10⁻¹⁷.

**The overlap.** H2AK119ubLateCtrl2 and H3K27acLateCtrl1 share the date 2024-01-03, male sex, age P68 and birth date 2023-10-27. "Same animals" is an inference from this metadata. The ub curve averages all four ub dates, so in one of three level splits (level date 2024-01-03) the ub curve includes the date of the level library. The report's wording, "level and change taken from different collection dates", is therefore inaccurate for the ub curve. The figure note at l.92 correctly limits itself to the H3K27ac change.

**Its effect is small and misattributed by the auditor.**

| Variant | Decile 1 | Decile 10 | Decile 10 − decile 1 |
|---|---:|---:|---:|
| Published | +0.076 | +0.456 | 0.380 |
| Held out: drop the level date from ub only where it coincides (like for like) | +0.066 | +0.443 | 0.376 |
| Disjoint dates (auditor's replacement range) | +0.046 | +0.419 | 0.372 |

- The disjoint variant also removes 2024-01-03 from the two splits in which it shares nothing with the level library.
- That date's gain lies above the mean of the other three dates. Averaged over splits, its decile 1 is +0.17 against a mean of +0.05, and its decile 10 is +0.57 against +0.42. The gap comes mainly from the low 2023-09-27 curve (−0.18 and +0.28). The other two dates sit at +0.20/+0.54 and +0.12/+0.43 ([by-date table](v_fc3_panelD_by_date.tsv)).
- Under the shared split, the 2024-01-03 curve has slope 0.62. That is not the steepest: 2023-09-27 is 0.74.
- So shared animals do not inflate the curve.
  - The 2024-01-03 ub slope exceeds the mean of the other dates by +0.042 in the shared split, against +0.029 and +0.017 in the two non-shared splits.
  - Dropping that date only from the shared split lowers the averaged slope from 0.380 to 0.376.
  - The part attributable to sharing, beyond what the date shows elsewhere, is about 0.002 (+0.019 extra excess, weighted 1/4 × 1/3). This last figure is my hand arithmetic from the logged lines.

**Corrected statement.** "The H3K27ac change is held out from the level library. The ub curve is held out in two of three splits. Holding it out in all three gives +0.07 → +0.44." The auditor's "+0.05 to +0.42" mixes dependence with date heterogeneity.

### FC4. Rounding (minor)

I confirmed every value from its source table. Three I recomputed from raw pair counts: +0.5548, +0.0547 and −0.2848. The others I read directly: −0.7831 (mean of four `lab_rnorm` dates), −0.2047, −0.3548 and −0.4448. Each stated value is off by 0.005–0.007.

- Six slips fit double rounding: −0.21, −0.36, −0.45, −0.29, +0.56 and +0.06. Each should be one step smaller in magnitude.
- **The DiffBind pair in report l.19 ("+0.44 on the lab scale … −0.79") is an estimator mix, not a double rounding.** There are two routes.
  - Lab_trace's track-based lab scale gives +0.4452 and −0.7831 (lab_trace README l.119 prints +0.445 and −0.783). The fresh reader proposed +0.45 and −0.78.
  - The depth-scale DiffBind values in `results/date_effects.tsv` (+0.7111, −0.5118) plus each date's lab offset (mean −0.2765) give +0.4346 and −0.7883.
  - The report's −0.79 therefore matches the second route and its +0.44 matches neither (+0.43 or +0.45).
  - Use one route throughout; I recommend the track route, +0.45 and −0.78.
  - The auditor's correction to −0.78 alone, keeping +0.44, would leave the pair inconsistent.

### FC5. Advice-log count and withdrawn list

- The advice log has 8 numbered rows and the handoff says "eight consultations". The report's list (l.198) enumerates seven occasions and omits #8, on the O5 IgG results.
- These register entries exist and are attributed to Fable but are missing from the report's list of withdrawals:
  - 13:51: withdrawn "H3K27me3 clearly falls/relocates from Polycomb domains";
  - 14:31 (consultation 8): the IgG "early Bap1 experiment" assumption, "whether unmarked reads are signal or background decides it" and "an IgG control would settle it".
- The −0.57 row was moved out of the comparator table and reframed at l.60, not withdrawn as a statement. Listing it as a withdrawal is optional.

### FC6. Process statements

- **"15 of them in full".** The novelty note tags 10 distinct sources [F] (Lovén, Egan, Reske, Parmar, Fursova, Conway, Campagne, Wang, Kolovos, Kang). The script's regex also returns "Oocytes" and "The"; these are the headings for Kang and Parmar, so the count stays 10. The agent's scratch holds 10 full-text XML copies. A csaw page read as a WebFetch summary could make 11. No source supports 15.
- **"Memory files unchanged".** `git diff --stat d125803 9f8c747` shows `memory/hypotheses.md` +120, `memory/opus_instructions.md` new (+17) and `literature/README.md` +2.
- **"Eleven agents' folders".** Seven delegated folders are under ub_composition: esc_control, lab_trace, other_assays, sensitivity, specific, spike and verify. Three are under reviews: opus_redteam, opus_factcheck and opus_freshread. `compartment/` has no README and holds Opus's own outputs. The eleventh agent, the literature agent, wrote a single file in `literature/`.
- **"1,897 small sub-peak increases".** The polycomb README gives 1,897 significant increases, of which 1,685 stay below the benchmark.

### FC7. Signal-pool range truncated (report l.60)

- The sweep holds the same background fraction b in both genotypes and uses the IgG control shape.
- The admissible b is limited by the **mutant**: intergenic unmarked share over IgG share = 0.6077. The control limit is 0.66.
  - The auditor's factcheck.tsv row already notes the mutant bound of about 0.60.
  - Its JSON finding cites only the 0.66.
- In this equal-fraction, IgG-shape sweep, the domains-minus-quiet contrast is +0.437 at b = 0.50, +0.710 at 0.55, +1.456 at 0.60 and +1.712 at the bound.
- It stays finite because mutant genic unmarked signal stays positive (0.047) when intergenic reaches zero.
- The −0.57 at the other end comes from a different model family: the other_assays signal-fraction diagnostic, with genotype-specific fractions.
- Corrected wording: "from −0.57 (genotype-specific background fractions) to about +1.7 (equal fractions with the IgG shape: +0.44 at b = 0.5, +1.46 at 0.6, +1.71 at the admissible limit b ≈ 0.61)".

### FC8. ESC calibration variant (report l.41)

The numbers are confirmed. Domain shares are −0.582 and −0.355. The input-corrected ChIP-Rx values are −0.123 and +0.227, and fly-only gives −0.431 and −0.081.

This is a qualification, not an error:
- The input-corrected factor is the delegate's stated primary calibration (Astra's `rx_factor`).
- The esc_control README already discloses the fly-only variant (mean −0.26).
- In both pairs and under both variants, the share fall exceeds the calibrated change. The report's point, that a share fall of this size does not show a per-nucleus loss, therefore survives.
- Only "flat" in "flat calibrated levels" depends on the variant: rep1 fly-only is −0.43.
- Proposed fix: name the variant ("input-corrected fly calibration").

### FC9. Investigation README and REPRODUCE

Every item is confirmed:
- README l.4 and REPRODUCE l.2 say "O1–O3", but O4 and O5 exist.
- README l.80 calls r −0.50 for H3K27me1 "absent"; it is an anticorrelation.
- README l.86 says the final handoff "will correct" the 10:53 message. Advice-log row 5 records "Slack correction sent at 12:51". I did not read Slack.
- README l.100 (further test 3) implies that an IgG would measure the amount of background, contrary to the 14:31 revision.
- README l.111 says "H3K27me3 control mark"; it should be H3K27me1.
- No `manifests/*.tsv` mentions the 2023 IgG BigWigs (`IgG_aligned_reads`, `pearson_corr`).

## Independent recomputation of the auditor's key numbers

| Quantity | Auditor | Mine | Agrees |
|---|---|---|---|
| Panel B non-unmarked fraction of control fragments, 5–100 kb | 35–42% | 35.1–42.1% (11.4%/21.2% beyond 500 kb) | yes |
| Panel D ub curve, disjoint dates | +0.05 → +0.42 | +0.046 → +0.419 | yes numerically; the interpretation is revised (FC3) |
| P12 H3K27me3 quiet by pair | +0.03, −0.01, +0.42, +0.34 | +0.031, −0.010, +0.423, +0.342 | yes |
| Statements in factcheck.tsv | 121: 63/17/1/20/13/7 | 121: 63 match, 17 secondary, 1 derived, 20 partly, 13 mismatch, 7 note | yes |
| Relative links | 144/144 resolve | 130 relative links in six documents, 0 missing, 5 external skipped | yes on "none missing"; the scope differs because the auditor also counted named paths in REPRODUCE |
| Rounding source values | seven values | the same seven source values. Six are double roundings. −0.79 reproduces as depth plus offset (−0.788), and the +0.44 in the same pair matches neither route. | partly: values yes; the cause of −0.79 differs |

## What I could not check

- Fragment-level recomputation. I relied on the delegates' count tables.
- The lab tracks and the −0.170/−0.172 averaging rule (FC10, a note).
- Whether the 2024-01-03 libraries come from the same animals, beyond matching metadata.
- The Slack history.
- The RING1B restatement (FC11, pending another unit).
- External papers.

## Proposed register entry (for primary Opus)

> **A-factcheck-verify (19:30–19:45 UTC; adversarial check of already-seen results).** [verify/](../reviews/opus_audit/factcheck/verify/README.md). The P12 H3K27me3 "weak-IP" error (FC1) is confirmed from raw pair counts. Active sites and other ub peaks are enriched in controls yet rise in all four pairs, so even 2024-12-06 is only partly weak-IP-like. The panel B mislabel (35–42% non-unmarked; plotted +0.32/−0.24 against quoted +0.36/−0.28) and six double-rounding slips are confirmed. The lab-scale DiffBind pair (+0.44/−0.79) mixes two estimators (+0.45/−0.78 from the tracks, +0.43/−0.79 from depth plus offset). Panel D shares one date with the level library, but holding it out properly gives +0.07 → +0.44 with an unchanged slope. The auditor's +0.05 → +0.42 mostly reflects dropping a high-gain date. The signal-pool range is bounded by the mutant (b ≤ 0.61) and reaches +1.71. The ESC "flat" wording depends on the variant, but the argument holds under both calibrations. The process-count corrections (eight Fable consultations, 10 full-text sources, 10 folders plus one file) and the README fixes are confirmed.
