# Review - Opus Audit - Factcheck - Overview

Source file: research/reviews/opus_audit/factcheck/README.md
# Fact-check of OPUS_REPORT.md and its companion records (audit unit "factcheck")

Delegate of primary Opus, December 19, 2026, 16:13–19:30 UTC (paused about 16:33–19:20). Opus 5.5 subagent. I sent no messages and edited no file outside this folder and `work/scratch/opus_audit/factcheck/`.

## Question

Does every number, range, count and factual claim in [OPUS_REPORT.md](../../../OPUS_REPORT.md) trace to a results file or log, and does it agree with that source? Are the report, the [handoff](../../../OPUS_HANDOFF.md), the [investigation README](../../../investigations/ub_composition/README.md), its [REPRODUCE.md](../../../investigations/ub_composition/REPRODUCE.md) and the [register section](../../../memory/hypotheses.md) consistent with one another? Do the statements withdrawn in the register still appear anywhere, figure labels included? Do the figure source tables match the text?

## Versions audited

Frozen at 16:15:36 UTC at research HEAD `9f8c747` ([frozen_versions.txt](frozen_versions.txt)). Line numbers in [factcheck.tsv](factcheck.tsv) refer to these copies.

| File | md5 at freeze | Changed by 19:21 UTC? |
|---|---|---|
| OPUS_REPORT.md | 48178eef… | no |
| investigations/ub_composition/README.md | 5f1544c4… | no |
| investigations/ub_composition/REPRODUCE.md | 62774124… | no |
| figure_main.py, figure_polycomb.py, both PNGs, figure_panelD.tsv, figure_polycomb_data.tsv | see frozen_versions.txt | no |
| OPUS_HANDOFF.md | 70ac6824… | yes: audit progress and the settle_ctrl3 result were added (16358bb8…) |
| memory/hypotheses.md | 09abd782… | yes: audit entry A1 was appended; the O1–O5 lines are byte-identical |

## Inputs (read only)

- The audited documents above, plus `/data2/codex/research/reviews/opus_fable/README.md`, `/data2/codex/research/reviews/opus_freshread/README.md`, `/data2/codex/research/reviews/opus_redteam/` and `/data2/codex/research/literature/opus_novelty.md`.
- Result tables under `/data2/codex/research/investigations/ub_composition/` (results/, compartment/, lab_trace/, other_assays/, specific/, sensitivity/, esc_control/, spike/) and `/data2/codex/research/investigations/temporal_order/results/`.
- `/data2/codex/research/investigations/fragments/results/public_metadata.tsv` (collection dates, sex, age, birth date).
- `/data2/codex/research/investigations/rna/tables/salmon_adult_adjusted_genes.tsv` and `/data2/codex/research/investigations/polycomb/README.md`.
- `/data2/codex/repos/astra-sources/research/bap1-paper.md` line 499.
- `/data/rs_256/genomewide_plots/` (deepTools matrix headers and md5 of the -ab track copies for libraries 5 and 6).

## Method

1. [code/extract_numbers.py](code/extract_numbers.py) lists every numeric token per line of the four frozen documents, 1,269 tokens in all ([numeric_tokens.tsv](numeric_tokens.tsv)). I used this list as the checklist.
2. [code/recompute.py](code/recompute.py) recomputes 67 groups of stated values directly from the tables they cite, each at the stated precision ([recompute.tsv](recompute.tsv), [log](logs/recompute.log)). The first run stopped on a formatting bug in my own code for a rounding check to tens. The second split two checks whose precision I had set wrongly (comparators, Figure 1M percentages). All three runs are in the same log. The 11 remaining non-matches are all reflected in factcheck.tsv.
3. [code/panelD_check.py](code/panelD_check.py) replicates main-figure panel D. The replica matches `results/figure_panelD.tsv` with a maximum difference of 8×10⁻¹⁷. Two variants test the "different collection dates" wording ([panelD_check.tsv](panelD_check.tsv), [log](logs/panelD_check.log)).
4. [code/panelB_composition.py](code/panelB_composition.py) measures, by distance stratum, how much of the bin set plotted in panel B is unmarked chromatin. It uses the sensitivity delegate's existing territory and per-library count tables ([panelB_composition.tsv](panelB_composition.tsv), [log](logs/panelB_composition.log)).
5. [code/check_links.py](code/check_links.py) resolves every relative link, image and anchor in the report, the handoff, research/README.md, the investigation README, REPRODUCE.md and the Fable log. It also resolves the scripts and paths named in REPRODUCE.md ([links.tsv](links.tsv), [log](logs/check_links.log)).
6. [code/extra_checks.py](code/extra_checks.py) saves the checks I first ran interactively, with their output in [logs/extra_checks.log](logs/extra_checks.log). They cover the offset averaging rule, the power calculation, the Hox genes in RNA, the deepTools matrix labels, the git diff of Astra's records, the full-text source count, Hox against its surround, the P12 H3K27me3 classes, the distance strata and the ESC calibration variants.
   - The script also joins factcheck.tsv to every value-bearing line of the frozen report ([coverage.tsv](coverage.tsv)). It finds 77 such lines. 76 of them have a fact-check row. The remaining one, line 172, is a false positive: its only "value" is the complex name PRC1.1.
   - Manual reading covered the rest: secondary sources, process claims, withdrawn wording, and the titles and footnotes of the rendered PNGs.
7. [code/build_factcheck.py](code/build_factcheck.py) writes [factcheck.tsv](factcheck.tsv) ([log](logs/build_factcheck.log)). It has 121 rows with these columns: statement, location, source, status, severity, note, and exact replacement text for every mismatch or partial match. The status code `no_source` turned out to be unnecessary: every value traced to at least a secondary source except the power calculation, which is marked `derived`.

**Status codes.**
- match: recomputed, or read directly from the cited table.
- match_secondary: stated only in a delegate README or the register, so it was not recomputed.
- partly: the number is correct, but the wording or scope is not.
- mismatch: the stated value disagrees with the source.
- derived: recomputed by me, with no source file.
- note: an observation with no effect on a number.

## Results

**Counts.** There are 121 rows: 63 match, 17 match_secondary, 1 derived, 20 partly, 13 mismatch and 7 note. 76 of the 77 value-bearing report lines are covered; the 77th is a false positive (PRC1.1). All 144 relative links and named paths resolve (149 checked, 5 external links not checked). The one checker flag was a false positive: `align_me3.py` lives in `other_assays/code`. No headline number in the report changes sign, and no finding changes direction. I found no critical defect.

### Reproduced defects

1. **P12 H3K27me3 "weak-IP pattern" (report l.101; register 12:57). Major, because it changes an interpretation.** The text reads "quiet chromatin +0.20 while every bound class falls". In other_assays the bound classes are other control ub peaks, active sites, bivalent sites and H3K27me3-only domains (`summarize_other.py` l.34). Recomputed from `other_assays/results/unit_effects.tsv`:
   - Two of the four bound classes rise in every pair: other control ub peaks +0.13 to +0.22, active sites +0.12 to +0.32.
   - Quiet chromatin rises only on 2024-12-06 (+0.42, +0.34). The 2023-08-15 pairs give +0.03 and −0.01.
   - The bound classes taken together fall −0.37 and −0.26 on 2024-12-06, but −0.06 and −0.00 on 2023-08-15.
   - Domains fall on both dates: −0.17 and −0.11 on 2023-08-15, −0.63 and −0.45 on 2024-12-06.
   - The weak-IP signature therefore belongs to one collection date. The other_assays delegate had warned that the pooled P12 mean is not stable.

   The scaled Hox conclusion is unaffected: −0.27, negative in all 4 pairs. Replacement text is in the TSV.
2. **Panel B label (report l.90; figure text "Bins outside control H3K27me3 and DiffBind ub peaks"). Minor.**
   - The plotted set (`excl_ctrl_me3_and_diffbind_ub`) removes only control H3K27me3 peaks and DiffBind up/down peaks.
   - Distance is measured to control H3K27ac peaks only. Beyond 5 kb from them, 35–42% of control fragments in the 5–100 kb strata and 11–21% beyond 500 kb lie in flank, other control ub-peak, ATAC/H3K4me3 or DiffBind-invariant bins, not unmarked chromatin.
   - Panel B intergenic reads +0.32 (5–10 kb) and −0.24 (>500 kb). The text quotes the unmarked-only profile from the same delegate table: +0.36 and −0.28. The sensitivity README prints −0.29, but its source tables give −0.2848; its other six strata match.
   - The qualitative gradient is the same in both sets.
3. **Panel D "level and change taken from different collection dates" (report l.25). Minor.**
   - The statement is true for the H3K27ac curve.
   - The H2AK119ub curve uses all four ub dates. 2024-01-03 is also an H3K27ac date, with the same sex, age (P68) and birth date, so it is probably the same animals.
   - Dropping that ub pair in the affected split gives +0.07 → +0.44. Using only ub dates that are never H3K27ac dates gives +0.05 → +0.42. The published curve is +0.08 → +0.46.
4. **Rounding errors (minor).** Most come from rounding a delegate README's three-decimal value a second time. Each stated value is followed by the source value and its correct two-decimal form.

   | Location | Stated | Source value | Correct |
   |---|---:|---:|---:|
   | report l.19, lab-scale lost peaks | −0.79 | −0.783 | −0.78 |
   | report l.40, l.116; register 12:45; README l.20, scaled H3K27me3 domain value | −0.21 | −0.2047 | −0.20 |
   | report l.41; register 13:51, ESC H3K27me3 share | −0.36 | −0.3548 | −0.35 |
   | report l.62, P12 Hox | −0.45 | −0.4448 | −0.44 |
   | report l.65, l.113, quiet chromatin beyond 500 kb | −0.29 | −0.2848 | −0.28 |
   | report l.116, H3K27me3 at ub-up sites | +0.56 | +0.5548 | +0.55 |
   | report l.116, H3K27me3 in quiet chromatin | +0.06 | +0.0547 | +0.05 |
5. **Process and record statements (minor).**
   - "Fable 5.2 was consulted seven times": the advice log and the handoff record eight. The list omits #8, on the O5 IgG results.
   - The list of withdrawn statements omits five items: "H3K27me3 clearly falls from Polycomb domains", the IgG "early Bap1 experiment" assumption, the −0.57 comparator row, "whether unmarked reads are signal or background decides it" and "an IgG control would settle it".
   - "15 of them in full": the novelty note tags 10 distinct sources [F].
   - "Astra's ... memory files unchanged": `memory/hypotheses.md` was appended and `memory/opus_instructions.md` added. `literature/README.md` also gained a pointer line.
   - "Eleven agents' folders": there are ten folders. The literature agent's output is one file.
   - "1,897 small sub-peak increases": 1,897 are significant increases, of which 1,685 stay below peak level.
   - Report table l.109 gives −0.170 for 2024-07-25, from the red-team gate. The register and the README give −0.172, from verify_lab_scale.py. The difference is the within-date averaging rule, not the bin set: the gate averages per-library log2 totals, and verify_lab_scale takes log2 of mean totals. The two rules differ only on the 2 v 2 dates, and both give a mean of −0.276.
6. **Investigation README and REPRODUCE (minor).**
   - The superseded table (l.111) says the "H3K27me3 control mark gave −0.29/−0.30". It was H3K27me1.
   - l.86 says "the final handoff message will correct it". The correction was sent at 12:51 UTC.
   - l.80 says the megabase pattern is "absent from" H3K27me1 (r −0.50). That is an anticorrelation, and the report calls it "the opposite way (r −0.60)" on the intergenic map.
   - Further test 3 still implies that an IgG measures the background amount. The 14:31 revision withdrew that.
   - Both documents say O1–O3 but include O4 and O5.
   - The 2023 IgG BigWigs are missing from `manifests/inputs.tsv`.

### Partly correct wording (minor)

- Report l.40: the independent region-set values −0.32, −0.34 and −0.17 are domain-minus-quiet contrasts. Their like-for-like baseline is −0.32, from the adult control peaks in the same check, not the −0.24 share placed beside them. The fresh reader flagged this (item 16) and it was not changed.
- Report l.60: the signal-pool range "−0.57 to +0.44" stops at a background fraction of 0.5. The same sweep reaches +0.71 at 0.55 and +1.46 at 0.60, inside the IgG-shape bound of 0.66. This makes the stated uncertainty larger, not smaller.
- Report l.62: "only HoxA and HoxB still fall" against the ±250 kb surround. HoxA falls on 4/4 dates and HoxB on 3/4. HoxD is 3/4 negative but small (mean −0.06). This bullet also combines two Hox region definitions: GENCODE spans ±10 kb, and H3K27me3 peak bins in 200 kb windows.
- Report l.25: the H3K27ac loss of −0.42 is decile 9. The top decile is −0.38.
- Report l.41: the ESC "calibrated" domain levels of −0.12/+0.23 use the input-corrected spike factor. Fly reads alone give −0.43 and −0.08, a calibrated fall in one pair. The point that a share fall can exceed the per-nucleus change survives (rep2). "Flat" calibrated domains depend on the variant.
- Report l.132: "+0.16 and +0.24" follow the order "H3K27me3 and H3K27ac" but belong to H3K27ac and H3K27me3 respectively.
- Report l.26: "extends 1–2 kb beyond summits". The gain peaks at 1–2 kb and is still +0.38 at 2–3 kb, the edge of the measured window.
- Report l.126: four of the lab's earlier ChromHMM deepTools matrices list only Ctrl/Mut 1–4, not 1–6. Every matrix uses the percentile tracks. The md5 of the -ab/5ab copies for libraries 5 and 6 equals that of the plotted tracks ([log](logs/track_md5_5_6.log)).
- Report l.166: "−0.35 beyond the block" still uses the withdrawn "block" wording.

### Named consistency suspects

| Suspect | Finding |
|---|---|
| −0.170 (report) vs −0.172 (register) | Averaging rule, not bin set. On the 2 v 2 dates, the [red-team gate](../../opus_redteam/code/claim1_gate.py) and lab_trace average per-library log2 totals (−0.1695, −0.2001). `verify_lab_scale.py` and `p99_other_marks.py` take log2 of mean totals (−0.1722, −0.1997/−0.2002). On the 1 v 1 dates they agree. Both give a mean of −0.276 ([log](logs/extra_checks.log) section 1). Use one rule, and −0.172 to match the README. |
| Fable "seven" vs eight | Eight is correct ([fable log](../../opus_fable/README.md) rows 1–8; handoff l.29). |
| 38–50% vs 49–59% vs 25–37% | Four different models, each correct for its own code. 25–37% is Opus's density spline (`logs/map_density_residual.log`, README "a quarter to a third", register 11:24). 28–31% is density alone (red team). 38–50% is density plus the H3K4me3 background proxy (red team, the value in the report). 49–59% adds all marks, low-MAPQ density and readability (register 12:02). Name the model wherever a figure is quoted. |
| Others found | Decile curve: register 10:31 gives +0.06→+0.44 (`level_strata.py`) and the report gives +0.08→+0.46 (panel D). Different estimators. Density matching: register 11:08 gives −0.33 to −0.44 (adds the quiet_all comparison) and the report and register 11:20 give −0.33 to −0.38 (quiet_strict5). H3K27me3 domains: −0.24 as a pair mean vs −0.25 on pooled tracks, both in finding 3. DiffBind ub-up: +0.71 by date in the text vs +0.695 by index pair in the Polycomb figure. |

### Withdrawn statements: do they survive?

| Statement | Report | Investigation README | REPRODUCE | Figures |
|---|---|---|---|---|
| "ESC prediction failed" | only in the withdrawn list | only as withdrawn | absent | absent |
| "moves as a block" | only in the withdrawn list, but "beyond the block" survives at l.166 | only as withdrawn | absent | absent |
| "not the diffuse ESC spread" | only in the withdrawn list | only as withdrawn | absent | absent |
| "lab scale hides the H3K27me3 domain loss" | only in the withdrawn list | absent | absent | absent |
| "matched in quiet chromatin" | only as withdrawn | l.12 cites −0.435 vs −0.436 with the explicit caveat that it adds no evidence about specificity | absent | absent |
| "IgG control would settle it" | absent; next test 2 is correct | partly survives in further test 3 | absent | absent |
| Regional map–RNA association | correctly downgraded | correctly downgraded | absent | absent |
| IgG "early Bap1 experiment" | absent ("provenance unconfirmed") | absent | absent | code docstring says "provenance partly unknown" |

Delegate READMEs are kept as written by design. The README's superseded table omits lab_trace l.308, which says the "moves as a block" summary holds for class averages.

### Figure source tables

- `results/figure_panelD.tsv` reproduces exactly. Its values agree with the text, except the H3K27ac endpoint noted above.
- `results/figure_polycomb_data.tsv` agrees with the text within rounding, except:
  - P12 Hox: −0.4448 in the table, −0.45 in the text;
  - H3K27me3 at ub-up sites and in quiet chromatin: +0.5548 and +0.0547, against +0.56 and +0.06;
  - P12 H3K27me3: the table contradicts "every bound class falls".
- The rendered titles and footnotes of both PNGs match the code. Panel A's "~0.28" is the mean; the per-date range is 0.17–0.44.

### Context from another audit unit (not checked here)

After the freeze, [settle_ctrl3](../settle_ctrl3/README.md) found that two of the four RING1B "mutant" libraries (260810 idx2 and idx4) show no Bap1 deletion. Every RING1B number in the report averages those two libraries in: l.62–63, l.119–120, l.141, l.167, and README l.92. Those numbers are arithmetically correct as stated, but they await restatement by pair under that unit.

## What I could not check

- External DOIs and papers. I did not reopen Fursova, Conway or the novelty-note sources.
- Statements that rest only on delegate READMEs: the red-team, specific, spike, lab_trace and sensitivity narratives, marked match_secondary. Their own tables were spot-checked where cited (claim1_gate_offsets, claim2_decile_effects, claim3_background_model, hox_by_date, distance_summary).
- The 10% between-animal CV behind "11–12 animals per genotype". The sample size reproduces (11.9 per group at 80% power, two-sided α = 0.05, d = 1.2), but the CV itself has no source.
- Whether the lab's 6 v 6 volcano notebooks used these tracks. This remains open, as the report says.

## Proposed corrections

Exact replacement text for every mismatch and partial match is in the `replacement` column of [factcheck.tsv](factcheck.tsv). In priority order:
1. Replace the P12 H3K27me3 sentence in report l.101 and the register's 12:57 wording with the by-date statement.
2. Relabel panel B in the report table and in the figure text. Quote either the plotted set or the unmarked-only profile, not one in place of the other.
3. Correct the rounding errors in item 4 above, and the Fable count and withdrawn list.
4. Fix the README l.111 mark name, the l.86 Slack statement and further test 3. Change "O1–O3" to "O1–O5".
5. Add the 2023 IgG tracks to `manifests/inputs.tsv`.

## Proposed register entry (for primary Opus to integrate)

> **A-factcheck. Do the report's numbers trace to their sources? (16:13–19:30 UTC; checks of already-seen results, not a prospective test.)** [factcheck/](../reviews/opus_audit/factcheck/README.md). 121 statements checked, covering 76 of 77 value-bearing report lines, with 67 value groups recomputed from their tables. No sign or direction changes, and all relative links resolve. One interpretive error: P12 H3K27me3 is not "weak-IP" with "every bound class falling". The quiet rise is confined to 2024-12-06, and active sites and other control ub peaks rise at both dates. Panel B plots a mixed bin set, not unmarked chromatin: 35–42% of control fragments in the 5–100 kb strata are flank, other-ub-peak or ATAC/H3K4me3 bins. Panel D's ub curve shares one collection date with the level-defining H3K27ac library; disjoint dates give +0.05 → +0.42 against +0.08 → +0.46. Seven double-rounding errors (≤0.01 each) and process counts are corrected: Fable eight consultations, 10 full-text sources, ten agent folders. The four "variance explained" figures come from four models.

## Files

[factcheck.tsv](factcheck.tsv) · [coverage.tsv](coverage.tsv) · [recompute.tsv](recompute.tsv) · [panelB_composition.tsv](panelB_composition.tsv) · [panelD_check.tsv](panelD_check.tsv) · [links.tsv](links.tsv) · [numeric_tokens.tsv](numeric_tokens.tsv) · [frozen_versions.txt](frozen_versions.txt) · [code/](code/) · [logs/](logs/)

Rerun from this folder with `P=/data2/codex/work/environments/astra/bin/python`:

```bash
$P -B code/extract_numbers.py /data2/codex/work/scratch/opus_audit/factcheck/frozen numeric_tokens.tsv
$P -B code/recompute.py recompute.tsv
$P -B code/panelB_composition.py panelB_composition.tsv
$P -B code/panelD_check.py panelD_check.tsv
$P -B code/check_links.py links.tsv
$P -B code/build_factcheck.py factcheck.tsv
$P -B code/extra_checks.py /data2/codex/work/scratch/opus_audit/factcheck/frozen factcheck.tsv coverage.tsv
```

The frozen copies used by the first command are in `/data2/codex/work/scratch/opus_audit/factcheck/frozen/`. The live documents have the same md5 for the report, the README and REPRODUCE.
