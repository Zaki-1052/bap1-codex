# Review - Opus Audit - Docfix - Overview

Source file: research/reviews/opus_audit/docfix/README.md
# docfix: bringing the Opus investigation record in line with the closing audit

Delegate of primary Opus, December 19, 2026, 21:30–21:55 UTC. This is a documentation and figure pass. No analysis was rerun. The only new figure input is the audit verifier's matched-density table, used for panel C's equal-density row.

The numbers come from [OPUS_REPORT.md](../../../OPUS_REPORT.md), which primary Opus had already revised, and from the verified audit units:
- [SUMMARY.md](../SUMMARY.md) and the [register](../README.md);
- [factcheck](../factcheck/factcheck.tsv) and [fix_rerun](../fix_rerun/README.md);
- [me3_matching](../me3_matching/README.md);
- [ring1b_propagation](../ring1b_propagation/README.md), with the [code_delegates_2 verifier](../code_delegates_2/verify/README.md);
- [code_delegates_1](../code_delegates_1/README.md), with its [verifier](../code_delegates_1/verify/README.md);
- [igg_new](../igg_new/README.md), [snp_blocks](../snp_blocks/README.md) and [pi_notes](../../../memory/pi_notes.md).

Pre-edit copies are in [before/](before/), unified diffs of every edit in [diffs/](diffs/), and render logs in [logs/](logs/). The `*_attempts.log` files hold the intermediate renders; `figure_main.log` and `figure_polycomb.log` hold the final renders at 21:45 UTC, which are also copied to `investigations/ub_composition/logs/`.

## Edits

| File | Change |
|---|---|
| [investigations/ub_composition/README.md](../../../investigations/ub_composition/README.md) | **New section.** "Closing-audit corrections" near the top, linking SUMMARY and OPUS_REPORT.<br>**Factcheck replacements.** Applied every replacement located in this README, including rows whose location only contains "U l.": O1–O5 title; P12 fractions sentence; checks-table specificity row; 12:51 Slack correction; further test 3; H3K27me1 superseded row; −0.20 scaled; region-set sentence; background range; P12 Hox −0.44; −0.28 beyond 500 kb; ESC −0.35 with the fly-only variant.<br>**Numbers.** Updated to the audit (table below).<br>**Restatements.** Finding 3 as two partly separable associations. RING1B on the three 260810 pairs: the Hox loss is not supported beyond signal fraction; the gain at H2AK119ub-up sites is robust.<br>**New table rows.** Checks: blind re-derivation, leave-Ctrl3-out, full-pair rebuild, strain background. Superseded statements: other_assays RING1B and H3K27me3, the weak-IP sentence, the lab_trace depth scale, the equal-density range, the "block" and "not established" sentences, sensitivity −0.29, IgG "mut".<br>**Method notes.** Ctrl3 and the unexcluded Cre regions. |
| [investigations/ub_composition/REPRODUCE.md](../../../investigations/ub_composition/REPRODUCE.md) | **Title** changed to O1–O5.<br>**Inputs list** adds the Opus fragment parquets, the adult H3K27me3 parquets, the IgG BigWigs and the panel C table.<br>**Step 3** gives the fixed converter and its run command; `jobs_all.txt` equals `jobs.txt` + `jobs2.txt` (checked by sorted diff).<br>**New section on the full-pair rebuild:** swap at 21:00:32 UTC; half-pair originals in `work/retained/opus/fragments_halfpair_superseded/`; estimator and float32 fixes; the `superseded/` folders; fix_rerun commands; the two fix_rerun checks now expected to differ.<br>**Software versions** rechecked at 21:35 UTC and unchanged: Python packages, plus samtools 1.22 and bowtie2 2.5.4 in mariner_env.<br>**New section on the figure revisions**, with superseded outputs and logs. |
| [investigations/ub_composition/other_assays/README.md](../../../investigations/ub_composition/other_assays/README.md) | Dated correction note added at the top; the body is unchanged.<br>**RING1B:** reported on the 260810 pairs; raw losses follow signal fraction; scaled Hox not supported (mut1/mut2 similar in size to the control scatter, mut3 larger, null of three pairings); ub-up gain robust; ub-down borderline; mut1/mut2 genotype undeterminable.<br>**P12 H3K27me3:** the "weak-IP" sentence is false; it was in the register, not in this README. |
| [manifests/inputs.tsv](../../../manifests/inputs.tsv) | Four rows appended, 7 fields each:<br>- the 2023 cerebellar IgG tracks (paths; md5s; Bap1-intact, female, probably young CDH1-colony libraries);<br>- the PI's byte-identical copies in `repos/new/igv/`;<br>- the Mouse Genomes Project REL-1505 SNP VCFs (EBI URL; the local copy is in scratch, 2.2 GB, not retained);<br>- the lab RING1B analysis set per the PI (260810 pairs, 260430 sensitivity, duplicates unflagged, genotype undeterminable from coverage, unused 260522 BigWigs). |
| [manifests/retained_files.tsv](../../../manifests/retained_files.tsv) | **Updated:** the "Opus fragment parquets" row now says full pairs since the 21:00:32 UTC swap (reruns complete about 21:21), 2.1 GB, the added `tlen_pos` column, the fixed converter and the md5 list.<br>**Appended:** a row for `work/retained/opus/fragments_halfpair_superseded/` (1.1 GB, superseded, kept to reproduce pre-rebuild numbers). 5 fields each. |
| [code/figure_polycomb.py](../../../investigations/ub_composition/code/figure_polycomb.py) | **Panel C (adult RING1B)** shows the three 260810 pairs as filled dots, with the bar at their mean. The 260430 pair appears as open markers and is excluded from the mean.<br>**Assertions:** 3 pairs kept and `260430_p4` dropped; unit and Hox pair names match.<br>**Caption under C:** raw RING1B shares follow a signal-fraction difference between pairs; raw losses should not be read as Bap1 effects; the robust result is the gain at H2AK119ub-up sites after scaling.<br>**Data table:** the 260430 rows are labelled "Sensitivity: …", so rows starting with "C " stay unique for `fix_rerun/verify/code/compare_reported.py`.<br>**Layout:** larger vertical padding; panel F note lowered. Docstring dated. |
| [code/figure_main.py](../../../investigations/ub_composition/code/figure_main.py) | **Panel B:** the note names the bins shown ("outside control H3K27me3 and DiffBind H2AK119ub peaks; includes flank, active and other ub-peak bins") and contains neither "quiet" nor "unmarked". The legend moved to the lower left. The docstring no longer says "quiet".<br>**Panel C, equal-density row:** now reads `code_delegates_1/verify/results/v7_density_unit_summary.tsv`. The bar is the range of decile means (deciles 4–7, 6 splits) over per-bin and per-non-N-base matching with the strict5 and held-out quiet filters: −0.41 to −0.28, asserted at two decimals. The dot is the held-out filter, per non-N base, deciles 4–6 (−0.346). Previously it drew lab_trace's split range (about −0.43 to −0.24, dot −0.355).<br>**Panel C, labels** (beyond the two changes requested): rows follow OPUS_REPORT ("Intergenic unmarked chromatin", "Unmarked gene bodies", "ESC Bap1-KO, all unmarked"). The caption explains both kinds of aqua bar. Panel A's class names are unchanged. |
| Figure outputs and logs | **Regenerated at 21:45 UTC:** `figures/ub_composition_main.{png,pdf}`, `figures/polycomb_classes.{png,pdf}`, `results/figure_polycomb_data.tsv`, `logs/figure_main.log` and `logs/figure_polycomb.log`.<br>**Previous versions:** `figures/superseded/*.preaudit`, `results/superseded/figure_polycomb_data.tsv.preaudit`, `results/superseded/figure_panelD.tsv.preaudit` and `logs/superseded/figure_{main,polycomb}.log.preaudit`. |

## Numbers changed in the ub_composition README

| Quantity | Before | After | Source |
|---|---|---|---|
| P12 share of held-out adult effect (ub / ac) | "about half" (46% / 33% in the register) | 45% / 33.5% | fix_rerun |
| Control developmental change, canonical vs neither (ac; ub) | not stated | +1.45 vs +0.82; +0.45 vs +0.12 (held-out controls) | fix_rerun |
| H3K27ac change by control H3K27ac decile | not stated | −0.12 → −0.42 (decile 9; −0.38 top) | fix_rerun, OPUS_REPORT |
| Panel D like-for-like hold-out | not stated | +0.07 → +0.44 | factcheck panelD_check |
| H3K27ac / H3K27me3 date-paired offsets | +0.16 / +0.24 | +0.152 (−0.046, +0.341, +0.161) / +0.236 (+0.159, +0.379, +0.172) | rederive A2, OPUS_REPORT |
| Gene bodies, depth scale | not stated | median −0.23 (70%), aggregate −0.04 | code_delegates_1 F1 |
| Equal control density comparator | −0.33 to −0.38 | −0.28 to −0.41 | code_delegates_1 verifier |
| Pooled domains minus unmarked | −0.001 | −0.001 (−0.028 without Ctrl3) | leave_ctrl3_out |
| B-compartment matched contrast | +0.21 | +0.21 (+0.11 to +0.21 across quintile conventions) | OPUS_REPORT |
| H3K27me3 at active sites | "+1.14 vs +0.48 … consistent with recruitment" | raw +1.14 vs +0.48; about +0.4 after balance; H3K27ac loss +0.47 to +0.56 at equal H2AK119ub change; two partly separable associations | me3_matching |
| H3K27me3 domain share | −0.24; −0.21 scaled | −0.24 on 3/3 dates (library interval −0.51 to +0.03); −0.20 scaled; −0.24 without the Cre+ pair | D4, factcheck row 29, P3 |
| ESC calibrated example | share −0.58, −0.36 | share −0.58, −0.35; input-corrected −0.12, +0.23; fly-only −0.43, −0.08 | factcheck row 104 |
| IgG enrichment over territory | 0.95–1.37× | 0.94–1.48× after masking artifact pileups | igg_new |
| Background models, signal-pool share | −0.57 to +0.44 | −0.57 to about +1.7 | factcheck row 42, M1 |
| Unmarked chromatin beyond 500 kb | −0.29 | −0.28 (+0.40 to −0.26 unrestricted) | factcheck row 49, D3 |
| RING1B | Hox −0.66 raw, −0.34 scaled, all 4/4; ub-up +0.40 | 260810 pairs: raw Hox −0.68, scaled −0.43 (not supported); ub-up +0.42 (+0.40 all four); ub-down −0.24 borderline | ring1b_propagation, code_delegates_2 verifier, fix_rerun |
| P12 H3K27me3 matched domains minus quiet | −0.54 | −0.53 | fix_rerun |

## Checks after editing

- **Panel D data.** `figure_panelD.tsv` is byte-identical to the pre-edit file (md5 `5e3da10f…`) after the final render.
- **Polycomb figure data.** All 24 non-RING1B rows of `figure_polycomb_data.tsv` are identical to the pre-edit table. The panel C rows are unique by class and reproduce fix_rerun's 260810 values: domains −0.300, active −0.197, quiet +0.204, ub-up +0.109, ub-down −0.469, Hox −0.682. Six "Sensitivity: …" rows hold the 260430 pair.
- **Rendered figures.** I opened both PNGs after the final 21:45 render. The edited panels show no clipping or overlap: main B and C; Polycomb C, F and the footer. Two earlier attempts were rejected: the first main-figure render clipped the panel B note at the right edge, and the first Polycomb render set the panel F note tight under its x-label. Panel A of the main figure was not edited; its legend touches one control-active dot, and I did not compare that with the pre-edit render.
- **fix_rerun guards.** These now differ by design, as stated in REPRODUCE:
  - `compare_outputs.py` "figure_polycomb_data.tsv identical": the table has 36 rows, and panel C holds the 260810 means;
  - the two RING1B rows of `fix_rerun/verify/code/compare_reported.py`, which compare panel C with a four-pair mean. Its uniqueness assertion still holds.

  No other script in `research/` reads `figure_polycomb_data.tsv` (grep). `factcheck/code/build_factcheck.py` only names the file.
- **Links.** All relative links and anchors in the three edited Markdown files and in this README resolve.
- **Manifests.** `inputs.tsv` has 7 tab-separated fields on every row; `retained_files.tsv` has 5.
- **Data files.** The new parquet files carry `ch, left, span, mapq, tlen_pos`; the superseded ones carry `ch, left, span, mapq`.

## Not done, and points for primary Opus

- **temporal_order.** `investigations/temporal_order/` has no README, so none was edited or created.
- **OPUS_REPORT.md is now stale in two places** (outside this delegate's write scope).
  - The Polycomb figure note says "The RING1B panel shows raw shares of all four pairs, including the 260430 pair". The panel now shows the 260810 pairs, with 260430 as open markers outside the mean.
  - Section C says "Scaled Hox (−0.43 on the 260810 pairs) lies inside the control–control null (±0.37)". Numerically, −0.43 lies outside ±0.37. The verifier's own wording, "inside that range", is also loose: −0.27 and −0.35 are below −0.25. The ub_composition README and the other_assays note now say that mut1 and mut2 (−0.27, −0.35 against pooled controls) are of similar size to the leave-one-out control scatter (−0.25, +0.33, −0.12), that mut3 (−0.65) is clearly larger, and that a null of three pairings cannot judge it.
- **Swap time.** The task gave "full-pair since 21:21 UTC". `fix_rerun/logs/commands.log` records the swap at 21:00:32 UTC, and the reruns finished at about 21:21. The manifests and REPRODUCE give both times.
- **Register.** The false "weak-IP" sentence remains in `memory/hypotheses.md` (12:57 entry). The O2/O3 entries still carry pre-rerun values (46%/33%; RING1B −0.60/−0.18; P12 H3K27me3 −0.54/−0.56/−0.50), for which fix_rerun proposes replacements. Memory files are outside this delegate's scope.
- **Not regenerated or edited.**
  - `other_assays/figures/class_shares.png`: its RING1B panel still pools four pairs; only the correction note was added.
  - The `lab_trace/` and `sensitivity/` READMEs keep their superseded statements, which are listed in the parent README's table.
- **Git.** Nothing was committed.
