# Review - Opus Audit - Docfix - Verify - Overview

Source file: research/reviews/opus_audit/docfix/verify/README.md
# Verification of the docfix pass

Delegate of primary Opus, December 19, 2026, 21:50–22:05 UTC. Read only outside this folder. No figure script was run, because both write in place through absolute paths. Nothing was committed.

**What was checked.** The edits recorded in [../README.md](../README.md), against:
- `OPUS_REPORT.md` as committed in `0de7162` (21:47:45 UTC). Primary committed the docfix files in that commit and corrected the two report lines docfix had flagged. The comparison uses that version, not the earlier one docfix saw. A later commit (`567546c`, 21:57:50 UTC) changed one Hi-C line of the report and none of the checked files; the concordance and factcheck scripts were rerun on that HEAD at about 22:01 UTC with the same results.
- the audit sources each number cites.

## Verdict

All five checks pass. Five small wording problems remain in the ub_composition README; they are listed under check 1. None changes a number.

## 1. README numbers against OPUS_REPORT.md

[code/check_concordance.py](code/check_concordance.py) · [results/concordance.tsv](results/concordance.tsv) · [log](logs/check_concordance.log)

**Agreement.** 53 quantities shared by the two documents were checked as text pairs, and all 53 agree. They cover offsets, gene bodies, active-site gain, deciles, P12 fractions, comparators, H3K27me3 (active sites, domains, region sets), the ESC example, Hox, IgG, the background range, the megabase map, E. coli and RING1B.
- The first run reported two misses. Both were my own pattern encoding (`x` for `×`, `rho` for `ρ`); after the fix there were none.
- The log holds the corrected run only.

**README-only numbers, traced to source:**

| README value | Source | Source value |
|---|---|---|
| control developmental change +1.45 vs +0.82 (H3K27ac); +0.45 vs +0.12 (H2AK119ub) | `fix_rerun/results/heldout_summary_compare.tsv` | 1.4543, 0.8155, 0.4502, 0.1248 |
| P12 H3K27me3 matched −0.53 (2/2) | fix_rerun | −0.531 |
| RING1B matched domains −0.42 (2/3) on the 260810 pairs | fix_rerun | −0.422 [2/3]; this is the three-pair value, not the four-pair −0.415 [3/4] |
| RING1B raw Hox per pair −0.07, −0.69, −1.29; −0.58 | figure table and ring1b_propagation l.161 | match |
| R_quiet 1.04, 0.91, 0.59; 0.70 | ring1b_propagation l.160 | match |
| Ctrl3: class effects move ≤0.03; −0.028 | `leave_ctrl3_out.tsv` | max \|Δ\| 0.0275 |
| Cre regions 7.45 Mb; ≤0.004; −0.243 → −0.264 | upstream | 0.0035 |
| +0.44 at b = 0.5, +1.46 at 0.6 | factcheck/verify | match |
| IgG md5s, byte-identical PI copies | `md5sum` on all five files | match |
| IgG Bap1-intact, female, probably CDH1 colony | igg_new | match |

**Two report lines docfix flagged as stale are now fixed by primary.** These are the "inside the control–control null (±0.37)" sentence and the "all four pairs" Polycomb figure note. Docfix's arithmetic objection was correct:
- ±0.37 is a control-versus-control scaled-Hox value: Ring1Bctrl1 against Ring1Bctrl2, 0.3699 (`ring1b_propagation/results/opus_pair_contrasts.tsv`, `null_ctrl_ctrl` row; the same value is in `code_delegates_2/verify/results/v2_ring1b_pooled.tsv`). I did not reconstruct how ring1b_propagation chose it as the null bound.
- It fits the four-pair −0.34, not the 260810 −0.43.

**Remaining wording issues in `investigations/ub_composition/README.md`:**
1. **Line 51, "to −0.28 beyond 500 kb (panel B)".** −0.28 is the unmarked-only stratum (`sensitivity/results/distance_date_effects.tsv`, `quiet_only_no_diffbind`: +0.364 at 5–10 kb, −0.285 beyond 500 kb). Panel B plots `excl_ctrl_me3_and_diffbind_ub`, which reads +0.317 and −0.235 for intergenic bins. The report keeps these apart (panel B row). Suggested: "to −0.28 beyond 500 kb in unmarked chromatin (sensitivity tables; panel B plots a broader bin set, +0.32 to −0.24)".
2. **Line 129, "Scored against pooled controls, mut1 and mut2 (−0.27, −0.35)".** In `v2_ring1b_pooled.tsv`, −0.27, −0.35 and −0.65 are means of the three per-control contrasts. Against pooled control shares they are −0.30, −0.37 and −0.68. The leave-one-out control values (−0.25, +0.33, −0.12) are against pooled shares of the other two controls. Suggested: "Averaged over the three controls". The same phrase appears in the docfix README (not-done list). The report does not say "pooled".
3. **Line 4, pre-registration.** The README says only "Predictions for O1 were recorded before outcomes". The report also states this for O2, and for O4 and O5 (before computing). This is factcheck row 3, which is located in the report only.
4. **Line 58, "anywhere from −0.28 to +0.65".** The report (line 87) and the audit verifier split this range: −0.28 to +0.38 for methods that do not rely on background bounds, +0.65 only with those unsupported bounds. Suggested: "from −0.28 to +0.38, or +0.65 with background bounds that the audit found unsupported".
5. **Line 27.** It quotes the register sentence as "raw P12 H3K27me3 libraries show the weak-IP pattern; every bound class falls". The register reads "…weak-IP pattern: quiet +0.20, every bound class down". Line 152 has the exact text.

## 2. Factcheck replacements

[code/check_factcheck.py](code/check_factcheck.py) · [results/factcheck_application.tsv](results/factcheck_application.tsv) · [log](logs/check_factcheck.log)

**Rows applying to the README or REPRODUCE.** In the README: 29, 30, 42, 44, 104, 105, 106, 108, 109, 111 and 112, plus row 49, whose text is in the README although its location field names only the report. In REPRODUCE: 105, and 118, which concerns `inputs.tsv`.

**Applied verbatim:** 29, 30, 49, 104, 105 (both files), 108, 109, 111 and 112. The script reports 105-U as absent only because link markup sits inside the sentence; the text "Questions O1–O5 in the [hypothesis register]" is present.

**Applied with later audit values rather than the literal replacement (correct):**

| Row | Factcheck replacement | Applied value | Source of the later value |
|---|---|---|---|
| 42 | "above +1" | "about +1.7" | factcheck/verify FC7: +1.71 at the bound b ≈ 0.61 |
| 106 | 46% / 33% | 45% / 33.5% | fix_rerun: 45.0% / 33.5% |
| 44 | −0.44 | P12 Hox −0.44, inside a reworded sentence | — |
| 118 | new `inputs.tsv` row for the IgG tracks | row added with provenance updated per igg_new (Bap1-intact, female) instead of "provenance unconfirmed" | igg_new |

**Old values.** They survive only where the README labels them as superseded: "not X" phrases in the correction list (46%/33%, +0.155, −0.21, −0.33 to −0.38, −0.29), the superseded-statements table, and the parenthesis "O5 reported 0.95–1.37× without masking".

**Report-only rows.** Row 31 (ESC −0.35) is also reflected. Row 3 is not (see issue 3 above).

## 3. Links

[code/check_links.py](code/check_links.py) · [results/links.tsv](results/links.tsv) · [log](logs/check_links.log)

**Markdown links.** Four files were checked: ub_composition README (91 links), REPRODUCE (12), other_assays README (73, whole file including the unchanged body) and docfix README (23).
- All 196 local links resolve.
- All 6 anchors resolve, including `#closing-audit-corrections-december-19-about-2140-utc` (used twice), `#interpretation-and-limits`, `#superseded-statements-in-delegated-reports`, the hypotheses section anchor and `#reconciled-comparator-range-for-primary`.
- The 3 external DOIs were not fetched.

**Paths named in REPRODUCE's new sections** ([code/check_named_paths.sh](code/check_named_paths.sh), [log](logs/check_named_paths.log)).
- Every path exists: inputs, fix_rerun scripts, md5 lists, the validation table, the six `superseded/` folders with `.halfpair` files, all six `.preaudit` files, the float32 tables and the half-pair folder (32 parquets).
- `jobs_all.txt` equals `jobs.txt` + `jobs2.txt` as sorted multisets (32 lines).
- The half-pair folder's "README" is `README.txt`.

**Docfix's own records.** `docfix/diffs/` holds all 7 diffs, including the README and REPRODUCE diffs. My own copies are in [diffs/](diffs/).

## 4. Figures

[code/check_figure_data.py](code/check_figure_data.py) · [log](logs/check_figure_data.log)

**Render order.** Outputs are dated 21:45:07–21:45:10 UTC; both scripts are 21:45:05. The current PNGs are byte-identical to HEAD `0de7162`. Both PNGs were opened and render without clipping in the edited panels.

**Polycomb figure.**
- Panel C is titled "Adult RING1B (3 260810 pairs, raw shares)". Filled dots and the mean bar are the 260810 pairs; the 260430 pair is drawn as open markers.
- Recomputed from `other_assays/results/unit_effects.tsv` and `hox_pair_effects.tsv`, all six panel C means, minima and maxima match the table (n = 3). Examples: domains −0.2998, Hox −0.6819, ub-up +0.1086.
- The six "Sensitivity:" rows match the 260430 values.
- (3 × mean + 260430) / 4 reproduces every pre-audit four-pair mean to 1e-12.
- The 24 non-RING1B rows are identical to `figure_polycomb_data.tsv.preaudit`.
- `figure_panelD.tsv` is byte-identical to its `.preaudit` copy.

**Main figure, panel B.** Neither the code nor the PDF text (`pdftotext`, [results/ub_composition_main.pdf.txt](results/ub_composition_main.pdf.txt)) contains "quiet" or "unmarked" in panel B's title, axis labels, legend or note. Those words appear only in panel A's class names and panel C's comparator rows.

**Main figure, panel C.**
- The equal-density row reads `v7_density_unit_summary.tsv`: range −0.4066 to −0.2795, dot −0.3455.
- The code checks this range with an assertion.
- The audit verifier's "reconciled comparator range" states the same range.

**Superseded copies.** `figures/superseded/*.preaudit` holds PNG and PDF for both figures. All four are non-empty and differ from the current files (md5). Their PDF text shows the old panel C title, "4 pairs".

**Panel A, not edited.** The legend entry "Lab percentile scale" sits next to one orange control-active dot in the pre-audit render too ([copy](results/superseded_copy_ub_composition_main.preaudit.png)). In the current render the layout shifted slightly and the dot now touches the end of the word "scale". This is cosmetic.

**Pre-audit copies are the previous commit's files.** The md5 of each `figures/superseded/*.preaudit` file equals the md5 of the same figure at commit `f00e3b7`, for all four files.

## 5. Manifests

[code/check_manifests.py](code/check_manifests.py) · [log](logs/check_manifests.log)

**Format.** In `inputs.tsv`, all 145 lines have 7 tab-separated fields, as the header does. In `retained_files.tsv`, all 102 lines have 5. Neither file has CR bytes or empty fields, and both end with a newline.

**Changes against `before/`.**
- `inputs.tsv`: 4 rows appended.
- `retained_files.tsv`: 1 row replaced ("Opus fragment parquets") and 1 appended (the half-pair superseded row).

**Spot checks of row content.**
- IgG md5s.
- Sizes: 2.1 GB full-pair, 1.1 GB half-pair, 2.2 GB of SNP VCFs (13 VCFs plus 13 md5 sidecars).
- 260522 RING1B index 41–44: present only as BigWigs in `/media/rs_256/normalization/`.
- Swap time 21:00:32 UTC, as in `fix_rerun/logs/commands.log`.

Software versions named in REPRODUCE all match: Python 3.12.16, numpy 2.3.5, pandas 2.3.3, pyarrow 20.0.0, scipy 1.18.1, statsmodels 0.15.0, matplotlib 3.11.2, bioframe 0.8.0, pyBigWig 0.3.30, samtools 1.22 and bowtie2 2.5.4. I ran that version check without `MPLCONFIGDIR`, so matplotlib created a temporary cache folder `/data2/codex/work/scratch/matplotlib-8ya4jvtw/`; it was already gone at 22:01 UTC.

## Rerun

From `/data2/codex/research`, with `P=/data2/codex/work/environments/astra/bin/python` and `V=reviews/opus_audit/docfix/verify`:

```bash
$P -I -B $V/code/check_links.py $V/results/links.tsv investigations/ub_composition/README.md investigations/ub_composition/REPRODUCE.md investigations/ub_composition/other_assays/README.md reviews/opus_audit/docfix/README.md
bash $V/code/check_named_paths.sh
$P -I -B $V/code/check_factcheck.py reviews/opus_audit/factcheck/factcheck.tsv investigations/ub_composition/README.md investigations/ub_composition/REPRODUCE.md $V/results/factcheck_application.tsv
$P -I -B $V/code/check_concordance.py investigations/ub_composition/README.md OPUS_REPORT.md $V/results/concordance.tsv
$P -I -B $V/code/check_figure_data.py
$P -I -B $V/code/check_manifests.py manifests/inputs.tsv reviews/opus_audit/docfix/before/inputs.tsv manifests/retained_files.tsv reviews/opus_audit/docfix/before/retained_files.tsv
pdftotext -layout investigations/ub_composition/figures/ub_composition_main.pdf $V/results/ub_composition_main.pdf.txt
```

`results/superseded_copy_*.preaudit.pdf` are copies of the superseded PDFs, made so that `pdftotext` would accept them; their text is in `results/*.preaudit.pdf.txt`.
