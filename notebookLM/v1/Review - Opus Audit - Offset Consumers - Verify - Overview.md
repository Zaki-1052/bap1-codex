# Review - Opus Audit - Offset Consumers - Verify - Overview

Source file: research/reviews/opus_audit/offset_consumers/verify/README.md
# Verification of unit `offset_consumers`

An adversarial check of the auditor's findings on which analyses read the lab's percentile-scaled ("rnorm" / plotting) tracks and how much a mutant-only scale factor moves them. Written 20:05 UTC, December 19, 2026. All checks came after the auditor's outcomes were seen. No lab, Astra, Opus or auditor file was edited. Everything new is in this folder.

## Verdicts in brief

| Finding | Auditor severity | Verdict | Corrected severity | One line |
|---|---|---|---|---|
| OC-Q1 ED9c absolute effects | major | **confirmed** | major (direction unchanged) | Reproduced through direct bigWig reads and, separately, through raw fragment counts. Every share-type scale gives H3K27ac about −0.55/−0.67 and H2AK119ub about +0.44/+0.46. Lab scale: −0.370/−0.478 and +0.209/+0.213. |
| OC-Q2 Hi-C Fig 1 dPC1–dK119ub correlation | minor | **partly confirmed** | note | The arithmetic reproduces exactly. The lab's own notebook says `f1_correlations` is a legacy table for dropped panels that "aren't used", so no current claim depends on it. |
| OC-Q4 §96 escaper per-peak signs | minor | **partly confirmed** | note | The counts reproduce exactly (MeCP2-GST 42 → 67/113). No located statement uses per-peak MeCP2-GST or H2AK119ub signs. The stated directions (H3K27ac, H3K27me3, ATAC) are robust. |
| OC-Q5 geography "rise" set | minor | **confirmed** | minor | Membership reproduces (822/2,020 → 954/2,176). Astra's reported "0.406" balanced H2AK119ub increase reads as about 0.605 on the depth scale (same weights). The contrast premise holds. |

Notes OC-Q3, OC-POLY and OC-FIG1 were not re-tested. For OC-MERGED, the merged-pair factors were recomputed. For OC-INV, the invariant rows C09, C21, C23, C24, C30, C49, C51 and C58 were re-read in code but not recomputed.

## Inputs (absolute paths)

- Plotted adult tracks: `/data/rs_256/genomewide_plots/{H2AK119ub,H3K27ac,H3K27me3,ATAC}*.bw`, listed in `/data2/codex/research/manifests/chromatin_tracks.tsv`. P12 H2AK119ub tracks are listed in the same manifest.
- Merged and representative tracks: `/data2/codex/repos/sdsc/bigwigs/*.bw` and `/data2/rs_256/hic/ref_bigwigs/*.bw`.
- Collection dates: `/data2/codex/research/investigations/fragments/results/public_metadata.tsv`.
- Raw fragments (adult public H2AK119ub 6 v 6, H3K27ac 5 v 5): `/data2/codex/work/retained/fragments/SRR371015*.parquet`.
- ED9c loci: `/data2/codex/research/investigations/nuclear/results/etv_ac_loci.tsv.gz`. Astra's site means: `.../site_values.tsv.gz`.
- Hi-C: `/data2/rs_256/hic/cool/paper/Figure1_domain_remodeling/{results/f1_tad_pc1.csv,scripts/fig1_compartment_tad.py,Figure1_compute.ipynb}`, `/data2/rs_256/hic/cool/paper/reference/tads/{tad_signal.py,TAD_master_autosomes.tsv}`.
- §96: `/data2/codex/repos/early-modality/{escapers_FINAL.csv,plots/visualizations/tables/96_escaper_histone_signal.tsv,viz_sections/section_96_escaper_histone_vs_rna.R,html/escaper_go_walkthrough.html}`.
- Geography: `/data2/codex/work/retained/acquisition/{full_panel.parquet,covariates/*.npy}`, `/data2/codex/research/investigations/acquisition/results/covariate_sources.tsv` and `/data2/codex/research/investigations/regulatory_dna/results/{upward_ub_weights.tsv.gz,geography.tsv.gz}`.

## Method and routes

| Script | Route | Same inputs as the auditor? |
|---|---|---|
| [v1_totals.py](code/v1_totals.py) | Autosomal totals of each **original bigWig** via pyBigWig `stats(type='sum', exact=True)`, chr1–19, no mask. Date-paired factors | No. The auditor summed Astra's 50 bp HDF5 repacks |
| [v2_q1_ed9c.py](code/v2_q1_ed9c.py) | ED9c interval means read **directly from the bigWigs**, checked against Astra's `site_values`. Three scales: lab, per-library equal totals, and a date-paired constant on mutants only | No (bigWig route; own totals) |
| [v7_q1_fragments.py](code/v7_q1_fragments.py) | **Raw fragments**: MAPQ ≥ 30 midpoints counted per ED9c interval, CPM per kb. Independent of tracks and of the percentile rule | No (fragment route) |
| [v6_q1_p12ub.py](code/v6_q1_p12ub.py) | The P12 H2AK119ub side statement in Q1 (bigWig route) | No |
| [v3_identity.sh](code/v3_identity.sh), [v3_q2_hic.py](code/v3_q2_hic.py) | Byte comparison of the ref pair. 60 random TAD span sums recomputed from bigWig. Correlation grid | Partly. The correlation uses the same `f1_tad_pc1.csv` |
| [v4_q4_section96.py](code/v4_q4_section96.py) | Escaper peak means re-extracted from the merged bigWigs (1-based to 0-based), checked against the cache | No (bigWig route) |
| [v5_q5_geography.py](code/v5_q5_geography.py) | ub_d rebuilt from Astra's `near` arrays with own totals. Astra's stored balancing weights reused (not refitted) | Partly. Same covariate arrays and weights |

[v8_provenance.sh](code/v8_provenance.sh) ([log](logs/v8_provenance.log)) holds the read-only greps behind the Q2, Q4 and Q5 verdicts and the inventory spot checks. Logs with UTC timestamps and command lines are in [logs/](logs/). Result tables are in [results/](results/). All runs exited 0 on the first attempt except v3, which was first run inline and is now saved as a script with a log.

## Results

### OC-Q1: confirmed (major; directions and set differences unchanged)

**Reproduction.** Interval means read directly from the 22 adult bigWigs match Astra's `site_values` to within 1×10⁻⁶ ([agreement](results/v2_q1_agreement.tsv)). On the lab scale I recover 390/559 and 338/496 negative H3K27ac sites, effects −0.3696 and −0.4782, and H2AK119ub +0.2088 and +0.2130. These are the values in `nuclear/timing.md` line 55.

Effect of removing the scale ([v2](results/v2_q1_ed9c.tsv), [v7](results/v7_q1_fragments.tsv)):

| Scale | H3K27ac loss set | H3K27ac gain set | H2AK119ub loss / gain | Loss − gain (ac / ub) |
|---|---|---|---|---|
| Lab (as reported) | −0.370; 390/559 negative | −0.478; 338/496 | +0.209 / +0.213 | +0.109 / −0.004 |
| Per-library equal totals (auditor's method) | −0.558; 446/559 | −0.667; 376/496 | +0.454 / +0.458 | +0.109 / −0.004 |
| Date-paired constant on mutants (+0.151 / −0.276) | −0.521; 433/559 | −0.630; 371/496 | +0.485 / +0.489 | +0.109 / −0.004 |
| **Raw fragment CPM (independent of tracks)** | **−0.554; 442/559** | **−0.666; 375/496** | **+0.439 / +0.444** | +0.112 / −0.005 |
| Raw fragments, date-paired | −0.523 (pairs −0.37, −0.73, −0.48) | −0.653 (−0.59, −0.80, −0.57) | +0.460 / +0.472 (all 4 pairs positive) | — |

**Reading.**
- Every library-share scale gives a larger H3K27ac loss than the lab scale: 41–51% larger for the loss set and 32–40% for the gain set. The H2AK119ub gain is about 2.1–2.3× the lab-scale value.
- Directions, the ac set difference (+0.109) and the ub set difference (−0.004) do not change.
- The depth-scale H3K27ac loss estimate (−0.558) falls outside Astra's printed interval [−0.467, −0.272].
- The raw-fragment check does not use bigWig totals or the equal-RPKM assumption. It does use a library-share closure (equal autosomal MAPQ ≥ 30 fragment totals). Neither scale is per nucleus.

**Corrections to the auditor's wording.**
1. The auditor's correction rescales each library to equal totals. Its implied factors are the unpaired ones (+0.189 for H3K27ac, −0.245 for H2AK119ub), not the date-paired +0.151 and −0.276 cited beside it. Both versions are in the table above.
2. "Well-established percentile offset" fits H2AK119ub. Its four date pairs are all negative (−0.30, −0.43, −0.17, −0.20), and the within-genotype SD of log2 totals is 0.098. It overstates H3K27ac:
   - the date-paired factors are −0.048, +0.342 and +0.161;
   - the within-genotype SD is 0.183.

   The raw-fragment result makes this moot for the Q1 magnitudes.
3. The P12 H2AK119ub sign flip reproduces ([v6](results/v6_q1_p12ub.tsv): −0.017 → +0.158 and +0.146 → +0.320). It rests on two runs with factors −0.07 and −0.28, and timing.md does not state it.

### OC-Q2: partly confirmed; severity note

- **Identity.** The ref pair is byte-identical to numbered H2AK119ubCtrl4 (2024-07-25) and Mut2 (2024-01-03), and to the sdsc merged files ([log](logs/v3_identity.log)). Its factor from my bigWig totals is −0.15199.
- **Arithmetic.** 60 random TAD span sums recomputed from the bigWigs match `f1_tad_pc1.csv` to within 2×10⁻¹¹ relative ([spot check](results/v3_q2_spotcheck.tsv)).
- **Effect of the factor.** Pearson for dPC1 against dK119ub (span) is −0.1291 at factor 0 and −0.0812 at −0.152. Spearman goes from −0.1848 to −0.1455, and the number of TADs gaining from 1,396 to 1,885. The majority of TADs flips between −0.300 (49.8% gaining) and −0.325 (51.3%) ([grid](results/v3_q2_hic.tsv)).
- **Why only partly confirmed.**
  - A grep of the whole paper tree (all file types) finds the TAD `_span_delta`/`_anchor_delta` columns only in `tad_signal.py`, its two output TSVs, `fig1_compartment_tad.py` and `f1_tad_pc1.csv`. No figure script or plot notebook reads them ([log](logs/v8_provenance.log)).
  - `/data2/rs_256/hic/cool/paper/Figure1_domain_remodeling/Figure1_compute.ipynb` (lines 74–75) states: "The script also still writes legacy tables for dropped panels (`f1_pc1_bins`, `f1_correlations`, `f1_loci`). They aren't used and can be deleted after a run." `f1_correlations.csv` is not on disk.
  - The dPC1–dmark correlations therefore feed no current figure. The auditor's "use in the paper unconfirmed" should read "unused (legacy, per the lab notebook)".
  - Panel D (the TAD volcano) reads only IR and p.adj from `f1_tad_pc1.csv` and is unaffected.
- **Wording error.** The auditor's summary range "Pearson −0.113 to −0.027 across factors 0 to −0.35" is mislabelled. Factor 0 gives −0.129; −0.113 is the value at −0.05.

### OC-Q4: partly confirmed; severity note

- **Reproduction.** Re-extracted peak means match the section 96 cache to within 1×10⁻⁶ for six marks ([agreement](results/v4_q4_agreement.tsv)).
- **Effect of the factor** ([table](results/v4_q4_section96.tsv)):
  - MeCP2-GST, factor −0.211: positive peaks 42 → 67 of 113, mean delta −0.181 → +0.385.
  - H2AK119ub, −0.152: 46 → 53 positive.
  - H3K36me3, −0.192: 26 → 47 positive.
  - Spearman with RNA moves by at most 0.011.
- **Why only partly confirmed.** I searched both copies of `escaper_go_walkthrough.html` and `docs/histones-cpgs.md` for H2AK119ub, K119ub, H3K36me3 and MeCP2 ([log](logs/v8_provenance.log)). I found no statement that uses these signs:
  - The escaper walkthrough (`html/escaper_go_walkthrough.html`) and `docs/histones-cpgs.md` report only the ρ values plus "H3K27me3 decrease, ATAC increase, and H3K27ac increase". Those directions hold on both scales (H3K27ac 112 → 113/113 positive; H3K27me3 24/113 positive on both; ATAC 103 → 101/113).
  - MeCP2 is not in panel 96a (`marks_to_plot`, script line 227).
  - H2AK119ub and H3K36me3 are plotted in 96a against a zero line, but neither majority flips (53/113 and 47/113 positive after removal).

### OC-Q5: confirmed (minor), with one added quantification

- **Reproduction** ([membership](results/v5_q5_membership.tsv)).
  - The rebuilt lab-scale ub_d equals the stored column exactly (max difference 0).
  - Split 11 windows go from 822 to 954 (KR) and 2,020 to 2,176 (Ac); 288 are added and none removed. Across the four splits, 284–294 are added.
  - The lab-scale ub_d of every added window lies between −0.106 and +0.099.
  - Added windows have unweighted adult T of −12.7 to −13.7 (KR) and +5.9 to +6.4 (Ac), the same directions as the retained set.
- **Weighted values** ([weights](results/v5_q5_weighted.tsv)).
  - Astra's stored weights reproduce the reported numbers exactly: T −8.617 and +6.280, ub_d 0.4061 in both arms.
  - Under the same weights, depth-scale ub_d is **0.605 vs 0.605** (difference 0.0003). The "+0.406" in geography.md (line 17 table, line 4 text) therefore reads about 0.605 (+49%) on the depth scale. The groups stay equal. FINDINGS.md does not quote 0.406 for this comparison; its only "0.406" (line 326) is an unrelated Hi-C log odds. FINDINGS line 50 describes the set as "showing a local increase", a lab-scale criterion.
  - The window counts in geography.md line 29 (822 KR, 2,020 Ac) are lab-scale counts.
- **Not refitted.** A refit on depth-scale ub_d would change the weights. The auditor's unweighted proxy (−19.52 → −19.66) reproduces but is not a reported number. Astra's raw-count reselection (−7.46 vs +7.36) supersedes this selection in FINDINGS.

## Independently recomputed key numbers

| Number | Auditor | Mine | Route | Agrees |
|---|---|---|---|---|
| Adult H2AK119ub / H3K27ac / H3K27me3 date-paired factor | −0.276 / +0.151 / +0.237 | −0.2763 / +0.1514 / +0.2368 | bigWig sums | yes |
| ATAC within-genotype SD of log2 totals | 0.069 | 0.0690 | bigWig sums | yes |
| Merged pairs H2AK119ub / MeCP2 / H3K27ac / H3K27me3 / ATAC | −0.152 / −0.211 / −0.089 / −0.008 / +0.036 | identical to 3 decimals | bigWig sums | yes |
| Q1 ED9c H3K27ac negatives and effects | 390→446/559, 338→376/496; −0.370→−0.558, −0.478→−0.667 | identical; raw fragments 442/559, 375/496; −0.554, −0.666 | bigWig + fragments | yes |
| Q1 ED9c H2AK119ub effects | +0.209→+0.454, +0.213→+0.458 | identical; fragments +0.439, +0.444 | bigWig + fragments | yes |
| Q2 span Pearson | −0.129; −0.081 at −0.152 | −0.1291; −0.0812 | same table, sums spot-checked | yes (range label wrong) |
| Q4 MeCP2-GST positive peaks | 42→67/113 | 42→67/113 | bigWig re-extraction | yes |
| Q5 rise windows | 2,842→3,130 | 2,842→3,130 | own totals, same arrays | yes |
| consumers.tsv classes | 73 = 30/24/8/5/5/1 | 30 sensitive, 24 invariant, 8 near-invariant, 5 not-a-consumer, 5 by-design, 1 producer | value_counts | yes |

## Provenance spot checks of the inventory (search unit)

I re-opened eight rows classified invariant, plus one claim:

- **C09** `preprocess_k119ub_bigwig.R:170–184`: the mutant is multiplied by the median of non-zero control gene bodies over the median of non-zero mutant gene bodies.
- **C24** `preprocess_k119ub_anchor_signal.R:160–175`: the same median rescale at loop anchors.
- **C23** `abc/.../preprocess_k119ub_enhancer_signal.R:165–182`: median-ratio normalization across the 8 samples.
- **C21** `k119ub_p12_limma.R:134`: `median_ratio_factors` size factors.
- **C30** S4 `04b_delta_mark_violins_bigwig.py:45–49`: log2(mut/ctrl) centered on a genome-wide random-bin median.
- **C49** `external_contrasts.py:148`: within-library log2 ratio of two site sets.
- **C51** `long_genes/evidence.py`: a contrast of per-gene effects between gene sets. Per-gene absolute effects are sensitive, as the auditor notes.
- **C58** `progression/switching.py:42`: within-library percentile ranks.
- **`anchor_span_signal`** appears under `research/` only in `setup/CONTEXT.source.md` (a copy of CONTEXT.md) and the audit's own files.

All of these support the auditor's classifications. The median-rescaled rows are invariant to the factor, with a "median region unchanged" closure of their own; C30 is near-invariant because of its pseudocount.

## Could not check

- OC-Q3 (§67b), OC-POLY, OC-FIG1 and the 121 files that name tracks but are not individually classified were not re-tested.
- The weighted −8.62/+6.28 estimate was not refitted on depth-scale ub_d. That needs Astra's balancing code to run against Astra's folders.
- Every scale used here closes on library totals (equal track totals or equal fragment totals). None is per nucleus. The raw-fragment check removes dependence on the bigWig totals and the percentile rule, not on the share closure.
- The lab directories the auditor did not search (`/data2/rs_256/workdir` and others) were not searched here either.

## Proposed corrections for primary Opus

1. **OC-Q1.**
   - Keep major.
   - Report the share-scale values with their source: per-library equal totals −0.558/−0.667 and +0.454/+0.458; raw fragments −0.554/−0.666 and +0.439/+0.444.
   - State that the applied correction implies +0.189/−0.245, not +0.151/−0.276.
   - Drop "well-established" for the H3K27ac factor.
2. **OC-Q2.** Downgrade to note and cite `Figure1_compute.ipynb` lines 74–75 (legacy, unused). Fix the Pearson range label (0 → −0.129).
3. **OC-Q4.** Downgrade to note: no located statement uses the per-peak MeCP2-GST, H2AK119ub or H3K36me3 signs. The stated directions are scale-robust.
4. **OC-Q5.**
   - Keep minor.
   - Add that the reported balanced "+0.406" H2AK119ub increase reads about 0.605 on the depth scale under the same weights, with the arms still equal.
   - Add that geography.md line 29's 822/2,020 are lab-scale counts (954/2,176 on the depth scale).

Proposed register line: *offset_consumers verification. Q1 confirmed by raw fragment counts (H3K27ac −0.55/−0.67, H2AK119ub +0.44/+0.44 on the share scale vs −0.37/−0.48 and +0.21/+0.21 on the lab scale); Q5 confirmed (0.406 → 0.605 under the same weights); Q2 and Q4 arithmetic confirmed but no current claim uses them (Q2 table is a legacy output per the lab notebook).*
