# Review - Opus Audit - Hi-C Outside Note - Overview

# W3-15 · Hi-C paper outside Astra's note

Delegate of primary Opus (Claude Opus 5.5), December 19, 2026, 19:30–21:20 UTC. Unit scope from the coverage
matrix (W3-15, low priority): cover the items the lab's own audit
`/data2/rs_256/hic/cool/paper/METHODS_AUDIT_2026-12-19.md` left unchecked (S3 and S5–S9 pileups, FitHiC2 trans
parameters, mapping QC) and independently replay one or two self-association numbers. I did not redo Astra's
Hi-C note (1C, 2E, S1F, loop selection, 4G, S9 Hox permutation labels) or the lab audit's own fixes.
All lab files were read only. Every script, command and log is in this folder.

The advisor tool was rate-limited at my first call and I did not retry. No outside review of these results exists.

## Summary

| # | Severity | Claim affected | Finding |
|---|---|---|---|
| F1 | major | Fig 7C, 7E, 7H; Supp 9D–F; Methods ¶22(i) | The 100 kb FitHiC2 trans calls were made **without bias correction**. The bias file held 1/ICE-weight (median ≈ 286), so FitHiC2's default bounds [0.5, 2] discarded 95% of loci. For trans pairs, FitHiC2 then multiplies (−1)(−1) = 1, which is a plain binomial test on raw counts. With normalized biases, 19–30% of the anchor-pair calls drop out (adult union 568 → 463, P13 union 6,194 → 4,441, Fig 7C set 5,365 → 3,994). Medians and ρ barely move. |
| F2 | major | Fig 7H "369 lost / 115 gained"; Supp 9 adult median Δ | The "net loss" of the adult trans network is inflated by which genotype calls the edges. Of the 484 RING1B⁺ edges, 423 come from control calls (87% weakened) and 179 from cKO calls (39% weakened). With edges chosen in other animals (P13 calls, scored in adult), 56.5% are weakened (58.3% with normalized bias) and the median is −0.27 (lab −0.66). The direction survives. The 76% figure does not. Fig 7C survives the same held-out test (median −0.83, ρ +0.165). |
| F3 | minor (METHODS) | Methods ¶5 | The revised Methods say reads were aligned with **bwa-mem v0.7.17**. The lab's pipeline records say nf-core/hic v2.1.0 with **Bowtie2 v2.5.4**. Mapping QC (fastp, MultiQC, HiC-Pro stats) is not on EC2, so ¶5's trimming and QC statements cannot be verified here. |
| F4 | note (verified) | Fig 4D, 4E | An independent pixel-level replay reproduces all 12 Fig 4D/E log2(cKO/control) values (fixedctrl, adult and P13), plus the 12 own-partition values, to ≤ 0.002 log2. Absolute scores are within 0.4%. The generator of the corner-10 table is not on disk. "Top 10%" is a 9.5% band that omits the top 2.5% of bins. |
| F5 | note | Fig 4B/4D trans dev trajectories; Fig 7C | All six P13 libraries have a higher trans fraction (0.208–0.259) than all six adult libraries (0.148–0.170). Age is confounded with this library property and with sequencing batch. Genotypes within an age match. |
| F6 | note | Supp 9A–C, Methods ¶22(ii) | The 250 kb Hox FitHiC2 runs are configured correctly (biases normalized to mean 1, bounds 0.1–10, 0 loci discarded). The two FitHiC2 analyses in the paper therefore handle bias differently. |

## Inputs

* Lab audit: `/data2/rs_256/hic/cool/paper/METHODS_AUDIT_2026-12-19.md` (second pass covered S3, S5, S6/S8A, S7 and S9A–C. Its remaining "not checked" items were mapping QC ¶5, FitHiC2 trans ¶22(ii) and pileup numbers).
* Methods: `/data2/rs_256/hic/cool/paper/METHODS_hic_analysis.docx` (paragraphs extracted to `/data2/codex/work/scratch/opus_audit/hic_outside_note/methods_paras.txt`; ¶5, ¶6, ¶22 and ¶41 cited below).
* FitHiC2 100 kb runs: `/data2/rs_256/hic/cool/exploratory/polycomb_loops_development/fithic_trans{,_P13}/{ctrl,mut}_100_{bias.gz,frag.gz,out/}`. Generator: `.../scripts/fithic_trans.py` (copied to `paper/Figure7_ring1b/scripts/upstream/`). Edge filter: `paper/Figure7_ring1b/scripts/build_trans_anchors_v2.py`, outputs `paper/Figure7_ring1b/results/trans_v2/`.
* FitHiC2 250 kb runs (S9): `/data2/rs_256/hic/cool/cooltools/mark_saddle/dev_comparison/results/dispersion_vs_compartment/fithic/*/`, generator `paper/Supplementary/S9_polycomb_trans_network/scripts/upstream/fithic_run.py`.
* FitHiC2 code: `/home/ubuntu/miniconda3/envs/cooltools/lib/python3.12/site-packages/fithic/fithic.py` (v2.0.8).
* Coolers: `/data2/rs_256/hic/cool/cooltools/mark_saddle/{adult,P13}/data/coolers/{ctrl,mut}_{25,100}kb.cool` (ICE weights; creation dates June 14–20, 2026) and per-animal 100 kb coolers in `.../dev_comparison/data/replicate_validation/coolers/100kb/`.
* Self-association: `paper/Figure4_development/results/F4DE_mark_selfassoc_dev.csv` ← `mark_saddle/blacklist_masked/{adult,P13}/self_association_scores_25kb_corner10.csv`. Signal tracks are in `mark_saddle/blacklist_masked/{tp}/signal_{mark}_{cond}_25kb.tsv`, and the definition is in `blacklist_masked/{tp}/saddle.py`.
* Panel data: `paper/Figure7_ring1b/results/{F7C_trans_dev.csv, ring1b_circos_edges.csv}`, `S9_trans_dOE_{adultcko,P13cko}.csv`; HOMER PC1 `paper/reference/homer/{adult,P13}_compartments.txt`; RING1B peaks `paper/reference/peaks/consensus/Epi/adult_ctrl_Ring1B.bed`.
* Pipeline records: `/data2/codex/repos/mariner_hi-c/Hi-C_Pipeline.md`, `loops-stats.md`, `/data2/codex/repos/astra-sources/methods/final-hic-methods.md`, `/data2/codex/repos/mariner_hi-c/lab/pipeline-scripts/juicer.sb`; merged `.hic` in `/data2/codex/repos/hic/{250402,250831}/`.

## F1. The 100 kb FitHiC2 trans calls carry no bias correction

**What the lab did.** `fithic_trans.py` writes `bias = 1/weight` for each 100 kb bin, or 1.0 when the ICE weight is NaN. It then runs `fithic -i … -f … -t bias.gz -r 100000 -x All -p 1` without `-tL/-tU`. Methods ¶22(i) describes this as "a bias file equal to the inverse ICE weight". `build_trans_anchors_v2.py` keeps inter-chromosomal pairs at q < 1e-3 with both 100 kb bins in the trans anchor set.

**What FitHiC2 did with it.** Its own logs ([excerpt](results/evidence_fithic_log_excerpt.txt), [table](results/fithic_run_logs.tsv)) report bias quantiles (5th/50th/95th) of 220.6/285.8/335.9 for adult control, 213.7/273.8/320.5 for adult cKO, 225.7/326.3/390.8 for P13 control and 223.9/331.6/397.7 for P13 cKO. They also report "Out of 24639 loci 23512 [adult control; 23,461, 23,521, 23,527 in the others] were discarded with biases not in range [0.5 2]". The loci it kept (1,127/1,178/1,118/1,112) are exactly the NaN-weight bins written as 1.0 ([per-bin table](results/fithic/)). FitHiC2 v2.0.8 sets a discarded bias to −1 (fithic.py lines 823 and 826). The branch at line 1057 that gives p = 1 to discarded loci skips inter-chromosomal pairs. Line 1100 then computes `prior_p = interChrProb*(bias1*bias2)` = interChrProb × (−1)(−1). In effect, the test is `bdtrc(count−1, N_inter, 1/n_nonzero_inter)` on raw counts with no bias term. ([code excerpt](results/evidence_fithic_code_excerpt.txt)).

**Verification of that reading.** `code/fithic_bias_recompute.py` streams the four significance files, which hold every observed pair with the p, q and bias values FitHiC2 used. Recomputing p from count, N_inter and interChrProb with the as-run bias product reproduces the file's p-values for 121,254,047, 114,343,514, 170,848,160 and 170,221,306 inter pairs. The largest relative deviation is 4.8 × 10⁻⁷ (7-digit rounding), and no pair deviates by more than 10⁻⁵. Re-implementing FitHiC2's BH variant (myStats: running maximum of p·n/rank, n = observed inter pairs + possible intra pairs) reproduces the q-values of the significant anchor pairs (max relative deviation 8 × 10⁻⁷). It also gives exactly the lab's anchor-pair call counts, 492, 229, 5,238 and 3,820 (`trans_v2/MANIFEST.csv`).

**Effect of normalizing the bias** (b = (1/w)/mean(1/w) over finite weights, FitHiC2 default bounds [0.5, 2], same counts, prior and BH scheme). [Summary](results/fithic_summary_all.tsv), [all anchor pairs with p/q under both](results/fithic/).

| Run | Anchor-pair calls, as run | Normalized bias | Retained | New | Genome-wide inter calls q < 1e-3, as run → normalized |
|---|---:|---:|---:|---:|---|
| adult control | 492 | 400 (−18.7%) | 400 | 0 | 418,176 → 328,311 (−21%) |
| adult cKO | 229 | 183 (−20.1%) | 181 | 2 | 335,861 → 282,153 (−16%) |
| P13 control | 5,238 | 3,885 (−25.8%) | 3,873 | 12 | 629,728 → 372,312 (−41%) |
| P13 cKO | 3,820 | 2,693 (−29.5%) | 2,681 | 12 | 695,803 → 417,489 (−40%) |

An interOnly-style BH (n = observed inter pairs) gives 412, 189, 3,952 and 2,737. The calls that drop out sit at high-coverage bins. In adult control the median normalized bias product is 1.26 for the 92 lost pairs, 1.18 for the 400 retained and 1.12 for all 50,993 observed anchor pairs.

**Downstream panels** (`code/trans_doe_replay.py`, an h5py re-implementation of `trans_doe_dPC1_panels.py` and `ring1b_circos.py`). The re-implementation reproduces `F7C_trans_dev.csv` (5,365 rows; sorted ΔO/E and ΔPC1 agree to 1.6 × 10⁻¹³), `S9_trans_dOE_adultcko.csv` (568) and `S9_trans_dOE_P13cko.csv` (6,194) exactly, and the 7H counts (484; 369 weakened / 115 strengthened). [Summary](results/trans_doe/trans_doe_summary.tsv), [7H counts](results/trans_doe/fig7h_ring_counts.tsv), [validation](results/trans_doe/validation_F7C.tsv).

| Panel quantity | As published | Normalized-bias edges |
|---|---|---|
| Fig 7C, control dev set: n, median log2(adult/P13), ρ(ΔO/E, ΔPC1) | 5,365, −0.844, +0.144 | 3,994, −0.933, +0.140 |
| Supp 9 adult cKO: n, median log2(cKO/ctrl), fraction < 0, ρ | 568, −0.245, 0.750, +0.251 | 463, −0.278, 0.765, +0.332 |
| Supp 9 P13 cKO: n, median, fraction < 0, ρ | 6,194, −0.199, 0.736, −0.101 | 4,441, −0.200, 0.752, −0.086 |
| Fig 7H RING1B⁺ adult edges: n, weakened/strengthened | 484, 369/115 | 416, 315/101 |

The bias problem changes the edge counts (by more than 20% at P13) but not the direction of any reported median or correlation. The RING1B pileups (7E: n = 4,967 dev, 471 adult, 5,696 P13) use these edge sets and would change in n. I did not rerun the coolpup pileups.

## F2. Which library calls an edge determines much of the reported "loss"

FitHiC2's power rises with trans depth. P13 libraries have 397.6 M (control) and 402.6 M (cKO) inter-chromosomal contacts, against 227.7 M and 209.4 M in adults. Adult control has 9% more than adult cKO. The calls are uncorrected binomial tests on raw counts (F1). An edge called in only one library is therefore more likely to be high in that library by chance. Comparing edges by where they were called (as-run edges; normalized-bias values in the summary file are similar):

| Set | n | median Δ | fraction Δ < 0 |
|---|---:|---:|---:|
| Fig 7C dev, called at P13 only | 4,873 | −0.898 | 0.869 |
| Fig 7C dev, called in adult only | 127 | +0.773 | 0.102 |
| Fig 7C dev, called at both ages | 365 | −0.378 | 0.644 |
| Fig 7C dev, **called in cKO libraries (held-out selection)** | 3,896 | −0.831 | 0.823 (ρ +0.165) |
| Adult cKO vs ctrl, called in ctrl only | 339 | −0.390 | 0.870 |
| Adult cKO vs ctrl, called in cKO only | 76 | +0.190 | 0.303 |
| Adult cKO vs ctrl, called in both | 153 | −0.194 | 0.706 |
| Adult cKO vs ctrl, **called at P13 (held-out)** | 6,193 | −0.123 | 0.602 (ρ +0.234) |
| P13 cKO vs ctrl, called in ctrl only / cKO only / both | 2,374 / 956 / 2,864 | −0.370 / +0.084 / −0.149 | 0.884 / 0.407 / 0.723 |
| P13 cKO vs ctrl, **called in adult (held-out)** | 568 | −0.201 | 0.778 |
| Fig 7H RING1B⁺, edges in the control call set | 423 | 369 weakened / 54 strengthened | 0.872 |
| Fig 7H RING1B⁺, edges in the cKO call set | 179 | 69 / 110 | 0.385 |
| Fig 7H RING1B⁺, **edges called at P13, scored in adult (held-out)** | 5,764 | 3,256 / 2,419 (89 exactly 0); median −0.268 | 0.565 |
| Same, normalized bias | 4,279 | 2,493 / 1,727; median −0.313 | 0.583 |

"Held-out" means the edges were chosen from other animals than those measured. That removes the winner's-curse bias from noise in the measured libraries, but it changes the population. The P13 anchor set differs from the adult one, so the held-out 7H set is not the published network.

**Reading.**
* **Fig 7C** survives this test. The developmental decline at these Polycomb-hub contacts is about −0.83 log2 with edges chosen in the cKO libraries, and ρ(ΔO/E, ΔPC1) = +0.165. Both the published and the held-out sets are dominated by P13 calls (4,873 of the 5,365 published edges are called at P13 only; the cKO call sets are 3,820 at P13 and 229 in adults) because P13 has more trans depth. The panel therefore describes contacts detected at P13. The 127 adult-only contacts rise (+0.77).
* **Fig 7H and the adult S9 genotype panel** overstate the loss. The published union draws on 2.4× more control than cKO calls at RING1B⁺ anchors (423 vs 179). Held-out selection keeps a modest net loss (56.5–58.3% weakened, median −0.27 to −0.31 single-pixel; adult 3×3 median −0.12 to −0.16), but not the 76% (369/484) shown.
* **P13 genotype loss** is robust to held-out selection (−0.20, 78% negative).
* These are sensitivity results, not replacements: the held-out sets change the anchor population. A cleaner test would call edges on a genotype-pooled map, or on one replicate per genotype, and measure Δ in the others.

## F3. Mapping and QC (Methods ¶5–¶6)

* **Aligner.** The revised Methods ¶5 says "each mate was aligned to mm10 with bwa-mem v0.7.17 (Li, 2013) using a two-step ligation-aware strategy". The lab's records disagree. `repos/mariner_hi-c/Hi-C_Pipeline.md` line 126 says "we are running the nextflow pipeline … based on Hic-pro's pipeline. (aligns with bowtie2 …)", and line 149 says "Mapping - results of bowtie2 alignment". `loops-stats.md` line 9 and `astra-sources/methods/final-hic-methods.md` lines 11, 15 and 69 give "nf-core/hic pipeline (v2.1.0) … Bowtie2 (v2.5.4) … `--very-sensitive -L 30 --score-min L,-0.6,-0.2 --end-to-end --reorder`", citing the Nextflow log (revision fe4ac65631). The two-step ligation-aware description matches HiC-Pro's Bowtie2 strategy. Proposed correction: replace bwa-mem v0.7.17 with Bowtie2 v2.5.4 (end-to-end then ligation-site-trimmed re-mapping, as implemented in nf-core/hic v2.1.0), and add Nextflow 25.04.6.
* **QC artifacts are not on EC2.** I found no fastp.sb, nfhic_pipeline.sb, MultiQC report, HiC-Pro stats (mapping, pairing, duplication, valid pairs) or `.mpairstat/.mergestat` files under `/data2/rs_256`, `/media/rs_256`, `/data` (depth ≤ 8) or `/data2/codex/repos` (depth ≤ 7). The fastp parameters in ¶5 (`--trim_front1/2 5 --cut_front --cut_tail --cut_window_size 4 --cut_mean_quality 20 --qualified_quality_phred 20 --unqualified_percent_limit 30 --length_required 20`), the duplicate removal and the "valid-pair yield" QC therefore remain unverified. They probably live on SDSC Expanse (`/expanse/lustre/projects/csd940/ctea/nf-hic/…`).
* **.hic normalizations.** The merged `.hic` copies on EC2 (`repos/hic/{250402,250831}/{ctrl,mut}_merged.hic`; Juicer Tools 2.20.00 header) store only KR vectors (105 and 210 entries) and no statistics attribute ([log](logs/hic_header_attrs.log)). ¶5–¶6 say the `.hic` files carry "KR and SCALE/INTER_SCALE". `loops-stats.md` says juicer pre computed VC, VC_SQRT, GW_SCALE, SCALE and INTER_SCALE, with no KR. `lab/hic-file-auditor/header.md` documents a late-ctrl merged file with VC/VC_SQRT/SCALE only. HiCCUPS ran with default flags (`juicer.sb` line 50: `juicer_tools hiccups "$HIC_FILE" "$OUTPUT_FILE"`) on per-replicate `.hic` files that are not on EC2. Methods should name the normalization HiCCUPS used. I cannot establish it here.
* **Replicate-level library composition** ([table](results/replicate_qc.tsv), from the per-animal 100 kb coolers; each merged cooler holds 0.006–0.021% fewer contacts than the sum of its three replicate coolers, so they are close but not identical builds). P13 libraries hold 555–611 M contacts and adult libraries 385–552 M. Adult control M1 has 385 M, the lowest; the lab's depth diagnostic already covers it. Trans fraction is 0.222/0.242/0.259 for P13 control and 0.248/0.208/0.237 for P13 cKO, against 0.148/0.170/0.160 for adult control and 0.157/0.161/0.159 for adult cKO. The share of cis contacts at ≥ 1 Mb is 0.355–0.414 at P13 and 0.412–0.442 in adults. The genotypes match within each age (F5).

## F4. Independent replay of Fig 4D/4E self-association scores

`code/saddle_replay.py` streams raw pixels with h5py and implements the score from its definition (`blacklist_masked/{tp}/saddle.py`), without the cooler or cooltools APIs:
* signal quantiles: 40 bins over qrange (0.025, 0.975), `np.digitize(right=False)`; top = labels 37–40, bottom = 1–4;
* trans O/E = balanced / (Σbalanced / n_valid_A·n_valid_B) for each chromosome pair;
* long-cis O/E (≥ 3 Mb) uses per-chromosome expected with cooltools' log-smoothing (σ = 0.1), loaded from its source file;
* score = mean O/E over top–top pairs / mean over top–bottom pairs, with zeros included and pair counts computed by convolution of class indicators.

[All 48 comparisons](results/saddle/compare_lab.tsv) · [log](logs/compare_saddle.log).

| Comparison | Cells | max abs. log2 difference | Relative difference in absolute scores |
|---|---:|---:|---|
| adult, 10% corner, vs `self_association_scores_25kb_corner10.csv` (= F4DE) | 12 | 0.0020 | −0.39% to 0.00% |
| P13, 10% corner | 12 | 0.0007 | −0.35% to −0.05% |
| adult, 20% corner, vs `self_association_scores_25kb.csv` | 12 | 0.0014 | −0.21% to +0.11% |

The lab's segment-jackknife SEs are 0.005–0.016 for fixedctrl. For example, adult K119ub trans is +0.2256 (lab) and +0.2251 (replay). Adult K27me3 long-cis is −0.1440 and −0.1430. P13 K119ub trans is +0.1411 and +0.1413. With the 20% corner the replay matches the run log of `saddle.py` itself (adult K119ub trans 2.7407/3.0532, against the log's 2.741/3.053).

Notes.
1. **Provenance gap.** No script on EC2 writes `self_association_scores_25kb_corner10.csv` (July 7). The `saddle.py` beside it is the 20% version, and its `OUT` points to `…/bl_masked_adult`, not that folder. A `corner_pct` option exists only in later dev_comparison scripts. The 0.2–0.4% absolute offset could not be traced.
2. **Definition.** "Top/bottom 10%" means labels 37–40 and 1–4 of 40 quantile bins over the 2.5–97.5% range. The top corner is the 88.0–97.5th percentile band (9,341 of 98,329 non-masked autosomal bins), so it omits the highest 2.5%. Because of ties at zero signal, the bottom corner holds 11,800 bins for adult K119ub control. Methods should say so.
3. **Normalization.** The scores use rank labels from the control track (fixedctrl), so they do not depend on the mutant-library offset of the percentile-normalized tracks (Opus O1).
4. **Replicate support.** The lab's per-animal tables (`dev_comparison/results/replicate_validation/rep_saddle_adult_{25,100}kb_corner10.tsv`; 3 vs 3) support adult K119ub trans (25 kb +0.219, t-test p = 0.034; 100 kb +0.262, p = 0.023) and K27me3 long-cis (100 kb −0.215, p = 3.8 × 10⁻⁵). The figure's error bars are genomic-segment jackknife SEs, which do not reflect animal-to-animal variation.

## F5. Age and trans fraction are confounded

All six P13 libraries have a higher trans fraction than all six adult libraries (above). The ages were also sequenced in different batches (250831 and 250402). The difference may be biological (progenitor-rich P13 cerebellum) or a library property such as more random ligation. The data cannot separate the two. Any adult-versus-P13 comparison of trans quantities inherits this confound: Fig 4B trans saddles, Fig 4D trans trajectories (K119ub 1.77 → 3.61, K27ac 2.87 → 7.21, K27me3 2.15 → 1.38) and Fig 7C. Uniform extra trans background at P13 would pull P13 O/E contrasts toward 1, which works against the 7C decline and the K27me3 trans decline in 4D. It would favor the K119ub and K27ac increases. Genotype comparisons within an age are unaffected (matched fractions).

## F6. The S9 250 kb FitHiC2 runs

`fithic_run.py` normalizes 1/w to mean 1 and runs `-x interOnly -tL 0.1 -tU 10` on pairs with ≥ 2 contacts. Its logs show bias quantiles 0.72–1.21 and "0 [of 9,859] were discarded". Dropping count-1 pairs makes FitHiC2's interChrProb equal to 1/(pairs with ≥ 2 contacts). The null then expects the mean count of retained pairs: 6.76 (adult control) to 9.97 (P13 cKO). The test is conservative, and Methods ¶22(ii) states the ≥ 2 filter. No problem found.

## Proposed corrections

1. **Methods ¶22(i), Fig 7C/7E/7H, Supp 9D–F (F1).** Normalize the 100 kb bias vector to mean 1, as `fithic_run.py` already does, and rerun FitHiC2 or re-filter the significances. Replacement numbers for the current definitions: adult union 568 → 463, P13 union 6,194 → 4,441, Fig 7C n 5,365 → 3,994 (median −0.93, ρ +0.140), 7H 484 → 416 (315/101). Or state that the trans calls are uncorrected binomial tests on raw counts. "A bias file equal to the inverse ICE weight" is misleading as written.
2. **Fig 7H and its legend (F2).** Do not present "369 lost / 115 gained" as the network-level effect without a genotype-neutral edge selection. With edges selected at P13, 56.5–58.3% of RING1B⁺ adult trans contacts weaken (median −0.27 to −0.31). Apply the same caveat to the adult S9 trans genotype median (−0.245 published, −0.12 to −0.16 held-out).
3. **Fig 7C wording (F2, F5).** Keep the panel. State that the edges are mostly P13-detected, because P13 libraries have 1.75× more trans contacts and a higher trans fraction, and that adult-only contacts behave oppositely.
4. **Methods ¶5 (F3).** Replace bwa-mem v0.7.17 with Bowtie2 v2.5.4 via nf-core/hic v2.1.0 (Nextflow 25.04.6, revision fe4ac65631). Verify the fastp flags and QC numbers against the Expanse MultiQC and HiC-Pro stats before submission. Report per-replicate valid pairs, duplication and cis/trans (the trans fractions above are from the binned coolers).
5. **Methods ¶6 and loop calling (F3).** State which normalization HiCCUPS used on the per-replicate `.hic` files, and correct which vectors the `.hic` files carry.
6. **Fig 4D/E (F4).** Commit the generator of `self_association_scores_25kb_corner10.csv`. Define the corner as the 88–97.5th / 2.5–12th percentile bands of 40 quantile bins. Consider showing the animal-level estimates, which exist, alongside the segment jackknife.

## Proposed register entries (for primary Opus)

* **HO1 (major, reproduced).** The 100 kb FitHiC2 trans runs behind Fig 7 and S9D–F discarded 95% of biases (1/w not normalized), so the calls are uncorrected binomial tests. With normalized biases, 19–30% of anchor-pair calls drop out. Medians and ρ are stable. Evidence: `results/fithic_summary_all.tsv`, `results/trans_doe/trans_doe_summary.tsv`.
* **HO2 (major, sensitivity).** The adult "net loss" of RING1B⁺ trans contacts (369/484) reflects selection on control calls. Held-out selection gives 56.5–58.3% weakened. Fig 7C's developmental decline survives held-out selection (−0.83, ρ +0.165). Evidence: `results/trans_doe/fig7h_ring_counts.tsv`.
* **HO3 (minor, documentary).** Methods ¶5 names bwa-mem. Lab pipeline records name Bowtie2 v2.5.4 / nf-core/hic v2.1.0. Hi-C mapping QC is not on EC2.
* **HO4 (note, reproduced).** Fig 4D/E self-association log2 values reproduce to ≤ 0.002 by an independent implementation. The corner-10 generator is missing.
* **HO5 (note).** P13 and adult Hi-C differ in trans fraction (0.21–0.26 vs 0.15–0.17 in every library). This is confounded with age and batch for cross-age trans comparisons.

## Limitations

* I did not rerun FitHiC2. The corrected p-values use the same counts, prior and BH scheme as the as-run files, with normalized biases. Intra-chromosomal p-values stayed as run (almost all were 1 because the biases were discarded). A real rerun would test intra pairs too, which changes the BH ranks slightly. The interOnly-scheme counts bracket this.
* The "held-out" selections change the edge population (other anchors, other animals). They show how much selection can move the medians. They are not corrected estimates.
* I did not replay any coolpup pileup (Fig 5A, 7E/F, S9A), the S3 GO analysis or the S5–S8 panels. The lab's second pass covered those.
* The mapping-QC statements stay unverified because the source files are not on EC2.
* The advisor was unavailable (rate-limited), so these results have had no independent review.

## Files

* `code/fithic_bias_recompute.py`, `code/run_fithic_recompute.sh`: FitHiC2 re-derivation (as run and normalized). Logs are `logs/fithic_recompute.log` (adult control, adult cKO, P13 control) and `logs/fithic_recompute_P13_mut.log`, with the command record in `logs/fithic_recompute.cmd`. Outputs: `results/fithic/{summary,anchor_pairs,bias}_*`, `results/fithic_summary_all.tsv`.
* `code/fithic_log_table.py` → `results/fithic_run_logs.tsv`. Evidence excerpts: `results/evidence_fithic_code_excerpt.txt`, `results/evidence_fithic_log_excerpt.txt`.
* `code/trans_doe_replay.py` → `results/trans_doe/` (log `logs/trans_doe.log`; two failed attempts kept as `logs/trans_doe_attempt{1,2}_failed.log`: a strict PC1 column assertion and a tuple-format bug, both fixed before the reported run).
* `code/saddle_replay.py`, `code/compare_saddle.py` → `results/saddle/` (logs `logs/saddle_replay_{adult,P13,adult_corner20}.log`; the first adult attempt failed on a long-cis pair-count assertion, kept as `logs/saddle_replay_adult_attempt1_failed.log`).
* `code/replicate_qc.py` → `results/replicate_qc.tsv`. `code/hic_header_attrs.py` → `logs/hic_header_attrs.log`.
* `results/MD5SUMS.txt`.

Rerun (about 1.5 h on 2–3 threads): `bash code/run_fithic_recompute.sh`, then `python code/trans_doe_replay.py results/fithic results/trans_doe` with the astra Python. Then run `python -I code/saddle_replay.py {adult,P13} results/saddle [8]` and `python code/compare_saddle.py results/saddle results/saddle/compare_lab.tsv` with the cooltools Python, which supplies numba for the smoothing. Finally run `python code/replicate_qc.py results/replicate_qc.tsv`.
