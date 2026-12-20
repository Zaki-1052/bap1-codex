# Review - Opus Factcheck - Overview

<!-- research/reviews/opus_factcheck/README.md -->
# Fact-check of OPUS_REPORT.md and the ub_composition README

Delegated read-only audit for primary Opus, December 19, 2026, 12:27–12:50 UTC. Opus 5.5 subagent. No messages were sent and no existing file was edited.

**Audited versions.** Research Git HEAD `271bc46`. md5 checksums: `OPUS_REPORT.md` af0f794a4085…, `investigations/ub_composition/README.md` c4dc5f8f7a63…, `OPUS_HANDOFF.md` d4b448e3ee50…. These files were last modified at 12:24:35, 12:24:56 and 12:25:18 UTC, and were unchanged at 12:44. Line numbers below refer to these versions. **R** = OPUS_REPORT.md, **U** = the investigation README, **H** = OPUS_HANDOFF.md.

**Method.** I traced each number to a table, log or delegate README. Where a claim is a simple read or mean, I recomputed it from the table in one inline Python pass at 12:43:
- the seven depth-scale class means, ranges and signs (`results/date_effects.tsv`);
- the lab-scale class means (`results/lab_scale_effects.tsv`);
- the per-mark p99 offsets (`results/p99_other_marks_offsets.tsv`);
- the per-date domains-minus-quiet values and their t interval;
- lab minus share per class in `results/lab_scale_other_marks.tsv`;
- all 16 rows of `specific/results/hox_by_date.tsv`.

46%/33%, the E. coli CI and the territory shares were recomputed separately. I checked links with a short Python script at `/data2/codex/work/scratch/claude-1000/-data2-codex/4632e8ff-15b6-45b6-9a22-f3e59eb1bde7/scratchpad/links.py`, which is disposable. That script is the only other file I wrote. External DOI and URL links were not checked.

## Short list: the most important fixes

1. **The map–RNA covariate description does not match the code (R l.24, U l.25).** The −0.15 (SE 0.04) and −0.33 slopes come from the "full" formula in `code/map_intergenic.py`. That formula is `ub_map + loglen + logbm + log1p(n_ac) + log1p(n_ubup) + adult_ctrl + adult_change + C(chrom)` and has **no term for the gene's own peak changes**. `own_any` appears only in `code/map_rna_adjusted.py`, which fits the whole-quiet map (−0.27/−0.26; −0.25 without own peaks). Either drop "the gene's own peak changes" or rerun both maps with `own_any`.
2. **Mislabelled and mismatched activity-decile ranges.**
   - R table l.58: "+0.06 → +0.74 pooled ratio" is the red team's **H3K27ac density (CPM per kb)** stratifier. Stratified by control H3K27ac CPM, as in panel D, the same pooled-ratio estimator gives +0.13 → +0.51 (`reviews/opus_redteam/results/claim2_decile_effects.tsv`; the red-team text says +0.14).
   - U l.11 says "+0.06 … to +0.44 (panel D)". `results/figure_panelD.tsv` gives +0.076 → +0.456, which is what R uses. The 0.06/0.44 values come from `temporal_order/logs/level_strata.log`, a different estimator.
   - In `figure_main.py` "held-out" applies to the H3K27ac change. The ub effect uses all four ub dates, with the level taken from separate H3K27ac libraries.
3. **The other-mark offsets disagree between documents.** U l.10 gives +0.20/+0.22, the pooled values in `results/lab_scale_other_marks.tsv` (0.204, 0.215). R and H give the date-paired values +0.155/+0.236 (`results/p99_other_marks_offsets.tsv`). The lab-versus-depth table in R (l.75–79) uses the pooled file, so its row differences (+0.19 to +0.21) do not equal the offsets in the preceding sentence. It also drops the register's caveat (12:14 entry) that control peaks and control signal come from the same libraries. In that pooled file, lab minus share is constant for H3K27me3 (0.208–0.217) but not for H3K27ac (0.155 at me3_only to 0.253 at quiet). The pooled H3K27ac rows are therefore not "depth plus one constant". The likely cause is pooling over libraries rather than date-pairing; this was not tested.
4. **Finding 4 and the RING1B row rest on `other_assays/`, which finished after R and U were written and is not committed.** The −0.57 signal-fraction value and RING1B −0.05/−0.34/−0.20/+0.40 trace only to that folder.
   - At 12:28 the adult H3K27me3 alignment was still running and the README held the `ADULT_ME3_*` placeholders.
   - By 12:44 the README (12:42) reads "Status: complete (… 12:45 UTC)". The placeholders are filled and `key_numbers.tsv` was rewritten at 12:40. The −0.57 and RING1B values are unchanged.
   - The README is still untracked in Git, the result tables are uncommitted, and no register entry covers the signal-fraction null, the RING1B scaling or the new adult H3K27me3 result.
   - **The new result bears directly on finding 4, and R and U do not have it.** Adult H3K27me3 falls in its own domains under both nulls: `me3_only − quiet` −0.29 (4/4), signal-to-noise −0.21 (4/4). Its share moves toward other-ub peaks (+0.37), ub-up sites (+0.56) and active sites (+0.64), not into quiet chromatin (+0.06). See `other_assays/README.md` §3.
   - R, U and H need updating. H's 13:30 cutoff note is now moot.
5. **Statements that go beyond the register:**
   - R l.19, "It does not precede the H3K27ac loss." The register (O2) says only that the data give no support for precedence and that two ages in different animals cannot order events. An earlier draft (`9b36a33`) kept the qualifier "at the two measured ages".
   - R l.71, "A specific per-nucleus loss is not established except at … the Hox clusters." Every Hox result is a library share, and the absolute scale is unknown (U l.89). Against the ±250 kb surround, HoxC and HoxD are near zero (`specific/README.md` item 6).
   - R table l.64, "no Hox RNA in either genotype." Hoxc9 and Hoxd11 pass the expression filter (baseMean 7–8, log2FC −0.21/−0.10, padj > 0.9; `investigations/rna/tables/salmon_adult_adjusted_genes.tsv`). Better: "near-zero, unchanged Hox RNA".
   - R l.9, "Most of this comes from gained peaks." The non-circular share is 36–58%. Only the circular DiffBind-up exclusion removes 75–100% (red team, claim 1).
   - R l.8/14, "each mutant library moves by one factor" with a positive H3K27ac shift. This holds for the mean and for two of three H3K27ac dates. On 2024-01-03 the offset is −0.04, and depth-scale H3K27ac at active sites is +0.01 on that date. The red team also flagged "about 0.28 for every mutant library" (R l.71, U l.88) as overstating uniformity: the dates range from −0.17 to −0.44.
   - R l.82 lists "tracks … transcription" under "What survives", but the map–RNA association is exploratory (register, 12:07 and 12:17).
6. **The Figure 1 paragraph (R l.71) states an inference as fact.** lab_trace §5 could not find the 1J/1M notebooks or their inputs. A bigwig source or BAM counts multiplied by the run factors are both possible. "0.16–0.21 on the depth scale" is the `me3_only` (−0.165) and `quiet_genic` (−0.210) class means. lab_trace's own reimplementation of the 1J and 1M region sets on the depth scale gives ratio-of-sums −0.146 and −0.137 for the H3K27me3 sets and **−0.013 for protein-coding genes** (per-region medians about −0.22). The gene-body sentence does not trace to the 1M region set.
7. **Process statements that are inaccurate:**
   - R l.4 says Astra's record, including memory, is "unchanged apart from one pointer line". `git diff --stat d125803 HEAD` shows 67 insertions and no deletions: README +2 and `memory/hypotheses.md` +65. This is a wording slip rather than an undisclosed change, because R's next sentence names the appended register section. Better: "MEMORY.md, STATUS, CONTINUATION and FINDINGS unchanged; the Opus section is appended to hypotheses.md."
   - Fable. H l.12 records a 12:10 consultation, so "before finalizing" (R l.105) is supported. Only the final review that H l.43 lists as next is pending. No Fable prompt or response is preserved: a search of all file types under `research/` finds only summaries (register 11:08 and 12:17, H, R). The CLAUDE.md asks that substantive objections be recorded, and the register partly does this.
   - The third withdrawn statement ("least compatible") survives only in Git `9b36a33`. The register's 12:02 red-team entry still carries "+0.50 … paired t ≈ 4.7" with no note of the withdrawal.
   - "Several delegated agents … rate-limited." Only `esc_control/README.md` records this. lab_trace and sensitivity record advisor input.
   - R l.4, "with predictions recorded before outcomes." O3 (10:55) and its follow-ups (density matching, map–RNA, intergenic map) are declared post hoc in the register.
   - U l.83 says "the handoff message corrects it". As of H 12:25, that Slack message had not been sent.
   - R l.86 quotes Astra as "markers of the response, without causal order". The source says "without **established** causal order" (`investigations/regulatory_dna/README.md`).
   - R l.37, "Astra's audit had not examined … the lab's normalization." Astra noted that the rnorm tracks are relative (`code/core/README.md` lines 11–12) and checked percentile normalization for H3K36me2 (`investigations/polycomb/index_updates.md` l.71). Astra did not quantify the genotype offset.
8. **Missing context in R l.101.** The red team's chr8 30–43 Mb block is the region the lab's `cre_artifact_blacklist.bed` already lists as `Math1cre_haplotype_block`. The red team found it in all 10 mutant libraries and 8 of 11 controls. "In most controls" is accurate, but it omits that the region is already known as Cre-linked.

## Links

All 46 relative links resolve to existing files: 12 in R and 34 in U. H has no Markdown links. The one anchor, U → `../../memory/hypotheses.md#opus-55-overnight-continuation-session-4632e8ff-from-1000-utc-dec-19`, matches its heading. One linked target, `other_assays/README.md` (linked twice from U), is untracked in Git, so a Git-based snapshot would lose it. External DOI links in R l.37 and U l.31 and l.91 were not checked.

## Claim-by-claim table

MATCH means the value agrees with the source after rounding. MISMATCH gives the source value. UNTRACEABLE means no source was found in the research tree. PARTLY means the number matches but the wording or scope does not.

| # | Where | Claim | Source checked | Verdict |
|---|---|---|---|---|
| 1 | R l.8 | p99 identical per mark: 8.49, 33.71, 25.08 | `results/p99_other_marks.tsv` (12, 10 and 8 tracks; ATAC 12.35–20.36) | MATCH |
| 2 | R l.9, l.55; U l.10, l.63 | ub offset −0.276; dates −0.30, −0.44, −0.17, −0.20; about 17% | `results/lab_scale_effects.tsv` readable −0.299/−0.435/−0.172/−0.200, mean −0.2765; 2^−0.276 = 0.826 | MATCH (red team gives −0.170 for 2024-07-25; rounding) |
| 3 | R l.9 | "Most" of the offset comes from gained peaks | red team claim 1: 36–58% non-circular, 75–100% circular | PARTLY |
| 4 | R l.10–12, l.56; H l.18 | H3K27ac +0.16 (−0.04, +0.35, +0.16); H3K27me3 +0.24 (+0.37, +0.16, +0.17); ATAC +0.01 | `results/p99_other_marks_offsets.tsv` +0.155, +0.236, +0.010 | MATCH |
| 5 | U l.10 | H3K27ac and H3K27me3 offsets +0.20 and +0.22 | `results/lab_scale_other_marks.tsv` (pooled) 0.204, 0.215 | MATCH to the pooled source; inconsistent with R and H (fix 3) |
| 6 | R l.14; U l.10, l.88 | Three independent recomputations | lab_trace `offset_summary.tsv`; `logs/verify_lab_scale.log`; red team `claim1_gate_offsets.tsv` | MATCH |
| 7 | R l.16, l.57; U l.11, l.57 | Active +0.33, range +0.153 to +0.515, 4/4 dates | `results/date_effects.tsv` | MATCH (recomputed 0.3296) |
| 8 | U l.58–62 | Other classes, depth scale: ub_other +0.199, flank +0.161, quiet_inter −0.126, quiet_genic −0.210, me3_only −0.165, with ranges | `results/date_effects.tsv` | MATCH (all recomputed) |
| 9 | U l.57–63; R l.71 | Lab scale: +0.060, −0.080, −0.112, −0.404, −0.479, −0.435 | `results/lab_scale_effects.tsv` | MATCH |
| 10 | U l.10 | me3_only −0.435, quiet −0.436 on the lab scale | same file (−0.4354, −0.4365) | MATCH |
| 11 | R l.17, l.58 | Decile gain +0.08 → +0.46 ("held-out") | `results/figure_panelD.tsv` 0.076 → 0.456 | MATCH ("held-out" refers to H3K27ac only) |
| 12 | U l.11 | +0.06 → +0.44 "(panel D)" | panel D: 0.076 → 0.456; `level_strata.log`: 0.064 → 0.436 | MISMATCH with the cited panel |
| 13 | R l.58 | "+0.06 → +0.74 pooled ratio" | red team: ac-density stratifier 0.056 → 0.738; same-stratifier CPM 0.135 → 0.505 | MISMATCH (mislabel) |
| 14 | R l.17 | H3K27ac loss deepens in parallel | panel D ac −0.12 → −0.42 (decile 9) / −0.38 (decile 10) | MATCH |
| 15 | R l.18; U l.11 | Nucleosomal; holds in every fragment-length class | red team decile table: sub, mono, di all rise | MATCH |
| 16 | R l.18 | "extends 1–2 kb beyond accessible summits" | `temporal_order/results/summit_zone_effects.tsv` mono +0.25 (<150 bp), +0.42 (150–1,000 bp), +0.48 (1–2 kb), +0.38 (2–3 kb, edge of the ±3 kb window) | PARTLY: it peaks at 1–2 kb and continues; U's "peaks 1–2 kb" is accurate |
| 17 | U l.76 | Subnucleosomal summit fragments −0.09 | same file, sub center −0.086 | MATCH |
| 18 | R l.19, l.67; H l.19 | P12 shows 46% of the ub gain and 33% of the ac loss | `temporal_order/results/heldout_summary.tsv` 0.457/1.001 and 0.426/1.298 | MATCH |
| 19 | R l.19 | "It does not precede the H3K27ac loss" | register O2 conclusion | Overstated (fix 5) |
| 20 | R l.21, l.60; U l.22 | 1 Mb map between dates r 0.91–0.96 | `specific/results/regional_maps_correlations.tsv` 0.910–0.964 | MATCH |
| 21 | R l.21, l.60; H l.20 | Intergenic-only map r 0.92–0.96 | `logs/map_intergenic.log` 0.917–0.964 | MATCH |
| 22 | R l.60; U l.24, l.78 | Residual after density r 0.89–0.97; density explains a quarter to a third | `logs/map_density_residual.log` r 0.891–0.972, R² 0.246–0.370 | MATCH. Red-team correction (38–50% with a generic background proxy; residual r 0.94–0.97) not incorporated |
| 23 | U l.24 | GC and readability explain 13% | `logs/map_gc.log` 0.128 | MATCH |
| 24 | R l.23; U l.24 | H3K27me1 r −0.60 | `logs/map_intergenic.log` −0.602 (intergenic map); whole-quiet map −0.50 | MATCH; state which map |
| 25 | U l.77 | Pattern "absent from" H3K27ac (−0.15) and H3K27me1 (−0.50); H3K4me3 not reproducible | `regional_maps_correlations.tsv` −0.147, −0.503; H3K4me3 between-date r 0.12 | Numbers MATCH; −0.50 is an anticorrelation, not absence |
| 26 | R l.22; U l.23 | B compartment strongest; chemosensory clusters; poor mappability | `logs/compartment_summary.log` −0.388 in the most-B quintile; `specific/README.md`; red team (20 strongest loss bins in the top 16% MAPQ<30) | MATCH |
| 27 | U l.26 | In B, maps track the PC1 change (ρ ≈ 0.5) | `logs/map_pc1.log` 0.499, 0.464 | MATCH |
| 28 | R l.24, l.61; U l.25 | Map–RNA slopes −0.15 (SE 0.04), 4,946 genes, and −0.33 | `logs/map_intergenic.log` −0.1468 (0.0381), −0.3270 (0.0417) | Values MATCH; covariate list MISMATCH (fix 1) |
| 29 | R l.26; U l.13; H l.21 | Domains minus quiet −0.001; "date interval −0.05 to +0.05" | `date_effects.tsv`: per date +0.036, −0.042, +0.013, −0.010, mean −0.0006; t-based 95% CI over 4 dates ±0.053 | MATCH; label it as a t interval |
| 30 | U l.14 | Matched PC1 × distance: −0.15 in A (4/4), +0.21 in B (0/4) | `compartment/matched_contrasts.tsv` −0.148, +0.212 | MATCH |
| 31 | R l.27; U l.15 | Equal control density −0.33 to −0.38 | `lab_trace/results/heldout_density_summary.tsv` strict quiet, deciles 4–6: −0.333, −0.375, −0.358 | MATCH. The set is all late H3K27me3 peaks, not the me3_only class, and the comparator is the dense tail of quiet chromatin (lab_trace caveat) |
| 32 | R l.28, l.62; U l.16 | Signal-fraction null −0.57 (6/6 pairs) | `other_assays/results/key_numbers.tsv` adj_me3_only −0.5727, 6/6 | MATCH. The 6 pairs fall within 4 dates; the source is uncommitted and has no register entry (fix 4) |
| 33 | U l.17 | Local ±250 kb surround +0.08 to +0.16 | `specific/README.md` item 4 | MATCH |
| 34 | R l.63; U l.19 | About 1% of domain fragments beyond quiet windows | `specific/README.md` band table: no-active domains, global reference +1.04 pp (intergenic +1.26; local −1.56) | MATCH |
| 35 | R l.29; U l.73 | ESC domains minus quiet −0.44 (−0.43, −0.45) | `esc_control/results/contrasts.tsv` −0.427, −0.452 | MATCH |
| 36 | R l.30, l.64; U l.19 | Hox lose on every adult date; P12 −0.45 | `specific/results/hox_by_date.tsv`: all 16 cluster × date values are negative against the global block (−0.24 to −1.02). Against ±250 kb, HoxA is 4/4 negative, HoxD −0.01 to −0.10, HoxB and HoxC mixed. `key_numbers.tsv`: P12 −0.445, 4/4 | MATCH |
| 37 | R l.30, l.64 | No detectable Hox derepression / "no Hox RNA" | salmon adult table: 2 of 39 Hox genes in the model, baseMean 7–8, padj > 0.9 | First MATCH; second overstated |
| 38 | R l.32, l.65; U l.89 | RING1B after scaling: domains −0.05; Hox −0.34; ub-down −0.20; ub-up +0.40, 4/4 | `other_assays/README.md` per-pair signal-to-noise table and `results/key_numbers.tsv` (adj_hox −0.343, 4/4 negative; adj_ov_down −0.203, 4/4; adj_ov_up +0.397, 0/4 negative; adj_me3_only −0.051, 2/4); unchanged after the 12:40 rewrite | MATCH (uncommitted) |
| 38a | R l.65 | Two of four mutant libraries carry most of the raw difference | `other_assays/README.md` bottom line 1 (mut3 and the single 260430 mutant; mut1 and mut2 inside the control range) | MATCH |
| 38b | R l.62 | Domains minus comparator −0.57 to +0.21 | panel C rows: signal-fraction −0.573, B-matched +0.212. The >500 kb distance stratum (+0.238) and the local surround (up to +0.16) are not in the panel | MATCH for the panel |
| 38c | R l.99; H l.30 | Ctrl3 carries Cre reads at mutant levels and has control-like chromatin | `spike/README.md` l.104–108 (105 *cre* pairs; mutants 41–96); `spike/results/expansion/ctrl3_phenotype_from_primary_shares.tsv` (ub-up share 0.086; controls 0.083–0.093; mutants 0.135–0.157) | MATCH |
| 38d | R l.14, l.92 | Script differs from the Methods; 6 v 6 notebooks not on EC2 | `lab_trace/README.md` bottom-line items 4–5 (no local-maxima step; 158-interval mask vs 271 peaks; chained runs; notebooks only in Slack, unreadable) | MATCH |
| 39 | R l.32 | Consistent with Figure S2E | `bap1-paper.md` l.130: "subtle increase in Ring1B … (Figure S2E)" | MATCH |
| 40 | U l.89 | RING1B −0.42, P12 H3K27me3 −0.54 after matching | `matched_contrasts.tsv` −0.424 (3/4), −0.537 (2/2; per-date range −0.16 to −0.91) | MATCH. Add other_assays' warning that the pooled P12 H3K27me3 value is not stable |
| 41 | R l.33, l.66; U l.27 | E. coli +0.23 (95% CI −0.08, +0.53); H3K27me1 −0.29, −0.30 | `spike/results/expansion/mark_summary.tsv` 0.225 (−0.077, 0.527); `date_differences.tsv` −0.292, −0.298 | MATCH |
| 42 | U l.27 | 170-fold dose range; 0.38 duplicate SD | `spike/README.md` | MATCH |
| 43 | U l.27 | +12% total vs −11% non-gaining | derived from a −0.16 non-gaining share (2^−0.16 = 0.895) | MATCH (derived) |
| 44 | U l.39–47 | Territory shares 3.1/0.1/4.5/3.7/18.7/30.4/39.5%; 45% unreadable | recomputed from `logs/build_labels.log` (45.3%) | MATCH |
| 45 | U l.71–72 | Blind reimplementation within 0.003; sensitivity ±0.04 (full mm10 on three pairs) | `verify/README.md` (max 0.0028); `sensitivity/README.md` (−0.04 to +0.03; pairs 1, 2, 6) | MATCH |
| 46 | R l.59 | Quiet chromatin +0.36 (5–10 kb) → −0.29 (>500 kb) | `sensitivity/README.md` §3 | MATCH for intergenic quiet bins outside DiffBind ub peaks. Inside genes the same restriction gives −0.09 at 5–10 kb, and lab_trace warns that apparent quiet gains near peaks are partly peak shoulders |
| 47 | R l.75–79 | Lab vs depth: H3K27me3 +0.84/+0.62 and −0.04/−0.25; H3K27ac −0.04/−0.23 | `lab_scale_other_marks.tsv` (pooled) | MATCH; pooled basis not stated (fix 3) |
| 48 | R l.71 | 1J/1K and 1M/1N on the −0.28 scale; depth decline 0.16–0.21 | lab_trace §5 and region_stats | PARTLY (fix 6) |
| 49 | R l.87 | Strand residual −0.161 [−0.384, +0.061]; CpG r 0.07; 24 shared mice | Astra register entries (04:14–04:45 and closing audit, .072) | MATCH |
| 50 | R l.86 | Quote of Astra | `investigations/regulatory_dna/README.md` | MISMATCH (omits "established") |
| 51 | R l.101 | chr8 30–43 Mb in most controls | red team (all 10 mutants, 8/11 controls; listed as `Math1cre_haplotype_block`) | MATCH; context missing (fix 8) |
| 52 | R l.4 | Astra's record unchanged apart from one README line | `git diff --stat d125803 HEAD`: README.md +2, memory/hypotheses.md +65, no deletions | MISMATCH in wording (the append is disclosed in the next sentence) |
| 53 | R l.105 | Fable consulted "before finalizing"; three statements withdrawn | register 11:08 (two withdrawals); Git `9b36a33` (third, and "little evidence"); H l.12 (12:10 consult); H l.43 (final review pending) | Consults supported by H; two withdrawals traceable in the register, the third only in Git; no prompt or response preserved |
| 54 | R l.105 | "Several" agents rate-limited; seven folder reports | only `esc_control/README.md` records rate limiting; 7 folders plus the red team | First UNTRACEABLE beyond one agent; second MATCH |
| 55 | U l.31 | Literature: Fursova "1.5–3-fold"; Gao 2014 citation | external, not checked. esc_control's own calibrated rise is about 1.9–4.6-fold by class (all readable 2.7–3.3) | Not checked |

## Internal consistency among R, U and H

- H is marked IN PROGRESS and lists adult H3K27me3, the final Fable review and the Slack correction as pending. R reads as final and U says the correction has been made. Adult H3K27me3 has since finished (fix 4), and its result is in none of the three documents.
- Red-team caveats on Claim 2 appear in neither R nor U: cell autonomy cannot be tested because nearly all control H3K27ac elements are granule-dominated, and H3K27me1 from other animals shows a parallel element-body gain scaling with H3K27ac.
- The other-mark offsets differ: U uses pooled values, R and H date-paired (fix 3).
- The decile range differs: U gives +0.06 → +0.44 and R +0.08 → +0.46, each citing panel D (fix 2).
- H's unresolved objections include cross-mark sharing of the loss tail on 2024-01-03 and P12 H3K27me3 versus a weaker IP. U carries the first. R carries neither: its table says only "mappability-sensitive", and it does not discuss P12 H3K27me3.
- Red-team corrections to Claim 3 (38–50% with a background proxy, and a replicating sex or date-pair component of SD about 0.10) appear in neither R nor U.
