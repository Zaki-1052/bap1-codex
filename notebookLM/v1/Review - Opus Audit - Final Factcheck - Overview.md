# Review - Opus Audit - Final Factcheck - Overview

Source file: research/reviews/opus_audit/final_factcheck/README.md
# Final fact-check of OPUS_REPORT.md and the audit SUMMARY.md

Delegate of primary Opus, December 19, 2026, 22:00–22:30 UTC. I read only outside this folder, sent no messages, ran no `rm` and killed no processes.

**What was checked.** Every number and factual claim in [OPUS_REPORT.md](../../../OPUS_REPORT.md) and [SUMMARY.md](../SUMMARY.md) was checked against the [register](../README.md), the unit READMEs and results, the unit `verify/` reports, [fix_rerun/number_changes.tsv](../fix_rerun/number_changes.tsv), the ub_composition results, [pi_notes](../../../memory/pi_notes.md) and [hypotheses.md](../../../memory/hypotheses.md) A1–A21 with its revisions.

**Precedence.** Verifier report, then post-rerun value, then unit README, then register, then hypotheses.

**Versions checked.** Both targets changed during the check. At 22:08 UTC (commit `f29e5be`) both took new snp_blocks wording, and at 22:29 (commit `f162843`) the report took a RING1B wording fix. Every quote was re-checked against the newest versions.

| File | md5 checked |
|---|---|
| `OPUS_REPORT.md` | `ca7266eb3251f5960df844ebb688131a` |
| `reviews/opus_audit/SUMMARY.md` | `8e04add30aa9917906763b98d01646a0` |

**Verifier reports consulted.** There are 38 unit `verify/` folders.
- **Read in full or in large part:** atac_counts, hic_outside_note, snp_blocks (the 22:01 draft and the 22:07 revision), docfix, gst_young, gst_scale, ring1b_propagation and parmar_method.
- **Read at the verdict table plus "Proposed corrections":**
  - igg_new, code_main, chromhmm, meth_result5 and offset_consumers;
  - rederive_offsets_background, fix_rerun and offset_marks;
  - gst_runs, upstream, provenance and genotype_sweep_chromatin (GSC-2/3);
  - genotype_sweep_dna_hic_rna, me3_matching, norm_literature and chipseeker;
  - astra_timing, astra_unreviewed and seacr_adult.
- **Searched for specific numbers:** code_delegates_1, code_delegates_2, rederive_me3_compartment, crossmark_diffbind, diffbind_runs, norm_compare, factcheck, meth_result4, astra_trans and coverage_matrix (for the last two I saw only script and number tables, not verdicts).
- **align_filters:** only a draft (22:16 UTC, results still running), used to establish that state.

## Result

**[issues.tsv](issues.tsv) holds 70 issues: 45 minor and 25 notes. None changes a headline conclusion.** The same list is in [issues.json](issues.json).
- Each row gives the exact quote, the problem, the source and replacement text.
- [build_issues.py](code/build_issues.py) checks that every quote occurs exactly once in its file ([log](logs/build_issues.log)).
- Three rows are not literal text replacements:
  - R14b has an empty replacement, which means "delete this line".
  - S06 and S23 start with `[INSTRUCTION, not replacement text]`.
- **Links.** All 62 relative links resolve from each file's own directory: 32 in the report and 30 in SUMMARY ([check_links.py](code/check_links.py), [log](logs/check_links.log)).
- **Withdrawn claims.** None reappears as a current claim (see below).

### Verifier corrections not yet carried into the documents

| Topic | IDs | Documents say | Verifier says |
|---|---|---|---|
| MeCP2-GST in young animals | R01, S01 | "at most about 10–14%" in young animals | The bound covers P13 only: about 8–13% on the library-size scale. P12 (2 v 2, +0.23 to +0.30) cannot be tested alone, and the young batches combined differ from zero (p ≈ 0.02). |
| ATAC mate counting | S05 | ~11% more calls | 6–8% |
| PCA on all sites | R10, S10 | Separation by construction; date/run is PC1 | Genotype still separates samples. It is on PC1 in S7A and in P12 H3K27ac/H3K27me3 |
| Figure 4C | R17, S16 | Gain at the peaks | The gain is regional: flanks +0.71 vs peaks +0.69 |
| Figure 4H | R18, S15 | Excess at "a few hundred" peaks | The excess comes mainly from one date pair. 73–98 peaks remain without a date term, 374–380 with one |
| Hi-C replacement counts | S17 | "approximate" | "not supported" (−18% to +14%, sign differs by age) |
| Hi-C Fig 1 dPC1–dK119ub | S34 | A finding | A legacy table for dropped panels; no current claim uses it |
| Percentile assumption | S19 | Bap1 gains "violate" invariance | Not shown; an untested assumption (NL1) |
| GST gene-body | S24 | — | Not resolved within any batch |
| Methylation sex | S20 | "about 40 islands" | No source: 13–45 island calls plus TSS and gene calls |
| chr8 haplotype | R12, R13, S21 | "Explains none"; extend list to 44–69 Mb | Associated windows span 33–71 Mb. The RNA test is underpowered (OR 1.62, CI 0.77–3.08). Flag chr8:30–72 Mb |
| 1J/1M scale range | S08 | — | Quote −0.28 to +0.38 without background bounds |
| 1J/1M inheritance | R11, S09 | Stated as fact | An inference |
| Timing interaction | R31, S35 | "Uniform compression" | Constancy across ages is not established |
| IgG flatness | R30 | Flat | Flat only after blacklist masking |

### Other minor errors

**Numbers mislabelled or without a source**
- **R27 and S30, RING1B.** "−0.08 vs −0.77" is the compartment-matched domain contrast. It is not raw Hox, which gives −0.38 vs −0.93. The verifier asks for per-pair values tracking R_quiet instead of these two-group means.
- **S11, H3K27me3 without the Cre-positive pair.** SUMMARY's "about −0.17 to −0.24" has no source. The pairs give −0.24 → −0.22 and the dates −0.25 → −0.23 ([script](code/h3k27me3_without_cre_pair.py), [log](logs/h3k27me3_without_cre_pair.log)).
- **R09, manuscript-defence table.** "A same-size bottom tail of domains measures −0.35" describes the DiffBind consensus tail, not domains.
- **R07, Hox/DiffBind-down exceptions.** They also occur under the IgG-shape bounds. Hox loses in 21 of 22 variants and DiffBind-down in 16 of 22.
- **R08, H3K27me3 domain share.** "−0.24, on 3/3 dates" mixes the library-level value with a date count; the date-level value is −0.25.
- **S31.** "About half … at P12" should read 45% and 33.5%.
- **R04, offset table.** Three rows are pooled, not paired: H2A.Z (paired −0.27), H3K36me3 and MeCP2-GST (paired −0.32).

**Report and SUMMARY disagree**
- **R15 and S22, agent counts.** The report says about 45 and SUMMARY about 40, both "in five workflows". The folders show 38 units, each with a verifier (about 76 agents). The records name six workflow IDs before this fact-check.
- **S12, RING1B gain.** SUMMARY gives +0.40 while reporting the 260810 pairs, where the value is +0.42.
- **S13, P12 weak-IP.** SUMMARY says "fits one of two dates"; the report says "one date at most".

**Scope and placement**
- **R03.** RING1B is listed under "Holds on every scale tested", but raw shares give a 260810 mean of +0.11, with one pair at −0.22.
- **R05.** "Each offset runs opposite…" was checked for four marks only.
- **R19 and S25.** "Excludes about a quarter" should say it excludes depletions larger than 27%.

**Process records**
- **R14 and R14b.** Two new memory files, not three.
- **R16.** "Withdrawn within about 30 minutes" fits RING1B only; Ctrl3 stood from 16:18 to 19:30.
- **S02, S03 and S04.** Three "verifier pending" tags are stale. Only align_filters is unfinished, and SUMMARY does not mention it.
- **S23.** The "21:xx" placeholder remains.

**Formatting**
- **S06.** A blank line detaches the ATAC row from its table.

### Notes (25)

**Wording refinements**
- excess versus raw gain at low-acetylation bins (R21);
- the assumed 10% CV in the sample-size estimate (R23);
- panel D's +0.05 → +0.42 mostly reflects dropping a high-gain date (R22);
- RING1B mutant values are means of three per-control contrasts (R25);
- "68/68", of which 50 rows were rechecked (R26);
- the H3K27me3 member of the Cre-positive trio is inferred (R29, S32);
- the omitted manifest edits (R28);
- the finding-6 heading, which echoes "block" (R24);
- B-compartment +0.11, which the verifier reproduced but does not recommend (R02);
- the per-run p99 and the 238-track count (R06, S29).

**SUMMARY details**
- ATAC_mut1's Cre signal (S26);
- summit-window widths (S07);
- baseline methylation in Result 4 (S28);
- fold 2.1–2.2 (S27);
- a paraphrase shown in quotation marks (S33);
- 7H mechanism (S18);
- the code-fix wording (R20).

**RING1B wording**
- the 3v3 RING1B loss excess needs both library-size factors and kept duplicates; it flips after deduplication too (R32, S36);
- the defence row calls scaled ub-down "not established", where section C and the verifier say "borderline" (R33).

## Checked and correct

These agree with their sources after rounding. Verifier or post-rerun values were used wherever one exists.

**Finding 1 and timing**
- Active-site gain +0.33, or +0.31 without Ctrl3.
- Panel D +0.08 → +0.46; the like-for-like hold-out gives +0.07 → +0.44.
- H3K27ac −0.12 → −0.42, the minimum at decile 9 (−0.416), with −0.38 at the top decile.
- Summit profile +0.25/+0.42/+0.48/+0.38.
- P12 fractions 45.0% and 33.5%.
- DiffBind-up +0.71/+0.44.
- Held-out controls +1.45 vs +0.82 and +0.45 vs +0.12.

**Offsets and comparators**
- Offsets by date (float64 `p99_other_marks_offsets.tsv`):
  - H2AK119ub −0.299/−0.435/−0.172/−0.200;
  - H3K27ac +0.152 (−0.046/+0.341/+0.161);
  - H3K27me3 +0.236 (+0.159/+0.379/+0.172).
- Other offsets as values: −0.22, −0.29, −0.19, −0.21, −0.17, +0.30.
- Domains −0.165, unmarked −0.164; on the lab scale −0.435/−0.436.
- Gene bodies −0.23 (70%) and −0.48 (87%); aggregate −0.04 vs −0.31.
- Scale ranges: −0.28 to +0.38, and +0.65 with bounds (9 methods, 22 variants).
- Comparator table: −0.001 (−0.028), −0.04, +0.05, A −0.15, B +0.21, −0.28 to −0.41, +0.08 to +0.16.
- Background: −0.004; −0.57 to about +1.7 (+1.69 at b = 0.607).
- IgG 0.94–1.48×.
- ESC −0.44, with the 27% exclusion.

**H3K27me3**
- Domain share 33.9% → 28.8%.
- Library interval −0.51 to +0.03; −0.29 / −0.20 scaled; −0.24 without the Cre+ pair.
- ESC −0.58/−0.35, −0.12/+0.23, fly-only −0.43/−0.08; depth −0.25 vs lab −0.04.
- Finding 9:
  - per-pair values;
  - 2025-04-01 date level +1.06 vs +0.33;
  - adjusted +0.13 to +0.45 (union of auditor and verifier);
  - +0.47 to +0.56;
  - 7–12-fold.
- Panel F −0.32/−0.32/−0.34/−0.17.
- P12 quiet +0.42/+0.34 vs +0.03/−0.01.
- P12 Hox H3K27me3 −0.27 (4/4); adult −0.02.

**Megabase map**
- r 0.91–0.96 and 0.92–0.96.
- Variance explained 25–37%, 49–59% and at most 28–44%.
- chr8 ρ −0.03; RNA slope −0.05 (SE 0.05).

**RING1B**
- +0.42/+0.40.
- Raw Hox −0.66, domains −0.42.
- Scaled Hox −0.43; per mutant −0.27/−0.35/−0.65; controls −0.25/+0.33/−0.12.
- ub-down −0.24. "Rests largely on mut3" also holds for ub-down, at −0.14/−0.19/−0.39 per mutant.
- 789/1,061 → 1,923/1,112.

**Hox, E. coli and normalization**
- Hox: H2AK119ub −0.63; P12 −0.44 (−0.4448); HoxA 4/4, HoxB 3/4; H3K27me3 −0.07.
- E. coli +0.23 (−0.08 to +0.53); H3K27me1 −0.29/−0.30; SD 0.38.
- The lab rule recovers about 4% (+0.06/+0.07 of +1.43/+1.72).
- Down calls 104–12,082.

**Manuscript checks**
- 1J/1M: 9,916/456 → 4,888/1,238; break-even 1.07–1.15×.
- 1L −0.22 vs +0.02, 0/4 dates.
- ChromHMM ±0.2; 4J 19.5%.
- 4H +0.19 vs +0.28.
- Text lines: 118 (5,097/41,392, 4.0%), 144, and 60 (24–29%, 10–11%).
- Annotation: 1D 14.5% vs 11.8%; S6D 24.1% vs 28.9%; 3C intron +9.
- ATAC 5.48%.
- Methods line 499 makes the five arguments tabulated: local maxima, 271 intervals, <10%, blot, single factor, and Ring1B/4M.
- Methylation: −0.32/96%; two-thirds (63–69%); 7,686/1,200; OR 3.1; 76.6%; 52.6 → 41.6%; 3.8-fold; +1.72 → +0.84; 78.7 → 51.9%.

**Hi-C**
- 95% of loci discarded; count ≥12–13.
- ΣO/E −0.33 to −0.36; median −0.34 to −0.40.

**Process records**
- 11 agents before the audit; 14 aborted; Fable 8 + 2.
- Literature: 42 consulted, 40 opened, 10 full text (distinct `[F]` sources), and 54 normalization sources.
- `pkill` at 10:19 and 13:00; `/data/fastq` emptied at 20:01:35.
- Git confirms Astra's STATUS, CONTINUATION, FINDINGS and MEMORY are unchanged, and that one pointer line (plus a blank line) was added to each README.

## Withdrawn claims

I searched both files for each withdrawn statement:
- Ctrl3 heterozygous;
- RING1B mutants not deleted;
- the H2AK119ub-specific PRC2 reading;
- P12 weak-IP;
- the O1–O5 withdrawals: "ESC prediction failed", "moves as a block", "least compatible with E. coli", "diffuse ESC spread", "lab scale hides", "matched in quiet chromatin", the immunoblot clause, "signal vs background decides", "IgG control would settle it", the map–RNA regional link, and the IgG "early Bap1 experiment".

Each appears only as a withdrawal. Three wordings are borderline:
- **S13.** SUMMARY's "weak-IP pattern fits one of two dates" partly revives the withdrawn reading.
- **R24.** The finding-6 heading echoes "block".
- **Defence row.** "If the total is in fact unchanged, the depth scale is the closer one" is conditional, so it does not revive "the blot favours the depth scale". It does assume equal background fractions, which O5 left open.

Both files carry the verifier corrections for:
- **Hox RING1B:** "not established";
- **1J/1M:** "sign not identified";
- **norm_compare range:** −0.28 to +0.38 without bounds;
- **Hi-C Fig 7H sizes.**

The one exception is SUMMARY's 1J/1M row, which quotes only −0.28 to +0.65 (S08).

## Source inconsistencies for primary (outside the two documents)

These were not reported as issues.

### `memory/hypotheses.md`

| Entry | Stale statement | Current status |
|---|---|---|
| A7 | "parmar_method and atac_counts verifiers pending" | Both verified, at 21:02 and 21:52 |
| A8 | "≤10–14%" | P13 ≤ about 8–13% |
| A9 | "56–58% held out" for Fig 7H | A different, P13-selected population. Corrected value: about 68–70%, ΣO/E −0.35 vs −0.51. "hic_outside_note pending" is also stale |
| A10 | "chr8:49–69 … explains no reported result"; "snp_blocks (pending)" | — |
| A21 | "−0.28 to +0.65" without +0.38; "norm_compare pending" | — |
| Heading | "from 10:00 UTC" | The report and handoff say 09:54 |

### Register

| Row | Stale statement | Verifier or current status |
|---|---|---|
| U1 | "Verifier pending" | Confirmed at 20:25 |
| G1 | "direction survives"; "P12 about 17%" | Not resolved within any batch; the P12 wording is changed |
| GY | "10–14%"; "8,195 → 10,041" | 8–13%; 10,177 vs 8,248 |
| AC | "≈11%"; "offsets track … mitochondrial share" | 6–8%; the chrM link is dropped for the genotype offset |
| N1 | "Bap1 gains violate" | Not shown |
| X2 | "≥5 up per down"; "genotype axis is PC2" | Not a floor; S7A is on PC1 |
| R1 | Attaches "−0.08 vs −0.77" to Hox | The values are for the compartment contrast |
| S2 | Effect column still describes the withdrawn call; "wave 2 verifier pending" | — |
| AF | Verifier running | Draft at 22:16 |

### [OPUS_HANDOFF.md](../../../OPUS_HANDOFF.md)

- "Scaled Hox −0.34 inside the control–control null ±0.37" is stale.
- "Unresolved objections" still cites the ESC benchmark as pending, and says the background-bin scale points against the lab scale.

## Rerun

From `/data2/codex/research`:

```bash
P=/data2/codex/work/environments/astra/bin/python
$P -I reviews/opus_audit/final_factcheck/code/build_issues.py   # rewrites issues.tsv; exits 1 if any quote is missing or not unique
$P -I reviews/opus_audit/final_factcheck/code/check_links.py OPUS_REPORT.md reviews/opus_audit/SUMMARY.md
$P -I reviews/opus_audit/final_factcheck/code/h3k27me3_without_cre_pair.py
```

After the documents are revised, `build_issues.py` fails on every quote that no longer matches, which shows which issues were applied.
