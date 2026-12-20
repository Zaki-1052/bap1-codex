# Review - Opus Audit - Astra Unreviewed - Overview

Source file: research/reviews/opus_audit/astra_unreviewed/README.md
# Audit of seven Astra studies that never had an outside review (W3-12)

**Result.** I checked 30 claims across the seven studies. Each claim carries one to four numbers. None of the seven studies has a numerical error that changes a claim.

| Outcome | Claims | Which |
|---|---:|---|
| Exact on the first attempt, blind to the study code | 25 | Most of §1 |
| Exact, but only after a second specification or after consulting study outputs or code | 4 | inside_genes gene counts (second weighting); perturbation_rna 249/455 and 27/68 (population taken from the study's output tables); cerebellar_dnmt A slope (score units taken from `extract.py`) |
| Approximate | 1 | perturbation_rna context-model Brd4 partial r, .136 against .130 |
| Not reached | 5 | §1, last list |

All selection and outcome steps use disjoint libraries. In adult DNA batch 2, the mice also supplied the H3K36me2 libraries used to form groups.

Reporting gaps:

- The README gives no batch split for the four-group +1.12 5hmCG headline. All four pools are positive, and no batch difference can be resolved.
- Three studies use RING1B gain flags built from 260810 libraries. The PI approved those libraries, but Opus's genomic check disputes two of the mutants. That question is unresolved and passed to `ring1b_propagation`.
- Two population or weighting definitions are not stated.
- In perturbation_rna, "replication" means reprocessing the same samples.

| | |
|---|---|
| **Delegate** | `astra_unreviewed` (Opus 5.5) |
| **Run** | 2026-12-19, 19:32–20:10 UTC. File times are in [logs/file_times.log](logs/file_times.log); commands in [logs/commands.log](logs/commands.log). |
| **Estimator definitions** | [definitions.md](definitions.md). File time 19:36:33Z, before the first recomputation at 19:37:13Z and before any study `.py`, `effects.tsv*`, `pools.tsv*` or `paired.tsv` was opened. Its header first said 19:52 by mistake. |
| **Code** | [code/](code/) |
| **Logs** | [logs/](logs/), each with a UTC start time and exit status |
| **Tables** | [results/](results/) |

**Depth of each check.**

- **L1** recomputes the number from the study's intermediate tables (per-window or per-gene measurements and saved weights) using my own reduction code. It tests the final arithmetic.
- **L2** goes back to retained primary data:
  - integer evoC counts in `work/retained/quant/{adult,P12}` and the original tracks in `work/retained/cg`;
  - the 14 original adult RNA BAMs;
  - the GSE67292 strand arrays.

**Caveat on blindness.** I had seen `inside_genes/results/four_rna_check.tsv` during orientation. The −0.126 check is therefore blind to the implementation but not to the value. I read every other headline value only in the READMEs.

## 1. Recomputed numbers

| Study | Claim (README) | My value | Depth | Match |
|---|---|---|---|---|
| four_dna | Concordant adult 5hmCG at 4,752 windows: +1.12 [0.78, 1.46] | **+1.118 [0.781, 1.456]** (DNA-balanced weights) | L1 + L2 | exact |
| four_dna | Concordant adult total: +1.19 [0.37, 2.01]; P12 5hmCG +0.05 | +1.189 [0.372, 2.006]; +0.050 | L1 | exact |
| four_dna | Distant gene bodies (731), discordant 5mCG +0.99 [0.36, 1.62] and 5hmCG −0.52 [−1.03, −0.01] | +0.990 [0.363, 1.618]; −0.519 [−1.031, −0.007] | L1 | exact |
| four_dna (L2) | Window T/M/H means for each pool | All 388 landmarks on chr18–19, 16 pools × 3 forms, recomputed from integer counts: maximum difference 0 | L2 | exact |
| four-group RNA | Discordant, adult held pairs −0.225, P11/P12 −0.099, difference **−0.126** | −0.2251 [−0.294, −0.156]; −0.0988; **−0.1263** | L1 (salmon normalized counts × saved gene weights) | exact |
| inside_genes | Within-gene 5hmCG share +0.180 [0.089, 0.271] | **+0.1799 [0.0889, 0.2708]** | L1 + L2 | exact |
| inside_genes | Total −0.042 [−0.154, 0.069]; 5mCG −0.125; 5hmCG +0.082 [0.007, 0.157] | −0.0421 [−0.154, 0.070]; −0.125; +0.082 [0.007, 0.157] | L1 | exact |
| inside_genes | Share by batch: +0.185 (batch 1), +0.175 (batch 2); 1,352/1,451 genes; 93.6% of weight | +0.1848 / +0.1749; 1,352/1,451; 93.59% | L1 | exact |
| inside_genes | Gene direction counts 794/558 (share), 658/694 (total) | 794/558 and 658/694, with assignment weights. **Unweighted per-gene averaging gives 769/583 and 697/655.** | L1 | exact on the second specification (definition unstated) |
| inside_genes (L2) | Block means | All 1,350 chr18–19 blocks recomputed from integer counts: maximum difference 0 | L2 | exact |
| local_rna | Zero core RNA in 308/541 tiles; −6.96 vs −8.02 pp; 53.4% [43.2, 63.7] of net deficit | 308/541; −6.964 vs −8.019; 53.4% [43.2, 63.7] | L1 + L2 | exact |
| local_rna | Zero aligned bases across ±2 kb in **170/541**; **−7.00 [−9.22, −4.78]**; 29.7% [19.3, 40.0] | 170/541; −7.001 [−9.220, −4.781]; 29.7% [19.3, 40.0] | L1 + L2 | exact |
| local_rna | 394/1,517 zero core (23.4%); 196/1,517 zero 4 kb (12.0%) | Same | L1 | exact |
| local_rna (L2 RNA) | Zero calls | 30/30 zero-4 kb tiles have no qualifying fragment in any of the 14 BAMs. 30/30 RNA-positive tiles do have fragments. 840/840 core counts equal the archived arrays. | L2 | exact |
| local_rna (L2 DNA) | Held-out `total_adult11` | Recomputed from integer counts, maximum difference 5.6 × 10⁻⁶ pp. All 541 tiles meet the ≥20-point screen in the selecting pools. | L2 | exact |
| cerebellar_dnmt | Gain **−34.60 [−35.33, −33.87]**; library means 58.83/56.94/23.03/23.53 | −34.60 [−35.33, −33.87]; 58.83/56.94/23.03/23.53 | L2 (GSE67292 strand arrays, my window labelling) | exact |
| cerebellar_dnmt | Stable −3.72 [−4.10, −3.34]; loss −3.14; all −7.85; gain − stable −30.88 | −3.72 [−4.10, −3.33]; −3.14 [−4.45, −1.83]; −7.85 [−8.35, −7.35]; −30.89 | L2 | exact; my stable set has 876,454 windows against 877,403 |
| cerebellar_dnmt | Paired-strand A slope, deletion − control: **−5.51 [−9.61, −1.40]**; per-library A +3.47 / +7.02 / +0.68 / −1.20; paired dyads 317–357 / 397–439 / 247–277 / 371–390 | Corrected run: **−5.51 [−9.61, −1.40]**; per-library A 3.47 / 7.02 / 0.68 / −1.20; dyad counts identical. The first run gave −4.56 [−7.96, −1.16] because of my units error (F8). [logs/cerebellar_dnmt_rerun.log](logs/cerebellar_dnmt_rerun.log) | L2 | exact after correction, informed by `extract.py` |
| nsd_check | Normal gain −1.62 [−1.73, −1.52] on 74,104/83,834 windows; control 40.92, cKO 39.29 | Same; 39,453/186/34,465 lower/equal/higher | L1 | exact |
| nsd_check | Loss +1.91; KR −2.64 (2,649/3,138); Ac −1.28 (6,341/7,037); background −1.56 (49,494/55,818) | Same | L1 | exact |
| nsd_check | KR − Ac **−1.36 [−2.08, −0.63]**; gain − loss −3.54 [−3.68, −3.40] | −1.36 [−2.08, −0.63]; −3.54 [−3.68, −3.40] | L1 | exact |
| asymmetry | Split correlation of the H2AK119ub asymmetry: 0.059 (1–400 bp), 0.516 (2–5 kb), 0.927 (12.5–50 kb); eligible centers 106,085 / 180,251 / 163,626 | 0.059, 0.516, 0.927; same counts. Intermediate bands 0.124, 0.260, 0.759. | L1 (retained arm tables) | exact |
| asymmetry | Unbalanced 2–5 kb orientation: 5mCG +0.27, 5hmCG +0.89, control classified sum −8.01 | +0.217 / +0.328 (batch 1 / batch 2; mean +0.27); +0.896 / +0.879 (+0.89); −8.04 / −7.98 (−8.01). My selection is 36,050 against the README's 36,051 (rounding). | L1 | exact |
| perturbation_rna | Common populations 7,750 (adult exon) / 7,741 (Salmon) / 7,792 (P11/P12) | Same, rebuilt from the stated filters | L1 | exact |
| perturbation_rna | Context-model partial r (before the pooled-normal TRAP covariate): Brd4 .130, Etv1 .025, Top1/2b −.026; Brd4 − Etv1 .106 | .136, .025, −.025; .112 | L1 | **approximate** (Brd4 within .006). The specification differs in an unidentified detail; see [logs/perturbation_variant.log](logs/perturbation_variant.log). |
| perturbation_rna | Raw Brd4 LFC ≤ −0.585: Bap1 adult negative 249/455, mean −.183, median −.033; P12 341/576 | 249/455, −.1833, −.0335; 341/576 | L1 | exact on the second attempt, after reading the study's direction table to find the population. That population is Brd4-only: 11,361 adult genes, not stated in the README. |
| perturbation_rna | Brd4 FDR < .01 loss genes: 27/68 with a significant Bap1 decrease; unmatched background 720/11,260 | 27/68; 720/11,260 | L1 | exact on the second attempt, as in the row above |

**Not reached:**

- the balanced asymmetry estimates (−0.27 / +0.44) and the grid ΔQ² values;
- the perturbation pooled-normal-TRAP partial correlations (.139 / .018 / .122), because that covariate is not in the retained joint table;
- the matched-strata enrichment (429/5,944, RR 4.70);
- an L2 check for nsd_check, which still rests on the study's own direct query of 274 windows;
- the local_rna summit table and the matched local_rna effects.

## 2. Do selection and outcome reuse the same libraries or animals?

| Headline | Selection | Balance or baseline | Outcome | Shared animals or libraries |
|---|---|---|---|---|
| four_dna +1.12 H | Adult H3K27me1 and H3K36me2 changes, with selection, baseline and validation libraries disjoint within each rotation. Panel built from adult H2AK119ub DiffBind and control H3K27ac/H3K27me3. | DNA controls of batch t | DNA mutant − control in the other batch, and the reverse | **Adult DNA batch 2 comes from the same 12 animals as the H3K36me2/me3 libraries.** No library is reused. |
| −0.126 RNA | Same histone groups | Gene control RNA from Ctrl1, Ctrl2 and Ctrl4 (code `gene_control = vals[:, [0, 1, 3]]`) | Ctrl/Mut 3, 5, 6, 7 (held) and all 10 P11/P12 | Disjoint. The 760-gene panel's baseMean ≥ 100 filter uses all RNA libraries, which is a selection on expression, not on genotype. |
| inside_genes +0.180 | Two H3K36me2 pairs nominate the blocks | Two other pairs give the baseline | All four adult DNA pools | Batch 2 animals are shared with H3K36me2, as the README states. Batch 1 +0.185 and batch 2 +0.175 agree. |
| local_rna 170/541 | Normal gain: adult batch-1 and P12 suffix-1 controls. K4/RING1B flags from chromatin libraries. | – | DNA: batch 2, mutant − control. RNA: 14 separate libraries. | Disjoint for the DNA outcome. Pooling the selecting batch would bias the effect (§3.4). |
| cerebellar_dnmt −34.60 | Lab evoC control pools (Bap1 cohort) | – | GSE67292, a different study and different mice | Disjoint |
| nsd_check −1.36 | Lab controls and lab chromatin | – | GSE212845 merged cortical tracks | Disjoint |
| asymmetry split r and orientation | H2AK119ub split A (replicates 1, 3, 4) | Split B chromatin and the opposite DNA batch | DNA in each batch | Disjoint libraries, same cohort |
| perturbation_rna | External DE genes | Sepp and normal TRAP covariates | Bap1 lab RNA | Disjoint. The external Etv1 and Top1/2b contrasts share physical controls, as the study states. |

### Shared material presented as replication

No study presents the shared adult pools as independent biological replication.

- **four_dna and inside_genes** say plainly that DNA batch 2 shares animals with H3K36. They give only some batch splits; see finding F1.
- **perturbation_rna** uses "replication" for technical reproductions (finding F5):
  - "Raw RNA replication across chromatin and DNA modification" means reprocessing the same deposited external libraries against the same Bap1 assays;
  - "independent control-split replication" means 24 rotations of the same Bap1 controls;
  - "the independently processed 44 external libraries" are the same public libraries, newly processed.
- **asymmetry's** "third set of chromatin libraries" is a disjoint subset of the same adult H2AK119ub cohort, and the README calls it a check.

The full list of matches for replication language is in [results/replication_language_hits.txt](results/replication_language_hits.txt).

## 3. Findings

**F1 (note). The four-group +1.12 5hmCG headline has no reported batch split.** The four sex-by-batch differences with DNA-balanced weights are:

| Batch | Female | Male | Mean | Animals |
|---|---:|---:|---:|---|
| 1 | +1.127 | +0.936 | +1.03 | Different from the H3K36 cohort |
| 2 | +1.194 | +1.216 | +1.21 | Same 12 animals as the H3K36me2 libraries that define the K axis |

- All four pools are positive.
- The gap between batches is within the pool-to-pool spread, so no batch difference is resolved.
- With the histone-only "original" weights the estimate is +1.024 [0.702, 1.347]. The DNA balancing therefore does not create the effect.
- **Proposed text:** "+1.12 [0.78, 1.46]; all four pools positive (batch 1, no shared animals: +1.13, +0.94; batch 2, shared with H3K36me2: +1.19, +1.22); +1.02 before DNA balancing." [results/four_dna_L1.tsv](results/four_dna_L1.tsv)

**F2 (note; open dependency, not quantified). The RING1B gain flags come from libraries whose genotype is disputed.**
- The KR, dual-mark and `flag_ring` populations use the three 260810 RING1B pairs: control index 1/3/5 and mutant index 2/4/6 ([chromatin_tracks.tsv](../../../manifests/chromatin_tracks.tsv)).
- The PI says these three pairs are good ([pi_notes](../../../memory/pi_notes.md)). Opus's [settle_ctrl3](../settle_ctrl3/README.md) check found that mutants index_2 and index_4 retain the floxed Bap1 exon 6–12 DNA. This is unresolved.
- Affected numbers:
  - local_rna: the 1,517 and 541 tile populations, including 170/541 and −7.00;
  - cerebellar_dnmt: the KR rows (−32.66 and the KR − Aclow difference);
  - nsd_check: the KR rows (−2.64 and KR − Ac −1.36).
- The arithmetic on the given populations is correct. Membership could change if RING1B gains were re-called from verified-deletion libraries. I did not redo this; it belongs to `ring1b_propagation`.

**F3 (note). inside_genes gene counts use an unstated weighting.** The direction counts (794/558, 658/694 and so on) average each gene's within-gene contrast over its assignments **weighted by the assignment weights**. Equal-weight averaging gives 769/583 for the share and 697/655 for the total. **Proposed text:** "genes counted by the weight-averaged contrast over the assignments that nominate them." [results/inside_genes_gene_counts_weighted.tsv](results/inside_genes_gene_counts_weighted.tsv)

**F4 (note). Unstated population and partial reproduction in perturbation_rna.**
- The directional counts (249/455) and enrichment (27/68 against 720/11,260) use a Brd4-only population: 11,361 adult and 11,925 P12 genes. These are autosomal protein-coding genes with Bap1 baseline ≥ 10 and Brd4 control CPM ≥ 1. This is not the 7,750-gene three-perturbation population used for the correlations, and CORE_BRD4.md should say so.
- My context-model partial r for Brd4 is .136, against the study's .1304. Etv1 and Top1/2b agree within .001. The pooled-normal headline (.139 / .122) could not be checked from retained tables.
- [results/perturbation_L1.tsv](results/perturbation_L1.tsv) · [results/perturbation_brd4_population.tsv](results/perturbation_brd4_population.tsv)

**F5 (note). "Replication" in perturbation_rna means technical reproduction.** See §2. **Proposed wording:** "independent reprocessing" for the 44 external libraries, and "repeated control splits" for the 24 rotations.

**F6 (note; no error). local_rna correctly uses a held-out DNA batch.**
- The DNA outcome `total_adult11` is the batch-2 contrast. Batch 1 controls selected the gain tiles.
- For the 541 tiles, the same contrast in the selecting batch 1 is −9.06, against −7.42 held out. Pooling all four adult pairs gives −8.24.
- The held-out design avoids a selection bias of about 1.6 points. The README numbers are the held-out ones. [results/local_rna_L2_dna_summary.tsv](results/local_rna_L2_dna_summary.tsv)

**F7 (note). In asymmetry, the unbalanced orientation is confounded by baseline at every band of 2 kb or more.**
- The arm chosen for its larger H2AK119ub change starts lower in adult-control classified CG by:
  - 8.0 points at 2–5 kb;
  - 11.0 points at 5–12.5 kb;
  - 6.1 points at 12.5–50 kb.
- The README reports and adjusts for this at 2–5 kb. Its main table gives balanced values only. The balanced values were not recomputed here.
- [results/asymmetry_oriented_unbalanced.tsv](results/asymmetry_oriented_unbalanced.tsv)

**F8 (note). The table units in cerebellar_dnmt were easy to misread, and I misread them.**
- `results/scores.tsv.gz` stores, for each 8-mer, the forward-minus-reverse difference in single-strand SD units: `A[comp] == −A` to 2 × 10⁻¹⁵.
- My first run assumed unidirectional scores, differenced them again and divided by the column SD. That multiplied the regressor by 2/1.655 and gave −4.56 [−7.96, −1.16].
- The ratio to the study's value is 0.8275 in every library. The paired-dyad sets were identical in every library and screen.
- I found the cause by reading `cerebellar_dnmt/extract.py::scores()`, so this check is not blind.
- With the table used as stored, the rerun gives −5.51 [−9.61, −1.40], with per-library slopes +3.47, +7.02, +0.68 and −1.20. This matches the study ([logs/cerebellar_dnmt_rerun.log](logs/cerebellar_dnmt_rerun.log)). The first run is kept in [logs/cerebellar_dnmt.log](logs/cerebellar_dnmt.log).
- **Proposed text:** in methods.md, say that the scores table already holds oriented differences.

**F9 (note). The −0.126 RNA difference uses held-out libraries; the "joint" column does not.**
- In `four_rna_check.tsv`, the `joint` column (adult −0.263; difference −0.163) uses DESeq2 estimates from all seven adult pairs, including the three training pairs.
- The training pairs alone give −0.316. All seven give −0.264. The held-out −0.225 is the right primary value, and the README uses it.

### Other observations, all consistent with the READMEs

- The cerebellar_dnmt result rests on 2 flox and 2 deletion libraries. All intervals are genomic and hold the libraries fixed, as the README says.
- Gain windows (83,834) touch only about 10–13k windows per library at one to four reads per CpG.
- The nsd_check scores are merged binary-coded tracks, not methylation percentages. The README states this.

## 4. Limitations of this audit

- L1 checks only confirm arithmetic on the saved intermediate tables and weights. I did not refit any weights:
  - the four_dna maximum-entropy weights;
  - the inside_genes nomination weights;
  - the local_rna overlap weights;
  - the asymmetry balance weights.
- The perturbation_rna inputs were not traced to raw counts.
- My cerebellar stable set uses the original 16-library tracks for the age screen (876,454 windows against 877,403). The difference does not move the mean (−3.72 both ways).
- Chromatin flags (K4, RING1B, H3K27ac) were used as given. See F2.

## 5. Proposed entries for the central hypothesis register

- **W3-12 audit of four_dna, inside_genes, perturbation_rna, local_rna, cerebellar_dnmt, nsd_check and asymmetry** (Opus delegate, 2026-12-19).
  - 30 claims recomputed: 25 exact on the first attempt and blind to the code; 4 exact after a second specification or after consulting study outputs or code; 1 approximate (Brd4 r .136 against .130); 5 not reached.
  - Selection and outcome use disjoint libraries throughout. DNA batch 2 shares animals with H3K36.
  - No claim changes. Reporting additions F1, F3, F4 and F8.
  - The RING1B-dependent populations are an open dependency for `ring1b_propagation` (F2).
  - Evidence: `reviews/opus_audit/astra_unreviewed/`.

## 6. Rerun

```bash
cd /data2/codex/research/reviews/opus_audit/astra_unreviewed
PY=/data2/codex/work/environments/astra/bin/python
export OMP_NUM_THREADS=1
for s in four_dna_recompute four_dna_L2 four_rna_recompute inside_genes_recompute inside_genes_L2 \
         local_rna_recompute local_rna_L2 nsd_recompute asymmetry_recompute perturbation_recompute \
         perturbation_brd4_population perturbation_variant cerebellar_dnmt_recompute; do
  $PY code/$s.py
done
```

`local_rna_L2.py` reads `results/local_rna_541_tiles.tsv`, which `local_rna_recompute.py` writes. `cerebellar_dnmt_recompute.py` takes about 10 minutes on one thread.
