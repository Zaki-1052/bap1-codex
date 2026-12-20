# Review - Opus Audit - Parmar Method - Verify - Overview

# Adversarial verification of audit unit parmar_method

Verifier delegate for primary Opus, December 19, 2026, 20:45–21:05 UTC.

- **Write scope.** I wrote only in this folder and in `work/scratch/opus_audit/parmar_method_verify/`.
- **Other files and actions.** I edited no other file, sent no messages, ran no `rm` and killed no processes.
- **Downloads.** The Parmar et al. 2025 XML (PLOS Genet 21:e1011843, doi 10.1371/journal.pgen.1011843) and supplements S2 and S3 were re-downloaded by DOI-based PLOS URLs. Their md5s match the unit's `downloads.tsv`: XML 0bfabc70…, S3 5426228a…, S2 cf85492b….
- **Advisor.** The advisor tool returned "rate-limited" at the planning stage and could not be consulted.

## Question

Can the unit's findings PM1–PM3 (major, major, minor) be refuted with independent minimal checks? Do its key numbers reproduce?

## What I did independently

None of these steps reuses the unit's `fast_tally.py`, R scripts or lab_trace sums.

1. **Exact region signal from the plotted tracks** ([code/region_means.py](code/region_means.py), [log](logs/region_means.log)).
   - Each of the 12 `/data/rs_256/genomewide_plots/H2AK119ub{Ctrl,Mut}{1-6}.bw` was expanded to 50 bp bins.
   - For the same BEDs I took the exact per-base integral over each region divided by its width (mean coverage), instead of a computeMatrix 2,000-bin sum. Under limma on log2, a per-region constant cancels.
   - The same script computed track totals over chr1–19, for all bins and for readable bins (labels code ≠ 7).
2. **My own limma script** ([code/limma_verify.R](code/limma_verify.R), [me3late log](logs/limma_verify_me3late.log), [genes log](logs/limma_verify_pcgenes.log)). It uses `~0+genotype`, contrast mut − ctrl, plain eBayes, BH, non-finite → NA, and FC = log2 ratio of means for the 1.5× filter. It covers the percentile and equal-track-total scales, autosome-only subsets and the global-ratio sweep at the crossover.
3. **A raw-fragment depth scale** that touches neither the lab tracks nor lab_trace ([code/fragment_counts.py](code/fragment_counts.py), [code/fragment_limma.R](code/fragment_limma.R), [log](logs/fragment_limma.log)).
   - Unique MAPQ≥30 chr1–19 fragment midpoints per region, per million unique fragments (CPM), from the public fragment parquet files.
   - Library→SRR mapping checked against `public_metadata.tsv`.
4. **Attribution test for the 2025-05-14 date** ([code/rpkm_vs_rnorm_2025.py](code/rpkm_vs_rnorm_2025.py), [log](logs/rpkm_vs_rnorm_2025.log)). This is the only date whose inputs entered the last percentile run as plain bamCoverage RPKM. I compared the RPKM inputs (`/media/rs_256/normalization/H2AK119ub{Ctrl5,6,Mut5,6}.bw`) with the plotted tracks.
5. **Parmar S3 re-analysis** ([code/s3_export_check.py](code/s3_export_check.py), [code/s3_limma_check.R](code/s3_limma_check.R), logs [coordinates](logs/s3_export_check.log), [limma](logs/s3_limma_check.log), [FC estimands](logs/s3_fc_estimands.log)). The first coordinate run failed on the early sheet's `Coordinates` header ([log](logs/s3_export_check_attempt1_failed.log)).
6. **Per-region agreement with the unit's sums** ([log](logs/compare_unit_sums.log)).
7. **Spot checks for PM4 and PM5.** S2 against `manual.mask.ultimate.bed`, plus reading `bigwig_normalization.r` lines 132–140 and `tally_signal_ctrlmut.py` lines 28–41.

## Results

### Verdicts

| id | unit severity | verdict | key evidence |
|---|---|---|---|
| PM1 | major | **confirmed** (numbers reproduce; inheritance remains an inference) | My independent signal and statistic give 9,914 / 456 (unit 9,916 / 456) vs 4,889 / 1,237 (unit 4,888 / 1,238) for H3K27me3 regions, and 11,421 / 708 (unit 11,421 / 707) vs 5,758 / 1,923 (unit 5,758 / 1,921) for genes. The raw-fragment CPM scale gives 5,102 / 1,169 and 5,879 / 1,812. Crossovers: genes c 0.10–0.15, regions 0.15–0.20. |
| PM2 | major | **confirmed** | Per-date offsets −0.299, −0.435, −0.170, −0.200 (equal totals); −0.31/−0.29, −0.41/−0.43, −0.17/−0.17, −0.20/−0.19 against fragment CPM (regions/genes). On 2025-05-14 the RPKM inputs give mut/ctrl **+0.035** and the plotted percentile tracks **−0.200**: the percentile step itself creates a −0.235 genotype shift (a 15% genotype-dependent factor). |
| PM3 | minor | **partly confirmed** | The 3D statistic (limma on log2, no renormalization) reproduces 9,024/9,024 calls. The plotted FC is the ratio of means (max Δ 1.1×10⁻¹⁵). The legend/coordinate mismatch holds. **But S5B's "logFC" is not the log2 limma coefficient:** it equals ln 2 × that coefficient exactly (slope 0.693147, IQR of the ratio 0.693147–0.693147). The 3D estimand difference is immaterial (1.5× calls 5,321 / 1,967 vs 5,357 / 1,995). |
| PM4 | note | confirmed (spot check) | 158/158 mask intervals occur exactly in S2 (272 rows, including two duplicated chrM rows). Under exact matching, 114 S2 rows are not mask intervals, 65 of them on chr1–19/X (400,298 bp). The unit's 113/64/394,868 uses a no-overlap criterion; the difference is one partially overlapping row. The code uses `quantile(x,.99)` and `nf <- z/z[1]`. |
| PM5 | note | confirmed (code read only) | `end_idx = start_idx + 2001` and `start_idx = end_idx - 1` give 2,001-column chunks that overlap by one. I did not re-quantify the size of the effect. |

### PM1 in detail

**Agreement with the unit.** Every cell in the unit's table reproduces within 2 calls, using a different implementation of region signal: exact integrals rather than a deepTools port.

- Per-region log2(unit sum / (2,000 × my mean)) has a median of −8×10⁻⁷ for regions and −2×10⁻⁷ for genes.
- The per-region SD across libraries is 3×10⁻⁴. Of gene cells, 99.96% agree within 0.01 log2.

[me3late_verify_calls.tsv](results/me3late_verify_calls.tsv), [pcgenes_verify_calls.tsv](results/pcgenes_verify_calls.tsv):

| set | scale | down / up adj.P<0.05 | 1.5× down / up | median FC | frac < 0 |
|---|---|---:|---:|---:|---:|
| late H3K27me3 regions (15,809) | percentile | 9,914 / 456 | 6,096 / 96 | −0.4735 | 0.883 |
| | equal track total (readable chr1–19) | 4,889 / 1,237 | 2,590 / 420 | −0.2293 | 0.718 |
| | equal track total (all chr1–19) | 4,882 / 1,237 | 2,589 / 420 | −0.2292 | 0.718 |
| | raw-fragment CPM, autosomes (15,346) | 5,102 / 1,169 | 2,611 / 387 | −0.239 | 0.727 |
| protein-coding genes (20,989) | percentile | 11,421 / 708 | 7,605 / 268 | −0.4907 | 0.872 |
| | equal track total (readable) | 5,758 / 1,923 | 2,874 / 731 | −0.2452 | 0.717 |
| | raw-fragment CPM, autosomes (19,787) | 5,879 / 1,812 | 2,797 / 658 | −0.252 | 0.723 |

- **Offset.** The limma logFC shifts by 0.2455 between the two scales (median −0.4766 vs −0.2312 for regions).
- **Sweep.**
  - Regions: down 2,360 > up 2,079 at c = +0.15, and down 1,781 < up 2,448 at +0.20.
  - Genes: down 3,697 > up 2,636 at +0.10, and down 2,852 < up 3,083 at +0.15.
  - The median turns positive between +0.20 and +0.25 for both.
- **Raw-fragment scale.** It never passes through the lab's tracks, factors or lab_trace sums, yet reproduces the equal-total picture: a majority down, down calls about halved relative to the percentile scale, and median about −0.24. The unit's lab_trace-based fragment sensitivity (4,991 / 1,136; 5,705 / 1,849) is consistent with it. That sensitivity used a different estimator (coverage), so the counts differ slightly.

**Attempted refutation.** The inference that 1J and 1M use these tracks rests on three things: Cole's statement; the Bap1 Methods sentence "Percentile normalization was applied to the CUT&RUN tracks, to genome-wide aggregate and metagene heatmaps, and to the quantitation of signal within predefined regions using edgeR and limma", which I verified verbatim at bap1-paper.md line 499; and the Parmar statistic, which applies no per-library renormalization (S3 check below).

I found no 1J or 1M figure file, notebook or table on disk that could test the inference directly. The search covered the unit's file-search log and `/data2/rs_256/hic/cool/paper`; the volcanoes there are Hi-C or RING1B. **The inheritance remains an inference, not a verified fact.** I agree with the severity: on any equal-total closure the majority direction holds, and it flips only if the mutant total is at least about 1.07–1.15× the equal-total scale. That makes the finding major, not critical.

### PM2 in detail

[logs/fragment_limma.log](logs/fragment_limma.log), [logs/rpkm_vs_rnorm_2025.log](logs/rpkm_vs_rnorm_2025.log), [results/track_totals.tsv](results/track_totals.tsv).

- **Track totals.** My totals equal lab_trace `rnorm_total_readable` × 50 (Ctrl1 2.38657×10⁹ / 50 = 47.73×10⁶). Same-date mutant/control log2 ratios: −0.2987, −0.4348, −0.1695, −0.2001; unpaired −0.2455 (all chr1–19: −0.2454).
- **Against fragment counts on the same regions.** Percentile signal per CPM, mutant/control by date: −0.314, −0.406, −0.166, −0.200 (regions) and −0.294, −0.426, −0.167, −0.195 (genes); unpaired −0.242 and −0.241. The offset therefore does not depend on choosing equal coverage totals over equal fragment counts.
- **Attribution, 2025-05-14.** The RPKM inputs give mutant/control **+0.035**; after percentile scaling, **−0.200**. The mutant inputs have higher 99th percentiles of non-zero bins (18.07, 19.28 versus 14.74, 17.15), as expected if gained peaks dominate the top percentile. Factors relative to RPKM are 0.646, 0.571 (ctrl) and 0.539, 0.494 (mut). The genotype-relative part is 0.850, a 15% correction.
  - The Methods say the factors were "small, generally requiring corrections of less than 10%". That is wrong for this date, both genotype-relative (15%) and absolute (35–51%, partly because the reference chain is arbitrary).
  - For the other three dates the inputs were outputs of earlier chained runs, so attribution rests on lab_trace's chain reconstruction, which I did not redo.
- **Wording nuance.** "Lowers every mutant library" is true relative to each library's same-date controls; the smallest same-date pair is Mut4/Ctrl4 at −0.083. Across dates the libraries overlap: Mut1's readable total (38.81×10⁶ in lab_trace units) exceeds Ctrl4's (38.31×10⁶).
- **Process note.** My first version of the fragment offset divided track totals by fragment counts. That double-normalizes depth, because the tracks are already RPKM. I withdrew it; the log is kept as [fragment_limma_attempt1_invalid_offset_metric.log](logs/fragment_limma_attempt1_invalid_offset_metric.log) with a note. Its limma call table is unaffected.

### PM3 in detail

[logs/s3_limma_check.log](logs/s3_limma_check.log), [logs/s3_fc_estimands.log](logs/s3_fc_estimands.log), [logs/s3_export_check.log](logs/s3_export_check.log).

**Reproduced:**

| candidate | agreement with published calls | max \|Δ adj.P\| |
|---|---:|---:|
| limma log2(x), NA, eBayes | 1.0000 (9,024 = 9,024) | 4.5×10⁻⁴ |
| trend=TRUE | 0.967 | |
| log2(x+1) | 0.998 | |
| edgeR cpm | 0.806 | |
| TMM | 0.778 | |

- Published "log2 FC" = log2(mean late / mean early), max Δ 1.1×10⁻¹⁵.
- 3D adj.P equals S5B adj.P on all 15,790 shared rows.
- Coordinates: 3D and S5B are the late set. 15,790/15,790 and 15,809/15,809 rows match `220310index29H3K27me3LatePeakRegions.bed` at start+1; only 16/15,790 match the "3B early peak regions" sheet. The Fig 3D legend ("identified by SEACR in the early cerebellum") and Results text ("in both the early cerebellum (Fig 3D) and late cerebellum (S5B Fig)") therefore disagree with S3.

**Refuted detail.** The unit's README says S5B's logFC "equal[s] the limma coefficient (mean of log2 differences)". It does not. S5B logFC = 0.693147 × the log2 coefficient for every row, so it is the coefficient on a **natural-log** scale. The unit's own [provenance log](../logs/provenance_checks.log) already shows a maximum difference of 1.886 from the log2 coefficient. Its "median 0.07" is a signed median; the median absolute difference is 0.16. The "differs by up to 2.9 log2" mixes ln units (S5B) with log2 units (3D).

**Corrected effect.**
- The estimand difference the unit highlights (ratio of means against mean of log2) is immaterial for Fig 3D:
  - 1.5× calls are 5,321 / 1,967 with the published FC and 5,357 / 1,995 with the coefficient;
  - median \|Δ\| is 0.012 log2 (95th percentile 0.070); the maximum of 4.8 comes from the two rows containing zeros.
- **New observation:** S5B's x-axis is in natural-log units despite being labelled like a log2 fold change. If its 1.5× lines are drawn at ±0.585 on that axis, they correspond to about 1.79×. Calls at that axis threshold are 3,764 / 986, against 5,357 / 1,995 for a true 1.5×. I have not seen the rendered figure; this is minor and concerns Parmar only.
- Nothing here changes PM1: its call counts use adj.P alone, which does not depend on the log base, and its 1.5× counts use the ratio-of-means FC as in 3D.

## Limitations

- **Notebook.** The 1J/1M notebook remains unseen, so I could not refute the inheritance itself, only its supporting chain.
- **Statistic.** My statistic uses the same limma package (3.62.1, R 4.4.2) as the unit, so that part is not a second-package implementation. The independence lies in the signal extraction, the fragment scale and the code.
- **Raw-fragment counts.** They use Astra's parquet fragments and count midpoints, not coverage. The fragment files already contain chr1–19 only.
- **Earlier dates.** I verified the percentile attribution directly only for 2025-05-14.
- **PM5.** Not re-quantified.
- **`p99_nonzero_masked` column.** In `results/track_totals.tsv` this is each track's own non-zero bins (9.04–9.80). It is not the lab rule's bin set, which lab_trace reports gives an identical 8.49 on all 12 tracks. I used it for no conclusion.

## Proposed corrections for primary Opus

1. **PM3 wording.** Replace "S5B … logFC equal to the limma coefficient, which differs by up to 2.9 log2" with: "S5B's logFC is the limma coefficient on a natural-log scale (= ln 2 × the log2 coefficient), so its axis is not in log2 units; 3D plots log2(ratio of means). The estimand difference changes 3D's 1.5× counts by under 2%." Lower PM3's practical weight, and add the possible 1.79× effective threshold in S5B as a note.
2. **PM2 wording.**
   - Say "relative to its same-date controls".
   - Add the direct 2025-05-14 attribution: RPKM inputs +0.035 → percentile −0.200.
   - Add the CPM-based per-date offsets, which show the offset does not depend on the coverage-total closure.
3. **PM1.** Keep it. Add the raw-fragment CPM counts as an independent depth check: 5,102 / 1,169 (regions, autosomes) and 5,879 / 1,812 (genes, autosomes).

### Proposed register entry

> **O1-parmar_method verification** (delegate, 20:45–21:05 UTC). An independent re-extraction (exact integrals, own limma code, raw-fragment CPM) reproduces PM1's 1J/1M-style counts within 2 calls on both scales. It confirms PM2's per-date offsets under two depth closures, and shows on 2025-05-14 that the percentile step turns a +0.035 RPKM mutant/control ratio into −0.200. PM3 is partly confirmed: the 3D statistic reproduces, but S5B's logFC is natural-log (ln 2 × the coefficient), not the log2 coefficient, and the 3D estimand difference is immaterial (<2% of 1.5× calls). The inheritance of the offset by 1J/1M is still inferred, since the notebook is unavailable. [README](../reviews/opus_audit/parmar_method/verify/README.md)

## Reproduce

From this folder, with `PY=/data2/codex/work/environments/astra/bin/python` and `RS="env -u R_LIBS R_LIBS_USER=/data2/codex/work/environments/mariner_env/astra-R R_LIBS_SITE=/data2/codex/work/environments/mariner_env/lib/R/library /data2/codex/work/environments/mariner_env/bin/Rscript"`:

```bash
$PY -I code/region_means.py results/                       # ~4 min
for L in me3late pcgenes; do $RS code/limma_verify.R results/${L}_region_means.tsv.gz results/track_totals.tsv $L results; done
$PY -I code/fragment_counts.py results/                    # ~2 min
$RS code/fragment_limma.R results
$PY -I code/rpkm_vs_rnorm_2025.py
# S3: download pgen.1011843.s003 (PLOS supplementary URL in ../logs/downloads.tsv) to <dir>/s003.xlsx, then
$PY -I code/s3_export_check.py <dir>/s003.xlsx <dir>
$RS code/s3_limma_check.R <dir>
```
