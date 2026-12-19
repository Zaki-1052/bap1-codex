# Specific H2AK119ub losses at control H3K27me3 domains, sized on held-out dates

Delegated analysis for primary Opus, December 19, 2026. Adult cerebellum, Bap1 Math1-Cre mutant versus control, 12 H2AK119ub CUT&RUN libraries from 4 collection dates. Collection dates are the experimental units. Two dates have one library per genotype; the other two have two per genotype.

![Held-out sizing figure](figures/specific_losses.png)

[PDF](figures/specific_losses.pdf) · [Figure code](code/make_figure.py)

## Answer in brief

Whether H3K27me3 domains lose H2AK119ub "specifically" depends on the reference chosen. The quiet-chromatin reference has its own large, reproducible structure.

1. **Domain-level changes beyond the block shift replicate. They are not regression to the mean.**
   - Selected on two dates and measured on the other two, the most negative 5%, 10% and 20% of domains have held-out excess of −0.66, −0.59 and −0.49 log2 beyond the global quiet shift.
   - A binomial counting-noise null gives 0.00 in every tail.
   - The most positive tails replicate just as strongly, at +0.80, +0.66 and +0.50.
   - The aggregate over all domains stays at the block: +0.030, −0.025, +0.028 and −0.006 on the four dates.
2. **Domain losses are no larger than the variation in ordinary quiet chromatin.**
   - Count-matched quiet windows selected the same way give held-out loss tails of −0.61, −0.59 and −0.56.
   - Under a count-stratified "quiet band", 1.0% of domains, holding 2.5% of control domain fragments, replicate a loss. The rate among quiet windows is 1.3% (2.2% of fragments).
   - Net of quiet chromatin, the fragment fraction with a specific loss is +0.35 percentage points (range over splits 0.21–0.45).
3. **The quiet reference is not a homogeneous block.**
   - Mutant/control ratios in quiet chromatin vary reproducibly at megabase scale. 1 Mb maps correlate at r = 0.91–0.96 between single collection dates.
   - The structure is specific to H2AK119ub. The same maps for H3K27ac correlate with it at r = −0.15, for H3K27me1 at r = −0.50, and H3K4me3 maps are not reproducible.
   - The ratio also rises with local control H2AK119ub density.
   - "The non-gaining genome falls as a block" is therefore true only of the mean.
4. **Against the local surround, domains gain.**
   - Domains sit +0.08 to +0.16 above quiet chromatin within ±250 kb on all four dates.
   - Their neighbourhoods themselves sit −0.09 to −0.17 below the global block.
5. **Against density-matched quiet chromatin, domains are depleted.**
   - At equal control density, measured on selection dates only, quiet windows gain +0.31 to +0.39 beyond the block. Domains sit between −0.14 and +0.05.
   - The comparison is possible only for the lower five deciles of domain density, about 25% of domain fragments. No quiet window reaches the upper deciles.
6. **Hox clusters are a real but exceptional case.**
   - All four lose against the global block on every date, by −0.24 to −1.02.
   - HoxB lies at the 0.5th percentile of domains and the 0.15th percentile of count-matched quiet windows.
   - Against the ±250 kb surround, HoxA stays negative on 4/4 dates and HoxB on 3/4, while HoxC and HoxD are near zero.
7. **DiffBind "down" peaks have a real loss of about −0.35 beyond the block, but it is not exceptional.**
   - A same-size bottom tail of the whole DiffBind consensus, selected on two dates, measures −0.35 on held-out dates (range −0.39 to −0.29). This matches the in-sample down-set value of −0.34.
   - Count-matched quiet windows in the same-size tail reach −0.57. Gains at ub peaks (+0.87) far exceed quiet windows (+0.26); losses do not.
   - Down peaks hold 63.5% of their control fragments in control H3K27me3-only bins.

## Methods

**Fragments and units.**
- Unique MAPQ≥30 autosomal fragments are assigned to 50 bp bins by midpoint, as in [composition.py](../code/composition.py).
- [cache_bins.py](code/cache_bins.py) caches per-library bin counts. It reproduces `n_unique` and all eight class totals of [counts_H2AK119ubLate.tsv](../results/counts_H2AK119ubLate.tsv) exactly for all 12 libraries ([log](logs/cache_bins.log)).
- Only readable bins (classes 0–6) are counted. Shares use each library's readable total.
- Counts are pooled within genotype within date. Pooled-count log ratios differ from the mean-of-log ratios in [date_effects.tsv](../results/date_effects.tsv) by ≤0.0017 for the quiet shift.

**Regions.**
- Control H3K27me3 consensus peaks (`K27me3_ctrl.bed`): 15,198 intervals, 15,091 autosomal. The 107 on chrX have no autosomal fragments and are dropped.
- 1,707 overlap a control H3K27ac, H3K4me3 or ATAC peak (`me3_with_active`); 13,384 do not (`me3_no_active`).
- With a minimum genotype-symmetric abundance of T ≥ 10 fragments per 10⁷ (mean of the 8 genotype-date pools), 14,454 domains pass. They hold 10,292,913 of 10,351,483 pooled control fragments.
- [Filters for every subset and reference](results/filters.tsv).

**Exclusions.**
- The lab subtracted the Math1-Cre artifact regions and `250123blacklist.bed` (254 regions, 2.14 Mb) from its control peaks, so the label array paints them as quiet.
- Both are excluded here from every quiet reference and from null placement. This shifts the quiet reference by about 0.003 ([date_shifts.tsv](results/date_shifts.tsv)).
- No K27me3 peak overlaps either region. 204 DiffBind peaks overlap Cre regions; `cre_included` runs are kept for the ub universe.

**Excess.** For each region and date, excess = log2((m/N_mut + p)/(c/N_ctrl + p)) − O_d.
- p is one fragment at the mean pooled depth of that date.
- O_d is the reference log2 mutant/control share for the same date. The references are:
  - `q01`: all quiet chromatin, classes 0+1 (the "block").
  - `q0`: intergenic quiet only.
  - `local250` and `local1000`: quiet bins within ±250 kb or ±1 Mb of the region, excluding the region ±5 kb. At least 20 kb of quiet bins is required; 151 domains lack it at ±250 kb.
- Set-level excess is observed over expected mutant fragments, log2(Σm / Σ c·(N_mut/N_ctrl)·2^O_d), with no pseudocount.

**Held-out design.**
- For each of the 6 two-versus-two date splits, regions are ranked on the mean excess of the two selection dates. A sensitivity run ranks on excess/SE instead (z rank).
- Tails of 5, 10 and 20% are selected and measured on the other two dates with equal date weights.
- Splits share dates (3 complementary pairs), so ranges over splits are not independent replicates.
- Filters and count strata use only genotype-symmetric totals. Density strata use control counts from the selection dates only.

**Nulls.** See [specific.py](code/specific.py).
- **Primary quiet windows.** For each domain, three draws each place one non-overlapping quiet window. A window holds L quiet bins, with L = domain readable bp × k / 50 and k = 4.31, the ratio of all-library fragment density in domains to quiet chromatin.
  - Windows lie inside one run of quiet-or-unreadable bins and cross no peak, flank, Cre or blacklist bin. Quiet chromatin is broken into 1.9 million readable runs averaging about 490 bp by the hard-masked reference, so windows may span masked bins, as the domains do.
  - Windows are then reweighted to the domains' T deciles ("T-matched"). This yields 45,273 windows, 43,060 with T ≥ 10.
- **Same-width windows** use k = 1 and have about 4× fewer fragments.
- **Binomial.** Each domain's own per-date totals are resampled at the zero-excess mutant fraction against its own reference (5 resamples). This is pure counting noise.
- The ub-consensus universe (40,852 peaks) is too large for non-overlapping placement in one draw, so its peaks are randomly partitioned across the three draws (k = 4.84).

**"Beyond the band"** means beyond the null's 5th (95th) percentile in both the selection pair and the held-out pair. Thresholds are computed within domain T deciles, and the same rule is applied to the null to give its replicated rate.
- With the binomial null this tests a replicated departure from the reference (the noise band).
- With quiet windows it tests specificity against quiet chromatin of the same abundance (the quiet band).

## Results

### 1. Held-out tails: global and local references

All 14,454 domains, raw rank, T ≥ 10; mean over 6 splits, with the range for the domains. Full table: [tails_summary.tsv](results/summary/tails_summary.tsv).

| Reference | Tail | Domains held-out loss (range) | Quiet windows | Binomial | Domains held-out gain | Quiet windows |
|---|---|---|---|---|---|---|
| global q01 | 5% | −0.66 (−0.75, −0.58) | −0.61 | −0.00 | +0.80 | +0.93 |
| global q01 | 10% | −0.59 (−0.66, −0.52) | −0.59 | −0.00 | +0.66 | +0.73 |
| global q01 | 20% | −0.49 (−0.55, −0.43) | −0.56 | −0.00 | +0.50 | +0.50 |
| local ±250 kb | 5% | −0.42 (−0.48, −0.37) | −0.56 | −0.00 | +0.77 | +0.61 |
| local ±250 kb | 10% | −0.35 (−0.41, −0.31) | −0.48 | −0.00 | +0.65 | +0.47 |
| local ±250 kb | 20% | −0.27 (−0.32, −0.24) | −0.40 | −0.00 | +0.51 | +0.33 |

- **Retention.** In-sample tails lose about a quarter of their size on held-out dates; for example the global 5% loss tail goes from −0.87 to −0.66.
- **Count of held-out dates beyond quiet.** Across 12 held-out date measurements per tail, domain loss tails fall beyond quiet windows on 7, 6 and 0 dates against the global reference, and on 0, 0 and 0 against the local reference.
- **Robustness.** The pattern holds for z ranking, T ≥ 25, `me3_no_active`, the intergenic reference and ±1 Mb.
- **Domains with active overlap** have weaker loss tails and weaker gain tails than quiet windows against the global reference (10%: −0.46 and +0.60, against −0.58 and +0.92).

**Fragment mass lost beyond the noise band** is the selected tail's share of held-out control domain fragments × (1 − 2^(held − binomial)). Against the global block it is 1.2%, 2.4% and 4.6% for the 5, 10 and 20% loss tails; gain tails add 2.7%, 4.6% and 7.3%. Against the quiet windows, the loss-tail mass is between −2.5% and +0.1% of domain fragments across tails and references. A negative value means domains lose less than the matched quiet windows.

### 2. Band calls (task item 5)

Mean over 6 splits; [band_summary.tsv](results/summary/band_summary.tsv). "Fragments" means the share of pooled control domain fragments.

| Band | Reference | Direction | Domains called | Null rate | Fragments called | Null fragments | Held-out excess of called |
|---|---|---|---|---|---|---|---|
| noise (binomial) | global | loss | 21.0% | 0.28% | 30.0% | 0.27% | −0.41 |
| noise (binomial) | global | gain | 19.2% | 0.26% | 21.8% | 0.22% | +0.48 |
| noise (binomial) | local ±250 kb | loss | 7.2% | 0.29% | 11.9% | 0.27% | −0.36 |
| noise (binomial) | local ±250 kb | gain | 22.1% | 0.26% | 28.2% | 0.20% | +0.46 |
| quiet windows | global | loss | 1.04% | 1.26% | 2.52% | 2.17% | −0.76 |
| quiet windows | global | gain | 7.5% | 3.2% | 2.9% | 2.4% | +0.72 |
| quiet windows | local ±250 kb | loss | 0.67% | 1.99% | 1.20% | 2.75% | −0.62 |
| quiet windows | local ±250 kb | gain | 9.9% | 2.6% | 6.3% | 2.4% | +0.73 |

- **The noise band answers whether the departure from the reference replicates.** For about 30% of domain fragments, the domain's loss beyond the global block replicates. An almost equal share replicates a gain.
- **The quiet band answers whether domains lose more than quiet chromatin of the same abundance.** Net of the null they do not: +0.35 points of fragments against the global reference and −1.6 against the local reference.

### 3. Reproducible heterogeneity, cross-date covariance

Covariance of excess between complementary date pairs estimates the variance of the true, reproducible excess. Counting noise is independent between pairs. Source: [crosspair_summary.tsv](results/summary/crosspair_summary.tsv).

| Reference | Domains: reproducible SD (corr) | T-matched quiet windows | Binomial |
|---|---|---|---|
| global | 0.38 (0.81) | 0.41 (0.83) | 0.00 |
| local ±250 kb | 0.30 (0.73) | 0.26 (0.68) | 0.02 |

### 4. Megabase structure of the quiet reference

Sources: [regional_maps.py](code/regional_maps.py), [correlations](results/regional_maps_correlations.tsv), [1 Mb maps by date](results/regional_maps_1mb_by_date.tsv.gz). Quiet bins exclude Cre and blacklist regions. 2,343 1 Mb bins have at least 200 kb of quiet sequence. Each map is centred on its mark's own quiet shift for that date.

- **H2AK119ub** maps agree between single dates at r = 0.910–0.964, and at r = 0.98 between date-pair means.
- **H3K27ac** maps agree between its two 2v2 dates at r = 0.81 but correlate −0.15 with the ub map.
- **H3K27me1** maps agree between dates at r = 0.83 and correlate −0.50 with the ub map.
- **H3K4me3** maps are not reproducible between dates (r = 0.12). Same-date H3K4me3 and H3K27ac maps correlate 0.08–0.10 with ub.
- No IgG or input libraries exist.

Copy-number, digestion or genetic-background effects would recur positively across antibodies. That makes them unlikely as the main source, but an H2AK119ub-antibody-specific difference in signal-to-background between genotypes is not excluded.

At the window level (about 10 kb), [probe_null_windows.py](code/probe_null_windows.py) gives a cross-half correlation of 0.855 for the final null windows ([log](logs/probe_null_windows.log)). Excluding the 2.2% of windows touching a DiffBind peak leaves the held-out 5% tails nearly unchanged (−0.54 and +0.76). Window-level excess correlates with T (Spearman 0.42) but not with genic fraction (−0.01). The 1 Mb bins with the largest losses include chr4:113, chr5:145, chr7:4–26, chr12:113 (Igh) and chr17:20–39 Mb, which contain olfactory-receptor, Vmn or Igh clusters. The largest gains include chr1:113–114, chr2:82, chr4:20, chr5:84, chr6:19–20 and chr8:52 Mb, which look gene-poor. These labels are from coordinates only and were not annotated systematically. In the run-3 window set, only 4 of the 40 most extreme bins touched the lab blacklist.

### 5. Density dependence

Source: [density_summary.tsv](results/summary/density_summary.tsv), figure panels D–E. Strata are deciles of domain control density, measured on the selection dates only.

- **Quiet windows:** held-out excess beyond the block is −0.09 in the lowest decile and +0.31, +0.39, +0.39 and +0.34 in deciles 2–5.
- **Domains:** −0.23, −0.14, −0.07, +0.01 and +0.05 in deciles 1–5, peaking at +0.09 in deciles 6–7 and falling to −0.04 in the top decile. The top decile holds 30% of domain fragments.
- **Comparable range:** quiet windows exist only up to decile 5, about 25% of domain fragments.
- **Local reference:** the same separation appears, with domains +0.01 to +0.10 and quiet windows +0.14 to +0.20 in deciles 2–4.

Interpretation needs care. If mutant libraries carry relatively more signal and less uniform background, high-density regions gain share and low-density regions lose it. Shares alone cannot separate that from biological redistribution toward ub-rich chromatin. Under either reading, H3K27me3 domains fall below the trend that quiet chromatin of similar density follows.

### 6. Hox clusters

Sources: [hox_by_date.tsv](results/hox_by_date.tsv) (pooled by date), [hox_library_shares.tsv](results/hox_library_shares.tsv) (per library), [hox_percentiles.tsv](results/hox_percentiles.tsv). Values below are for K27me3 peak bins inside each 200 kb window, by date: 2023-09, 2024-01, 2024-07, 2025-05. Readable bp per cluster: HoxA 123,221; HoxB 117,295; HoxC 148,825; HoxD 112,511.

| Cluster | vs global block | vs local ±250 kb | vs local ±1 Mb | Percentile among domains, T ≥ 50 (global / local250) | Percentile among quiet windows (global / local250) |
|---|---|---|---|---|---|
| HoxA | −0.44, −0.40, −0.38, −0.60 | −0.26, −0.17, −0.27, −0.46 | −0.39, −0.37, −0.35, −0.51 | 7.4 / 6.9 | 16.7 / 17.5 |
| HoxB | −0.78, −0.86, −0.70, −1.02 | +0.06, −0.14, −0.25, −0.39 | −0.21, −0.49, −0.49, −0.61 | 0.5 / 12.8 | 0.15 / 31.7 |
| HoxC | −0.25, −0.35, −0.24, −0.45 | +0.03, −0.06, +0.04, −0.14 | −0.01, −0.08, −0.09, −0.24 | 14.9 / 27.5 | 29.9 / 54.2 |
| HoxD | −0.40, −0.33, −0.37, −0.48 | −0.06, +0.01, −0.10, −0.09 | −0.22, −0.17, −0.24, −0.30 | 10.1 / 24.7 | 22.7 / 50.1 |

Whole-interval values are within 0.02 of the peak-bin values. Two dates are 1v1, so per-library shares are given separately. The ±250 kb surround of a Hox cluster contains only 91–250 kb of quiet bins and may carry sub-threshold Polycomb chromatin. A local reference can therefore absorb part of a domain-wide loss.

### 7. DiffBind down peaks (task item 6)

Composition of the 5,008 autosomal down peaks ([diffbind_composition.tsv](results/diffbind_composition.tsv)):

| Class | Control fragments | Mutant fragments | Readable territory |
|---|---|---|---|
| me3_only | 63.5% | 63.8% | 53.1% |
| ub_other | 19.2% | 19.3% | 26.6% |
| active | 9.0% | 8.8% | 10.8% |
| bivalent | 3.9% | 4.0% | 2.3% |
| flank | 3.0% | 2.9% | 5.1% |
| quiet (genic + intergenic) | 1.2% | 1.2% | 2.2% |

For comparison, up peaks hold 9.0% of control fragments in me3_only bins and 37.2% in active bins.

**In-sample** ([diffbind_insample_summary.tsv](results/summary/diffbind_insample_summary.tsv); selected using all four dates, so biased):

| Reference | Down peaks by date | Mean |
|---|---|---|
| global | −0.37, −0.34, −0.26, −0.40 | −0.34 |
| local ±250 kb | −0.07, −0.13, −0.09, −0.18 | −0.12 |
| local ±1 Mb | −0.14, −0.20, −0.15, −0.23 | −0.18 |

**Held-out analogue** ([down_peaks.py](code/down_peaks.py), [diffbind_heldout_summary.tsv](results/summary/diffbind_heldout_summary.tsv)). The universe is the up + down + invariant consensus, Cre-excluded, T ≥ 10: 40,502 peaks. The bottom 12.3% (4,992 peaks, the size of the down set) is selected on two dates and measured on the other two.

| Reference | Held-out excess (range) | In-sample | Quiet windows, same-size tail | Binomial | Overlap with DiffBind down |
|---|---|---|---|---|---|
| global | −0.35 (−0.39, −0.29) | −0.44 | −0.57 | 0.00 | 72% |
| local ±250 kb | −0.20 (−0.22, −0.17) | −0.30 | −0.45 | 0.00 | 52% |

For gains, the up-sized top tail measures +0.87 against +0.26 for quiet windows, with 91% overlap with DiffBind up. T ≥ 25 gives the same values within 0.02.

Selecting within the down set itself (literal version, [tails_summary.tsv](results/summary/tails_summary.tsv), subset `ub_down_literal`) gives held-out −0.74, −0.67 and −0.59 for the 5, 10 and 20% bottom tails. These are biased because set membership used all dates.

## Caveats

- **Shares only.** All quantities are shares within a library and cannot establish absolute, per-nucleus change. A loss of share at domains with constant total H2AK119ub is consistent with either redistribution or dilution by gains.
- **Few units.** There are 4 collection dates, two of them 1v1. The 6 splits are 3 complementary pairs, so no p-values are given.
- **Choice of reference decides the answer.** The global block, the local surround, count-matched quiet and density-matched quiet each give a different sign or size of "specific loss". None is privileged by these data.
- **T-matching conflates length and density.** Count-matched quiet windows are about 4.3× longer than domains at about 4.3× lower density. The density strata address this only for the lower half of domain densities.
- **Local references may absorb domain-wide biology.** Quiet surrounds near Polycomb clusters may themselves carry sub-threshold Polycomb chromatin.
- **The density gradient has two readings.** It may reflect a genotype difference in signal-to-background, technical or biological, rather than locus-specific biology.
- **Non-gaining is not homogeneous.** The structure in quiet chromatin is reproducible across collection dates and specific to H2AK119ub. The lab's statement that the non-gaining genome falls as a block holds only for the mean.

## Failed attempts and superseded runs

| Log | What happened |
|---|---|
| (no log) | The first `cache_bins.py` call failed because process pools need `/dev/shm`, which is read-only in this sandbox; it was switched to threads. Its log was overwritten by the successful rerun. |
| [run 1](logs/specific_run1.log) | Failed on an integer cast in the binomial null. |
| [run 2](logs/specific_run2_float32_bug.log) | `readable_bp` was accumulated as a float32 cumulative sum, with about 64 bp resolution near 1e9. Null window lengths were wrong and 25% of windows were nearly empty. Results discarded; fixed with float64. |
| [run 3](logs/specific_run3.log) | Global references only, with Cre excluded from quiet but not the blacklist. Outputs and code are archived in [results/archive_run3_global_only/](results/archive_run3_global_only/). Its global-reference tail results agree with v2 within about 0.01. |
| [run 4](logs/specific_run4.log) | The build stage completed. Analysis stopped at a dict-union bug in `density_strata`. |
| [run 5](logs/specific_run5_reuse.log) | Final run (`--reuse` of the run-4 tables). |
| [down_peaks run 1](logs/down_peaks_run1.log) | Used run-3 outputs (archived). The final version is [down_peaks_v2.log](logs/down_peaks_v2.log). |

## Reproduce

```bash
cd /data2/codex/research/investigations/ub_composition/specific
export MPLCONFIGDIR=/data2/codex/work/cache/mpl OMP_NUM_THREADS=4
PY=/data2/codex/work/environments/astra/bin/python
$PY code/cache_bins.py           # ~1 min; writes /data2/codex/work/scratch/opus/specific/bins/*.npz (~2 GB)
$PY code/specific.py             # ~15 min; peak tables, nulls (scratch), held-out tails, bands, covariances, density, Hox
$PY code/down_peaks.py           # DiffBind in-sample and size-matched held-out analysis
$PY code/regional_maps.py        # 1 Mb quiet maps for four marks
$PY code/summarize.py            # results/summary/*.tsv
$PY code/make_figure.py          # figures/specific_losses.{pdf,png}
```

- **Inputs:** fragment parquets in `/data2/codex/work/retained/fragments/`, labels in `/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz`, control peaks in `/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/`, DiffBind full peaks in `/data2/codex/repos/early-modality/data/PI/adult/`, and the Cre and blacklist BEDs as named in the code.
- **Seeds** are fixed in `specific.py` and `down_peaks.py`.
- **Null tables** are in `/data2/codex/work/scratch/opus/specific/null_v2_*.tsv.gz` and are regenerated by `specific.py`.
- **Environment:** the astra Python environment (Python 3.12, numpy, pandas, pyarrow).

## Proposed entry for research/memory/hypotheses.md (for primary to integrate)

**Specific H2AK119ub loss at control H3K27me3 domains, held-out sizing.**

*Prior.* Class-level shares gave −0.165 for domains against −0.164 for quiet chromatin. A shared block shift was hypothesised, with domains inside the band.

*Test.* Per-domain excess against four references (global quiet, intergenic quiet, local ±250 kb and ±1 Mb). Tails were selected on two dates and measured on the other two (all 6 splits). Three nulls: count-matched quiet windows, same-width windows and a binomial resample. A matched-tail analogue was run for DiffBind down peaks.

*Outcome.*
- Domain-level heterogeneity replicates (held-out bottom 10% −0.59, binomial 0.00) but is symmetric (top 10% +0.66).
- It is no larger than the heterogeneity of count-matched quiet chromatin (bottom 10% −0.59). Net fraction of domain fragments with a specific loss beyond the quiet band: +0.35 points.
- Against the local surround, domains gain (+0.08 to +0.16).
- Against density-matched quiet chromatin, domains are depleted by 0.3–0.45, but only for the lower 25% of domain fragments.
- Quiet chromatin carries a reproducible, H2AK119ub-specific megabase landscape (r = 0.91–0.96 between dates) that also depends on density.
- Hox clusters, especially HoxB, are outliers against the global block.
- DiffBind down peaks: held-out −0.35, against −0.57 for the same-size quiet-window tail.

*Conclusion.* Rejected: the claim of a domain-specific loss beyond the variation of comparable chromatin, under the global, local and count-matched references. Unresolved: whether domains are depleted relative to a density-dependent expectation; that depends on whether the density gradient is technical or biological. Revised: the "block" description of non-gaining chromatin.
