# Specific H2AK119ub losses at control H3K27me3 domains, sized on held-out dates

Delegated analysis for primary Opus, December 19, 2026. Adult cerebellum, Bap1 Math1-Cre mutant versus control, 12 H2AK119ub CUT&RUN libraries from 4 collection dates. Collection dates are the experimental units. Two dates have one library per genotype; the other two have two per genotype.

![Held-out sizing figure](figures/specific_losses.png)

[PDF](figures/specific_losses.pdf) · [Figure code](code/make_figure.py)

## Answer in brief

The size of a "specific" loss depends on the reference chosen. The quiet-chromatin reference has its own large, reproducible structure.

1. **Domain-level changes beyond the block shift replicate. They are not regression to the mean.**
   - Among all 14,454 domains, the 5%, 10% and 20% most negative on two dates have held-out excess of −0.66, −0.59 and −0.49 log2 beyond the global quiet shift on the other two dates.
   - A binomial counting-noise null gives 0.00. Gain tails replicate equally (+0.80, +0.66, +0.50).
   - The all-domain aggregate stays at the block: +0.030, −0.024, +0.027 and −0.006 on the four dates.
2. **Size of the specific loss beyond ordinary quiet chromatin of the same fragment count. It is small and only in the most extreme tail of control H3K27me3-only domains (`me3_no_active`, 12,767 domains).**
   - The 5% loss tail measures −0.67, against −0.61 for count-matched quiet windows. The difference is −0.06 (split range −0.13 to −0.01; beyond quiet on 10 of 12 held-out date measurements).
   - With intergenic quiet as the reference the difference is −0.10 (−0.16 to −0.06; 12 of 12).
   - The 10% and 20% tails do not differ from quiet windows (−0.01 and +0.06).
   - Domains that replicate a loss beyond the count-stratified quiet band hold 3.0% of control me3-only fragments, against 2.0% expected from quiet windows. The net is **+1.0 percentage point** (split range 0.70–1.25), or +1.3 with the intergenic reference.
   - Across all domains the net is +0.35 points (0.21–0.45).
   - Against the local ±250 kb surround the net is −1.6 points: no specific loss.
3. **The quiet reference is not a homogeneous block.**
   - Mutant/control ratios in quiet chromatin vary reproducibly at megabase scale. 1 Mb maps correlate at r = 0.91–0.96 between single collection dates.
   - The structure is specific to H2AK119ub: the same maps for H3K27ac correlate with it at r = −0.15 and for H3K27me1 at r = −0.50, and H3K4me3 maps are not reproducible.
   - It tracks local control density measured on the other dates (r = 0.48–0.53).
   - Losses concentrate in clustered chemosensory and secretory gene families (Vmn, Olfr, Skint, Mup, Esp, Scgb). Gains concentrate in gene-poor regions with long neuronal genes (Cadm2, Kcnip4, Cntnap5a, Pcdh9, Epha5).
   - The brief's description of the non-gaining genome "falling as a block" is true of the mean only.
4. **Against the local surround, domains gain.** Domains sit +0.08 to +0.16 above quiet chromatin within ±250 kb on all four dates. Their neighbourhoods sit −0.09 to −0.17 below the global block.
5. **Against density-matched quiet chromatin, domains sit lower, but on thin support.**
   - At equal control density (measured on selection dates), quiet windows not touching any DiffBind peak gain +0.22 to +0.26 beyond the block in density deciles 2–4. Mean n per split is 1,070, 194 and 40 windows.
   - Domains sit at −0.14 to +0.01 in the same deciles. Against the local reference the gap shrinks to 0.02–0.06.
   - Dense quiet windows increasingly touch DiffBind peaks (19–58% in deciles 2–5). No quiet window reaches the densities of the upper half of domains.
6. **Hox clusters are a real but exceptional case.**
   - All four lose on every date against the global block, by −0.24 to −1.02.
   - HoxB lies at the 0.5th percentile of domains and the 0.15th percentile of count-matched quiet windows.
   - Against the ±250 kb surround, HoxA stays negative on 4/4 dates and HoxB on 3/4, while HoxC and HoxD are near zero.
7. **DiffBind "down" peaks lose about −0.35 beyond the block, and the loss survives held-out selection, but it is not exceptional.**
   - A same-size bottom tail of the DiffBind consensus, selected on two dates, measures −0.35 (range −0.39 to −0.29) on held-out dates, matching the in-sample −0.34.
   - The same-size tail of count-matched quiet windows reaches −0.57. Gains at ub peaks (+0.87) far exceed quiet windows (+0.26); losses do not.
   - Down peaks hold 63.5% of their control fragments in control H3K27me3-only bins.

The claim most in need of independent review is the reading of the density gradient. If mutant libraries carry more H2AK119ub signal relative to uniform background, shares rise in dense regions and fall in sparse ones. That would produce items 3 and 5 without any locus-specific biology. Shares cannot separate this from redistribution toward ub-rich chromatin. A proposed test is in [Next test](#next-test).

## Methods

**Fragments and units.**
- Unique MAPQ≥30 autosomal fragments are assigned to 50 bp bins by midpoint, as in [composition.py](../code/composition.py).
- [cache_bins.py](code/cache_bins.py) caches per-library bin counts. It reproduces `n_unique` and all eight class totals of [counts_H2AK119ubLate.tsv](../results/counts_H2AK119ubLate.tsv) exactly for all 12 libraries ([log](logs/cache_bins.log)).
- Only readable bins (classes 0–6) are counted. Shares use each library's readable total.
- Counts are pooled within genotype within date. Pooled-count log ratios differ from the mean-of-log ratios in [date_effects.tsv](../results/date_effects.tsv) by ≤0.0017 for the quiet shift.

**Regions.**
- Control H3K27me3 consensus peaks (`K27me3_ctrl.bed`): 15,198 intervals, 15,091 autosomal. The 107 on chrX have no autosomal fragments and are dropped.
- 1,707 overlap a control H3K27ac, H3K4me3 or ATAC peak (`me3_with_active`); 13,384 do not (`me3_no_active`).
- With a minimum genotype-symmetric abundance of T ≥ 10 fragments per 10⁷ (mean of the 8 genotype-date pools), 14,454 domains pass (12,767 no-active). They hold 10,292,913 of 10,351,483 pooled control fragments.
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
  - Windows lie inside one run of quiet-or-unreadable bins and cross no peak, flank, Cre or blacklist bin. The hard-masked reference breaks quiet chromatin into 1.9 million readable runs averaging about 490 bp, so windows may span masked bins, as domains do.
  - Windows are reweighted to the domains' T deciles ("T-matched"). This yields 45,273 windows, 43,060 with T ≥ 10.
  - The task asked for quiet windows of similar count and width. Because quiet chromatin is about 4.3× less dense, both cannot hold at once.
- **Same-width windows** (k = 1) match width and have about 4× fewer fragments. The density strata compare at equal density.
- **Binomial.** Each domain's own per-date totals are resampled at the zero-excess mutant fraction against its own reference (5 resamples). This is pure counting noise.
- The ub-consensus universe (40,852 peaks) is too large for non-overlapping placement in one draw, so its peaks are randomly partitioned across the three draws (k = 4.84).

**"Beyond the band"** means beyond the null's 5th (95th) percentile in both the selection pair and the held-out pair. Thresholds are computed within domain T deciles, and the same rule is applied to the null to give its replicated rate.
- With the binomial null this tests a replicated departure from the reference (the noise band).
- With quiet windows it tests specificity against quiet chromatin of the same abundance (the quiet band).

## Results

### 1. Held-out tails

Raw rank, T ≥ 10; mean over 6 splits, with the split range for domains. "Dates beyond" counts how many of the 12 held-out date measurements (6 splits × 2 dates) are more extreme than the quiet windows. Full table: [tails_summary.tsv](results/summary/tails_summary.tsv).

**Loss tails**

| Subset | Reference | Tail | Domains (range) | Quiet, T-matched | Quiet, same width | Binomial | Domains − quiet (range) | Dates beyond |
|---|---|---|---|---|---|---|---|---|
| all (14,454) | global | 5% | −0.66 (−0.75, −0.58) | −0.61 | −0.53 | −0.00 | −0.05 (−0.12, −0.00) | 7 |
| all | global | 10% | −0.59 (−0.66, −0.52) | −0.59 | −0.50 | −0.00 | +0.00 (−0.06, +0.05) | 6 |
| all | global | 20% | −0.49 (−0.55, −0.43) | −0.56 | −0.46 | −0.00 | +0.07 (+0.03, +0.11) | 0 |
| all | local ±250 kb | 5% | −0.42 (−0.48, −0.37) | −0.56 | −0.45 | −0.00 | +0.14 | 0 |
| all | local ±250 kb | 10% | −0.35 (−0.41, −0.31) | −0.48 | −0.40 | −0.00 | +0.13 | 0 |
| all | local ±250 kb | 20% | −0.27 (−0.32, −0.24) | −0.40 | −0.33 | −0.00 | +0.13 | 0 |
| no-active (12,767) | global | 5% | −0.67 (−0.75, −0.59) | −0.61 | −0.54 | −0.00 | −0.06 (−0.13, −0.01) | 10 |
| no-active | global | 10% | −0.60 (−0.68, −0.54) | −0.59 | −0.50 | −0.00 | −0.01 (−0.07, +0.03) | 6 |
| no-active | global | 20% | −0.50 (−0.57, −0.45) | −0.56 | −0.46 | −0.00 | +0.06 (+0.01, +0.09) | 2 |
| no-active | intergenic | 5% | −0.71 (−0.78, −0.64) | −0.62 | −0.52 | −0.00 | −0.10 (−0.16, −0.06) | 12 |
| no-active | intergenic | 10% | −0.64 (−0.71, −0.58) | −0.61 | −0.51 | −0.00 | −0.03 (−0.09, +0.01) | 7 |
| no-active | local ±250 kb | 5% | −0.41 (−0.47, −0.36) | −0.55 | −0.43 | −0.00 | +0.14 | 0 |
| no-active | local ±250 kb | 10% | −0.35 (−0.41, −0.30) | −0.48 | −0.39 | −0.00 | +0.13 | 0 |

**Gain tails**

| Subset | Reference | 5% (quiet T-matched) | 10% | 20% |
|---|---|---|---|---|
| all | global | +0.80 (+0.93) | +0.66 (+0.73) | +0.50 (+0.50) |
| all | local ±250 kb | +0.77 (+0.61) | +0.65 (+0.47) | +0.51 (+0.33) |
| no-active | global | +0.81 (+0.90) | +0.67 (+0.69) | +0.51 (+0.46) |

- **Retention.** In-sample tails lose about a quarter of their size on held-out dates; for example the all-domain global 5% loss tail goes from −0.87 to −0.66.
- **Robustness.** Under z ranking or T ≥ 25, domain-minus-quiet loss differences range −0.03 to +0.12 for all domains and −0.05 to +0.11 for no-active domains (intergenic reference: down to −0.08). They are always positive against local references (+0.11 to +0.24). The pattern holds: at most a small specific loss in the extreme tail, and none against local references.
- **Domains with active overlap** (1,687) have weaker loss and gain tails than quiet windows against the global reference (10%: −0.46 and +0.60, against −0.58 and +0.92).

**Fragment mass lost beyond the noise band** is the selected tail's share of held-out control domain fragments × (1 − 2^(held − binomial)). Against the global block it is 1.2%, 2.4% and 4.6% of all-domain fragments for the 5, 10 and 20% loss tails; gain tails add 2.7%, 4.6% and 7.3%. Against the quiet windows, the loss-tail mass for all and no-active domains is between −4.1% and +0.3% of domain fragments, across tails, ranks, T thresholds and references. A negative value means domains lose less than matched quiet windows.

### 2. Band calls (task item 5)

Mean over 6 splits; [band_summary.tsv](results/summary/band_summary.tsv). "Fragments" means the share of pooled control domain fragments.

| Subset | Band | Reference | Direction | Domains called | Null rate | Fragments called | Null fragments | Net fragments (range) | Held-out excess of called |
|---|---|---|---|---|---|---|---|---|---|
| all | noise | global | loss | 21.0% | 0.28% | 30.0% | 0.27% | +29.7 | −0.41 |
| all | noise | global | gain | 19.2% | 0.26% | 21.8% | 0.22% | +21.6 | +0.48 |
| all | noise | local ±250 kb | loss | 7.2% | 0.29% | 11.9% | 0.27% | +11.6 | −0.36 |
| all | noise | local ±250 kb | gain | 22.1% | 0.26% | 28.2% | 0.20% | +28.0 | +0.46 |
| all | quiet | global | loss | 1.04% | 1.26% | 2.52% | 2.17% | +0.35 (0.21, 0.45) | −0.76 |
| all | quiet | global | gain | 7.5% | 3.2% | 2.9% | 2.4% | +0.53 | +0.72 |
| all | quiet | local ±250 kb | loss | 0.67% | 1.99% | 1.20% | 2.75% | −1.56 | −0.62 |
| all | quiet | local ±250 kb | gain | 9.9% | 2.6% | 6.3% | 2.4% | +3.8 | +0.73 |
| no-active | noise | global | loss | 21.0% | 0.28% | 30.8% | 0.27% | +30.5 | −0.44 |
| no-active | quiet | global | loss | 1.17% | 1.18% | 3.02% | 1.98% | +1.04 (0.70, 1.25) | −0.77 |
| no-active | quiet | intergenic | loss | 1.29% | 1.07% | 3.22% | 1.96% | +1.26 (1.06, 1.49) | −0.80 |
| no-active | quiet | local ±250 kb | loss | 0.60% | 1.91% | 1.02% | 2.58% | −1.56 | −0.66 |

- **The noise band answers whether the departure from the reference replicates.** About 30% of domain fragments sit in domains whose loss beyond the global block replicates, and a similar share replicates a gain.
- **The quiet band answers whether domains lose more than quiet chromatin of the same abundance.** Only the H3K27me3-only domains show a small net excess, +1.0 to +1.3 points of their fragments, and only against global or intergenic references.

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

**The map tracks density.** The ub map on one date pair correlates with log2 control quiet density on the other pair at r = 0.48–0.53 (Spearman 0.51–0.66), over 4 pairings ([map_vs_density_1mb.tsv](results/map_vs_density_1mb.tsv)). Density accounts for about a quarter of the megabase variance. The landscape and the density gradient of item 5 overlap but are not identical.

**Window-level structure.** For the final null windows (about 10 kb), [probe_null_windows.py](code/probe_null_windows.py) gives a cross-half correlation of 0.855 ([log](logs/probe_null_windows.log)). Excluding the 2.2% of windows touching a DiffBind peak leaves the held-out 5% tails nearly unchanged (−0.54 and +0.76). Window excess correlates with T (Spearman 0.42) but not with genic fraction (−0.01).

**Gene content** of the 20 most negative and 20 most positive 1 Mb bins, from GENCODE vM25 gene names ([extreme_1mb_bins_genes.tsv](results/extreme_1mb_bins_genes.tsv)):
- **Loss bins** contain clustered chemosensory and secretory gene families: Vmn1r/Vmn2r (chr7:8–26, chr17:18–19), Olfr (chr2:88–89, chr9:19), Skint (chr4:112–113), Mup (chr4:60), Esp (chr17:39) and Scgb (chr7:32).
- **Gain bins** contain 0–3 genes against a genome-wide mean of 8.9. Those genes include long neuronal genes: Cadm2, Kcnip4, Cntnap5a, Pcdh9, Epha5, Sema3a, Zfp804a and Ptprk.
- chr12:114 Mb (the Igh region in mm10) has no gene records in this annotation, so it is not labelled.
- In the run-3 window set, 5 of the 40 most extreme bins touched the lab blacklist.

### 5. Density dependence

Sources: [density_summary.tsv](results/summary/density_summary.tsv) and, with windows touching DiffBind peaks removed, [density_strata_ubpeak_check_q01_summary.tsv](results/density_strata_ubpeak_check_q01_summary.tsv), [local250 version](results/density_strata_ubpeak_check_local250_summary.tsv) and [touching fractions](results/density_null_ubpeak_touch.tsv). Strata are deciles of domain control density, measured on the selection dates only. Values are held-out excess; n is the mean number of quiet windows per split.

| Domain density decile | Domains, global | Quiet windows (all), global | Quiet windows not touching a ub peak, global (n) | Fraction of quiet windows touching a ub peak | Domains, local | Quiet not touching, local |
|---|---|---|---|---|---|---|
| 1 | −0.23 | −0.09 | −0.13 (38,936) | 2% | −0.02 | −0.09 |
| 2 | −0.14 | +0.31 | +0.22 (1,070) | 19% | +0.01 | +0.08 |
| 3 | −0.07 | +0.39 | +0.26 (194) | 32% | +0.06 | +0.11 |
| 4 | +0.01 | +0.39 | +0.24 (40) | 44% | +0.10 | +0.13 |
| 5 | +0.05 | +0.34 (20) | — | 58% | +0.14 | — |
| 6–10 | +0.09 to −0.04 | no windows | no windows | — | +0.19 to +0.05 | — |

- Deciles 1–5 hold about 25% of domain fragments; the top decile holds 30%.
- Same-width quiet windows not touching ub peaks give +0.19, +0.27, +0.29, +0.33 and +0.38 in deciles 2–6.

Two readings fit. If mutant libraries carry relatively more signal and less uniform background, dense regions gain share and sparse regions lose it. Alternatively, H2AK119ub redistributes toward ub-rich chromatin. Shares alone cannot separate them. Under either reading, H3K27me3 domains sit below the trend that quiet chromatin of similar density follows. The gap is 0.23–0.36 against the global reference and 0.02–0.06 against the local reference, in deciles 2–4 only.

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
- **Few units.** There are 4 collection dates, two of them 1v1. The 6 splits are 3 complementary pairs, so no p-values are given; ranges and counts of held-out dates are descriptive.
- **Choice of reference decides the answer.** The global block, intergenic quiet, the local surround, count-matched quiet and density-matched quiet each give a different sign or size of "specific loss". None is privileged by these data.
- **Count matching and width matching cannot both hold.** Count-matched windows are about 4.3× longer than domains. Equal-density comparison exists only for the sparser half of domains, and the densest quiet windows partly overlap DiffBind peaks.
- **Local references may absorb domain-wide biology.** Quiet surrounds near Polycomb clusters may themselves carry sub-threshold Polycomb chromatin.
- **The density gradient has two readings**, technical signal-to-background or biological; see item 5.

## Next test

Fit a two-component share model per date pair. Model the 1 Mb quiet log ratio as a function of 1/density, which a specific-signal-plus-uniform-background mixture predicts. Fit on two dates and predict the other two, then ask:
- How much of the megabase landscape and of the domain excess the fitted background term explains.
- Whether H3K27me3 domains fall below the extrapolated curve.

Spike-in or total-ub scaling information, if the lab has it, would settle the absolute direction.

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
| [density_check](logs/density_check.log) | Review follow-ups: ub-peak-free density strata, map versus density, gene content. |

## Reproduce

```bash
cd /data2/codex/research/investigations/ub_composition/specific
export MPLCONFIGDIR=/data2/codex/work/cache/mpl OMP_NUM_THREADS=4
PY=/data2/codex/work/environments/astra/bin/python
$PY code/cache_bins.py           # ~1 min; writes /data2/codex/work/scratch/opus/specific/bins/*.npz (~2 GB)
$PY code/specific.py             # ~15 min; peak tables, nulls (scratch), held-out tails, bands, covariances, density, Hox
$PY code/down_peaks.py           # DiffBind in-sample and size-matched held-out analysis
$PY code/regional_maps.py        # 1 Mb quiet maps for four marks (writes scratch regional_counts_1mb.tsv.gz)
$PY code/density_check.py        # review follow-ups (needs the outputs above)
$PY code/probe_null_windows.py   # window-level probe of the quiet null (run from this directory)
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

*Test.* Per-domain excess against global, intergenic, ±250 kb and ±1 Mb quiet references. Tails were selected on two dates and measured on the other two (6 splits). Three nulls: count-matched quiet windows, same-width windows and a binomial resample. A size-matched held-out tail was run for DiffBind down peaks.

*Outcome.*
- Domain heterogeneity replicates and is symmetric: bottom and top 10% at −0.59 and +0.66 against the global block, with the binomial null at 0.00.
- Beyond count-matched quiet chromatin, H3K27me3-only domains show a small specific loss confined to the most extreme 5%: −0.06 to −0.10 log2, holding +1.0 to +1.3 points of their control fragments net of the quiet band.
- Against the ±250 kb surround there is none, and domains sit +0.08 to +0.16 above it.
- Against density-matched, ub-peak-free quiet windows, domains are lower by 0.23–0.36 (global) or 0.02–0.06 (local), measurable in domain density deciles 2–4 only.
- Quiet chromatin carries an H2AK119ub-specific megabase landscape (r = 0.91–0.96 between dates) that correlates 0.5 with control density.
- HoxB and HoxA are outliers.
- DiffBind down: held-out −0.35, against −0.57 for the same-size quiet tail.

*Conclusion.* Supported: a small specific domain loss (≤0.1 log2, about 1% of domain fragments) beyond comparable quiet chromatin, under global references only. Unresolved: depletion relative to a density-dependent expectation, which depends on a technical or biological reading of the density gradient. Revised: the "block" description of non-gaining chromatin.
