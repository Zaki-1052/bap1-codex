# Study - Ub Composition - Sensitivity - Overview

<!-- research/investigations/ub_composition/sensitivity/README.md -->
# Sensitivity of the adult H2AK119ub whole-library composition result

> **Read first (added by primary Opus, December 19, 2026, 23:15 UTC).** This delegated report is kept as written. Several of its statements were later revised or withdrawn; the replacements, with sources, are listed in [Superseded statements in delegated reports](../README.md#superseded-statements-in-delegated-reports) (2 rows for this folder). The current reading is in [../README.md](../README.md) and [OPUS_REPORT.md](../../../OPUS_REPORT.md).

Delegated analysis for primary Opus, 2026-12-19 10:15–11:20 UTC. Builds on [../code/composition.py](../code/composition.py) and [../code/summarize.py](../code/summarize.py). Their outputs in [../results/](../results/) and `labels_50bp.npz` were not modified; sha256 was rechecked.

## Answer in brief

### 1. Read filters and the reference mask do not move the primary result

H3K27me3-only domains minus quiet chromatin, unmatched and date-paired, stays between −0.04 and +0.03 log2 mutant/control share under every setting tested ([figure, panel A](figures/me3_minus_quiet_sensitivity.pdf)):

* no duplicate collapsing;
* MAPQ ≥1 or ≥42;
* fragments <150 or 150–300 bp;
* the full-mm10 remap, at MAPQ ≥30 or ≥1.

### 2. The near-zero me3_only − quiet value hides a distance dependence that comes mostly from quiet DNA

Compare each class against the nearest control H3K27ac peak ([panel B](figures/me3_minus_quiet_sensitivity.pdf)):

| Distance | me3_only | quiet | me3_only − quiet | Dates negative (difference) |
|---|---:|---:|---:|---:|
| 5–10 kb | −0.117 | +0.107 | −0.225 | 4/4 |
| 10–20 kb | −0.203 | +0.002 | −0.205 | 4/4 |
| 20–50 kb | −0.233 | −0.090 | −0.143 | 4/4 |
| 50–100 kb | −0.242 | −0.160 | −0.082 | 4/4 |
| 100–200 kb | −0.207 | −0.226 | +0.019 | 2/4 |
| 200–500 kb | −0.157 | −0.249 | +0.092 | 0/4 |
| >500 kb | −0.005 | −0.243 | +0.238 | 0/4 |

**me3_only is nearly flat.** From 5 to 500 kb it sits at −0.12 to −0.24, about the level quiet DNA reaches beyond 100 kb. Only the >500 kb stratum departs, at −0.005; that stratum is 18% of me3_only territory.

**quiet has a steep gradient**, from +0.11 down to −0.25. The sign change of the difference therefore comes mainly from quiet's gradient.

**Near active elements, two readings remain open.** The data cannot separate "H3K27me3-only domains lose H2AK119ub" from "they do not share the proximity gain while all non-gaining DNA is diluted". The scale is compositional.

**Robustness of the strata** ([far_check.tsv](results/far_check.tsv), [code](code/check_far.py)). This independent recount reproduces every stratum value.
* Leave-one-chromosome-out ranges are narrow: −0.241 to −0.211 at 5–10 kb, and +0.219 to +0.254 at >500 kb.
* All 19 chromosomes contribute to every stratum, and none holds more than 12% of its territory.
* No me3_only territory lies in the Math1-Cre regions. Excluding those regions from quiet changes >500 kb from +0.238 to +0.260.
* Individual large domains within a chromosome were not examined.

**A single distance-standardised number is misleading.** Standardising gives +0.032 (0/4 dates negative). It is dominated by the 72% of me3_only territory beyond 100 kb, so do not quote it alone.

**Control H2AK119ub peaks outside H3K27me3 (ub_other).** Relative to equidistant quiet DNA they rise steadily with distance: +0.08 at 5–10 kb, +0.28 at 50–100 kb, +0.50 at 200–500 kb and +0.69 at >500 kb. Leave-one-chromosome-out minimum is +0.671.

### 3. The change is a smooth gradient with distance from active elements, not a focal effect at peaks

Quiet bins are ≥5 kb from every control peak of any mark. Restricted further to bins in no DiffBind H2AK119ub peak of any kind, intergenic DNA gives:

| Distance | log2 mut/ctrl share | Dates negative |
|---|---:|---:|
| 5–10 kb | +0.36 | 0/4 |
| 10–20 kb | +0.19 | 0/4 |
| 20–50 kb | +0.04 | 0/4 |
| 50–100 kb | −0.10 | 4/4 |
| 100–200 kb | −0.21 | 4/4 |
| 200–500 kb | −0.27 | 4/4 |
| >500 kb | −0.29 | 4/4 |

* The fall is monotonic.
* The share is clearly elevated through 10–20 kb.
* 20–50 kb (+0.04) cannot be distinguished from the unknown neutral point of a compositional ratio.

**Inside gene spans**, the same restriction loses from 5 kb on: −0.09 at 5–10 kb, −0.23 at 20–50 kb, −0.28 at 100–200 kb.

**All readable bins.** The intergenic gain peaks at 0.5–1 kb (+0.86), next to rather than inside acetylated peaks (+0.65 in peak). [Figure](figures/distance_profile.pdf).

### 4. Gene-body loss does not scale up with expression

Silent genes lose the most, and expressed gene bodies have a flatter profile across distance. Quiet gene bodies, mean of 4 dates ([figure](figures/expression_tiers.pdf)):

| Group | Unadjusted | Standardised to the H3K27ac-distance mix of all quiet gene bodies |
|---|---:|---:|
| Top expression tertile | −0.168 | −0.152 |
| Middle tertile | −0.187 | −0.186 |
| Bottom tertile | −0.245 | −0.200 |
| Silent: not in the RNA model (median control TPM 0; 0.1% have TPM > 1) | −0.380 | −0.278 |
| Quiet intergenic | −0.126 | — |

**Contrasts.**

* Top − bottom tertile: +0.077 unadjusted (4/4 dates positive). After distance standardisation it shrinks to +0.048 (1/4 dates negative).
* Silent − top tertile: −0.126 standardised (4/4 dates).

**By distance.**

| Distance | Bottom tertile | Silent | Top tertile |
|---|---:|---:|---:|
| 5–10 kb | +0.107 | +0.097 | −0.096 |
| 10–20 kb | −0.059 | −0.085 | −0.165 |
| 50–100 kb | −0.267 | −0.347 | −0.217 |
| 200–500 kb | −0.287 | −0.507 | −0.108 |
| >500 kb | −0.232 | −0.518 | −0.034 |

* Bottom-tertile and silent bodies gain near active elements and lose heavily far from them.
* Top-tertile bodies change less across the range. They do lose more than bottom-tertile bodies at 5–50 kb.
* Silent bodies lose most in every stratum from 20 kb outward.

**Interpretation (not established here).** H2AK119ub share is redistributed toward the 0–20 kb neighbourhoods of active elements. It is diluted from DNA far from them, most strongly in silent genes. H3K27me3-only domains do not share the proximity gain beyond 2 kb. The 0.8% of their territory within 2 kb of an H3K27ac peak gains +0.12 to +0.18. Remote ones (>500 kb) and remote control H2AK119ub peaks hold or gain relative share.

## Design and definitions

* **Unit.** A collection date pairs mutant and control libraries. There are four dates for the 12 lab-index libraries and three single pairs (pairs 1, 2, 6) for the full-mm10 comparison.
  * Per date: mean log2(share) over mutants minus mean log2(share) over controls.
  * Dates are never pooled. Reported: means over dates, per-date ranges and the number of negative dates.
  * No p-values or intervals: there are four units.
* **Share.** Fragments with midpoint in a class divided by fragments in all readable classes of the same library, as in the primary analysis. Shares are compositional:
  * A uniform change in total H2AK119ub per nucleus is invisible.
  * A gain in one class forces losses elsewhere.
  * Only differences between classes are scale-free.
* **Classes.** The 50 bp grid and priority rules are unchanged from the primary: control-only peaks, described in the docstring of [code/composition_copy.py](code/composition_copy.py). Quiet bins are ≥5 kb from every control H3K27me3, H3K27ac, H3K4me3, ATAC or H2AK119ub peak.
* **Fragments.** Proper autosomal pairs from the [lab-index parquets](../../fragments/README.md) and the [full-mm10 remap](../../masking/ubiquitin.md). MAPQ is the minimum of the two mates. Midpoint = left + span // 2.
* **Distance.** From the bin centre to the nearest edge of the control H3K27ac consensus peaks (19,463 BED intervals, merged first).
  * A bin overlapping a peak is "in peak".
  * Classes: 0–0.5, 0.5–1, 1–2, 2–5, 5–10, 10–20, 20–50, 50–100, 100–200, 200–500 and >500 kb.
* **Genic.** Inside any vM25 gene span in the lab's BED, which is ~95% protein-coding. "Intergenic" therefore includes lncRNA and other non-coding loci.

## Validation

* **Label builder.** Run with a 5 kb flank on the lab FASTA, the copy reproduces all 57 arrays of the primary `labels_50bp.npz` bit for bit ([log](logs/build_flank5000_rebuild.log)).
* **Counting engine.** Its primary filter reproduces every value of the H2AK119ubLate rows in the primary `results/date_effects.tsv`: max abs difference 8.3 × 10⁻¹⁷ ([validation.tsv](results/validation.tsv)). All 12 `n_q30_dedup` values equal the primary `n_unique`.
* **Fragment totals.** Full-mm10 unique fragments for pairs 1, 2 and 6 sum to 185,049,191, and the lab-index totals for the same six libraries to 101,112,458. Both match [../../masking/ubiquitin.md](../../masking/ubiquitin.md).
* **Chromosome coding.** The maximum fragment end lies at 99.82–99.95% of the named chromosome's length on every chromosome, in both fragment sets.
* **Sum checks in code.** Every scheme's counts sum to the filter total. The tier split reproduces quiet_genic and quiet_inter.
* **Independent recomputation.** Distance and tier arrays were recomputed on 20,000 random bins with bioframe.closest and direct coordinate predicates: 0 distance-class mismatches and 0 tier mismatches ([log](logs/verify_arrays.log), [sample](results/verify_arrays_sample.tsv.gz)).

## Results by task

### (a)–(c) Read filters and fragment length

[filters_summary.tsv](results/filters_summary.tsv) · [per date](results/filters_date_effects.tsv) · [per library](results/filters_library_shares.tsv). Mean over 4 dates:

| Filter | quiet | me3_only | active | ov_up | ov_down | me3_only − quiet |
|---|---:|---:|---:|---:|---:|---:|
| Primary: MAPQ≥30, deduplicated | −0.164 | −0.165 | +0.330 | +0.711 | −0.512 | −0.001 |
| (a) no duplicate collapsing | −0.164 | −0.166 | +0.324 | +0.712 | −0.519 | −0.002 |
| (b) MAPQ≥1 | −0.162 | −0.158 | +0.333 | +0.719 | −0.503 | +0.005 |
| (b) MAPQ≥42 | −0.163 | −0.167 | +0.327 | +0.708 | −0.515 | −0.004 |
| (c) <150 bp | −0.165 | −0.151 | +0.312 | +0.715 | −0.534 | +0.014 |
| (c) 150–300 bp | −0.158 | −0.197 | +0.371 | +0.722 | −0.522 | −0.040 |
| >300 bp (completeness only) | −0.159 | −0.134 | +0.281 | +0.637 | −0.466 | +0.025 |

**Duplicates.** 9–21% per library (mean 15.2% in controls, 14.1% in mutants).

**Fragment length.** The share of fragments under 150 bp varies widely: 38% (Ctrl6) to 71% (Ctrl1), and 60% (Mut1) to 71% (Ctrl1) within one date.

* **Mono-nucleosome fragments (150–300 bp):** me3_only − quiet is −0.040, negative on 4/4 dates (−0.070, −0.005, −0.033, −0.052). This is the only filter setting with a consistent sign. The effect is small, about 3% in share.
* **Sub-nucleosomal fragments (<150 bp):** +0.014, negative on 2/4 dates.

### (d) Flank radius

[flank_summary.tsv](results/flank_summary.tsv) · [per date](results/flank_date_effects.tsv) · [territory](results/flank_territory.tsv). The radius moves territory between flank and quiet. Peak classes are untouched.

| Flank | flank, % readable | quiet, % readable | quiet | flank | me3_only − quiet | dates negative |
|---|---:|---:|---:|---:|---:|---:|
| 2 kb | 9.0 | 79.6 | −0.121 | +0.231 | −0.044 | 4/4 |
| 5 kb (primary) | 18.7 | 69.9 | −0.164 | +0.161 | −0.001 | 2/4 |
| 20 kb | 43.2 | 45.4 | −0.233 | +0.049 | +0.068 | 0/4 |

me3_only stays at −0.165 at every radius. The sign of the comparison follows the reference: quiet's own loss deepens as near-peak territory is reassigned to flank.

### Distance-resolved me3_only versus quiet

Added; motivated by (d) and (g). [code/matched.py](code/matched.py) · [summary](results/matched_summary.tsv) · [per date](results/matched_date_effects.tsv) · [territory by distance](results/matched_territory_by_distance.tsv).

**Territory by distance to the nearest H3K27ac peak.**

| Class | 5–50 kb | 50–100 kb | 100–200 kb | 200–500 kb | >500 kb |
|---|---:|---:|---:|---:|---:|
| me3_only | 11.7% | 15.1% | 22.0% | 31.9% | 18.4% |
| quiet | 25.4% | 13.3% | 14.9% | 21.6% | 24.8% |

A further 0.8% of me3_only lies within 5 kb, where quiet does not exist.

**log2 mut/ctrl share by distance.**

| Distance | me3_only | quiet |
|---|---:|---:|
| 5–10 kb | −0.117 | +0.107 |
| 10–20 kb | −0.203 | +0.002 |
| 20–50 kb | −0.233 | −0.090 |
| 50–100 kb | −0.242 | −0.160 |
| 100–200 kb | −0.207 | −0.226 |
| 200–500 kb | −0.157 | −0.249 |
| >500 kb | −0.005 | −0.243 |

**Per-stratum differences.** The brief gives the means. Per-date values are under `group == by_distance_me3_only_minus_quiet`. The range across dates is −0.327 to −0.177 at 5–10 kb and +0.198 to +0.292 at >500 kb.

**Direct standardisation.** Quiet counts are re-weighted to me3_only territory per distance class; observed me3_only is restricted to the common strata.

* Distance only: +0.032 (dates +0.065, +0.001, +0.047, +0.016).
* Distance × genic: +0.027 (one date −0.006).

Both weighted averages hide the sign change.

**Limit.** Distance class is only one proxy for neighbourhood activity. Compartment, lamina association, gene density and CpG content were not matched.

### (e) Full UCSC mm10 versus the laboratory hard-masked index

**Setup.**

* Same trimmed reads for pairs 1, 2 and 6: Ctrl1/Mut1 2023-09-27, Ctrl2/Mut2 2024-01-03, Ctrl6/Mut6 2025-05-14.
* Full-mm10 labels use the same control peak BEDs. Only readability changes: non-N ≥50% in full mm10, plus assembly gaps.
* Settings prefixed `q1__` use MAPQ ≥1.

[fullmm10_summary.tsv](results/fullmm10_summary.tsv) · [per date](results/fullmm10_date_effects.tsv) · [territory](results/fullmm10_territory.tsv) · [lab × full class cross-tab](results/fullmm10_territory_crosstab_bp.tsv) · [per-library hidden shares](results/fullmm10_library_shares_split.tsv).

| Mean of 3 single pairs | lab index, lab labels | full mm10, lab labels | full mm10, full labels | full mm10, full labels, MAPQ≥1 |
|---|---:|---:|---:|---:|
| quiet | −0.152 | −0.151 | −0.147 | −0.146 |
| me3_only | −0.185 | −0.188 | −0.177 | −0.164 |
| active | +0.312 | +0.316 | +0.331 | +0.342 |
| flank | +0.167 | +0.176 | +0.216 | +0.223 |
| me3_only − quiet | −0.033 | −0.037 | −0.030 | −0.018 |

**The reference mask does not change the me3_only versus quiet comparison.** Its date values move from (+0.036, −0.042, −0.094) to (+0.012, −0.012, −0.091).

**Why the three-pair subset differs from the 12-library primary (−0.001).** The 2025-05-14 date uses only pair 6 here (−0.094, versus −0.010 with both pairs). This is sampling, not mapping.

**Territory hidden by the lab mask.** 1,050 Mb of autosomal sequence is readable in full mm10 but not on the lab index. The control peaks were called on the masked index, so nearly all of this territory falls in classes away from peaks:

| Class | Hidden (Mb) | % of the class's full-mm10 territory |
|---|---:|---:|
| quiet_inter | 621 | 54 |
| quiet_genic | 252 | 38 |
| flank | 170 | 40 |
| me3_only | 1.6 | 3.8 |
| ub_other | 2.3 | 4.4 |
| active | 2.7 | 4.3 |
| bivalent | 0.03 | 1.3 |

In full-mm10 mapping, this territory holds 33.7–35.0% of each library's MAPQ≥30 fragments (controls 33.9–35.0%, mutants 33.7–34.2%) and 36.1–37.4% at MAPQ≥1. In the hidden territory itself, mean of 3 pairs:

| Hidden-territory class | MAPQ≥30 | Pairs negative | MAPQ≥1 |
|---|---:|---:|---:|
| quiet | −0.155 | 3/3 | −0.163 |
| me3_only | −0.140 | 3/3 | −0.130 |
| flank | +0.262 | 0/3 | +0.261 |
| active | +0.513 | 0/3 | +0.523 |
| all hidden territory | −0.017 | 3/3 | −0.033 |

**Uniquely mappable masked sequence behaves like readable territory of the same class.** There is no masked-sequence-specific rise of H2AK119ub in quiet chromatin. Scope:

* The claim covers only sequence where reads can be placed (MAPQ ≥30 or ≥1).
* High-copy repeats with MAPQ 0 remain unmeasured.
* I did not check here that the lab mask corresponds to RepeatMasker annotation.

### (f) Quiet chromatin split by adult control nuclear RNA

[expression_summary.tsv](results/expression_summary.tsv) · [per date](results/expression_date_effects.tsv) · [territory](results/expression_territory.tsv) · [gene join and tiers](results/gene_expression_tiers.tsv) · distance-standardised and per-distance rows in [matched_summary.tsv](results/matched_summary.tsv).

**Gene join.** 20,593 autosomal vM25 genes, joined to vM10 RNA rows by symbol and chromosome:

| Outcome | Genes |
|---|---:|
| Matched with span overlap | 19,581 |
| Matched by symbol and chromosome only | 2 |
| Unmatched (own category) | 1,010 |
| Matched but absent from the DESeq2 normalised-count table: "silent", median control TPM 0 (own category) | 5,448 |
| In the model; tertiles computed on these | 14,135 |

**Expression measure.** Mean over the 7 adult control columns: SRR37101549, 560, 571, 582, 593, 609 and 610 (RNAseqLateCtrl7…1).

| Ranking | Tertile cut points |
|---|---|
| Normalised counts | 39.9 and 204.9 |
| TPM sensitivity (salmon transcript TPM summed per gene) | 4.04 and 18.45 |

A bin inside several genes takes the highest tier.

**TPM ranking.** Top − bottom is +0.075 unadjusted and +0.046 standardised. Silent − top is −0.126 standardised.

**The three groups as specified:**

| Group | log2 mut/ctrl share |
|---|---:|
| Genic-expressed (T3) | −0.168 |
| Genic-low or not expressed (T1, T2 and silent) | −0.239 |
| Intergenic | −0.126 |

Each is negative on 4/4 dates.

**All genic bins outside control H3K27me3** (any class, including flanks and peaks):

| Genic group | log2 mut/ctrl share |
|---|---:|
| Top tertile | +0.013 |
| Middle tertile | +0.010 |
| Bottom tertile | −0.069 |
| Silent | −0.210 |
| Intergenic, same restriction | +0.056 |

### (g) Distance profile to the nearest control H3K27ac peak

[distance_summary.tsv](results/distance_summary.tsv) · [per date](results/distance_date_effects.tsv) · [density by genotype](results/distance_enrichment_by_genotype.tsv).

**Restrictions.**

1. All readable bins.
2. Excluding control H3K27me3 peak bins.
3. Additionally excluding DiffBind H2AK119ub up/down full peaks.
4. Quiet classes only, with no DiffBind H2AK119ub peak of any kind (`ovl == 0`). This is the cleanest test of spread, because quiet bins are ≥5 kb from every control peak of any mark.

**Intergenic, all readable bins:**

| Distance | log2 mut/ctrl share |
|---|---:|
| In peak | +0.65 |
| 0–0.5 kb | +0.83 |
| 0.5–1 kb | +0.86 |
| 1–2 kb | +0.78 |
| 2–5 kb | +0.57 |
| 5–10 kb | +0.37 |
| 10–20 kb | +0.22 |
| 20–50 kb | +0.09 |
| 50–100 kb | −0.02 (3/4 dates negative) |
| 100–200 kb | −0.09 |
| 200–500 kb | −0.14 |
| >500 kb | −0.16 |

**Effect of restriction 3.** In-peak falls to +0.35; 0.5–1 kb stays at +0.84. At 5–10, 10–20 and 20–50 kb the values are +0.32, +0.18 and +0.06.

**Genic.** The gain crosses zero near 5 kb and stays negative out to >500 kb.

**Aggregated >50 kb bin, as named in the assignment** ([table](results/distance_over50kb_aggregate.tsv), [code](code/over50.py)):

| Bins | Intergenic | Genic |
|---|---:|---:|
| All readable | −0.108 | −0.132 |
| Quiet only, no DiffBind peak | −0.231 | −0.257 |

All four values are negative on 4/4 dates.

**Density.** Intergenic fragment density relative to the readable genome mean. Geometric mean over libraries within a date, then arithmetic mean over dates:

| Distance | Controls | Mutants |
|---|---:|---:|
| 5–10 kb | 1.15 | 1.48 |
| 10–20 kb | 1.15 | 1.34 |
| 20–50 kb | 1.15 | 1.23 |

Mutants are lower than controls at greater distances:

| Distance | Controls | Mutants |
|---|---:|---:|
| 100–200 kb | 1.03 | 0.97 |
| 200–500 kb | 0.86 | 0.79 |
| >500 kb | 0.60 | 0.53 |

## Caveats

* **Compositional scale.** Shares cannot tell loss of H2AK119ub per nucleus from dilution by gains near elements. Statements concern relative redistribution. The neutral point of every log2 ratio is unknown.
* **Peak sets were called on masked alignments.** Full-mm10 classes for newly readable sequence are therefore almost all quiet or flank by construction, which is why the hidden territory is reported separately.
* **Unequal pairing on one date.** 2025-05-14 has two pairs on the lab index but only one in the full-mm10 comparison.
* **Distance is a coarse proxy.** Distance to an H3K27ac peak stands in for an active neighbourhood. Compartment, gene density, CpG content and lamina association were not matched. The distance-resolved me3 comparison removes one confounder, not all.
* **Expression tiers.**
  * They come from separate adult animals, the nuclear RNA cohort.
  * The vM25 BED is coding-only.
  * "Silent" means absent from the DESeq2 model; control TPM confirms near-zero expression.
* **Length bands depend on library digestion,** which varies more between libraries than between genotypes.
* **Four dates is the experimental sample size.** Sign consistency on 4/4 dates is the strongest statement made.
* **The far-distance classes (>100 kb) were added after seeing results,** following review of the first, open-ended >50 kb class.

## Revisions, failed attempts and fixes

* **Withdrawn headline.** The first version of this README reported the distance-standardised me3_only − quiet (+0.031) as "no sign of an H3K27me3-domain-specific loss". Independent review (advisor) pointed out that it averages over a sign change. The open-ended far bin (>50 kb) carried 87% of me3_only territory. I split that bin into 50–100, 100–200, 200–500 and >500 kb, recounted all libraries, and now report per-stratum differences.
* **Second review: overstated wording corrected.**
  * "me3_only loses more near active elements" is now presented as two profiles. me3_only is nearly flat; quiet DNA has a steep gradient.
  * "The gain extends 10–50 kb" is now stated as a monotonic gradient, clearly positive only through 10–20 kb.
  * The far strata were checked by leave-one-chromosome-out and by Math1-Cre exclusion.
  * An aggregated >50 kb row was added.
* **Standardisation strata.** The first distance-only standardisation included in observed me3_only the 0.8% of its territory that has no quiet counterpart. It is now restricted to common strata.
* **Parallel counting.** `multiprocessing.Pool` failed with `OSError: [Errno 30] Read-only file system` (`/dev/shm`). The engine now runs sequentially, as three processes on disjoint job lists.
* **Summarizer.** The first run failed on a pandas reindex with duplicate labels in the flank-territory fraction. Fixed.
* **verify_arrays.py.**
  * The first draft joined on a per-chromosome bin index, which is not unique across chromosomes; it was fixed to use a unique id before running.
  * The first run was killed after ~10 min because each `NpzFile[key]` access decompressed a whole array. Arrays are now cached.

## Files and reproduction

```bash
cd /data2/codex/research/investigations/ub_composition/sensitivity
PY=/data2/codex/work/environments/astra/bin/python; R=/data2/codex/work/retained/opus/ub_composition
export OMP_NUM_THREADS=1 MPLCONFIGDIR=/data2/codex/work/cache/mpl
$PY code/composition_copy.py --build --labels $R/labels_50bp_flank5000_rebuild.npz --flank 5000   # identity check
$PY code/composition_copy.py --build --labels $R/labels_50bp_flank2000.npz --flank 2000
$PY code/composition_copy.py --build --labels $R/labels_50bp_flank20000.npz --flank 20000
$PY code/composition_copy.py --build --labels $R/labels_50bp_fullmm10_flank5000.npz --flank 5000 --fasta /data2/codex/work/reference_data/mm10.fa
$PY code/labels_extra.py --out $R/labels_50bp_extra.npz --genes_out results/gene_expression_tiers.tsv
O=results/counts   # the run used /data2/codex/work/scratch/opus/sensitivity/counts_v2, then copied here
$PY code/count_variants.py --territory --outdir $O --jobs lab:SRR37101563 lab:SRR37101564 lab:SRR37101565 lab:SRR37101566 lab:SRR37101567 lab:SRR37101568
$PY code/count_variants.py --outdir $O --jobs lab:SRR37101569 lab:SRR37101570 lab:SRR37101572 lab:SRR37101573 lab:SRR37101574 lab:SRR37101575
$PY code/count_variants.py --outdir $O --jobs full:SRR37101563 full:SRR37101567 full:SRR37101568 full:SRR37101569 full:SRR37101574 full:SRR37101575
$PY code/summarize_variants.py --counts $O --out results
(cd code && $PY matched.py --counts ../$O --out ../results && $PY verify_arrays.py && $PY check_far.py && $PY over50.py && $PY figures.py)
```

| Item | Purpose |
|---|---|
| [code/composition_copy.py](code/composition_copy.py) | Parameterised copy of the primary label builder (flank, FASTA). Refuses to overwrite `labels_50bp.npz`. |
| [code/labels_extra.py](code/labels_extra.py) | Expression tiers (counts, TPM) and the 12-class H3K27ac distance per 50 bp bin. |
| [code/count_variants.py](code/count_variants.py) | One parquet load per library; 7 filters × 3 label schemes. Writes per-library counts and JSON receipts. |
| [code/summarize_variants.py](code/summarize_variants.py) | Validation gate, then (a)–(g). |
| [code/matched.py](code/matched.py) | Distance-resolved and standardised comparisons. |
| [code/verify_arrays.py](code/verify_arrays.py) | Independent array check. |
| [code/check_far.py](code/check_far.py) | Independent recount by chromosome; leave-one-chromosome-out and Math1-Cre region checks. |
| [code/over50.py](code/over50.py) | Aggregated >50 kb row. |
| [code/figures.py](code/figures.py) | Figures. |
| [results/counts/](results/counts/) | Per-library counts, receipts and `territory.tsv` (1.7 MB). Everything downstream of them is regenerable in seconds. |
| [logs/](logs/) | Logs. |
| `/data2/codex/work/retained/opus/ub_composition/labels_50bp_{flank2000,flank20000,fullmm10_flank5000,extra,flank5000_rebuild}.npz` | Label arrays (~85 MB, ~2 min to rebuild). The rebuild file serves only as an identity check. |

### Proposed hypotheses-register entry (for primary Opus)

**H2AK119ub composition sensitivity, 2026-12-19.**

**Questions.** Posed by the assignment; no predictions were recorded beforehand.

* Is the composition result robust to read filters, flank radius and the reference mask?
* Does gene-body loss scale with expression?
* Is the gain focal?

**Outcomes.**

* Filters and full mm10: unmatched me3_only − quiet stays within ±0.04.
* Flank radius moves it from −0.044 (2 kb) to +0.068 (20 kb).
* Gene-body loss does not scale with expression. Silent genes lose most at every distance ≥20 kb from H3K27ac peaks.
* The change is a monotonic gradient with distance from H3K27ac peaks. In quiet intergenic DNA outside any DiffBind peak it is positive through 10–20 kb (+0.19) and negative beyond 50 kb.

**Exploratory, after inspecting results (far bins added post hoc).**

* me3_only is nearly flat with distance, at −0.12 to −0.24 out to 500 kb. Quiet DNA falls steeply.
* me3_only − equidistant quiet is −0.22 at 5–10 kb and −0.08 at 50–100 kb, negative on 4/4 dates in each.
* Beyond 200 kb the difference is +0.09 to +0.24, negative on 0/4 dates.
* Leave-one-chromosome-out and Cre-region checks pass.
* ub_other − quiet rises with distance, reaching +0.69 beyond 500 kb.

**Status.** Supported descriptive observation: relative redistribution of H2AK119ub organised by distance from active elements. Compositional scale and mechanism remain open.
