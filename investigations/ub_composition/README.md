<!-- research/investigations/ub_composition/README.md -->
# Where does the H2AK119ub go after Bap1 loss?

**Status: in progress (Opus 5.5, December 19, 2026).** This page is updated as the checks finish. Question O1 in the [hypothesis register](../../memory/hypotheses.md#o1-where-does-the-h2ak119ub-go-composition-of-the-whole-library-not-only-peaks). Predictions were recorded before any outcome.

## Why ask

The Bap1 manuscript describes bidirectional *redistribution* of H2AK119ub at constant total: gains at active euchromatic sites, losses at H3K27me3 heterochromatin and in gene bodies. A limiting PRC1 pool is proposed for the losses. Every analysis behind this uses a relative scale: DiffBind on unnormalized BAMs, or a 99th-percentile peak-height scaling. On a relative scale a gain somewhere forces an apparent loss everywhere else. The question is whether the heterochromatic loss is **specific** (domains lose more than other non-gaining chromatin) or **shared** (all non-gaining chromatin falls together because the gains raise the denominator).

In mouse ESCs the answer is known with spike-in calibration (Fursova et al. 2021, [Genes Dev](https://doi.org/10.1101/gad.347005.120); Conway et al. 2021, [Mol Cell](https://doi.org/10.1016/j.molcel.2021.06.020)). Bap1 loss raises H2AK119ub 1.5–3-fold throughout the genome and Polycomb domains rise least.

## Method

Each library's unique MAPQ≥30 autosomal fragments are assigned by midpoint to one of seven classes defined **only from control data** (adult consensus control peaks from the lab's `Func_annotation_v2/.../Epi` folder):

| Class | Definition | Share of readable territory |
|---|---|---:|
| me3_only | control H3K27me3 peak, no control H3K27ac/H3K4me3/ATAC peak | 3.1% |
| bivalent | control H3K27me3 overlapping an active control peak | 0.1% |
| active | control H3K27ac, H3K4me3 or ATAC peak, no H3K27me3 | 4.5% |
| ub_other | control H2AK119ub peak outside the above | 3.7% |
| flank | within 5 kb of any of the above | 18.7% |
| quiet_genic | inside a GENCODE vM25 gene span | 30.4% |
| quiet_inter | everything else readable | 39.5% |

"Readable" excludes assembly gaps and 50 bp bins that are mostly N in the laboratory's hard-masked mm10 (45% of the autosomes). The genotype effect is the mean over collection dates of log2(mutant share / control share). The four adult H2AK119ub collection dates pair one or two controls with one or two mutants. Shares cannot establish an absolute per-nucleus scale. A contrast between two classes is independent of that scale.

[Class construction](code/composition.py) · [Summary](code/summarize.py) · [Cross-tabulation with DiffBind peaks](code/crosstab.py) · [Label arrays](../../manifests/retained_files.tsv) at `work/retained/opus/ub_composition/labels_50bp.npz`

## Results so far

### 1. All non-gaining chromatin falls together. Polycomb domains are not depleted relative to quiet chromatin.

Adult H2AK119ub, 12 libraries ([shares](results/library_shares.tsv), [date effects](results/date_effects.tsv), [log](logs/summary_v1.log)):

| Class | log2 mutant/control share, mean of 4 dates | Range over dates |
|---|---:|---|
| control H3K27me3-only domains | −0.165 | −0.245 to −0.102 |
| quiet intergenic | −0.126 | −0.183 to −0.089 |
| quiet genic | −0.210 | −0.231 to −0.189 |
| bivalent | −0.154 | −0.233 to −0.101 |
| flanks ≤5 kb | +0.161 | +0.130 to +0.208 |
| other control ub peaks | +0.199 | +0.150 to +0.251 |
| control active sites | +0.330 | +0.153 to +0.515 |

The domain-minus-quiet contrast is −0.001 (dates +0.036, −0.042, +0.013, −0.010; 95% t interval over dates −0.053 to +0.052). An [independent interval-based reimplementation](verify/) written without access to this code gives the same contrasts (domains minus genic quiet +0.045, minus intergenic quiet −0.038).

**Positive control.** On Conway et al.'s Bap1-KO and WT ESC H2AK119ub ChIP-Rx libraries, the same share method gives domains minus quiet −0.43 and −0.45, while the fly spike-in shows every class rising and domains rising least. The method detects the ESC-type depletion when it is present. The cerebellar interval excludes a contrast more negative than about one-eighth of the ESC value. [ESC control](esc_control/README.md).

### 2. Inside the domains, a subset falls further and a subset rises

In controls 8.96% of readable fragments lie in H3K27me3-only domains: 2.75 points inside DiffBind-down peaks, 0.78 inside DiffBind-up peaks and 5.43 elsewhere. DiffBind-down fragments sit 64% in those domains, 19% in other ub peaks and 9% at active sites. Excluding DiffBind up and down peaks, the rest of the domains fall −0.133, close to intergenic quiet chromatin (−0.148). [Cross-tabulation](logs/crosstab.log). The DiffBind sets are selected on these libraries. Their held-out size is being measured in [specific/](specific/).

### 3. The gain is nucleosomal, spreads over kilobases and scales with activity

At 19,050 control H3K27ac elements, the adult ub gain measured on held-out dates rises with the control H3K27ac level of the element: +0.06 log2 in the lowest decile to +0.44 in the highest. It does not rise with the control ub level. Around 36,335 control ATAC summits the mutant gain is in mononucleosomal fragments and is largest 1–2 kb from the summit (+0.48), not at it (+0.25). Short fragments at the summit do not rise (−0.09). Non-specific cutting of open chromatin by pA-MNase would predict the opposite pattern. [Strata](../temporal_order/logs/level_strata.log) · [Profiles](../temporal_order/results/summit_zone_effects.tsv).

## Pending checks

[Held-out specific losses](specific/) · [Lab normalization trace](lab_trace/) · [Sensitivity](sensitivity/) · [RING1B, P12 ub and H3K27me3](other_assays/) · [Non-mouse carry-over calibration](spike/)
