# Independent verification of the adult H2AK119ub composition result

**Verdict.** I wrote a separate implementation, without looking at the original code or results first. It reproduces every adult H2AK119ub date effect in `../results/date_effects.tsv` within 0.003 log2; the largest difference is 0.0028, in active. No date effect or date contrast reaches the 0.02 threshold. Library-level shares do exceed it for two classes, bivalent (mean 0.049) and active (0.025), because of class geometry. The genotype contrast cancels these differences, and they are fully explained below. The headline contrast replicates. The mean over dates of me3_only minus quiet is −0.0007 log2 here and −0.0006 in the original, with per-date differences of at most 0.0004.

When I applied the original's two 50 bp geometric rules to my code, it reproduced every class count in all 12 libraries exactly. The two rules are any-overlap bin painting and the rule that a bin is readable only if at least 50% of its bases are not N. Snapping alone removes the library-level share differences. The 50% readable rule alone accounts for every difference in fragments excluded as unreadable.

Verified by: subagent (Claude Opus 5.5) for the primary Opus investigator, December 19, 2026, 10:13–10:45 UTC.

## What was blind

* `verify_composition.py` was written and run before I opened `../code/*.py`, `../results/*`, `../logs/*` or the counts tables. Inputs were the fragment parquets, the peak BEDs, the gene and gap annotations and the lab FASTA, as specified in the assignment.
* `blind_freeze.txt` records the UTC time (10:22:04) and SHA-256 checksums of the blind script and its outputs, taken before I opened any original file. `sha256sum -c blind_freeze.txt` passes; its first line is a timestamp, which accounts for the one "improperly formatted" warning.
* Some knowledge was shared rather than independent. The class definitions, library-to-genotype map and collection dates come from the primary investigator's brief, which mirrors the original design. So does the fragment extraction upstream, since both implementations read the same `work/retained/fragments/*.parquet`. This check therefore verifies the computation and the geometry. It does not independently verify the choice of classes or the read processing.

## Method (blind implementation)

* **Fragments.** For each library: MAPQ ≥ 30, then deduplication on (ch, left, span), using a packed uint64 key. Midpoint = left + span//2, as a 0-based base. Raw, MAPQ ≥ 30 and unique counts are in `library_shares.tsv`.
* **Classes.** Exact base-level interval arithmetic on chr1–19, using elementary segments between all boundaries, with no bins. Each BED is first restricted to chr1–19 and merged.
  * A = K27ac ∪ K4me3 ∪ ATAC (control); M = K27me3 (control); Ub = K119ub (control).
  * me3_only = M − A; bivalent = M ∩ A; active = A − M; ub_other = Ub − (M ∪ A).
  * flank = (U ± 5,000 bp, clipped) − U, where U = M ∪ A ∪ Ub.
  * quiet_genic = GENCODE vM25 gene spans minus the above; quiet_inter = everything else.
* **Exclusion.** Assembly gaps ∪ runs of N or n ≥ 50 bp in `/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa`, removed last from every class. The FASTA has no lowercase n. N-runs ≥ 50 bp cover 1,094,541,142 bp, which with gaps gives 1,094,541,187 bp (44.4% of autosomal length). The partition plus the exclusion sums exactly to the autosomal length, 2,462,745,373 bp. Fragments whose midpoint falls on an excluded base are dropped from the denominator.
* **Statistic.** share = class count / sum of the seven classes. For each date, the statistic is mean log2(share) over mutants minus mean log2(share) over controls, followed by the equal-weight mean over the four dates. The overlays are the DiffBind adult `K119ub_fullpeak_up.bed` and `_down.bed`, which do not overlap each other. Their counts are expressed over the same seven-class denominator, both restricted to readable bases (`ub_up`) and over all fragments (`ub_up_any`, the original's convention).

## Blind results (`date_effects.tsv`)

| class | 2023-09-27 | 2024-01-03 | 2024-07-25 | 2025-05-14 | mean | original mean |
|---|---:|---:|---:|---:|---:|---:|
| me3_only | −0.102 | −0.245 | −0.161 | −0.150 | −0.164 | −0.165 |
| bivalent | −0.234 | −0.102 | −0.103 | −0.184 | −0.156 | −0.154 |
| active | +0.154 | +0.517 | +0.371 | +0.285 | +0.332 | +0.330 |
| ub_other | +0.250 | +0.241 | +0.151 | +0.150 | +0.198 | +0.199 |
| flank | +0.167 | +0.210 | +0.142 | +0.130 | +0.162 | +0.161 |
| quiet_genic | −0.189 | −0.230 | −0.221 | −0.199 | −0.210 | −0.210 |
| quiet_inter | −0.098 | −0.183 | −0.136 | −0.089 | −0.126 | −0.127 |
| quiet (genic + inter) | −0.138 | −0.203 | −0.174 | −0.139 | −0.164 | −0.164 |
| **me3_only − quiet** | +0.036 | −0.042 | +0.014 | −0.010 | **−0.0007** | −0.0006 |
| me3_only − active | −0.256 | −0.763 | −0.532 | −0.435 | −0.496 | −0.494 |
| overlay: DiffBind up | +0.718 | +0.800 | +0.651 | +0.676 | +0.711 | +0.711 |
| overlay: DiffBind down | −0.515 | −0.549 | −0.439 | −0.544 | −0.512 | −0.512 |

* **Label check.** The share in DiffBind up peaks rises and the share in down peaks falls on every date, so the SRR-to-genotype mapping agrees with the DiffBind direction.
* **Reference sensitivity** (`contrasts.tsv`; my observation, not a reproduction of an original claim). The near-zero me3_only − quiet = −0.0007 averages two contrasts of opposite sign. me3_only − quiet_inter is negative on all four dates (−0.004, −0.063, −0.025, −0.061; mean −0.038). me3_only − quiet_genic is positive on three of four (+0.087, −0.015, +0.060, +0.050; mean +0.045). Against intergenic quiet chromatin, me3_only loses slightly more share in mutants on every date, but the first date is only −0.004 and there are four dates. Against genic quiet chromatin it loses less. "No excess loss from Polycomb-only domains beyond quiet chromatin" therefore holds for the combined quiet reference. Its direction depends on which quiet subclass serves as the reference.
* **Sample sizes.** Dates contribute 1, 1, 2 and 2 libraries per genotype. The four date contrasts are the experimental units.

## Comparison with the original and the source of every discrepancy

* **Fragment counts.** Raw, MAPQ ≥ 30 and unique counts are identical in all 12 libraries. Genotype and date assignments are identical. My readable denominators are 0.04–0.11% larger.
* **Library-level shares** (`comparison_library_shares.tsv`, log2 of mine / original). The bivalent share is lower by 0.049 on average (maximum 0.051). Active is lower by 0.025 (maximum 0.028) and ub_other higher by 0.012. All other classes differ by less than 0.005. The readable-restricted overlays differ by at most 0.0053 (up) and 0.0057 (down); the means are −0.004 and −0.004. These differences cancel in the genotype contrast, because the same class geometry applies to every library.
* **Which definition causes them** (`verify_variants.py`, one change at a time; `comparison_*.tsv`):

| variant | bivalent share | active share | excluded fragments | identical class counts | max date-effect diff |
|---|---:|---:|---:|---:|---:|
| exact (blind) | −0.0485 | −0.0248 | differ, up to 30,412 | 0/12 | 0.0028 |
| snap peaks, genes and flank to the 50 bp grid | −0.0002 | −0.0002 | differ | 0/12 | 0.0004 |
| 50% readable bins plus gap-touching bins only | −0.0482 | −0.0246 | identical | 0/12 | 0.0028 |
| both rules | 0 | 0 | identical | **12/12** | **0** |

* **Explanation.** The original paints any 50 bp bin touched by a peak, so each class edge extends outward by up to 49 bp. For bivalent, a bin also counts when an H3K27me3 peak and an active peak fall in the same bin without overlapping at base level. Painting alone adds 4.5% to bivalent territory and 1.9% to active (`variant_class_bp.tsv`, snap vs exact). Together with the 50% readable rule the net differences are 4.1% (1,918,050 vs 1,842,560 bp) and 1.3%. The corresponding share differences are 3.4% for bivalent (2^0.0485) and 1.7% for active (2^0.0248).
* **Exclusion.** The original's bin rule (< 50% non-N in a 50 bp bin, or touching a gap) excludes 21.9 Mb more than exact N-runs ≥ 50 bp. Under it, every library's excluded fragment count matches the original exactly.
* **End-of-chromosome padding.** The remaining 427 bp in `bp_unreadable` comes from the original multiplying bin counts by 50 for the partial last bin of each chromosome.
* **Conclusion on discrepancies.** No date effect differs by more than 0.02 log2; the largest difference is 0.0028, in active. No discrepancy needed explanation beyond these two rules.

## Limits

* Both implementations measure shares of fragments within a library. A share falling can reflect redistribution of reads toward gained classes; it does not establish an absolute per-nucleus loss. A me3_only change equal to the quiet change is a statement about composition, not about absolute H2AK119ub.
* Four collection dates are the replication units. No interval or test is computed here.
* I verified only the H2AK119ubLate rows of the original tables. The original also contains H3K27ac, H3K4me3 and H3K27me1 libraries and a newer `crosstab.py`, which I did not check.

## Rerun

```bash
cd /data2/codex/research/investigations/ub_composition/verify
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MPLCONFIGDIR=/data2/codex/work/cache/mpl
PY=/data2/codex/work/environments/astra/bin/python
$PY -I verify_composition.py --out . --scratch /data2/codex/work/scratch/opus/verify   # ~5 min, blind result
$PY -I verify_variants.py --out .                                                       # ~20 min, four geometries
$PY -I compare.py | tee compare.log                                                     # comparison tables
```

Environment: astra Python 3.12, with numpy, pandas and pyarrow. Arrow threads are capped at 8. bioframe is not used; the interval arithmetic is implemented in numpy in `verify_composition.py` (`merge`, `contains` and `build_partition`) and checked by the exact partition-sum test. Logs: `run.log`, `variants.log` and `compare.log`.

## Original files compared (pinned)

The original folder was changing while I worked: `crosstab.py` and `crosstab_*` appeared at 10:14–10:15 UTC. My comparison refers to these versions.

```
fac2ef3075dc19c7280e13d81aef8591fe8decf8e320503105f5e1888e8fdb4f  results/date_effects.tsv          (mtime 10:05:45)
6de3254b38500482cffc1c03b6cb9a08c7a4f629a048ce48341534f87c12a585  results/library_shares.tsv        (10:05:45)
528e799b9058cbf30ca3fbde056ff1e9408986930862114f118262337ea2efea  results/counts_H2AK119ubLate.tsv  (10:05:28)
c4137a03f4a692212bbe96d672690550d1ba5956ad053a82b39704277904bb11  results/counts_H2AK119ubLate_territory.tsv
3b141e83360760c92a55e18aa0f7e32f249558a0aab769d58756125cd6c3ade9  code/composition.py               (10:03:08)
c7bac2da4b8ec8b8646a5bcd8b35ed8ca927b735a37087f134d94bb6364a2ede  code/summarize.py                 (10:05:42)
```

## Files

* `verify_composition.py`: blind implementation.
* `verify_variants.py`: one-rule-at-a-time variants, written after reading the original.
* `compare.py`: comparison tables.
* `library_shares.tsv`, `date_effects.tsv`, `contrasts.tsv`, `class_bp.tsv` and `set_bp.tsv`: blind outputs.
* `variant_*.tsv`: per-variant shares, effects and territory.
* `comparison_*.tsv`: differences from the original.
* `blind_freeze.txt`: blind-stage checksums.

## Proposed entry for the hypotheses register (for the primary investigator)

* **Question.** Does the adult H2AK119ub share result (me3_only loses share like quiet chromatin, while active, ub_other and flank gain) depend on the 50 bp binning or on implementation details?
* **Test.** A blind exact-interval reimplementation, followed by one-rule-at-a-time emulation of the original.
* **Outcome.** The original reproduces in every date effect within 0.003 log2. me3_only − quiet = −0.0007 (blind) vs −0.0006 (original). Applying both original 50 bp rules gives identical class counts in 12/12 libraries.
* **Caveat.** The direction of me3_only relative to the quiet subclasses depends on the reference. Against intergenic it is −0.038, negative on 4/4 dates. Against genic it is +0.045, positive on 3/4 dates.
