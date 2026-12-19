<!-- research/reviews/opus_audit/norm_compare/verify/README.md -->
# Adversarial verification of unit norm_compare

Verifier: Opus 5.5 delegate of primary Opus. Writes only here and in
`/data2/codex/work/scratch/opus_audit/norm_compare_verify/`.

## Refutation criteria (recorded 2026-12-19 20:58 UTC, before any recomputation)

- **Counts.** My own pass over the fragment parquets must give the unit's N per library exactly (same filter rules). A mismatch is a finding in itself.
- **Offsets.** A recomputed genotype offset S (log2, mean over dates) agrees if within 0.02. A difference of 0.02–0.10 means "partly confirmed". A difference above 0.10, or a different sign, refutes that number.
- **Class effects.** Depth-scale share effects agree if within 0.01.
- **edgeR calls.** Call counts agree if within 5% (or 50 calls) under the same design and scale. The qualitative claim (the range of down calls across scales spans more than an order of magnitude) is refuted only if my range is narrower than 10-fold.
- **ESC benchmark.** The truth is re-derived from `conway_ev_scales.tsv`, with and without the input term. A sub-claim of the form "method X does (not) recover" is refuted if it flips under the fly-only definition. Such a flip leads to "partly confirmed" for N1, not to a full refutation, unless the anchor-method headline flips too.
- **N4 bound windows.** The claim that the bound "anchors on windows losing most share" is refuted if windows selected on **control libraries only** (no mutant data in the selection) have a mean share change within 0.1 of the all-window mean.
- **N6.** The attribution "quantization" is refuted for the 0.15 per-date gap if ±1 count at p99 in both libraries cannot span it.

(Results follow below as they are computed.)
