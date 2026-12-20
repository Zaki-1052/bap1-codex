# Review - Opus Audit - Rederive Me3 Compartment - Specification

Source file: research/reviews/opus_audit/rederive_me3_compartment/SPECIFICATION.md
# Pre-computation specification (blind re-derivation)

Written 2026-12-19 ~16:17 UTC, before any count, share or contrast was computed, and before
opening any Opus code, compartment result table, compartment log or other_assays class-overlay
result. Only READMEs, hypotheses.md, file listings, parquet schemas, peak BED line counts,
the PC1 table schema and the public sample metadata had been read.

## Labels (built from primary inputs, not from Opus's npz)

* Genome: chr1–chr19 of the lab hard-masked mm10 FASTA
  `/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa`. 50 bp bins, bin b = [50b, 50b+50).
  Readable fraction rf = non-N bases / 50 (last bin: / its length). Readable: rf >= 0.5
  (sensitivity: rf > 0.5).
* Bin "in" an interval if it overlaps it by >= 1 bp.
* Control peaks: `/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/`
  `K27me3_ctrl.bed` (me3), `K27ac_ctrl.bed` | `K4me3_ctrl.bed` | `ATAC_ctrl.bed` (act),
  `K119ub_ctrl.bed` or `K119ub_ctrl_v3.bed` (ub; chosen by the README's 3.7% territory figure,
  which is a published description, not an outcome).
* Classes (priority): bivalent = me3 & act; me3_only = me3 & !act; active = act & !me3;
  ub_other = ub & !me3 & !act; flank = none of these but within 5 kb (bp) of any me3/act/ub
  interval; quiet_genic = rest inside a GENCODE vM25 `gene` feature span (all gene types,
  `repos/mariner_hi-c/abc/reference/gencode.vM25.annotation.gtf.gz`); quiet_inter = rest.
  "Quiet (unmarked)" = quiet_genic + quiet_inter.
* DiffBind overlay (adult, `repos/early-modality/data/PI/adult/K119ub_fullpeak_{up,down,invariant}.bed`):
  bin-level overlap; priority up > down > invariant if a bin touches more than one (count reported).
* Distance to the nearest control H3K27ac peak (`K27ac_ctrl.bed`), from the bin midpoint
  (0 inside a peak).
* PC1: `work/retained/contacts/pc1_bins.parquet`, column `adult_ctrl` (control adult mean,
  oriented positive = A), assigned to each 50 bp bin by its 25 kb bin.

## Counting

Unique fragments: MAPQ >= 30 first, then duplicates collapsed on (ch, left, span); midpoint
bin (left + span // 2) // 50; fragments whose midpoint bin is unreadable are dropped from the
denominator. Share = cell count / readable total. Counts stored sparsely by
(25 kb PC1 bin, class, overlay, fine distance bin) so that every stratification below is
arithmetic on one count table. Fine distance edges (kb): 0 (inside), (0,5], (5,10], (10,20],
(20,50], (50,100], (100,200], (200,500], >500.

## Part (a), adult H3K27me3, 4 v 4

Pairing: numbered Ctrl n / Mut n (n = 1..4). Dates 2024-01-03 (1), 2024-07-25 (2),
2025-04-01 (3, 4). Effect: log2(mut share / ctrl share) per pair.
* Primary (bin-level cell, as described in other_assays README): active class ∩ ub-up overlay
  versus active class ∩ no overlay.
* Literal task reading (peak-level): whole `K27ac_ctrl.bed` peaks overlapping any ub-up interval
  versus K27ac_ctrl peaks overlapping no up/down/invariant interval; fragments with readable
  midpoint inside such a peak.
* Also: H3K27ac-only bin-level cells, the swapped 2025-04-01 pairing (Ctrl3/Mut4, Ctrl4/Mut3),
  date-level geometric means, fragment counts per cell.

## Part (b), compartment-matched domains minus quiet

Primary specification (declared now):
* Quintiles of `adult_ctrl` PC1 with cut-points over readable 50 bp bins (territory-weighted),
  bins with missing or exactly-zero PC1 excluded.
* Distance strata (kb from nearest control H3K27ac peak): 5–20, 20–50, 50–100, 100–500, >500.
  Domain bins within 5 kb have no quiet comparator (quiet is by construction > 5 kb from every
  peak) and are excluded; their share of domain territory is reported.
* Per unit and stratum s: d_s = log2 R_me3,s − log2 R_quiet,s, with R = mutant/control share
  (date units: geometric means of library shares within genotype and date).
* Combined: weighted mean of d_s with weights = control-defined domain territory (readable bins)
  in s. A = quintiles 4–5, B = quintiles 1–2, pooled = quintiles 1–5.
* Thin cells: a stratum is dropped for an assay if any library has < 10 fragments in its domain
  or quiet cell; dropped domain territory is reported.
* Units: adult H2AK119ub 4 collection dates; adult H3K27me1 2 dates; P12 H3K27me3 2 dates;
  RING1B pairs (1,2), (3,4), (5,6) on 260810 and (9,10) on 260430.

Grid (sensitivity, all reported): quintile cut-points over 25 kb bins (unweighted); A/B by PC1
sign; finer distance edges (5–10, 10–20, 20–50, 50–100, 100–200, 200–500, >500); including
the < 5 kb domain bins in the 5–20 stratum; weights = control domain fragments; and an
indirect-standardization ratio-of-sums estimator
log2(Σ_s D_mut,s / Σ_s D_ctrl,s) − log2(Σ_s D_ctrl,s · R_quiet,s / Σ_s D_ctrl,s).

Gate: before stratifying, reproduce published class-level values (adult H2AK119ub by date:
active +0.330, me3_only −0.165, quiet_inter −0.126; adult H3K27me3 by pair me3_only
−0.253/−0.294/−0.086/−0.316) to about 0.005, or explain the difference.
