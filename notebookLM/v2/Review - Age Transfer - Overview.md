# Review - Age Transfer - Overview

<!-- reviews/age_transfer/README.md -->
# Shared CpG positions give different chemical contributions in the two age series

**The reported contrast is correct on the same CpGs.** The developmental increase in the fitted sequence association has a larger measured 5mCG component in the Laas series and a larger 5hmCG component in the lab series. The comparison does not identify a developmental switch. The ages overlap, preparation differs with age, and the two technologies establish 5hmCG in different ways. There is one Laas preparation per age with two chemical treatments. The sequencing lanes are technical replicates.

[Primary account](../../investigations/granule_dna/complete.md) · [Audit plan](plan.md) · [Recount](recount.py) · [Results](recount.tsv) · [Per-screen denominators](coverage.tsv) · [Verification log](recount.log). This supplementary audit followed the initial results. Codex thread `01a28ce1-e5b6-7241-9bfc-3014ffbc8b31`.

## Independent calculation

At 45,258–47,642 CpGs per screen in 500 bp windows normally gaining ≥20 points of total modification, both strands had ≥1 call in each of the 16 evoC and four Laas libraries. These units are changes in a regression coefficient, in percentage points per SD of the **single-orientation** DNMT3A reference score. H is signed ordinary bisulfite minus oxidized bisulfite (BS − OxBS) in Laas, and a classified chemical state in evoC. The latter also has untyped modified calls.

| Age contrast | Total | 5mCG | 5hmCG | 5mCG minus 5hmCG |
|---|---:|---:|---:|---:|
| Laas P21 minus P7 | +5.771 | +4.279 | +1.493 | +2.786 [2.119, 3.453] |
| Lab adult minus P12 controls | +2.831 | +0.734 | +2.107 | −1.373 [−1.589, −1.158] |
| First minus second | +2.940 | +3.545 | −0.614 | **+4.159 [3.504, 4.814]** |

I separately read the [binary evoC counts](../../investigations/evoc_strands/input/evoc_strands.zip) and [stored Laas counts](../../investigations/granule_dna/results/counts_all.tsv) and matched the reference plus C by autosome and position. I rebuilt the score table from the three original workbooks using [these definitions](../../investigations/sequence/methods.md), reverse complemented the lexical 8-mers and checked all target words against the [context table](../../investigations/evoc_strands/results/context.parquet). The [panel](../../investigations/direction/results/em_panel.parquet) supplies written and shifted indices. I recreated all four normal-gain screens from the [original control summaries](../../investigations/em_strands/results/reference_labels.tsv.gz) and verified their flags. The unused P12 suffix and adult batch supply both sexes for evaluation. Each assay has equal site weights.

I fit plus-minus strand differences separately for the original chemical channels using chromosome sums of cross-products, with a second check by residualizing the DNMT3A score against the other terms. I formed the Laas M minus H contrast as twice the OxBS coefficient minus the BS coefficient. I repeated the original strong and aligned raw gap tests and all three common depth rules. I omitted each autosome keeping all screens and coefficients together, and used the 95% t multiplier with 18 degrees of freedom times √18 times the population SD of the omitted estimates. These intervals hold all libraries fixed. They do not address variation among biological samples or exploration. All 405 gain rows of the [source table](../../investigations/granule_dna/results/shared_ages.tsv), including intervals and each screen value, matched to within 5 × 10⁻¹¹. All 36 site counts matched the [coverage table](../../investigations/granule_dna/results/shared_ages_coverage.tsv).

**Suggested clarification.** The [comparison code](../../investigations/granule_dna/overlap_age.py) uses all eligible targets including 1,255–1,331 per selection from the background draw alone. The earlier lab analysis used the 15% tail draw alone. The [sampler](../../investigations/direction/select_targets.py) gives every eligible tail CpG the same chance of inclusion before coverage filters. Restricting both studies to the earlier 15% draw gives 44,003–46,311 sites and +4.250 [3.668, 4.832] for the cross-study M minus H contrast. The distinction affects the denominator without changing the conclusion.

## Checks on assay and preparation

* I checked the saved GEO SOFT [metadata](../../investigations/granule_dna/results/metadata.tsv) against [the eight runs](../../investigations/granule_dna/results/runs.tsv). GSM9705183 and GSM9705185 are ordinary BS despite “5hmC” in their titles. GSM9705184 and GSM9705186 are OxBS. The P7 protocol uses P5–7 pups and enriched proliferating precursors, while P21 uses sorted NeuN and NeuroD1 granule nuclei. The lab series uses different cohorts and pooled DNA, with an [adult age caveat](../../investigations/cohorts/README.md). I verified 155 block receipts and contiguous ranges totaling 1,213,304,075 spots and 644,586,899 events before panel and duplicate filtering. The original public reads were not downloaded again.
* I inspected [the mapper](../../investigations/granule_dna/oriented.cpp), [paired placement](../../investigations/tet_reference/code/full_map.cpp), [index](../../investigations/tet_reference/code/map40.cpp) and [aggregation](../../investigations/granule_dna/aggregate.py). My [orientation check](orientation.py) verified 1,024 calls sampled across all eight runs, both strands, both mates and both call states. It traced each observed base, cycle and quality to its raw read and checked the reference CpG. Reverse events have a physical cytosine one base beyond the forward C coordinate. Recounting chromosome 18 from packed events using literal forward-genome fragment endpoints confirmed all 918,434 counted observations at 33,644 CpGs. [Checks](probes.tsv) · [Log](orientation.log). This verifies the encoding and deduplication in the tested material. It cannot measure selection bias of the exact mapper.
* Requiring common support separately in both mates and the main counts leaves 9,968–10,537 sites. The M minus H cross-study contrast is +4.54 [2.97, 6.12] with read 1 and +4.06 [2.82, 5.29] with read 2. Requiring both separate lanes and main counts leaves 2,235–2,317 sites. Lane estimates are +4.61 [0.44, 8.78] and +5.74 [1.25, 10.24]. Each individual lane's Laas M minus H change alone has a wide interval spanning zero. These measurements reuse the same preparations. Neither check excludes a shared preparation effect. [Coverage and per-screen estimates](coverage.tsv).
* [Lambda controls](../../investigations/granule_dna/results/control_by_assay.tsv) show higher CG retention in OxBS at P21 than P7 (354/23,209 versus 240/27,046) and more retention in the second mate. They do not measure oxidation efficiency of genomic 5hmCG or a strand-specific genomic error. An additive shift equal on both strands would cancel. A shift in the **directional OxBS slope** matters twice in M minus H. Holding BS and lab estimates fixed, an upward bias of 1.393 points per SD in the OxBS age change would erase the Laas M excess. A bias of 2.080 would erase the difference between studies. Under a narrower model in which a constant fraction f of true H alone remains protected in OxBS across both ages, the corrected M minus H change would be T − 2H/(1−f), using the measured T and H slope changes. The two thresholds correspond to f = 0.483 and 0.582. These are illustrative thresholds under specified assumptions, **not measured error rates**. [Derivation in code](sensitivity.py) · [Values](sensitivity.log). Cell mixture, incomplete conversion, mapping and differential recovery can have other effects.

## Reproduction

Use the retained [full Laas study](../../investigations/granule_dna/methods.md), [evoC extraction and reference inputs](../../investigations/evoc_strands/methods.md) and [assay workbooks](../../investigations/sequence/reproduce.md). The raw orientation check also requires the original block directories in `work/retained/granule_dna/blocks` and the indexed mm10 FASTA. Logs include versions and input hashes. These deterministic single-process commands completed with status zero.

~~~bash
set -e
source research/code/activate.sh
export POLARS_MAX_THREADS=2 TMPDIR="$WORK/scratch/age_transfer"
export XDG_CACHE_HOME="$TMPDIR/cache" MPLCONFIGDIR="$TMPDIR/mpl"
mkdir -p "$TMPDIR"
cd "$RESEARCH/reviews/age_transfer"
for step in recount orientation sensitivity
do
    "$PY" -u "$step.py" >"$step.log" 2>&1
done
~~~

**Proposed index entry.** Independent recount on identical CpGs verifies +4.159 [3.504, 4.814] for Laas P7–P21 minus lab P12–adult change in the M minus H strand coefficient. Restriction to the initial 15% draw gives +4.250. Direction persists on common mate support. Different preparations, chemistries and overlapping age ranges prevent inference of a specific developmental switch.
