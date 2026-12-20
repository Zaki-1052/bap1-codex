<!-- investigations/granule_dna/methods.md -->
# Original public reads and reproducible arm definitions

[Biological comparison](README.md) · [Predictions](predictions.md) · [Run manifest](results/runs.tsv) · [Independent study of the deposited tracks](../../reviews/mixture_critique/sources.md).

## Design and source

[The catalogue](catalog.py) checks GEO SOFT, NCBI SRA and ENA. The four experiments GSM9705183 through GSM9705186 correspond in order to P7 BS, P7 OxBS, P21 BS, P21 OxBS. The series labels for 5hmC refer to the downstream difference. The two source libraries without an oxidation step measure BS protection, which can include both 5mC and 5hmC. There are eight runs SRR38318573–80. L001 and L002 comprise technical lanes, not separate animals. The [first attempt](../../logs/granule_dna_catalog.log) found the same two runs multiple times in the SRA experiment records. I resolved identical entries before checking that the independent [source totals](../../logs/granule_dna_lanes.log) agree.

[raw.py](raw.py) uses the public normalized archives in 8,000,000-spot ranges, reading every numbered spot of each requested block from the SEQUENCE table via vdb-dump, toolkit 3.4.1. It validates the numbers, 151-base mates and quality record structure. A partial block is not complete without a receipt. The per-block manifests link the archive ID, command, read range, reference files, tool source hashes, number of events and all checksums. Streaming a range doesn't verify the whole archive's MD5. `first_three` contains spots 1 through 24,000,000 per lane. `first_six` doubles the per-lane prefix. `all` has 155 blocks over 1,213,304,075 paired spots. Only stages with a complete ledger and finished result tables should be interpreted.

## Matching and counting

I reused the [verified two-strand, reduced-alphabet mm10 reference](../tet_reference/raw.md), including the [paired placement function](../tet_reference/code/full_map.cpp), in [a new read parser](oriented.cpp). Only an informative subset of cytosines contributes, even when all spots are processed. The estimator is not the authors' whole-genome alignment.

1. R1 uses 139 cycles starting at zero-based 6. I reverse-complement the corresponding R2 substring starting at 10 and reverse qualities. Eligible 40-base reduced sequence keys must be unique in the index. Within each mate, four blocks with step 25 each contribute distinct candidate positions. The containing 64-base portion must agree with the reference, allowing C/T at the relevant genomic cytosines. Require at least Q20 for the call. Use an internal opposite-mate match consistent with a fragment of 74–1,000 bases. Incompatible chromosome, strand or endpoints within a spot disqualify the spot.
2. The two adjacent physical cytosines of a CpG become one forward C coordinate with a separate strand bit. Keep the orientation, position within the inferred fragment, fragment length, observed C versus converted call, mate, block and quality. [Direct verification](validate.py) reconstructs the orientation, calls and all packed records after removal of contradictory placements in the first 16,384 pairs of each run. [Counts](results/event_checks_all.tsv) · [Log](../../logs/granule_verify_all.log). Both members of an overlapping pair can appear in the binary event data.
3. [aggregate.py](aggregate.py) restricts to the 1,019,291 eligible CpGs in [any normal gain or loss screen](../direction/results/common.tsv) and checks each block's checksum. Pool the two lanes per library in run order and retain the first event at the same CpG, strand and fragment endpoints. Using `value >> 11` as the deduplication key excludes mate, block, base quality and C status. Overlapping mates within a pair enter R1 first. Fragments with identical estimated ends can be distinct molecules. A reconstruction with literal endpoints and a set of tuples on chr19 verifies the deduplicated counts. The two stored counters per location and strand are unprotected and retained. Different reference experiments can use different encodings.
4. I recalculated after selecting R1 or R2, each lane, the first or last two blocks of eligible read positions, fragments under 250 or from 250 through 600 bp, Q30 or the last copy per position. These are technical sensitivity tests with changing support. The latest-copy rule also changes which observation survives at some overlaps.
5. In [compare.py](compare.py) the main test is on identical positions in both ordinary BS experiments with both strands represented at P7 and P21. Compute unadjusted gap, each side, difference, fraction of randomly drawn discordant strand calls favoring each side (as log₂ odds) and the continuous linear model from the [Bap1 study](../em_strands/methods.md). Denominators are observed C plus T calls. The same calculation uses the separate oxidized signal or all four signals. The latter supplies the signed estimate H = BS − OxBS. Retain negative estimates. In a distinct control of total levels, combine the two strand counts first. Compare the same positions with the separate processed BS-only files from Methbase after reciprocal, sequence-conserving mm10–mm39 mapping. These measures consume the same raw source and are not independent biology. For the H version of the latter comparison one available strand need not be the same between assays.
6. [Neighbor analysis](neighbors.py) uses [the fixed-effects calculation](../sequence/methods.md) with a separate mean at each window and equal total contribution per window. Require two or more positions on common support across the four chemical channels. Estimate the conditional TET score slope on the signed BS-minus-OxBS difference and its direct age-by-direction contrast. I also checked the explicit group-centered regression, count identities and M, H and total slope identities. Coverage rules of one or three calls on the merged CpG and on both strands at one call are distinguished.
7. Minimum coverage is applied before orienting. An unreported group can have inadequate support. The coverage tables contain the site counts and cutoffs. A main comparison requires 200 sites on every autosome omission for a continuous score, 100 for a signed subgroup or merged result. The multivariate neighboring-site comparison requires 75 windows across all 19 autosomes. Spatial uncertainty uses leave-one-autosome-out estimates and a two-sided 95% t reference with 18 degrees of freedom, preserving all repeated screen choices. Biological variation is not estimable.

## Rerun

Build the [raw-mapping reference](../tet_reference/full_methods.md), [independent Methbase join](../../reviews/mixture_critique/reproduce.md) and [DNA selection grid](../direction/reproduce.md) including the 19 per-chromosome arrays. The private activation paths use the lab toolkit through conda run. Original library metadata and hashes are in the catalogue. Use fresh output locations to avoid overwriting an existing result.

~~~bash
source research/code/activate.sh
d="$RESEARCH/investigations/granule_dna"
mkdir -p "$WORK/downloads/granule_dna" "$WORK/retained/granule_dna" "$WORK/scratch/granule_dna"
"$PY" -u "$d/catalog.py"
bash "$d/build.sh"
nice -n 2 "$PY" -u "$d/raw.py" probe --workers 2
"$PY" -u "$d/validate.py" all
nice -n 1 "$PY" -u "$d/raw.py" all --workers 4
for stage in first_three all
do
    "$PY" -u "$d/aggregate.py" "$stage"
    "$PY" -u "$d/compare.py" "$stage" main
    "$PY" -u "$d/compare.py" "$stage" technical
    "$PY" -u "$d/neighbors.py" "$stage"
done
~~~

The main collector reuses validated early blocks. The companion command `nice -n 1 "$PY" -u "$d/tail.py" --workers 8` can run concurrently on the same Linux EC2 system after all eight lanes have validated early blocks. I used this to complete late regions of the files while the ordinary collector worked forward. The [first launch](../../logs/granule_tail_part1.log) stopped on glibc 2.27's missing renameat2 wrapper. [The final implementation](tail.py) checks the Linux header, no-overwrite behavior and staging roots before transferring completed directories. It uses the exact same mapper, validated receipts and separate scratch. Serial ordinary collection alone recovers these sites. [Build](../../logs/granule_build_single.log) · [Pilot](../../logs/granule_probe_status.tsv) · [Forward](../../logs/granule_all_status.tsv) · [Late blocks](../../logs/granule_finish_status.tsv) · [First 24M per lane](../../logs/granule_three_part1.log) · [Age contrast](../../logs/granule_first_contrasts_part1.log) · [Technical checks](../../logs/granule_first_checks_part1.log) · [Adjacent sites](../../logs/granule_first_neighbors_part1.log).

## Full read checks and comparison of the two age series

[Results](complete.md) · [Raw block ledger](results/all_ranges.tsv) · [Counters](results/all_counters.tsv) · [Complete collection](../../logs/granule_all_part1.log) · [Assembly of calls](../../logs/granule_complete_aggregate_part1.log) · [Primary comparison](../../logs/granule_complete_main_part1.log) · [All ten alternate restrictions](../../logs/granule_complete_technical_part1.log) · [Within-window checks](../../logs/granule_complete_neighbors_part1.log).

I confirmed that the 155 ranges begin with spot 1, never overlap, are contiguous and end at the recorded count in all eight runs. The collection excludes incomplete blocks. Neither sequencing lanes nor random partitions within a run provide biological replicates. Only the previously selected high-confidence genomic subset informs the contrast. Reprocessing the P7 and P21 studies does not convert them into the same experiment or cell preparation as the lab samples.

The [common-site audit](overlap_age.py) checks chromosome, exact forward C position, the oriented 8-mer assignment, shifted word and age-screen membership at the intersection of the 211,420-site lab panel and the full-sequencing study. All sampled CpGs within the eligible tails enter, including sites selected only by the separate 0.5% draw. A [separate review](../../reviews/age_transfer/README.md) checks the restriction to the 15% tail draw and underlying counts. Coverage thresholds 1, 2 or 3 apply to **every** strand in all 16 evoC and four Laas libraries. The genotype-matched lab control estimate at each stage is the average over the two unused sex-specific observations. The unadjusted gap uses the indicated score selection. For slopes the design is the same seven columns as in the [main analysis](../em_strands/methods.md). I used direct least squares at each autosome omission, each age and all linear contrasts with the same genomic rows. The change in M minus the change in H is tested by direct subtraction with those same omissions. The interval on a between-study contrast conditions on the four external libraries. No estimate separates study from chemistry and stage.

The source protocol for all four samples reports 0.25 ng lambda DNA per 250 ng input. I used the [public technical reader](../sequence/stream_controls.cpp) built for the [prior comparison](../sequence/reproduce.md), with the same C/T-insensitive candidate search, paired-read test and phage reference. See [reader](../sequence/check_em.cpp). The secondary plasmid reference in the reader gave one candidate pair (SRR38318573) in 16 million, versus 11,262 lambda pairs. Only lambda entered this calculation. A single candidate does not establish that a plasmid control was used. I verified the first 1,024 spot identities and bases against the archived probes and compared a sample of each lane's retained calls with the original mate sequence, strand, position, reference dinucleotide and quality. I used Q20, zero-based read cycles 15 to 135 and offset ≥15 and <length−15, then one observation per spot and genomic cytosine. An optional stricter rule collapses fragments by their reported start, span, strand and cytosine within each technical lane. These control reads do not certify oxidation efficiency, initial modification, or behavior in chromatin.

After producing the full stage, [the evoC strand panel](../evoc_strands/methods.md) and compiling the reader in the sequence study, run from the workspace root.

~~~bash
source research/code/activate.sh
d="$RESEARCH/investigations/granule_dna"
"$PY" -u "$d/lambda_qc.py" --workers 6
"$PY" -u "$d/overlap_age.py"
"$PY" -u "$d/figure.py"
~~~

[Control scan](../../logs/granule_control_scan_part1.log) · [Lane hashes](results/control_ranges.tsv) · [Study overlap](../../logs/granule_matching_check.log) · [Figure](../../logs/granule_plot.log). The concurrent command output of the control scan can interleave. The fixed accessions, indices, command builder, lane-specific copies and receipts retain the precise ranges. The reference source and binary hashes are printed at the start of the log.
