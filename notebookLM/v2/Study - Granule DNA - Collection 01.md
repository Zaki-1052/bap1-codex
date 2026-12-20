# Study - Granule DNA - Overview

<!-- investigations/granule_dna/README.md -->
# The strand difference develops early in an independent granule-lineage series

**[Read the completed analysis of 1,213,304,075 paired spots](complete.md).** The average difference between strands increases by 8.32 points at normal gains and decreases by 3.18 points at normal losses. The 5mCG and 5hmCG contributions differ between this earlier developmental series and the lab's P12 to adult data. [Figure](figures/development.pdf) · [Common positions and controls](complete.md#chemistry-depends-on-the-comparison). Only one preparation per age. P7 is the source label for a protocol describing P5–7.

## Initial measurement and prediction record

**In the balanced initial set of 192 million read pairs, the strand pattern associated with normal gain emerges between P7 and P21.** This comparison comes from normal animals, with one library per stage and chemistry. It supports the timing and cellular relevance of the [normal cerebellar observation](../direction/README.md). It does not replicate a Bap1 effect. [Original predictions](predictions.md) · [Methods and checks](methods.md).

This section preserves the first comparison on three disjoint blocks per lane, covering 24 million read pairs per lane. I chose the equal prefix after the pilot and before the first comparisons by developmental group. Every technical sensitivity below can reuse the same reads. The [completed series](complete.md) includes this prefix.

## Which strand differs at P21?

The [Laas et al. preprint](https://doi.org/10.64898/2026.05.05.722847) and [public files](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE329502) describe precursor-enriched P7 cells and granule neurons at P21. Both age and enrichment differ. The source has two sequencing lanes for each of four chemical libraries. I reanalyzed raw reads because the deposited calculated 5hmC track has [asymmetric genomic support](../../reviews/mixture_critique/sources.md). The following comparison uses ordinary BS. Protection includes 5mC and 5hmC. It is independent of that processed track.

Use the laboratory's *separate* P12-to-adult control observations to specify regions normally gaining or losing ≥20 points in combined modification. Among CpGs with a directional DNMT3A preference of ≥1 score SD and a TET preference of ≥0.5 SD in the same direction, measure protection on the jointly favored side minus its partner at the very same CpGs across the two ages. Positive values refer to the strand favored in the reference assays.

| Population | Common CpGs per screen | P7 gap | P21 gap | Difference [95% genomic interval] |
|---|---:|---:|---:|---:|
| Normal gains | 5,848–6,128 | −0.08 | +8.63 | +8.71 [6.71,10.70] |
| Normal losses | 1,166–1,237 | −1.43 | −2.92 | −1.49 [−6.06,3.07] |
| Gain minus loss | | +1.35 | +11.55 | **+10.20 [5.07,15.33]** |

All differences are percentage points. With the continuous score in [the original regression](../em_strands/methods.md), using all 30,086–31,753 eligible gain sites per screen, the A coefficient goes from −0.48 to +5.34. It grows by +5.82 [5.18,6.47] per SD, versus +0.19 [−1.09,1.47] on the 6,088–6,398 loss sites. Direct difference +5.63 [3.99,7.28]. The intervals quantify chromosome-to-chromosome variation holding the actual preparations fixed. Only a few thousand sites with complete chemistry and strand support remain at this depth, sharply limiting chemical attribution.

[Estimates](results/first_three/main.tsv.gz) · [Counts](results/first_three/main_coverage.tsv.gz) · [Four assignments](results/first_three/main_screens.tsv.gz).

* Retaining just the first or second mate gives +6.37 and +5.56 for the change of A slope in gains, and taking just one lane gives +6.26 and +7.40. Dividing eligible read positions into earlier and later groups gives +5.98 and +5.04. The short versus long insert selections yield +5.24 and +3.82, and retaining Q30 gives +5.77. The narrower aligned-score gain-minus-loss comparison is more variable. Its two lane estimates are +19.75 [9.23,30.27] and +6.15 [−2.71,15.01]. Different restrictions change which CpGs qualify. [All alternatives](results/first_three/) · [Execution](../../logs/granule_first_checks_part1.log).
* The strong change in T itself also occurs on a much less restrictive set of positions. Require at least one call in each of the four chemical libraries, merging any observed strands, and ≥5 in both Methbase reprocessing tracks of the ordinary BS raw source. In normal-gain regions T goes from 33.59% to 43.89%. In the KR and lower acetylation groups it rises by **7.49 and 7.88** points, respectively. The first screen includes 6,677 and 11,551 CpGs. Our ordinary BS estimates on all the gain sites exceed Methbase by 1.30 and 2.43 points respectively at P7 and P21. They measure overlapping reads, with different mapping, reference builds, coverage and filtering. This difference matters for absolute amounts.
* For the provisional H comparison I subtract OxBS from BS at the same site, retaining negative differences. In windows with at least two such dyads the TET score association with H is 0.74 points lower in gains than losses at P7 and 1.16 higher at P21, taking differences **within each window** before fitting. The change of that contrast is +1.90 [0.24,3.56] points per SD. Both age-specific intervals include zero, and joint strand support is too low for an equivalent paired analysis of both groups. This is a much less certain endpoint. [Values](results/first_three/neighbors.tsv.gz) · [Matched coverage](results/first_three/neighbors_support.tsv).

The experiment does not identify a specific time of onset. P7 and P21 differ in lineage stage, preparation and cell composition. A young precursor preparation is particularly different from adult bulk nuclei. The data cannot establish that an individual neuron passed through the indicated intermediate states.


---

# Study - Granule DNA - Complete

<!-- investigations/granule_dna/complete.md -->
# The normal strand difference emerges in another granule-lineage study

**In regions where the lab's controls gain modified CG, the difference between strands grew by 8.32 percentage points from P7 to P21 in the independent series. Where the lab's controls lose modification, it shrank by 3.18 points.** At the same positions in the two experiments, the 5mCG contribution to the growing sequence preference is larger in the P7–P21 series. The 5hmCG contribution is larger in the lab's P12–adult controls. This distinction could reflect timing, cell populations or the different chemistries.

These are differences between two source preparations in [Laas et al.](https://doi.org/10.64898/2026.05.05.722847), a preprint. **There is one preparation per age and one library per preparation and chemistry.** Two technical lanes do not provide biological replication. I use the series label P7. The protocol describes P5–7 precursors, and the P21 preparation is sorted granule nuclei. Age and preparation therefore differ together. The study tests a prediction about normal cells. It does not test the response to Bap1 loss in new mice. [Source records](../../reviews/mixture_critique/sources.md) · [Predictions](predictions.md) · [First 192 million pairs](README.md) · [Methods](methods.md).

![Strand changes in early development and their chemical contributions](figures/development.png)

[Figure PDF](figures/development.pdf) · [Plotted numerical comparisons](results/figure_checks.tsv) · [Two studies on common sites](results/shared_ages.tsv) · [Figure code](figure.py).

## What changed with the full data?

I inspected all 1,213,304,075 paired spots across the eight runs in [GSE329502](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE329502) in 155 blocks. The strict strand-specific mapper retained 644,586,899 CG observations before restricting to selected positions and removing duplicate observations. It maps a high-confidence subset and differs from the source study's whole-genome alignment. The [full QC record](results/all_counters.tsv), [per-run ledger](results/all_ranges.tsv), [assay and coverage audit](results/raw_inputs_all.tsv), [unique counts](results/support_all.tsv) and [marker screens](results/all/main_coverage.tsv.gz) preserve each level.

“Favored” in this first test means the strand with both a higher DNMT3A sequence score (difference ≥1 SD) and a higher TET-on-5mC score (≥0.5 SD). Both scores come from external measurements. The gap is that strand's percentage of protected calls minus the opposite strand's percentage. I required coverage of both strands at both ages by ordinary bisulfite sequencing. The normal-gain and normal-loss windows come solely from the lab's control screens of at least 20 percentage points. Each row averages four such screens over the same external preparations.

| Control screen | Matched CpGs per screen | P7 gap | P21 gap | Change [95% genomic interval] |
|---|---:|---:|---:|---:|
| Gain | 96,975–102,337 | −0.28 | +8.04 | +8.32 [7.92,8.73] |
| Loss | 18,419–19,353 | −0.05 | −3.23 | −3.18 [−4.09,−2.27] |
| Gain minus loss | | −0.23 | +11.27 | **+11.50 [10.50,12.50]** |

Intervals omit whole autosomes and hold the samples fixed. The difference of changes was +10.20 [5.07,15.33] in the prefix, which is included here. Requiring at least three calls per strand gives +9.83 [8.54,11.12]. Analyzing lanes separately gives +10.33 and +11.44. Restriction to read 1 or read 2 gives +10.92 and +11.57. The full set of ten technical alternatives spans +10.33 to +12.13, including the read-cycle, quality, insert length and deduplication checks. Each restriction can also change which sites are observed. [All estimates](results/all/main.tsv.gz) · [By selection](results/all/main_screens.tsv.gz) · [All checks](results/all/) · [Log](../../logs/granule_complete_technical_part1.log).

A second test regresses the plus-minus difference on six directional scores, using **all** sequence contexts. At the 496,479–523,703 eligible gain CpGs the adjusted DNMT3A coefficient increases from −0.40 to +5.14, a change of +5.54 points per SD [5.44,5.63]. At 97,139–101,502 loss CpGs this coefficient also increases slightly, by +0.87 [0.65,1.09]. The gain-minus-loss difference in this change is +4.67 [4.46,4.88]. The declining raw gap at loss sites above concerns specifically the two scores pointing the same way. Here the adjusted TET coefficient changes by −4.74 in losses versus −2.50 in gains. Thus a positive adjusted DNMT3A coefficient can coexist with a negative gap in the subset. The DNMT3A score shifted 21 bp changes by +0.06 at gains and +0.14 at losses. None of these coefficients directly estimates enzyme activity.

## Chemistry depends on the comparison

Ordinary bisulfite protection estimates the total (T). The oxidized preparation gives an estimate of 5mCG (M). Their signed difference gives an estimate of 5hmCG (H). After requiring one call on each side at **both ages in both chemical assays**, 65,413–69,118 of the aligned-score gain sites qualify. The mean gap increases by 8.23 points, comprising 4.98 M [4.51,5.44] and 3.25 H [2.73,3.78]. Fitting over the broader 335,722–354,721 common gain CpGs gives a slope increase of +5.50 points per SD comprising +4.12 M and +1.38 H. In the ten technical variants on their own support, the M coefficient increase ranges +3.55 to +4.20 and H +1.20 to +1.88.

The [laboratory chemistry study](../evoc_strands/README.md) gave a larger **H** contribution over its age range. I saw both results before making the next [comparability check](../../reviews/final/audit_scope.md). I required the **same CpGs in all 16 evoC and all four BS/OxBS libraries** with both strands observed, and re-fitted the original score model. Each evoC comparison still uses controls held apart from the age screen. The result below uses 45,258–47,642 gain CpGs per screen. This is the change in a fitted slope, in percentage points per single-orientation score SD.

| Difference between ages | T | M | H | M contribution minus H contribution |
|---|---:|---:|---:|---:|
| P21 minus P7 in Laas et al. | +5.77 | +4.28 | +1.49 | +2.79 [2.12,3.45] |
| Adult minus P12 in lab controls | +2.83 | +0.73 | +2.11 | −1.37 [−1.59,−1.16] |
| First contrast minus second | +2.94 | +3.54 | −0.61 | **+4.16 [3.50,4.81]** |

The small untyped contribution to evoC T is included. The last contrast is +4.05 [2.85,5.26] with two calls per strand. At three it is +3.22 [−0.95,7.39], with as few as 1,171 sites. The lab adult genotype effect on the T slope remains −1.49 at the primary common positions. [Full table](results/shared_ages.tsv) · [Denominators](results/shared_ages_coverage.tsv) · [Implementation](overlap_age.py) · [Log](../../logs/granule_matching_check.log).

The [independent source review](../../reviews/age_transfer/README.md) reproduced all 405 gain estimates. This common-position comparison uses all targets meeting the age-screen criterion. In addition to the 15% draw within the age tails, the primary selection includes 1,255–1,331 sites from the separate background draw in each gain screen. Restricting to the 15% draw alone gives +4.25 [3.67,4.83] for the last contrast. The reviewer checked both mate selections on identical positions, the packed chromosome 18 counts and the original treatment labels. Since the M minus H contribution equals twice OxBS minus BS in the external series, a directional change in OxBS slope bias of 1.39 points per SD could erase the external M excess. That value quantifies sensitivity. It is not an estimate of the bias.

These estimates motivate looking for a change in the chemical composition of the strand preference over maturation. The two intervals overlap, the assays measure the forms differently and only the first series includes P21. **These data cannot show a switch from 5mCG to 5hmCG between P21 and adulthood.** An additional age assayed in the same system would test that idea. The laboratory's grade of evidence for a *decline in the adult mutant* still rests on the original Bap1 experiments.

### Neighboring CpGs in the same window

In the [comparison of neighbors](results/all/neighbors.tsv.gz) I centered reference scores and observed chemical differences within each 500 bp window, then gave each eligible window equal weight. I compared the resulting H association with the TET score at gains versus losses. This concerns variation **between different CpGs**, distinct from the two strands of a given CpG. The gain-minus-loss coefficient is −0.31 [−0.49,−0.12] at P7, opposite to my expectation, and +1.70 [1.46,1.95] at P21. The difference +2.01 [1.72,2.30] is close to the first +1.90. It reflects a decline of −2.14 points per SD in the normal-loss group versus −0.13 in gains. The direct difference remains +2.09 with at least one observation per strand throughout, and +1.97 with at least three per merged CpG. [Eligible windows](results/all/neighbors_support.tsv) · [Regression checks](../../logs/granule_complete_neighbors_part1.log).

## What the controls allow

* The two chromatin groups both gain protection over these ages. Merging strands and requiring coverage in all four chemical libraries plus ≥5 in each separate Methbase BS-only profile leaves 28,580–29,971 KR and 50,430–51,640 Ac CpGs. In KR, T increases +8.24 and H increases +6.53. In Ac, T increases +7.49 and H increases +9.03. These subsets have different starting levels. I do not use this as a test of matching or of a difference in kinetics. In all normal gains the BS results exceed Methbase by 1.50 and 2.54 points at P7 and P21. These two calculations use overlapping source reads with different reference processing and masks. Their discrepancy limits interpretation of absolute amounts.
* Negative BS-minus-OxBS estimates at individual positions occurred for 33.8% and 25.4% of normal-gain CpGs at P7 and P21 on that merged support. I kept signed differences. Averaging over many sites helps with random error. It cannot remove a preparation difference.
* The [public sample records](results/metadata.tsv) describe lambda spike-in DNA. I inspected the first two million pairs of each lane separately. At lambda CGs after quality and cycle filtering, ordinary BS retained C at 398/35,822 observations (1.11%) at P7 and 198/18,690 (1.06%) at P21. OxBS retained 240/27,046 (0.89%) and 354/23,209 (1.53%). The second mate gives more retention than the first in each assay. These are estimates on a **subset** of control reads. The control's exact initial modification state and oxidation of genomic 5hmCG remain uncertain. I applied no universal correction. The two lane, two mate and coverage comparisons weigh against a simple single-lane explanation of the large ordinary BS contrast. They cannot calibrate reaction efficiency for any particular genomic site. [Lanes](results/control_calls.tsv) · [Per preparation](results/control_by_assay.tsv) · [Read ranges and checksums](results/control_ranges.tsv) · [Execution](../../logs/granule_control_scan_part1.log).


---

# Study - Granule DNA - Methods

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
