<!-- investigations/polycomb/conway_record.md -->
# Processing the ESC comparison

The [analysis plan](conway_plan.md) specifies the question and the biological alternatives. This page records the measurements, sources and checks. I completed the [14-profile E14 empty-vector comparison](conway_results.md). The remaining backgrounds are described here to preserve the initial choice of sources. They supplied no additional read measurements.

## Prior evidence and treatment direction

[Conway et al., Molecular Cell 2021](https://doi.org/10.1016/j.molcel.2021.06.020) investigated BAP1 catalytic activity in mouse embryonic stem cells. Their [Fig. 5](https://pmc.ncbi.nlm.nih.gov/articles/PMC8428331/figure/fig5/) compares several backgrounds across intergenic regions or genomic windows. Their supplement already shows H3K36me2 and H3K27me3 fold changes in 5 kb windows. I read the main methods, key-resources table, figures and [supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC8428331.1/mmc1.pdf), including Figs. S3F–G and S4. I checked the corresponding [GEO study](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE162739), [SRA BioProject](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA682824) and ENA. A search in the research materials for selected accessions and sample aliases found no earlier table analysis. It covered the specified source and code formats up to 2 MB and cannot exclude work under other names.

The [61 chosen runs](results/conway_libraries.tsv) are all paired mouse ChIP experiments from the two submissions represented in GEO. They contain 45 IPs and 16 inputs. The [pair table](results/conway_pairs.tsv) gives the direction as second minus first. The counts below are profiles per condition. Separate submissions and numbered replicates do not establish independent cloned lines.

| Panel | First condition | Second condition | H2AK119ub and H3K27me3 | H3K36me2 | H3K27ac |
|---|---|---|---:|---:|---:|
| E14 empty vector | WT | Bap1 knockout | Two each | Two | — |
| E14 add-back in knockout | BAP1 WT | BAP1 C91S | Two each | Two | — |
| E14 parental comparison | WT | Two distinct Bap1 knockout clones | One control and one per clone | — | One control and one per clone |
| E14 PRC2.2 cofactors | Aebp2/Jarid2 knockout | Additional Bap1 knockout | One each | — | — |
| TCF2.2 comparison | TcfKO in GEO | TcfBap1KO | One each | — | — |
| TCF2.2 PRC2.1 cofactors | Pcl1–3 knockout | Additional Bap1 knockout | One each | — | — |

The key-resources table lists E14, both knockout clones, the two rescue conditions and the AEBP2/JARID2 conditions as 129P2/Ola. It separately lists TCF2.2, TCF2.2 with BAP1 loss, TCF2.2 with PCL1–3 loss and TCF2.2 with both perturbations. [Højfeldt et al.](https://doi.org/10.1016/j.molcel.2019.07.031), the cited source of the TCF2.2 and PCL1–3 knockout lines, describe 129B6F1 male embryonic stem cells. I interpret TcfKO and TcfBap1KO as the matching reference pair for the PCL comparison. This inference uses the paper and sample roster. I found no separate strain field for the individual libraries. Comparing the effect of losing one set of cofactors with losing the other requires attention to these backgrounds, clones and sequencing batches. There is just one IP pair per mark in each cofactor comparison.

The first E14 vector H2AK119ub and H3K27me3 profiles come from the earlier submission. The second profiles are labeled rep2 in the later submission. Both H3K36me2 replicates were submitted in that latter group. A supplied narrow-peak list has just 69 or 37 H3K36me2 calls in the two WT-EV profiles, and 46 or 73 in the two knockout-EV profiles. The two WT-EV H2AK119ub profiles have 52,445 and 8,670 calls. This motivates measuring quantitative signal from matched read samples. Presence of a called peak and signal in a window remain separate outcomes. The antibody reported in the mESC methods for H3K36me2 is Abcam ab9049. The laboratory neuronal H3K36 worksheet specifies Active Motif.

The name, sample type and original filenames for [GSM4958826](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4958826) agree on the C91S input in BAP1-knockout cells. One description instead names WT-plus-C91S. The article also puts a BAP1 WT plasmid name in parentheses in the C91S row of its key-resources table. The figures identify a catalytic mutant in the BAP1 knockout. The three consistent label sources associate the input with that condition in the initial roster. This later panel was outside the final acquisition. H3K27ac in the non-vector profiles has a dedicated second input per line. The methods use one genomic input per cell line for ChIP-Rx. Other library-level assignments by condition remain assumptions.

[Article identifiers](results/papers_prc.tsv) · [Højfeldt record](results/conway_papers.tsv) · [Figure retrieval](logs/conway_figures.log) · [Prior search](logs/conway_existing.log) · [All relevant mouse profiles, including unused comparisons](results/conway_sources.tsv) · [Identity and matching logic](code/conway_manifest.py) · [Input descriptions](logs/conway_manifest.log)

## Sequencing and spike controls

The original paper describes chromatin immunoprecipitation after cross-linking and sonication in mESCs. Its assay uses 5% S2 fly chromatin for the histone ChIP controls. Mouse and fly reads were mapped separately, rejecting reads mapping to both. The paper used fastp and Bowtie 1.2.2, unique paired alignment with insert range 10 to 1,000 bp, and 50 bp coverage vectors. Its ChIP-Rx scale uses fly mapped reads in IP and the paired mouse-to-fly ratio in the corresponding input. The public full-depth processed files available per IP here are narrow MACS2 intervals.

- I obtain the NCBI normalized SRA object, with the declared byte count and MD5, and require vdb-validate to succeed. The archive representation can differ in original names, pairing details or quality representation from submitted FASTQs. The chosen run's GEO ID, biological sample, SRA experiment, paired library and base counts are checked across records. The deposited read lengths in the earliest group are not uniformly 50 bp.
- I sample two million complete spots per library, in 16 random circular blocks of 125,000 across equally spaced sections of the original archive. The RNG uses NumPy default_rng with seed array [64863, numeric SRR]. These are blocks of original spot order, which can correlate with sequencing quality. They are not two million exchangeable observations or a source of extra biological replication. The readout of H3K36me2 and H3K27me3 therefore uses aggregate comparisons and separate replicates where available. The raw quality, sampling ranges, selected FASTQ hashes, and post-trim counts are retained. RNA, Hi-C, human cell-line data, and unrelated genotypes are excluded.
- vdb-dump with the stated one-based blocks must return exactly the paired mate IDs requested, in order and with matching sequence and quality lengths. Each spot's original numerical ID is retained until both species are processed. The first input SRR13204623 also underwent independent sampling of the complete submitted-to-ENA paired FASTQs after validating their compressed MD5 hashes. The two 2,000,000-record mate files agree exactly with the SRA selections by [SHA-256](results/conway_selection_check.tsv), after replacing the names by the same numerical spot IDs.
- I use fastp 1.0.1 for adapter detection in paired mode with poly-G trimming and a 20 nt minimum. A portable BioConda Bowtie 1.2.3 native executable reads the laboratory mouse index and the new fly index. Paired-end unique alignment uses `--chunkmbs 1024 -m 1 --best -S --no-unal -q -I 10 -X 1000 --seed 1`. The GEO record for the first submission reports these primary options. Exact historical versions, source sequencing depth, class-specific trimming and downstream coverage differ. No base quality filter follows from the PHRED encoding. Under this version the `-m 1` suppression condition still creates two unmapped mate records for a multi-hit pair despite `--no-unal`. The parser checks that the count of these records matches the program's independent suppression tally and that every reported alignment matches a proper pair with the same spot number and consistent endpoints. Total reported, suppressed and failed counts must equal the filtered number of input pairs. The [direct parser check](results/conway_parse_check.tsv) used the first 5,000 raw sampled pairs in the WT-EV input. The independently parsed pysam full SAM and the split compact reader agreed on all fields and records for both references, including 1,484 mapped mouse pairs and 70 mapped fly pairs.
- Cross-species matching uses the spot numbers. If one species supports a unique alignment, I exclude the pair when the other species has either a unique hit or a suppressed multi-hit. I retain counts in each category. A proper autosomal fragment contributes one midpoint using the left of the two middle bases. Repeated endpoints are retained for comparability. Distinct endpoints irrespective of read orientation serve as a sensitivity. The Parquet includes coordinates, span, orientation, sampling stratum and duplicate status. Mate sequences and temporary alignments are removed only after verification.
- The two principal scales are counts per million retained mouse autosomal fragments and spike-adjusted coverage per million retained fly fragments, multiplied by the fly/mouse mapping ratio of the input. For example, the ChIP-Rx factor for a raw bin count is 10⁶ × fly(input) / [fly(IP) × mouse(input)]. Mouse(input) uses all accepted mouse contigs. The normalization assumes consistent input and IP handling and enough uniquely mapped reads in both references. A position-specific input bias will not cancel from this scalar. A uniform factor, including the entire spike scale, cancels from a within-library ratio of two nonzero mean signals.

[Run indexing](code/conway_geo.py) · [Raw sampling](code/conway_reads.py) · [ENA check](code/conway_test.py) · [Spot probe](logs/conway_probe.log) · [Compact parser](code/conway_pairs.cpp) · [Alignment and reconciliation](code/conway_align.py) · [Direct validation](code/conway_verify.py)

## References and genomic units

I used the laboratory mm10 index at `/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10` only for the initial two calibration profiles. The key [reference audit](reference_check.md) showed that the lengths matched but 42.53% of all autosomal positions were newly hard-masked. The full analysis uses the independently confirmed 66-contig [UCSC mm10 sequence](../masking/results/unmasked_index.tsv) distributed by Bowtie. The reference index base is `work/reference_data/mm10_full/mm10`. Independent source profiles, read files, alignments, window counts and statistics are distinguished by the [reference paths](code/conway_paths.py). Early code for the pilot is in [the archive](earlier/before_reference_check/). The NCBI [Drosophila Release 6 assembly plus ISO1 MT](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000001215.4/) is the fly reference. GenBank and RefSeq agree per assembly report. The 1,870 sequences span 143,726,002 bp in this representation. The local RefSeq identifiers need not agree with the precise set of auxiliary contigs in the originally used UCSC download. This choice matters primarily for the spike adjustment. I used the NCBI archive over verified HTTPS after the UCSC mirror's TLS certificate could not be verified. Checks cover all sequence lengths, the reference report MD5, and the sequence file MD5.

I count autosomal 5 kb windows from chromosome position zero, then sum complete windows to form 25, 50 and 100 kb bins without crossing chromosome boundaries. I remove bins touching any mm10 ENCODE v2 blacklist interval or gap, or including masked N bases, and require complete widths. No Cre-specific mask is applied to these ESCs. The study's independent E14 WT H3K27ac and H3K27me3 peak files define an active group. At 50 kb there are 42,941 usable bins, of which 8,648 touch a WT H3K27ac peak but lack a WT H3K27me3 peak. In a separate definition 9,096 overlap neither an annotated GENCODE vM25 gene nor a WT H3K27me3 peak. These populations can overlap each other. An entire 50 kb interval can include more than one regulatory site. No one-to-one correspondence with cerebellar H2AK119ub summit windows or any single gene is assumed.

[Reference hashes](results/conway_reference.tsv) · [Fly mapping](results/conway_fly.tsv) · [UCSC attempt](logs/conway_xml.log) · [NCBI checks](logs/conway_sources.log) · [Peak files and hashes](results/conway_peak_sources.tsv) · [Counts per peak file](results/conway_peaks.tsv) · [Window construction](code/conway_bins.py) · [Grid sizes](logs/conway_bins.log)

## Direct test of the reference change

On the same 5,000 raw input mate pairs, Bowtie 1.2.3 retained 1,484 against the supplied index and 3,418 against the full index. For the first 5,000 post-trim WT-EV H3K36me2 pairs, the increase was from 1,443 to 3,628. For 1,472/1,473 and 1,430/1,430 pairs accepted under both indices the chromosome, mate starts and orientation agreed. A separately parameterized Bowtie 2.5.4 comparison with both mate MAPQs at least 30 retained 1,570 versus 3,552 input pairs and 1,528 versus 3,765 IP pairs. These tests suggest that sequence masking, more than the choice between the two mapper implementations, reduced usable depth in those examples. Mapper settings and assumptions are still consequential at many repetitive loci.

The formal cross-genotype study requires all profiles to use the same full reference. The only hard-masked remeasurements of two million paired spots each are the two WT pilots. Before any comparison, the full processing code verifies that the selected spot IDs, hashes of both FASTQs and both trimmed mate files match those of the original hard-masked pilot. The primary pre-existing non-vector peaks are the authors' outputs and serve separate genomic ascertainment roles. A label ending in `_E14-input_peaks_p10` is consistent with the [high-depth E14 genomic input for peak calling](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4958798). The inputs used to estimate a sequencing scale are the lower-depth, condition-specific samples. For example, [GSM4958823](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4958823) describes its role in the normalization of WT-plus-EV.

[Initial single-reference probe](results/conway_probe_alignments.tsv) · [Both references](results/conway_full_probe.tsv) · [Compiled reader checks](logs/conway_full_validation.log) · [Two masked library summaries](results/conway_hard_pilot_qc.tsv) · [New reference checks](results/conway_full_reference.tsv)

## Reproduction from the public archives

Run the following commands in order on a fresh copy under the same root layout as the [shared core](../../code/core/README.md). Run each command through the [logging wrapper](code/log.sh) with a new unique label to include the full per-stage implementation hashes. Set the environment as in the common workflow. The Bowtie archive installer downloads a specific public BioConda release and writes just two compiled tools and metadata under the dedicated work/retained/polycomb/conway/tools directory. It modifies neither laboratory nor other research environments. See [software record](logs/bowtie_setup.log). The first two hard-masked runs in the execution record were prepared manually. All subsequent steps use the identical commands with state and checksum guards. The generated artifacts from this step are under work/retained/polycomb/conway, except for temporary data in work/scratch/polycomb/conway.

```bash
source research/investigations/polycomb/code/env.sh
D="$PC/code"
bash "$D/k36_geo.sh" GSE162739
"$PY" "$D/conway_geo.py"
bash "$D/conway_sources.sh"
"$PY" "$D/conway_manifest.py"
"$PY" "$D/conway_software.py"
"$PY" "$D/bowtie_setup.py"
"$PY" "$D/conway_reference.py"
bash "$D/conway_figures.sh"
"$PY" "$D/conway_peaks.py"
"$PY" "$D/conway_bins.py"
g++ -std=c++17 -Wall -Wextra -O3 -I"$MARINER/include" "$D/conway_pairs.cpp" \
  -L"$MARINER/lib" -Wl,-rpath,"$MARINER/lib" -lhts -o "$PCWORK/conway/tools/compact"
"$PY" "$D/conway_reads.py" probe
"$PY" "$D/conway_reads.py" sample
bash "$D/conway_bowtie.sh"
"$PY" "$D/conway_verify.py"
"$PY" "$D/conway_test.py"
```

The pilot SAM test in the original execution used the first 5,000 pairs while the subsequent ENA cross-check was still in progress. The separate sample command above regenerates the exact FASTQ selection for the pilot when running sequentially. The archive test regenerates the same selection and discards those temporary FASTQs only after both mate files match. It retains the verified archive until trimming and validation.

[Delivery inventory](results/conway_libraries.tsv) · [Mapper software](code/bowtie_setup.py) · [Actual compile](logs/conway_compile.log) · [Live progress](checkpoint.md) · [Analysis plan](conway_plan.md)

The [additional multi-thread SAM check](code/conway_parallel_check.py) reused the pilot FASTQs and full unfiltered SAM files immediately after the initial single-thread test in the reproduction order. The [three and four worker outputs](results/conway_parallel_check.tsv) reproduce all fields of the reference pairs, with chunks of 1,973 and 3,027 instead of 2,000 and 3,000. The rerun pinned all workers to one allowed CPU for the 5,000-pair test. Production alignment can use one to four cores. Each production batch independently checks for duplicate spot IDs, missing mates, counts of accepted and suppressed mappings, complete spot coverage and disjoint species assignments.

```bash
# Choose one locally available CPU for the validation job.
taskset -c 28 "$PY" -u "$D/conway_parallel_check.py"
```

### After preparing the pilot

The [earlier masked read driver](logs/conway_orchestration.txt) stopped after the first two normalized SRA runs when the problem with the alignment reference became clear. Use `CONWAY_REFERENCE=hard` for those two profiles and preserve the two pilot SAMs before running the full protocol. The pilot data should never be joined to the full data for biological contrasts. For the technical comparison the first K36me2 profile also retains its binary records for exact spot matching.

Complete the [paired index preparation](code/mask_compare.py) after obtaining and checking both the historical and the full mm10 indices. Use exactly the same `MM10_FULL_INDEX` as below. The first two stages of the original mESC pilot were interleaved with the reference verification, validation and second trimming. To repeat from the same directories, use fresh download areas as described earlier, and run conway_read_probe.sh after both pilots have been trimmed but before processing the second IP. The existing sample-based code checks both selected hashes.

```bash
source research/investigations/polycomb/code/env.sh
D="$PC/code"
export MM10_FULL_INDEX="$WORK/reference_data/mm10_full/mm10"
"$PY" "$D/mask_compare.py" --indices
# Before the first K36 IP is aligned, with the two masked pilots trimmed
bash "$D/conway_read_probe.sh"
"$PY" "$D/conway_read_comparison.py"
# With the two masked pilots aligned
CONWAY_REFERENCE=hard "$PY" "$D/conway_counts.py" pilot
CONWAY_REFERENCE=full "$PY" "$D/conway_paths.py"
CONWAY_REFERENCE=full "$PY" "$D/conway_full_validation.py"
# One independently checked stage of the main 61-library run
bash "$D/conway_full_step.sh" 350000
```

Repeat the final step until the driver returns `finished` and [the full run inventory](results/) contains 61 validated profiles. The [actual unmasked command loop](logs/conway_full_orchestration.txt) keeps multiple verification steps independent and increases thread use from one to two to four as the other workers release resources. Its final completion flag requires verification of all 61 Parquet SHA-256 hashes.

The small paired-read probes check mapping and fragment assignment. Labels such as `unmasked` in the count summaries refer to 5 kb windows passing the gap and ENCODE filters. The full and hard alignment references are tracked separately from those analysis masks.

### The two-million-pair calibration

I remeasured the same sampled spots in the first WT-EV input and WT-EV H3K36me2 IP. Both pre- and post-trim mate hashes matched across references. In the input, accepted autosomal fragments numbered 560,293 with the lab reference and 1,315,480 with the full reference. The IP had 547,636 and 1,366,302. Across the active 50 kb windows the correlation of count ranks under the two references was only 0.601 for input and 0.648 for IP. The IP-to-input ratio of mouse to fly mapping ratios changed from 9.59 to 10.24. These are technical replicates of a computational procedure on each fixed set of reads. The scales assume consistent spike recovery.

For the IP I retained numerical spot IDs from both runs and matched every fragment. Of 544,798 spots accepted as autosomal in both, 544,669 agreed on chromosome, outer span and first-mate orientation. Of the 821,504 additional pairs under the full reference, 821,491 spanned one or more newly visible bases. Only 492,461 of their midpoints were themselves newly visible bases. Conversely, 43,305 pairs with exactly matching positions had midpoints within the extra masking. This is possible for long fragments with mapped ends on either side of a hidden interval.

The 69 deposited narrow H3K36me2 regions accounted for only 5,244 of 1,366,302 midpoint observations in the full-reference pilot IP. Of these, 4,225 mapped to a single interval on chr2:98,666,746–98,667,170 in mm10 BED coordinates. This interval is entirely masked in the lab reference. It lies outside the prespecified analytical grid of complete 50 kb bins free of gaps and ENCODE v2 blacklist intervals. Only 52 of the 5,244 peak-overlapping pairs were in the analytical 50 kb grid, including just 21 in an active window. The public narrow peak calls are therefore inappropriate as a summary of broad H3K36me2 occupancy in these data. This probe does not quantify the distribution of contamination or repetitive alignments elsewhere in the genome.

[IP and input comparisons](results/conway_pilot_comparison.tsv) · [Spot identity](results/conway_pilot_pairs.tsv) · [Span and midpoint overlap](results/conway_pilot_position.tsv) · [Individual called sites](results/conway_pilot_called_sites.tsv) · [Coverage audit](logs/conway_peak_visibility.log) · [Comparison code](code/conway_reference_pair.py)

```bash
# Run after both pilot profiles in both references are complete.
CONWAY_REFERENCE=full "$PY" "$D/conway_counts.py" pilot
CONWAY_REFERENCE=full "$PY" "$D/conway_reference_pair.py"
CONWAY_REFERENCE=full "$PY" "$D/conway_peak_visibility.py"
```

## Complete collections and verification

The [full manuscript-level question](conway_plan.md) calls for 61 profiles. The [closeout instruction](ACTIVE_ASSIGNMENT.md) led to a shorter comparison at a balanced boundary. The first 14 E14 profiles supply all empty-vector measurements. The remaining rows below are unexecuted alternatives. The [order](results/conway_libraries.tsv) and the [tested boundaries](logs/esc_collection_release.log) were defined before examining any H3K27me3 responses by K36 group.

| Profiles through | Additional data | What can be tested |
|---:|---|---|
| **14 (completed)** | E14 WT and Bap1 knockout with empty vector | Direct EV comparison and calibration, WT non-vector peak indicators for selection only |
| 29 | Additional non-vector WT and two KO clones | Measured knockout across clones and adjustment for quantitative H3K27ac |
| 43 | E14 Bap1 KO plus functional BAP1 or C91S | Transfer and reciprocal comparison of the K36 order in rescue |
| 49 | E14 AEBP2/JARID2 knockout with and without Bap1 KO | Effect of removing BAP1 in that E14 cofactor background, including H2AK119ub |
| 61 | TCF2.2 controls and PCL1–3 knockout, each with and without Bap1 KO | The PCL contrast against its own background and comparison with the E14 AEBP2/JARID2 estimates |

The deferred 49-profile [E14 wrapper](code/conway_aj.py) would use the same grid, read sources, weighting and analysis steps as the larger comparison. It requires the original 43-profile summary and checks all overlapping calibration columns. The E14-specific cofactor adjustment includes only the E14 measurements whose cell lines are present. The [normal all-background analysis](code/conway_contrasts.py) retains the full roster and all its original adjustment terms. Predefined commands for the possible scopes are in [the serial plan](logs/esc_scope_plan.txt) and [the production analysis queue](logs/esc_analyses.txt). Scheduling tests and execution of a scientific comparison are recorded separately.

The [direct 50 kb recount](code/conway_windows.py) and [R verification](code/conway_check.R) are additional checks of the main window comparisons. They use independent half-open interval counting, original sample names, the published pairing direction, submitted position weights and each chromosome omission. The [calibration comparison](code/conway_arm_response.py) distinguishes the changes within each K36 group under autosomal counts, fly-only normalization and fly plus cell-line input. Those three scales can change whether a group has a positive response. Their high-versus-low log ratios must be identical within numerical precision. The per-window events here require some observed signal in every nominal pair in a comparison and report the missing pairs separately. The [original unweighted rates](code/conway_rates.py) use aggregate signal across the pairs, with an additional check on each pair when requiring all signs to agree.

[Source processing](code/conway_reads.py) · [Time and allocation notes](workflow_notes.md#concurrency-and-mesc-coverage-decisions) · [Initial collection decision](logs/conway_collection_limits.tsv) · [Final coverage](logs/closeout_limits.tsv) · [Technical concern about the second-read adapter](conway_plan.md#trimming-check-at-0259-utc-before-response-estimates)

