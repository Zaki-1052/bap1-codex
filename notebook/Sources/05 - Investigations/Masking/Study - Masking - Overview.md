<!-- investigations/masking/README.md -->
# The two mm10 references differ in which bases are visible

**The laboratory Bowtie2 index has an additional 1,047,471,934 autosomal Ns relative to the BSgenome mm10 sequence.** This affects 42.53% of autosomal positions. Of the 20,383,623 reference CpGs used to define the DNA grid, 12,562,357 have sequence at both bases in the laboratory reference. The bases are identical wherever both references specify sequence. This is a difference in the masking of the genome within the same assembly.

This affects what reads an assay can recover and where its peaks can be called. It does not follow that the observed differences between mutants and controls are artifacts. The same sequence was available to both genotypes under a given alignment procedure. The implications for specific biological contrasts require checking the measurements at the same sites.

## Evidence about the references

The Polycomb investigation first raised this issue during a control experiment. Its [direct reconstruction](../polycomb/reference_check.md) of the Bowtie2 index identified the exact [collocated laboratory FASTA sequence](../polycomb/results/reference_mask_by_chrom.tsv). I compared each of those contigs to the corresponding sequence from BSgenome.Mmusculus.UCSC.mm10 1.4.3. All 66 names and lengths agree. [Per-contig hashes and counts](results/sequence.tsv) · [Input identities](results/reference_checks.tsv).

* [BAM headers](results/alignment_sources.tsv) from **108 verified paths** name the same index prefix in their Bowtie2 commands. These comprise 12 ATAC, 8 P12 H3K27ac, 8 P12 H3K27me3, 8 early H2AK119ub, 8 RING1B, 34 H2A.Z-family and 30 GST libraries. The 30 include different stages and supporting files beyond the main differential analysis. I found none of the original trimmed read pairs at their header paths. All eight sorted RING1B BAMs have zero unmapped records in their index. The other 54 unique paths inspected from adult DPA sheets were missing at the specified locations. This does not establish absence from lab storage or prove that every lab alignment used this reference. Reprocessing the available public data tests a controlled reference change.
* The [Bowtie2 distribution](https://bowtie-bio.sourceforge.net/bowtie2/index.shtml) has a UCSC mm10 index. Its [manifest](results/bowtie_manifest.json) leaves the original build command and version unknown. I checked all ZIP CRCs and [digests](results/index_files.tsv), verified [dictionary hashes](results/dictionary.tsv) and recovered [all 66 actual sequences](results/unmasked_index.tsv) with bowtie2-inspect. They match the BSgenome export. Contig order differs across the FASTA, dictionary and index. All joins use names. The first sequential dictionary-order assertion failed and was replaced with a name and length match and a check on each sequence. I stored the new index in private working storage.
* Reference masking differs from mappability. More sequence can make an alignment ambiguous as well as restore alignments. A masked dyad can lie in the insert between two unmasked read ends. A coverage track can smooth or extend signal over a masked base. No site's measured signal was set to zero based on its mask in this analysis.

## Recalculate DNA on positions visible to chromatin assays

The exact common DNA grid contains 18,698,728 dyads. Among them 11,996,824 have readable bases at both positions in the index, while 9,446,470 have no Ns in either base or within 75 bp on either side. The latter test requires 152 contiguous bases. I retained each primary summit as long as it had at least one eligible dyad in each of its center and flank windows. I also compared all sites in the exact same retained summits to separate changes in membership from changes in CpG distribution.

| Measurement and group | All DNA sites | Both CpG bases readable | Also readable ±75 bp |
|---|---:|---:|---:|
| Core minus flank 5hmCG, ATAC loss | +7.49 (3,782) | +7.35 (3,759) | +7.21 (3,642) |
| Core minus flank 5hmCG, ATAC gain | −2.00 (8,266) | −2.03 (8,225) | −2.04 (8,044) |
| Core total modification, H2AK119ub gain | +3.09 (15,567) | +3.08 (15,512) | +3.07 (15,296) |
| Core total modification, RING1B gain | −4.52 (756) | −4.50 (755) | −4.46 (752) |
| H2AK119ub gain inside RING1B gain | −2.14 (484) | −2.16 (484) | −2.25 (478) |

Parentheses give summit counts. Effects are adult mutant minus control, percentage points. In the ATAC loss group, 95.2% of the center bases and 70.3% of the 501–2,000 bp flank bases have specified sequence. Only 37 out of 3,782 complete 4,001 bp windows have no Ns. This helps explain why excluding entire windows severely reduces support and selects different loci. The above contrasts retain their main direction and magnitude under base-level restrictions.

[Coverage](results/coverage.tsv) · [Counts by chromosome](results/dna_mask.tsv) · [Library observations, matched selection and intervals](results/cg_effects.tsv.gz) · [Method of inference](../ring_dna/methods.md). I also checked the identity that summing the two disjoint sets of bases recovers the original sums in every region and sample.

## Remapping

The [paired raw comparison](paired.md) holds the same biological libraries, QC, trimming approach, mapping options and fragment definition and changes the reference to the full sequence. H3K27ac, normal H3K4me3 and [the H2AK119ub comparison](ubiquitin.md) are complete. Changing the H2AK119ub mapping reference yielded 185.05 million unique high-quality autosomal fragments instead of 101.11 million from the same three pairs of libraries. The difference in DNA changes remained close to 15 percentage points after equalizing gains on both mappings. [Figure](figures/matched_reads.pdf). The full-reference files remain separate from all laboratory-reference results. In the [first H3K27me3 subset check](../polycomb/reference_check.md), almost all the additional mapped fragments touched newly visible sequence. The read retention difference alone cannot set the size or direction of a change in a genotype contrast.

## How to repeat this analysis

Source the [private environment](../../code/activate.sh) and start from the [core preparation](../../code/core/README.md), [raw fragments](../fragments/README.md), [atlas](../lineage/README.md) and the [common control DNA and Gu mapping](../ring_dna/methods.md) through joint.py. The original BAM sources are in the [early and adult chromatin](../fragments/README.md), [variant](../variant/README.md) and [Polycomb](../polycomb/ring.md) analyses. The BED interval classifications are already fixed. Use a fresh workspace for re-export. The code intentionally prevents overwriting a preexisting reference.

~~~bash
source research/code/activate.sh
d="$RESEARCH/investigations/masking"
mkdir -p "$WORK/reference_data/mm10_full" "$WORK/scratch/masking" "$WORK/retained/masking" "$d/results"
"$MARINER/bin/Rscript" --vanilla "$d/export.R"
"$PY" "$d/index.py"
"$PY" "$d/audit_reference.py" fasta
"$PY" "$d/dictionary.py"
"$PY" "$d/audit_reference.py" inspect
"$PY" "$d/headers.py"
"$PY" "$d/panels.py"
"$PY" "$d/compare.py"
~~~

[Original references checked](../../logs/mouse_bowtie_indices.log) · [Export](../../logs/mask_full_reference.log) · [Download](../../logs/mask_index_official.log) · [Sequence](../../logs/mask_fasta_audit.log) · [First dictionary](../../logs/mask_dictionary.log) · [By name](../../logs/mask_dictionary_names.log) · [New index reconstruction](../../logs/mask_index_recover_part1.log) · [BAM commands](../../logs/mask_bam_sources.log) · [CpGs](../../logs/mask_sites_part1.log) · [Effects](../../logs/mask_compare.log).

[Remapping driver](remap.py) uses the original [public library pipeline](../fragments/align.py) with distinct output, scratch and index paths. It requires the same hashes and input sizes as the original. Every new input read count and fastp summary is compared to the earlier run. I also record whether all compressed, trimmed FASTQ hashes agree. The planned ten-library H3K27ac repetition was reduced to the balanced [two-pair check](paired.md) following Zara's updated scope. The initial drivers assigned four and five threads to different stages. [First pair](../../logs/mask_ac_first_status.tsv) · [Remaining eight](../../logs/mask_ac_others_status.tsv). Never start two jobs on the same run in the same working directory.
