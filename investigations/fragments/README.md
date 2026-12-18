<!-- investigations/fragments/README.md -->
# Recounting regulatory signal from the sequencing libraries

**The P12 signal is robust to removing duplicate fragments.** On the external early and late H3K27ac sites, the P12 mutant shift in the log₂ ratio of late to early signal is +0.355 [+0.177,+0.533] from unique high-quality midpoint counts. The original normalized tracks give +0.352 [+0.175,+0.529]. All four mutant ratios exceed all four controls in the new measurement. This is a processing check on the same experiment.

The [independent reference comparison](../development/README.md) defined the loci and direction of the contrast. The [cell-state study](../lineage/) tests the specificity of that result to developmental phase. The first table reports the mutant minus control difference in log₂(mean fragments per late site / mean fragments per early site), 5,524 late vs 4,986 early distal loci.

| Fragment definition | P12 H3K27ac | Adult accessibility |
|---|---:|---:|
| All proper autosomal pairs | +0.355 | −0.267 |
| Both reads MAPQ ≥30 | +0.356 | −0.267 |
| MAPQ ≥30, duplicate endpoints collapsed | +0.355 | −0.257 |
| Same, <100 bp | +0.328 | −0.266 |
| Same, 100–179 bp | +0.378 | −0.218 |
| Same, ≥180 bp | +0.319 | −0.276 |

[Early H3K27ac](results/H3K27acEarly_effects.tsv) · [Early libraries](results/H3K27acEarly_ratios.tsv.gz) · [Adult ATAC](results/ATAC_effects.tsv) · [ATAC libraries](results/ATAC_ratios.tsv.gz)

The adult ATAC result in the third row is −0.257 [−0.459,−0.056]. Restricting the external sets to sites with replicated DNase detection at both ages gives +0.309 [+0.151,+0.466] in early H3K27ac and −0.286 [−0.412,−0.160] in adult ATAC. The ages and assays differ. Comparing these two columns does not give an age interaction for either measurement. The adult H3K27ac realignment is in progress.

## Cohorts

[NCBI PRJNA1418631](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1418631) identifies 105 public runs across RNA and chromatin assays. [metadata.py](metadata.py) linked the [ENA inventory](../rna/tables/public_bioproject_ena.tsv) to public BioSample and SRA XML. Each SRA record yields the BioSample identifier in the inventory. The [resulting table](results/public_metadata.tsv) preserves individual metadata, originally submitted mates, file sizes, checksums and public links if available. [Lookup and hashes](../../logs/public_chromatin.log).

| Public comparison | Control / mutant runs | Reported ages | Notes |
|---|---:|---|---|
| H2AK119ub, H3K27ac and H3K27me3, early | 4 / 4 per mark | P12 | The same two collection dates and sex counts occur across assays. Shared animals are possible. |
| H3K27ac, late | 5 / 5 | P60–68 | Three collections. The youngest collection is labeled P61 in controls and P60 in mutants. |
| H3K27me1, late | 4 / 4 | P63–78 | Two collections |
| H3K27me3, late | 4 / 4 | P50–68 | All male. Some DPA age labels differ by one day. |
| H2AK119ub, late | 6 / 6 | P50–68 | Three male and three female per genotype |
| H3K4me3, late | 4 / 3 | P50–68 | No equivalent mutant in the P68 collection |
| ATAC, late | 6 / 6 | P92–144 | Two collections, all male |
| RNA, early and late | 5 / 5 and 7 / 7 | P11–12 and P50–126 | [RNA cohort and workbook audit](../rna/REPORT.md) |

The public field `number` enumerates records, 1 to 105. It supplies no cross-assay mouse identifiers. Birth and collection dates are useful for batch sensitivity but insufficient to identify individual animals. Source ages may differ slightly from historical naming conventions. The public experiment descriptions distinguish cerebellar Math1-Cre and control groups. The age ranges preclude a claim of universal age or individual matching across assays.

## Methods and audit

The original P12 H3K27ac alignments have the SRA accession in the filename and read names. The original ATAC alignments have the public assay label, with matching genotype and numbered samples. [Local sources](results/H3K27ac_sources.tsv) · [ATAC sources](results/ATAC_sources.tsv). The original BAM alignments used Bowtie 2.4.2 with the lab mm10 index. The command header has `--phred33`, an input quality *encoding*. A Q33 filter cannot be inferred from this flag. The draft methods should distinguish the two.

I read pairs from each original BAM, collating coordinate-sorted input first. I retained primary, proper pairs mapping to the same autosome. [pairs.cpp](pairs.cpp) requires matching read names, mate flags and positions. It uses the outer aligned endpoints, including an explicit check against the template length, and takes the smaller MAPQ. I tested the number of proper pairs in the first library of each genotype against an independent samtools flag count. The full [P12](results/H3K27ac_bam.tsv) and [adult ATAC](results/ATAC_bam.tsv) count records include per-library counts, lengths, sex chromosome counts and file identities.

[recount.py](recount.py) counts each original fragment once by its midpoint in ±500 bp windows. Even lengths use the left of the two central bases. For the duplicate sensitivity I retained one pair per chromosome, start and span, preferring higher MAPQ regardless of read 1 orientation. This can remove true fragments sharing endpoints and is a sensitivity analysis. The lab paper explicitly kept duplicates. I checked 342 interval sums in each library against a direct filter. Comparing counts with signals at all 111,795 public Frank centers gave the highest Pearson correlation to the corresponding named signal track for all eight [early H3K27ac](results/H3K27acEarly_track_match.tsv) and twelve [ATAC](results/ATAC_track_match.tsv) libraries. These are comparisons of log1p transformed mean-scaled signal between two measurements of the same material.

[contrasts.py](contrasts.py) compares log ratios using a separate library observation per preparation. The primary model subtracts collection-specific intercepts. The P12 fit has 5 residual degrees of freedom and the ATAC fit 9. Its t intervals assume common residual variance. Label reassignment within collections gives two-sided fractions 2/36 for the P12 and 10/400 for the adult ATAC third-row comparison. It is a sensitivity diagnostic, conditional on exchangeability. Source files include every group and processing variant, and reference comparisons were selected during a broader exploration. Absolute abundance and locus-specific effects cannot be inferred from a ratio of the two pooled means.

The public reanalysis uses [align.py](align.py) to obtain original archive FASTQs with exact sizes and MD5 checks. When only a normalized public SRA object is exposed, the workflow requires a matching MD5, vdb-validate and mate-name checks using the [same archive converter as the RNA work](../rna/quantify_public_rna.py). This route can differ from original FASTQs in read names or quality. The processing uses fastp 1.0.1 with paired-end adapter detection, poly-G trimming, a 20 nt cutoff and no read deduplication. Bowtie 2.5.4 uses the original lab mm10 index, `--dovetail --phred33 --seed 1`. This differs from the original Trimmomatic and Bowtie versions and provides a processing sensitivity check. Each chunk saves a hash after both subprocesses exit successfully. The final number of input mate pairs must equal fastp's post-filter count and the retained pairs must match the file length. See [interruptions](../../logs/fragment_interruptions.md).

## Reproduction

Run under the same root layout as [the core preparation](../../code/core/README.md). The atlas anchors and the Frank and ATAC panels must exist before recounting. Override `TE_ANALYSIS`, `LAB_2`, `ATAC_BAM_DIR`, `MM10_INDEX` as needed. The outputs under work/retained/fragments and the compact per-sample files here should be kept together for a resumed run.

```bash
source research/code/activate.sh
f="$RESEARCH/investigations/fragments"
"$PY" "$f/metadata.py"
g++ -std=c++17 -Wall -Wextra -O3 -I"$MARINER/include" "$f/pairs.cpp" -L"$MARINER/lib" -Wl,-rpath,"$MARINER/lib" -lhts -o "$WORK/retained/fragments/pairs"
"$PY" "$f/local.py" --assay H3K27ac
"$PY" "$f/local.py" --assay ATAC
for tag in H3K27acEarly ATAC
do
    "$PY" "$f/recount.py" --assay "$tag"
    "$PY" "$f/contrasts.py" --assay "$tag"
done
```

[Compile log](../../logs/fragment_compile.log) · [P12 reads](../../logs/original_ac.log) · [ATAC reads](../../logs/original_atac.log) · [P12 counting](../../logs/frag_P12.log) · [ATAC counting](../../logs/frag_atac.log) · [P12 contrasts](../../logs/P12_frag_verified.log) · [ATAC contrasts](../../logs/ATAC_frag_verified.log). The [first contrast run](../../logs/P12_fragment_contrasts.log) failed on an ambiguous pandas attribute. Explicit genotype column selection corrected it before estimation.

The following commands describe the separate public realignment tasks, started with these settings. Check [current progress](../../STATUS.md) before restarting them.

```bash
"$PY" "$f/align.py" --threads 5 --marks H3K27ac
"$PY" "$f/align.py" --threads 5 --marks H3K27me1
"$PY" "$f/align.py" --threads 4 --marks H3K4me3
```
