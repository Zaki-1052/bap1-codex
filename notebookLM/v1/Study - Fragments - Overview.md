# Study - Fragments - Overview

<!-- investigations/fragments/README.md -->
# Recounting regulatory signal from the sequencing libraries

**The shift changes sign with age in the reprocessed H3K27ac libraries.** The mutant effect on the late-to-early ratio is +0.355 log₂ units at P12 and −0.518 in adults. The direct difference between effects is **−0.873 [−1.090,−0.655]** after adjusting for collection. The two age groups use different cohorts. These analyses use the original laboratory mm10 alignment reference. The [reference sensitivity investigation](../masking/paired.md) subsequently tested the same input pairs on the full index. See also the [complete adult H2AK119ub series](../masking/ubiquitin.md).

![Individual H3K27ac libraries and the effect of marker choice](figures/age_fragments.png)

[PDF](figures/age_fragments.pdf) · [Individual libraries](results/ac_age_points.tsv) · [Intervals](results/ac_age_plot.tsv) · [Code](history_figure.py) · [Interactions](results/ac_interactions.tsv)

On the external early and late H3K27ac sites, the P12 mutant shift in the log₂ ratio of late to early signal is +0.355 [+0.177,+0.533] from unique high-quality midpoint counts. The original normalized tracks give +0.352 [+0.175,+0.529]. All four mutant ratios exceed all four controls in the new measurement. This is a processing check on the same experiment.

The [independent reference comparison](../development/README.md) defined the loci and direction of the contrast. The [cell-state study](../lineage/) tests the specificity of that result to developmental phase. The first table reports the mutant minus control difference in log₂(mean fragments per late site / mean fragments per early site), 5,524 late vs 4,986 early distal loci.

| Fragment definition | P12 H3K27ac | Adult H3K27ac | Adult accessibility |
|---|---:|---:|---:|
| All proper autosomal pairs | +0.355 | −0.513 | −0.267 |
| Both reads MAPQ ≥30 | +0.356 | −0.513 | −0.267 |
| MAPQ ≥30, duplicate endpoints collapsed | +0.355 | −0.518 | −0.257 |
| Same, <100 bp | +0.328 | −0.579 | −0.266 |
| Same, 100–179 bp | +0.378 | −0.505 | −0.218 |
| Same, ≥180 bp | +0.319 | −0.487 | −0.276 |

[Early H3K27ac](results/H3K27acEarly_effects.tsv) · [Early libraries](results/H3K27acEarly_ratios.tsv.gz) · [Adult ATAC](results/ATAC_effects.tsv) · [ATAC libraries](results/ATAC_ratios.tsv.gz)

The adult ATAC result in the third row is −0.257 [−0.459,−0.056]. Restricting the external sets to sites with replicated DNase detection at both ages gives +0.309 [+0.151,+0.466] in early H3K27ac and −0.286 [−0.412,−0.160] in adult ATAC. The ages and assays differ. Comparing these two columns does not give an age interaction for either measurement. In the adult H3K27ac comparison the adjusted interval is [−0.690,−0.345], with all five mutant ratios below every control. The three collection-specific effects are −0.331, −0.600 and −0.528. Within-collection label reassignment gives 2/72. At sites accessible at both ages, the H3K27ac interaction is −0.810 [−0.992,−0.627]. [Adult estimates](results/H3K27acLate_effects.tsv) · [Adult libraries](results/H3K27acLate_ratios.tsv.gz).

### Which developmental step?

The same acetylation libraries behave differently across markers chosen from the normal single-nucleus accessibility atlas. At 2,376 mature P63 versus 781 mature P14 sites, we estimate +0.071 log₂ units at P12 [0.025,0.116] and +0.111 in adults [0.057,0.165]. Both intervals condition on collection. Without that adjustment, they include zero. The interaction is +0.040 [−0.023,0.102]. At the 781 P14 versus 778 mature P4–7 sites the effects are +0.178 and −0.267 instead, with a direct age interaction of −0.445 [−0.595,−0.295]. The two contrasts share the P14 panel and are exploratory. [How the atlas subgroups were defined](../lineage/README.md).

At 22,217 P14-active sites in the Frank DNase panel, selecting age-exclusive peak calls in the independent reference study gives a −0.484 [−0.641,−0.327] adult effect. Comparing the top and bottom fifths of quantitative change on the same starting population gives −0.010 [−0.095,+0.074]. At 36,419 active sites in the separately defined atlas, the quantitative Frank comparison gives +0.004 [−0.079,+0.087]. The quantitative comparison by the age course in labeled granule cells gives +0.200 [+0.094,+0.307], with an adult difference Frank minus Zhao of −0.197 [−0.240,−0.153]. **Large effects at sites that change peak status can coexist with small effects at sites chosen by a quantitative score.** The control studies distinguish assay, developmental period and tissue composition imperfectly.

When holding the opposite study's score similar and weighting to balance measured normal features, the Frank and Zhao effects are −0.220 and +0.275. The direct difference is −0.495 [−0.598,−0.391]. Further balancing laboratory controls while assessing independent libraries reduces this difference to −0.256 on average (−0.310 to −0.204 over the four overlapping splits). These repeat the [previous ranking and weights](../nuclear/history.md) on new counts from the same biological samples. [All source values](results/history_frag_libraries.tsv.gz) · [All contrasts](results/history_frag.tsv.gz) · [Code](history_counts.py)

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

[recount.py](recount.py) counts each original fragment once by its midpoint in ±500 bp windows. Even lengths use the left of the two central bases. For the duplicate sensitivity I retained one pair per chromosome, start and span, preferring higher MAPQ regardless of read 1 orientation. This can remove true fragments sharing endpoints and is a sensitivity analysis. The lab paper explicitly kept duplicates. I checked 342 interval sums in each library against a direct filter. Comparing counts with signals at all 111,795 public Frank centers gave the highest Pearson correlation to the corresponding named signal track for all eight [early H3K27ac](results/H3K27acEarly_track_match.tsv) and twelve [ATAC](results/ATAC_track_match.tsv) libraries. The correlations for all ten [new adult H3K27ac profiles](results/H3K27acLate_track_match.tsv) are .994–.998 with the expected name after rounding to three decimals. These are comparisons of log1p transformed mean-scaled signal between two measurements of the same material.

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


For the age interaction, add the public adult H3K27ac realignment above and the following commands after the [normal reference calculations](../nuclear/history_methods.md).

~~~bash
"$PY" "$f/recount.py" --assay H3K27acLate
"$PY" "$f/contrasts.py" --assay H3K27acLate
"$PY" "$f/contrasts.py" --assay interaction
"$PY" "$f/history_counts.py"
"$PY" "$f/identity.py"
"$PY" "$f/history_figure.py"
~~~

[Alignment through completion](../../logs/ac_resume_status.tsv) · [Last library](../../logs/ac_resume_part5.log) · [Adult count check](../../logs/adult_ac_recount_part1.log) · [Contrasts](../../logs/adult_ac_contrasts_part1.log) · [Direct interaction](../../logs/age_ac_contrasts_part1.log) · [History](../../logs/history_counts.log) · [Identity](../../logs/residual_ac_identity.log) · [Rendered and inspected](../../logs/ac_raw_figure.log). Nine adult H3K27ac libraries used original mates, one the normalized public archive. The main comparison has five per genotype in three balanced collections, giving six residual degrees of freedom.

The original one-sided centering diagnostic in [recount.py](recount.py) correlates a centered track with an uncentered read profile and does not always recover the expected match. The uncentered comparisons match and support the original numbered groups. [A second comparison](identity.py) subtracts each genotype's mean normalized log profile from both the read counts and the BigWig signal at each position. It recovers all 30 expected track identities among same-genotype alternatives in each of two site populations with and without duplicate filtering. In the Frank panel the adult H3K27ac proper pair correlations after centering are .898–.971, with the highest alternative .288. This identifies library fingerprints. It does not match individual mice across assays. [All matches](results/residual_mapping.tsv) · [Public and operational collection dates](results/H3K27acLate_mapping.tsv).
