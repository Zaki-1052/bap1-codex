# Study - Cohorts - Overview

<!-- investigations/cohorts/README.md -->
# Which measurements share animals?

**The adult H3K36 experiments and adult evoC batch 2 share the same 12 listed mice.** All four mice in the shallow WGBS and EM-seq pilots are named in the adult evoC pools, one in each of the four male pools. The DNA chemistries provide useful independent ways to measure a molecular signal, with shared biological material. The 12 mice in adult evoC batch 1 have different tags from the H3K36 mice. Analyses can use those libraries to check the H3K36 comparison on a separate set of animals. Each batch has just two observed evoC libraries per genotype, one of each sex.

## How I connected the records

* The [adult run QC](../../manifests/evoc_samples.tsv) specifies three contributors to each of the four batch 1 pools. Its batch 2 field is empty.
* The [planning sheet](https://ferguson-lab-hq.slack.com/archives/C0A7T48DQL8/p1771878727491149) and [completed pooling calculation](https://ferguson-lab-hq.slack.com/archives/C0A7T48DQL8/p1771886120909309) list identical tags. I checked the original table against the 12 individual labels and the four pool definitions in the latter. Nominal contributions based on recorded concentrations and planned volumes range from 33.29% to 33.37%. These are calculated inputs. Actual representation after library preparation can differ.
* The [submitted library identities](https://ferguson-lab-hq.slack.com/archives/C0A7T48DQL8/p1773248662266929) match the four mixture names and the corresponding FASTQ stems on both mates in `mariner_hi-c/biomodal/upstream/rename_batch2.sh`, down to the extra underscore in both female files. The renamed labels match the adult QC and downstream metadata. This resolves the linkage by sex, genotype and batch. It does not independently genotype the underlying tissue.
* The [H3K36 preparation sheet](https://ferguson-lab-hq.slack.com/archives/C036QJ3CYPM/p1771785629678969) repeats the same 12 mouse tags, genotype assignments, sex and birth dates in three locations. They match the four batch 2 DNA groups. The [discussion of the shared nuclear preparation](https://ferguson-lab-hq.slack.com/archives/C0A7T48DQL8/p1771549776501949) explained that the nuclei would be split between DNA extraction and CUT&RUN. Each K36 mark has six single-mouse libraries per genotype. The evoC design only permits association with a three-mouse pool.
* [Pilot coverage files](../../results/core/wgbs_samples.tsv) use mouse IDs 3139 and 3391, present in batch 1, and 3200 and 3201, present in batch 2. The [pilot lab record](../noncg/records/legacy/lab_pilot.md.source) links WGBS and EM-seq by those IDs. The [deep EM-seq workbook](https://ferguson-lab-hq.slack.com/files/U09HUJEN1L1/F0BDTQCUE2V/260628_emseq_bap1_adult.xlsx) explicitly identifies material from the evoC samples, lists the evoC round and repeats the 24 tag IDs in its pooling sheet. All eight pools match the earlier and later evoC assignments by ID, sex and genotype. The birth dates of all 12 batch 2 mice match the K36 workbook. [Direct crosswalk](results/deep_EM_evoC.tsv) · [Code](link_em.py) · [Log](../../logs/deep_sample_link.log). The chemistry and library preparation differ, while animal identities recur.
* The [adult pool table](results/adult_evoC.tsv) contains the four observable libraries per genotype, each expanded to its three animal labels. The [H3K36 key](results/k36_to_pools.tsv) preserves both the preparation and submitted labels. Controls and mutants with equivalent numbers need not be paired. Use the study-specific strata in the analyses.

## A name changed between preparation and sequencing

The two H3K36 assays use Active Motif reagents according to the preparation sheet. Sheet 1 has a typo in its title (H3K37me3). The H3K36me3 entries in the body, reagent row, [library mix](https://ferguson-lab-hq.slack.com/archives/C036JNVRREF/p1773014650690939) and [CJF 33 manifest](https://ferguson-lab-hq.slack.com/archives/C036JNVRREF/p1773081003396839) agree. The submitted H3K36me3 indices are 37–48 in place of 1–12. The sample order, marks and genotype labels agree. H3K36me2 uses 14–25 throughout.

H3K36me2 **index 21, S8** is labelled mut4 at preparation and is attached to female 3193. Both the subsequent mix and the sequencing manifest call it ctrl4, duplicating index 20. The downloaded track name follows that manifest. [DiffBind count profiles](../polycomb/results/k36_fingerprints.tsv) confirm that S8 and the corresponding track refer to the same signal. This establishes file correspondence. I made a separate check at genomic features tied to the Cre allele and Bap1 deletion, using the [same exclusion interval](../../code/core/README.md) normally omitted from biological analyses.

* At the 10 kb Atoh1 locus, S8 has mean H3K36me2 signal 2.236. The five unambiguous mutants range from 2.086 to 3.002. The six controls range from 0.676 to 1.170. Relative to the two adjacent 50 kb stretches, S8 has a ratio of 2.829, above every control. The locus was already known to be distorted by Math1-Cre. H3K36me3 has an even stronger separation across the 12 labels on that mark.
* Across the Bap1 exon 6–12 interval relative to flanking portions of the gene, H3K36me3 ratios in controls are 1.056–1.679 versus 0–0.524 in mutants. H3K36me2 is weak there. Its ratios overlap and cannot assign S8 reliably. Sex-chromosome and chr8 regions were also checked. [Every signal](results/k36_markers.tsv) · [Coordinates](results/marker_coordinates.tsv).
* The evidence favors a naming error at submission. I keep the first five-pair analysis and require a six-pair sensitivity for conclusions that depend on this assignment. Direct records of the physical index or genotyping from the sequenced DNA would be stronger. [Five- and six-pair results](../polycomb/README.md).

## What P12 and adult mean for evoC

The [final P12 lineup](https://ferguson-lab-hq.slack.com/archives/C0A7T48DQL8/p1786137642682699) shows 24 distinct labels in eight pools. Each genotype has two male and two female libraries. I transcribed the [image](lineup.png) to [a small table](early_source.tsv), including cage, dates and sample IDs. The [sequencing mixture](https://ferguson-lab-hq.slack.com/archives/C036QJ3CYPM/p1788454118607669) lists the eight pool names. [Earlier isolation plans](https://ferguson-lab-hq.slack.com/archives/C0A7T48DQL8/p1784841700342099) reproduce the recorded cage, birth date and mouse label for all 13 of the final 24 that were on those two days. The final assignment uses several litters in both conditions. Some libraries can share a litter, but no contributing mouse label occurs twice. Calendar differences in the lineup are 12 days for 21 mice and 11 days for three (ctrl F 3, mut M 3 and mut F 3). This is a date calculation. Day-counting conventions can differ. I retain the label P12.

The K36 workbook and subsequent messages about dissection on the weekend of nuclear isolation support treating the date on the workbook as an approximate collection date for adult evoC batch 2. Subtracting date of birth yields 129 or 154 days for males and 163 days for females, with the same composition in both genotypes. These ages are inferred, subject to whether tissue was stored. They are substantially later than the P60 convention in the analysis labels. **Use “adult” for biological interpretation** and retain P60 when naming the source contrast. Timing, batches and processing differ by age. These data do not locate an onset. [Early mouse and pool assignments](results/P12_evoC.tsv) · [Adult date checks](results/K36_age_intervals.tsv).

## Check and reproduce

[Adult code](assignment.py) · [Adult execution](../../logs/cohort_records.log) · [Early code](early.py) · [Early execution](../../logs/early_pooling.log). [Adult original file identifiers](results/files.tsv) and [early identifiers](results/early_files.tsv) include the source messages and exact SHA-256 hashes. The original spreadsheets contain additional lab material. They stay in the designated working area. I stored just the corresponding identifiers and relevant sample fields here. To rebuild, download the identified spreadsheets from the private lab posts to `$WORK/downloads/lab_records/<file_id>.xlsx`, or set RECORDS to a directory with those filenames. The deep EM comparison also requires F0BDTQCUE2V.xlsx (hash in the [execution log](../../logs/deep_sample_link.log)) and the [pilot/deep QC](../noncg/results/deep_meta.tsv). The downloaded screenshot is the input for verifying the manual transcription. Its digest is checked in the script. Run from the workspace root after generating the [core measurements](../../code/core/README.md) and [RNA exon file](../rna/REPORT.md).

```bash
source research/code/activate.sh
"$PY" research/investigations/cohorts/assignment.py
"$PY" research/investigations/cohorts/early.py
"$PY" research/investigations/cohorts/link_em.py
```

Tag-to-sample claims in this note reflect experimental records. They cannot exclude pipetting mistakes or establish the proportions in the final data. I have not used these pooling links for cross-assay mouse-level regression.

## Does the shared H3K36 cohort change the 25 kb result?

The [regional comparison](../contacts/cg_response.md) survives the sample checks. The table gives the improvement in chromosome-held-out Q² after adding a single term to the model with nuclear RNA and the other histone and compartment measurements. Each row uses the same 87,797 intervals in every column. A value of 0.01 means an improvement equivalent to one percentage point of the observed outcome variance.

| Predictor and outcome | Batch 1 DNA only | Batch 2 DNA only | All DNA |
|---|---:|---:|---:|
| H2AK119ub change for classified sum | .0323 | .0311 | .0346 |
| H3K36me2 change for classified sum | .0013 | .0020 | .0018 |
| PC1 change for 5hmCG share | .0081 | .0089 | .0089 |
| H2AK119ub change for 5hmCG share | .0001 | <.0001 | .0001 |

The first row improves prediction in 19 of 19 chromosomes in each batch. The H3K36me2 contribution is small in this particular joint model. The batches each leave one observed male and one female pool per genotype, and have different precision. The difference between batch 1 and batch 2 is too small here to justify attributing the association to the shared animals. This test does not exclude an H3K36 contribution through a change shared by another measurement.

With all six H3K36me2 pairs and removal of H3K36me3, the corresponding combined-DNA estimates for H2AK119ub versus the classified sum and PC1 versus 5hmCG share are .0333 and .0085. This addresses the H3K36me3 [specificity concern](../polycomb/README.md) and the S8 label. I reproduced the original pooled five-pair ΔQ² values for both terms to within 10⁻⁸. These comparisons apply to the full regional model. Adjacent-window comparisons answer a different [positional question](../asymmetry/).

[Code](region_test.py) · [Results](results/regional.tsv) · [By chromosome](results/regional_chromosomes.tsv.gz) · [Log](../../logs/cohort_region_test.log). After the [contacts RNA steps](../contacts/reproduce.sh), use the same shell as above and run `"$PY" research/investigations/cohorts/region_test.py` from the workspace root. The first series is labelled five pairs. The `include_me3` field denotes inclusion of H3K36me3. The entry `no_RNA_no_PC` measures the increment of PC1 in the model without RNA.
