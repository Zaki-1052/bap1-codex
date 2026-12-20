<!-- investigations/contacts/abc.md -->
# What changed in the ABC comparison?

The original ABC analysis captures a real association with adult nuclear RNA. A large part of that association can already be recovered by weighting the same elements' activity changes by distance. These elements passed an ABC threshold, so Hi-C has already helped select them. I therefore also built a separate analysis starting before the threshold.

**Some apparently gained or lost predictions came from a promoter filter.** A gene could be included in only one of the two files that Step 6 compared. Its activity, contact and ABC score in the other file were set to zero, even when that file's companion table contained measurements. I recovered both sets of measurements for all 14,457 affected pairs. This changes individual assignments and leaves the overall RNA association intact.

## Where the zero came from

The lab ran the Broad Institute ABC model for the two genotypes using a common ATAC consensus with a promoter inclusion list. Both the WT and KO peak inputs have precisely the coordinates in `mariner_hi-c/peaks/atac_seq/consensus_all.bed`. The lab's consensus-generation script uses ≥2 replicates within genotype from its first batch, then a union across genotypes. The ABC step added TSS windows and merged overlapping elements. I verified that the two Neighborhoods outputs cover the same 84,685 intervals and 28,217 genes, with 27,768 intervals classified as promoters. Each element's activity matches the geometric mean of the average of five H3K27ac RPM values and a single aggregate ATAC RPM value, within rounding. Both configs disable quantile normalization. See [inputs and code hashes](results/gene_element_files.tsv) and [verification](logs/prepare-initial.log).

The ABC model considers elements within 5 Mb of a target gene. It divides each activity × adjusted-contact product by the sum for that target, then sets its own promoter's score to one. The 5 kb Hi-C term comes from a merged map per condition, using SCALE with row scaling in the available upstream code. It includes a power-law adjustment and distance-based pseudocount. Another QC step can replace a low-coverage promoter's contacts entirely with power-law values. Using the exact self-promoter and partner power-law matches to six decimals, I flagged [1,365 possible affected pairs](results/abc_possible_imputations.tsv.gz), 77 with measured RNA. These matches suggest replacement and can include coincidences. A positive `hic_contact` field alone cannot guarantee a physical measurement. The replicate analysis reads actual counts.

In both `GeneList.txt` files, Expression is missing for every row. The model's `determine_expressed_genes` then uses a **promoter activity quantile cutoff of 0.30** independently by genotype. The code in `predict.py` writes separate files for genes above and below it. The lab's `step6_delta_abc.py` starts from the above-cutoff table only, removes self-promoters and takes an outer join on coordinates and target symbol. It fills a missing condition with zero. A pair survives if the score reaches 0.02 in at least one condition. Thus a promoter falling across the quantile threshold makes every retained link to that gene appear to change by at least 0.02.

This mechanism is directly checkable. Every artificially zeroed adjusted-contact row matched a promoter quantile below 0.30 in its missing condition, and vice versa. I located **all** affected pairs in the matching `EnhancerPredictionsAllPutativeNonExpressedGenes.tsv.gz` under `mariner_hi-c/abc/repo/results/{WT,KO}_cerebellum/Predictions`. I checked coordinates, target, distance, expression flag, non-self status and recovered activity against the source neighborhoods. No imputation of my own was needed.

## How much changes?

The following counts condition on the original pairs. Genes excluded in both genotypes and additional pairs passing the cutoff solely on the previously omitted side are outside this calculation. The source's |ΔABC| > 0.01 rule is an effect-size cutoff without an inferential test.

| Original cohort | Pairs / genes | Missing side restored | Sign of ΔABC reverses | Falls to ≤0.01 in magnitude | Reverses and still exceeds 0.01 |
|---|---:|---:|---:|---:|---:|
| All | 179,709 / 20,538 | 14,457 / 1,713 genes | 4,924 | 6,301 | 2,258 |
| With RNA | 113,943 / 13,749 | 3,035 / 339 genes | 1,093 | 1,484 | 470 |

Among the 14,457 restored pairs, **8,559 (59.2%) change category** from loss or gain to the opposite direction or below the cutoff. These account for 9.9% of the 86,626 source entries strictly above 0.01 in absolute printed scores. The lab's separate file contains three additional [rounding ties](results/abc_threshold_rounding.tsv). The activity × contact product itself changes sign for 4,718 restored pairs. At the gene level, 92 of the 13,749 with RNA change direction for the summed product and 70 for summed ΔABC.

This repair applies to the historical selection, including chrX and potential Cre artifacts as in the lab table. It does not turn a low-activity promoter into a validated target. For comparing genotypes, use a common eligibility set, or include a pair of measured values while annotating genes that fail the threshold. Keep the two meanings of “not expressed” separate. The flag is based on chromatin here.

[Denominators](results/abc_denominators.tsv) · [recovery totals](results/abc_recovery.tsv) · [threshold transitions](results/abc_threshold_transition.tsv) · [restored entries with coordinates](results/abc_restored_pairs.tsv.gz) · [source file hashes](results/abc_files.tsv) · [validation hashes](results/abc_validation_files.tsv)

## Do the measured contact changes explain transcription?

The original Step 15 summed activity, contact and product changes separately by gene. Its [six reported correlations](source/abc_step15_original.tsv) reproduce within 0.000001 using a direct join to the workbook. That comparison gives the simple activity sum equal weights at all distances. To isolate the role of changing weights, write average activity and contact over the two genotypes as Ā and C̄. Each link satisfies

```
Δ(A × C) = C̄ × ΔA + Ā × ΔC
```

This is an identity up to rounding and does not by itself attribute a fraction of the RNA change to either term. The table shows Spearman correlations of each gene sum with mutant-minus-control log2 RNA change. The inverse-distance weights use a 5 kb floor.

| Pairs and RNA group | Genes | ΣΔA | Σ(ΔA / distance) | Σ(C̄ ΔA) | Σ(Ā ΔC) | ΣΔ(A × C) |
|---|---:|---:|---:|---:|---:|---:|
| Source, all RNA | 13,749 | .252 | .331 | .338 | .170 | .343 |
| Restored, all RNA | 13,749 | .269 | .350 | .353 | .179 | .360 |
| Both eligible, all RNA | 13,410 | .268 | .350 | .354 | .181 | .362 |
| Restored, RNA adjusted P < .05 | 1,895 | .556 | .661 | .660 | .433 | .679 |
| Restored, nonpromoter ≥20 kb | 12,107 | .210 | .253 | .268 | .152 | .270 |

Only 43,446 of 113,943 RNA-matched predictions concern nonpromoter elements at least 20 kb from the target TSS. Another 56,016 pairs overlap other promoters. The stronger correlations among differentially expressed genes condition on the outcome. Proximity and joint selection of elements from either condition remain in all rows. Genomic regions and repeated promoters share information. These descriptive correlations motivate the held-out chromosome analysis.

[All model choices and cohorts](results/abc_components.tsv) · [scores by gene](results/abc_gene_scores.tsv.gz) · [recovery code](code/abc_recovery.py) · [validation code](code/abc_validation.py) · [recovery log](logs/abc_recovery-initial.log) · [validation log](logs/abc_validation-initial.log)

## Using the restored values

The [restoration utility](code/restore_pairs.py) takes the original Step 6 table or a subset retaining the same columns, and writes a new table with both conditions and a flag. It refuses to overwrite an existing output. With Python, NumPy and pandas available, run from this investigation's directory.

```bash
python code/restore_pairs.py /path/to/delta_abc_all_pairs.tsv /path/to/restored.tsv.gz
```

This [tested command](logs/restore_pairs-test.log) produced 179,709 records. Use the matching source version in [abc_files.tsv](results/abc_files.tsv). The script flags changed rows and retains the lab's convention for positive raw contact flags. Interpret these cautiously given the QC behavior described above. The broader study uses all candidate opportunities and independently calculated replicate contacts.
