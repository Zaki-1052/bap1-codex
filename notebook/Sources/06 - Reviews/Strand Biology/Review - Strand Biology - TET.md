<!-- reviews/strand_biology/tet.md -->
# Net 5hmC gain and loss of total modification can favor different strands

In a public TET3 perturbation, **CCGT has less increase in ACE protection than its reverse complement ACGG in all 16 outer flanks**. Their average loss of WGBS protection is similar. The other two sequence pairs selected by the same published rule behave differently. This is a reason to test empirical signatures of both outcomes in the cerebellar data.

![Two measures of the TET3 response for 48 pairs of sequence contexts](tet.png)

[PDF](tet.pdf) · [Plot data](tet_plot.tsv) · [Plotting code](plot_tet.py) · [Library counts](counts/counts.tsv) · [All endpoint estimates](rates/expanded_nonCGI.tsv)

## What the original study measured

[Ravichandran et al. (Science Advances 2022)](https://doi.org/10.1126/sciadv.abm2427) characterized the preference of TET enzymes for **MCGW**. Here M means A or C, W means A or T and the second base is the target C. The convention is 5′ to 3′ on the substrate strand. Their biochemical readout in Figs. 1–2 requires conversion of 5mC beyond 5hmC to products susceptible to bisulfite. Their structural and mutational work in Fig. 3 supports a contribution from contacts on both strands. Sequence determinants overlap with binding motifs of transcription factors.

In Figs. 4–6, they induced the catalytic domain of mouse TET3 in Tet-triple-null mouse embryonic stem cells. When only one strand matches MCGW, its **average** rate of WGBS signal loss was higher than its partner's (Fig. 6B–C). The rate is calculated across genomic occurrences of an oriented hexamer. Their samples do not link the two strands of each molecule. Fig. 4G relates this loss to a separate ACE-seq measure of net accumulation of protected cytosine, largely 5hmC. [Public WGBS](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE159205) · [Public ACE](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE199083) · [Dataverse](https://doi.org/10.7910/DVN/UTMEWY)

## My reanalysis

I was aware of the published association and the WGBS results for the three core pairs before looking at the processed ACE calls. [Dated analysis plan](tet_audit_plan.md). I oriented each reference-verified CG using the target base and aggregated protected and total calls for each six-base sequence in each library. I used three libraries per endpoint, weighted equally. The two measurements span different 12-hour windows.

* **WGBS loss** equals the protected fraction at 6 h minus that at 18 h under induction. With equal weight per time, the linear slope at 6, 12 and 18 h depends only on the endpoints, so the midpoint libraries are unnecessary. A positive value denotes greater loss.
* **ACE gain** equals the protected fraction at 12 h under induction minus the 0 h control. A positive value denotes increased protection in ACE-seq.
* In each case subtract the result for the reverse complement. Compare at all 16 possible outer flanks of an oriented 4-mer, each with equal weight. For an oriented 8-mer with central CG, use `word[1:7]` as the hexamer. Only three core pairs match MCGW on a single side. ACGT is a tie.

| Orientation | Extra WGBS loss in points | Positive pairs | Extra ACE gain in points | Positive pairs |
|---|---:|---:|---:|---:|
| ACGA minus TCGT | +6.28 | 16/16 | +18.09 | 16/16 |
| CCGA minus TCGG | +4.59 | 16/16 | +9.51 | 16/16 |
| CCGT minus ACGG | +0.45 | 9/16 | **−7.60** | **0/16** |

These are percentage-point differences over the whole interval. Rates in the [table](rates/quartets.tsv) divide by 12. In the last row, the nine possible choices of one library from each endpoint give mean differences of +0.13 to +0.67 points for WGBS and −10.83 to −5.32 for ACE. The comparisons share libraries and the 16 sequence pairs are a complete set of contexts, not biological replicates. Exposure time does not identify the duration of turnover at any site.

For CCGT and ACGG before induction, ACE protection was 0.89% and 1.48%. At 12 h it was 27.09% and 35.28%. The pre-existing difference could reflect sequence-dependent conversion or other background. Subtraction removes only a constant additive difference. All 16 ACE signs recur using each genomic strand separately. [Core estimates](compare/core.tsv) · [Reference-strand split](compare/strand.tsv) · [All loci, including CpG islands](rates/all.tsv)

## How related are these profiles?

The ordinary Pearson correlation between the two rates across all 256 oriented hexamers, excluding islands, is .669. For the differences between each orientation and its reverse complement it is .757. This latter measure is the cosine between the vectors of differences over distinct complementary pairs. Duplicating each pair with reversed sign supplies no extra observations. My expectation of weaker agreement for the differences failed in this comparison. When islands are included, r is .757 across the raw rates and .767 across the differences. The unmasked squared correlation of .574 is consistent with the study's .57 in Fig. 4G. [Results by mask and ACE sample](rates/assay_concordance.tsv)

For each assay I also compared two estimates of change built from disjoint endpoint libraries. Across the 18 possible disjoint comparisons the median cosine is .779 for WGBS and .931 for ACE. After removing the average difference for each of the 16 possible oriented 4-mers, the two assays still agree to some extent, cosine .565. These residuals are less reproducible. The corresponding medians for disjoint libraries are .517 and .612. Large scores can reflect the central flanks, and the concentrations and substrates differ across studies. [Cross-products](residual.tsv) · [Individual splits](rates/disjoint.tsv)

On a uniform grid of 4,096 oriented 8-mers, I compared these **differences** to the [biochemical controls](../../investigations/nanopore/results/biochemical_scores.tsv.gz).

| Sequence preference | WGBS loss | ACE gain |
|---|---:|---:|
| Adam murine TET1/2, starting 5mC | .796 | .706 |
| Adam murine TET1/2, starting 5hmC | .719 | .548 |
| Erlitzki human TET2, first oxidation | .541 | .834 |
| Erlitzki human TET2, further oxidation | .546 | .784 |
| Gao murine DNMT3A | .323 | .083 |
| Gao murine DNMT3B | .276 | .452 |

The two assays order the first and third scores differently. This suggests that the profiles can add information. The high correlations also limit attribution in regressions that include many of them simultaneously. [All scores and baseline controls](compare/correlations.tsv) · [Definitions](../../investigations/sequence/methods.md) · [Adam et al.](https://doi.org/10.1038/s42003-022-03033-4) · [Erlitzki et al.](https://doi.org/10.1093/nar/gkag956)

## Verification and unresolved differences

1. [Read counts](counts/totals.tsv) in all 12 libraries match the protected and total CG counts in [Supplementary Data 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC9451156.1/sciadv.abm2427_data_files_s1_and_s2.zip). Bismark's second column in these files tracks the call, not the genomic strand. For a 1-based C position use the forward six-base sequence. For G use the reverse complement around the preceding C. The authors' `call_hexamers.py` confirms this convention. Among the supplied calls 35,380/7,703,102 WGBS and 3,891/1,479,855 ACE positions fail to specify a CG in the matching reference and are excluded. They are predominantly reverse-oriented G calls. The cause is unresolved. Displacing coordinates by one base sharply reduces reference agreement in a diagnostic chromosome. [QC by chromosome](counts/qc.tsv) · [Diagnostic](mismatch.log)
2. In the [Dataverse source](tet_files.tsv) the `non_CGI_84` column of `Slope_summary.txt` matches all 26 displayed ranks, sequences and rounded rates in Fig. 6A. `non_CGI_72` does not. All 256 unrestricted WGBS slopes reproduce `ALL_84` to 6.3 × 10⁻¹⁵ points per hour. [Source comparisons](rates/fig6a_checks.tsv) · [Rank test](tet_panel.log)
3. The released `classify_CGI.py` constructs zero-width BED entries from Bismark positions. Its posted use of `subprocess.call` on a BedTool result does not describe a directly runnable interval calculation. I checked the implied intersections independently. Starting from a 1-based position p, I excluded a call when [p−1, p+1) overlaps a CpG island. This leaves 6,504,489 WGBS and 1,282,386 ACE calls. With this single pass, 243/256 WGBS slopes match `non_CGI_84` to 10⁻⁷, maximum difference 0.00874. Subtracting calls overlapping an already masked call also removes [15 neighboring calls](boundary.tsv). **All 256 then agree within 7.4 × 10⁻¹⁵.** This verifies the source of the published series despite its label. [Second-intersection calculation](tet_boundary.py) · [Result](tet_boundary.log). My direct WGBS–ACE comparisons use a consistent single pass for both. The other mask definitions give very similar signs. Minimum/median observations per retained hexamer and library are 87/2,671.5 for WGBS and 32/552.5 for ACE, pooled over genomic occurrences.
4. There are limits to reproducing the publication from its summaries. In `tet3.xlsx`, sheet `all`, 49 CG measurements span 38 distinct hexamers. The largest single average is 0.05795 per minute for CACGTG, consistent with Fig. 1. Comparing the log of mean measured activity per hexamer with the reconstructed loss rate yields r²=.545. Averaging log activities gives .570, and using the 49 rows separately gives .596. None exactly recovers Fig. 4C's .61. The two deposited non-island columns for decitabine and TET3 give r²=.00282, compared with .028 for Fig. 6G. I did not reprocess the decitabine samples and cannot establish whether the inputs and time interval were identical. I use neither comparison to calibrate the neuronal measurements. [Diagnostic results](tet_source_check.log)

## Use of the two scores

For comparison to the precise published result, [tet_panel.tsv](tet_panel.tsv) gives `loss_pp_per_h`, the negative of the signed Fig. 6A series. For both empirical assays, [rates/expanded_nonCGI.tsv](rates/expanded_nonCGI.tsv) gives `WGBS_pp_per_h` and `ACE_pp_per_h` plus their forward-minus-reverse differences. Preserve both signs and the underlying units. A score SD should be computed on single orientations before differencing if matching the laboratory convention.

A WGBS loss is compatible with oxidation beyond 5hmC, repair and replication-dependent dilution in these cycling cells. An ACE increase can reflect either faster formation or slower consumption of 5hmC. The two windows overlap only in part. Neither score directly measures the first or second catalytic step in granule neurons. For those reasons a difference between the scores, including at CCGT, is useful for external prediction and insufficient to identify a reaction in the Bap1 model.
