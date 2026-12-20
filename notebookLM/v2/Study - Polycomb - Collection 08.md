# Study - Polycomb - Results - Rebalance - Overview

<!-- investigations/polycomb/results/rebalance/README.md -->
# Frozen four-group inputs and flanks

These files support primary Astra's independent analysis of DNA at the exact positions and weights of [the four-arm study](../../joint_methyl.md). They are measured histone, RNA and covariate inputs. This study did not rerun the primary DNA tests. Use the **landmark** key throughout. All genomic coordinates are zero-based, half-open mm10. The chromosomes are chr1–chr19.

## Original matching input

[Full site matrix](d.parquet) contains all 4,752 sites and 507 input fields of the main assay. The original site ID and calling-interval start and end in that table are distinct from the centered ±2,000 bp intervals used for signal. Use [keys.tsv](keys.tsv) for those exact centered windows and their order. The canonical four-arm weights with verbatim field precision are in [methyl_keys_main.tsv](../methyl_keys_main.tsv) and [methyl_keys_genes.tsv](../methyl_keys_genes.tsv). The latter is a separate fit on 760 expressed genes. The keys file inside this directory uses a numerical round trip for the weights. The two versions have the same positions.

The arrays in [arrays.npz](arrays.npz) use axes site, genotype, sample. The second axis is control then mutant. Sample indices are zero-based on disk. The corresponding one-based indices, assay and sample information are in [libraries.tsv](libraries.tsv). The keys landmark, chrom and center also appear in this NPZ. Reproduction of the inputs can start in the activated Polycomb environment with the following Python fragment.

```python
import os
from pathlib import Path
import numpy as np
import pandas as pd
from methyl_disjoint import nominate

path = Path(os.environ["PC"]) / "results" / "rebalance"
d = pd.read_parquet(path / "d.parquet")
follow = pd.read_parquet(path / "follow.parquet")
with np.load(path / "arrays.npz", allow_pickle=False) as z:
    assert np.array_equal(z["landmark"], d.landmark)
    m, k = z["m"], z["k"]
for x, groups, partition in nominate(d, m, k, follow, "main"):
    # Use this partition before advancing the generator.
    assert x.shape[0] == groups.size == 4752
```

* m is H3K27me1 log₂(CPM + 0.25) and k is H3K36me2 log₂(1 + normalized plotting signal), including sample pair 4. k36me3 uses the latter transform with six samples per genotype. The [H3K36me3 assay caution](../../specificity.md) applies.
* The two H3K27me3 ages use early and adult. The H3K27me1 and H3K27ac arrays use me1 and ac. Each has suffixes _counts, _cpm and _log. All use proper paired autosomal midpoints with both mate MAPQs ≥30, CPM at this threshold and log₂(CPM + 0.25), respectively. These are the outcome measurement arrays. The original H2AK119ub and H3K27ac matching features in d came from the supplied BigWigs.
* The field baseline_k in d starts at zero. The different held-out controls in each partition determine the actual value. [meta.json](meta.json) lists the common and within-group constraints. [rotations.tsv](rotations.tsv) gives the sample assignments for all 288 original fits, with the one-based indices in comma-separated lists.
* [follow.parquet](follow.parquet) contains six columns for checking the responses. The original fitting process does not condition on these outcomes. The d matrix contains additional exploratory and older outcome columns outside the control list, including prior DNA estimates, single-file proxies and H3K27me3 responses. Use explicit covariate names. The original mixed object column historic_gain is encoded as a nullable Boolean.
* For the plotting-track summaries, suffixes _c, _m and _d are the means of log₂(1 + signal) in controls, in mutants and the difference (mutant minus control). Suffixes _lc, _lm and _ld are the corresponding native linear quantities. In d, a prefix n_ marks the near 1,001 bp centered window and f_ the 11–50 kb band. For H3K27ac, H2AK119ub and H3K27me3, e_ marks P12. For PC1, e_pc is the **P13** compartment assay. The study has no early ATAC profile in this matrix. PC1 is averaged on its original linear scale.

The [input reconstruction](../../code/methyl_export.py) and [log](../../logs/methyl_export.log) validate the round trip of all d and follow fields, all arrays and the order of sites. They also check the original group counts and cuts in all 288 rotations and repeat one full entropy fit for each of eight H3K27me1 assignments. [Hashes](inventory.tsv)

## Matched left and right bands

The tile containing the summit is tile zero. The 3–10 kb flanks cover the 1 kb tiles at offsets −10 through −3 and +3 through +10. For the 11–50 kb flanks the offsets are −50 through −11 and +11 through +50. Distances are defined between tile centers and can differ from summit distances by up to 999 bp.

* [flank_3_10.parquet](flank_3_10.parquet) is the combined 3–10 kb comparison, with one row per site in the same order as d.
* [flanks.parquet](flanks.parquet) uses region near (3–10) or outer (11–50) crossed with side left, right or both. Start and end denote the actual contiguous region on a side. They are null on a combined row because the two flanks are disjoint. The indicator in_4437 gives the exact subset with complete support through 50 kb on both sides used for the original spatial comparisons.
* [flank_tiles_3_10.parquet](flank_tiles_3_10.parquet) is the 1 kb table used for the 3–10 kb comparison. It includes native per-track measurements even for excluded tiles. Use valid, the conjunction of no Cre, other artifact or gap overlap, for the historical mask. One genomic tile may appear in several positions if it belongs to the neighborhoods of multiple summits. hidden_bp is the number of additional hard-masked bases in the laboratory index. This is separate from the indicator valid.
* Regional values average native track intensities over valid tiles first. Each retained tile has equal weight. A combined row pools the valid tiles from both sides before any log transformation. The columns named like individual tracks and their _lc and _lm averages are untransformed normalized signal. These are relative assay intensities and do not quantify molecules per cell. The native K36me2 values for all six samples are included. The k36me2 group summary uses five pairs, excluding pair 4. k36me2_six uses the six pairs. [All track labels and provenance](flank_tracks.tsv)
* The indicator complete requires every tile valid. The weaker adequate indicator requires ≥70% of the tiles on **each** contributing side. A partial regional mean remains available where at least one tile qualifies. The columns cre, artifact and gap in the regional tables count tiles touched. The regional hidden_fraction uses all expected bases in the band.
* PC1 starts and ends refer to native 25 kb bins. Each valid 1 kb tile contributes the PC1 value from its containing clean 25 kb bin if all three control and three mutant values are available. A native bin may therefore receive several tiles. This is a length-weighted average of overlapping sequence. Multiple tiles from the same bin add no new independent PC1 measurements, and a bin can overlap the focal position as well as a flank. The pc_complete and e_pc_complete fields require complete chromatin and PC1 coverage. Partial PC1 means use pc_tiles and e_pc_tiles valid positions. PC1 suffixes _c, _m and _d are control, mutant and mutant-minus-control averages of the original component scores. Individual PC1 columns have suffixes ctrl_M1 to ctrl_M3 and mut_M1 to mut_M3.
* Of 4,752 positions, 4,738 have complete 3–10 kb flanks by the original genomic mask and 4,682 also have complete PC1 at both ages. The 11–50 kb numbers are 4,441 and 4,301. A further four of the 4,441 miss closer tiles. [QC table](flank_qc.tsv) · [Data preparation](../../code/methyl_flanks.py) · [Verification](../../logs/methyl_flank_export.log) · [Hashes](flank_sources.tsv)

## Direct fragment measurements at the 4,437 eligible positions

[flank_counts_initial.parquet](flank_counts_initial.parquet) contains 17,748 rows, each identified by landmark, region and side. The 48 columns named after individual samples are raw counts. [flank_libraries_initial.tsv](flank_libraries_initial.tsv) gives the assay, condition, unit and normalization denominator. The histone libraries are H3K27me3 at both ages, adult H3K27me1 and adult H3K27ac. Their denominators are the passing mapped fragment depths. The 14 nuclear RNA columns use overlapping paired RNA fragments and the original 25 kb TMM effective depths. Counts multiplied by 10⁶ and divided by denominator give CPM. The [spatial check](../../joint_methyl.md#which-parts-of-this-pattern-depend-on-the-measurement) averages the two flank CPM values, multiplies by 4,001 divided by the length on one side, then uses a 0.25 offset for the mean-log version. These measurements are distinct from the plotting intensities above.

[Source and checks](../../code/methyl_flank_counts.py) · [Run log](../../logs/methyl_flank_counts.log) · [Hashes](flank_counts_initial_inventory.tsv)



---

# Study - Polycomb - Regional

<!-- investigations/polycomb/regional.md -->
# Does an H3K27me3-enriched neighborhood predict new local signal?

**The evidence for simple spreading into an under-marked site is weak.** The normal developmental H3K27me3 change at 11–50 kb initially identifies active sites with larger Bap1-mutant H3K27me3 gains. That comparison changes substantially after matching local chromatin. The normal level at P21 identifies a strong *relative* difference between the center and its flanks, but much of this reflects how the outer region itself responds.

A model in which nearby repressive chromatin influences local accumulation is reasonable. In mouse embryonic stem cells, [Oksuz et al., Figures 2 and 6](https://doi.org/10.1016/j.molcel.2018.05.023) used inducible PRC2 recovery and targeted recruitment to test formation of H3K27me2/3 domains. That work distinguishes shorter-range spreading from longer-range contacts. In the Bap1 study no recruitment site was manipulated. The comparisons below test spatial predictions only. A separate [promoter contact analysis](pif.md) tests a related but distinct prediction.

## Testing the normal developmental profile

I used [Mätlik et al.](https://doi.org/10.1101/gad.350594.123) [GSE223485](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE223485) for normal cerebellar H3K27me3. The [library table](results/matlik_tracks.tsv) has five P7, four P12 and five P21 ChIP IP tracks and four, three and four input tracks. P7 granule cell progenitors were isolated by Percoll gradient. P12 and P21 samples were sorted NeuN-positive and NeuroD1-positive nuclei. Consequently an age contrast includes differences in the isolation method and biological population. These measurements do not provide an earlier timepoint for any of the Bap1 animals.

The summit lies in a 1 kb tile. The central 5 kb comprises this tile and two neighbors on either side. The outer interval pools tiles 11–50 on either side. I divided each track's mean in a region by its median over complete clean 5 kb bins on the same chromosome, added 0.1, and took log₂. I subtracted this value for the contemporaneous input from the IP value. For the current comparison, I first averaged replicate IPs 1 and 2 because they share an input. Then I averaged across input groups. The results are relative measures, not H3K27me3 stoichiometry.

The initial [reference comparison](results/normal_H3K27me3_all.tsv) tested whether increased Bap1-mutant H3K27me3 marks sites that normally lose this mark as granule cells mature. The P21-minus-P7 difference in the center's within-chromosome percentile gave Spearman ρ = −0.023 [−0.063, +0.018] with the local adult mutant-minus-control effect, using 4,752 active gain sites. The P21 level alone gave +0.288 [0.246, 0.329]. There is little support for a simple reversal of the normal local change. The earlier [Ramesh gene list comparison](results/published_compare_all.tsv) also tested complementary promoter-level predictions about developmental loss and Kdm6b.

Looking outside the central 5 kb gave a more interesting association. For the outer intervals, P21-minus-P7 log enrichment correlated +0.226 with the 4,001 bp H3K27me3 response at the summit. For the central 5 kb the equivalent coefficient was +0.059. The flanking change was reproducible when using disjoint sets of IP and input tracks (ρ = +0.918). It was also strongly related to GC content (ρ = −0.626). Tissue isolation and sequence-dependent effects could contribute.

[Initial and revised normalizations](code/external_sites.py) · [Matched 1 kb grid](code/regional_grid.py) · [Regional summaries](results/regional_summary_primary.tsv.gz) · [All spatial correlations](results/regional_correlations_primary.tsv) · [Age and sequence checks](results/regional_age_checks.tsv)

## Direct comparisons

There are 4,746 sites with adequate support in all three intervals, including the 3–10 kb neighbors. I used the original training chromosomes to set the upper and lower quarters of each reference variable. I measured the log₂ ratio of upper to lower group mean H3K27me3 signal in each adult Bap1 library and then compared mutant to control. The table gives the estimated genotype effect, including the direct effect on the center-to-flank ratio in the last column. Intervals there use four nominal library pairs.

| Normal H3K27me3 variable | Weights | Center | Outer | Center minus outer [95% interval] |
|---|---|---:|---:|---:|
| P21 minus P7 at 11–50 kb | Unadjusted | +0.383 | +0.149 | +0.234 [+0.144, +0.324] |
| Same | Local balance | −0.031 | +0.086 | −0.117 [−0.208, −0.027] |
| Same | Also regional variables | −0.052 | +0.001 | −0.053 [−0.113, +0.008] |
| P21 level at 11–50 kb | Local balance | +0.205 | −0.682 | +0.887 [+0.637, +1.137] |
| P21 outer minus center | Local balance | +0.040 | −0.514 | +0.554 [+0.317, +0.791] |
| Change in outer minus center from P7 to P21 | Local balance | +0.026 | +0.259 | −0.233 [−0.303, −0.162] |

The local match balances baseline and genotype changes in H2AK119ub and H3K27ac, P12 control H3K27me3, baseline accessibility, position, chromosome and sequence covariates. The larger regional match adds GC and CG content in the flanks, initial compartment, outer H2AK119ub, H3K27ac and accessibility and input DNA changes. For the P21-minus-P7 outer contrast, the first comparison uses 1,134 and 1,223 sites. The local match gives effective sizes of 623 and 604. The regional match reduces this to 326 and 323. Several specifications that add further variables or use the five reserved chromosomes have insufficient overlap. They have no effect estimate.

The P21 outer level gives an apparent increase in the relative center-to-flank ratio of +0.887 after local matching. The center alone changes by +0.205 [−0.037, +0.446]. The outer region changes by −0.682 [−0.757, −0.607]. Thus the magnitude of the relative increase provides weak evidence for a large independent effect at the center. Both attempts to also match initial adult H3K27me3 in a separate control-library subset had insufficient overlap. A normal H3K27me3-rich neighborhood could correspond to a high baseline from which a relative decrease is more likely. I would not interpret this as movement of modified histones.

Using the two sides of one site gave little evidence of preferential *inner* response toward the side showing more normal H3K27me3 accumulation 11–50 kb away. After local matching the adult log₂ contrasts were +0.004 at 1–2 kb, −0.005 at 3–10 kb, and +0.142 at 11–50 kb. This result differs from the strong localization to a side chosen using the adult H3K36me2 difference in the [paired comparisons](timing.md).

[Matching support](results/regional_balance.tsv) · [Effects at each interval](results/regional_effects.tsv.gz) · [Each library](results/regional_libraries.tsv.gz) · [Other features](results/regional_covariates.tsv.gz) · [Paired side effects](results/side_effects.tsv)

## Technical findings that change interpretation

- **P12 to P21 is sensitive to how the inputs are combined.** In the first split the estimates of P21-minus-P12 outer input abundance correlated −0.935 between halves. The IP-minus-input change correlated −0.249. This split kept the shared inputs together but used different replicate-number distributions at each age. Comparing nominal replicate numbers 1 and 2 against 3 and 4, using those numbers at both ages, gave +0.105 for input and +0.555 for IP-minus-input. Numbers at different ages do not establish that preparations were matched. The apparent trajectory depends on technical choices. [All splits](results/regional_age_concordance.tsv)
- **One input appears shared between studies.** GSM6957476 (P7 H3K27me3 replicate 3 input) and GSM9722306 (P7 H3K36me2 input) have r = 0.999999 in 1 kb tile means and r = 0.999998 after differencing adjacent tiles. For every other input pair the latter correlation was at most 0.534. The SRA spot counts, bases and original compressed sizes of the two runs under GSM9722306 sum exactly to those of the one run under GSM6957476. Do not treat the input-normalized profiles as independent. The P21-minus-P7 outer correlation with central Bap1 response was similar when leaving out the P7 third replicate. [Metadata](results/regional_input_sources.tsv) · [Profile comparison](results/regional_input_agreement.tsv) · [Sensitivity code](code/regional_validation.py)
- **This test was prompted by the data.** The first prediction concerned normal loss of H3K27me3 at the site itself. I looked at the flanks after seeing a difference between central and regional correlations. The [history](questions.md) records that chronology. The exploratory intervals condition on the examined regions, particular exposures and controls. They do not adjust for the whole search.


---

# Study - Polycomb - Zic

<!-- investigations/polycomb/zic.md -->
# Different responses within one Zic1–Zic4 regulatory region

**Two comparably strong H2AK119ub gains near the same promoter pair have very different H3K27me3, RING1B and Hi-C responses.** The gain near 90.69 Mb lies in a previously studied cerebellar regulatory region. Its H3K27me3 increase is large enough to reach the lower tail of a late reference peak distribution, but a mutant consensus peak still misses the summit. A different pair of summits at 91.41 Mb gains clear peaks. Both fall inside a long noncoding gene.

[View the map (PDF)](figures/zic_map.pdf) · [PNG](figures/zic_map.png) · [Editable SVG](figures/zic_map.svg) · [Underlying chromatin](results/zic_tracks.tsv.gz) · [Displayed profiles](results/zic_signal_display.tsv.gz) · [Hi-C tracks](results/zic_profile_display.tsv) · [Contact ratios](results/zic_contact_choices.tsv)

I chose the locus after seeing large RING1B and H3K27me3 changes in the 91.41 Mb region. The comparison with the two more distant sites followed inspection of all 16 qualifying summits in this interval. The examples illustrate how responses can differ. The intervals quantify variability across libraries conditional on this selection. The [broader comparison](pif.md) tests how far the observation extends to other chromosomes.

## Two similarly affected H2AK119ub sites

All coordinates below are mm10 on chromosome 9. The exact summit positions are zero-based. Window effects are mutant minus control, measured as differences of mean log₂(1 + signal) in a 4,001 bp window. The final column tests that difference directly between sites, using a contrast inside each library first. Each assay contributes its own biological replicates. The two sites share their promoter-capture partners in a separate study of normal granule progenitors.

| Measurement | 90,692,826, ub_295 | 91,964,260, ub_223 | First minus second [95% interval] |
|---|---:|---:|---:|
| Adult H2AK119ub DiffBind peak, log₂ fold | +1.560 | +1.623 | Separate peak tests |
| Adult H2AK119ub window, 6 per genotype | +0.994 | +0.960 | +0.033 [−0.114, +0.181] |
| P12 H3K27me3, 4 per genotype | +0.136 | +0.330 | −0.193 [−0.491, +0.105] |
| Adult H3K27me3, 4 per genotype | +2.414 | +0.182 | +2.233 [+1.543, +2.922] |
| Adult RING1B, 3 per genotype | +2.832 | +0.661 | +2.170 [+1.603, +2.737] |
| Adult H3K27ac, 5 per genotype | −1.034 | −0.512 | −0.522 [−0.789, −0.256] |
| Adult H3K36me2, 5 per genotype | +0.057 | +0.424 | −0.367 [−0.691, −0.042] |
| Adult GST–MeCP2 probe, 7 per genotype | +2.452 | +0.765 | +1.687 [+1.306, +2.068] |

The adult H3K27me3 levels at the first site, as percentages of the separate late peak reference, change from 4.0% to 64.8%. At the second site they change from 2.3% to 4.6%. Neither site has a consensus peak covering the exact summit. The stronger late responder belongs to the *lowest* P12 response third and the middle adult H3K36me2 response third. The two-feature rule in the [main analysis](README.md) misses this site. The 90.69 Mb peak has strong genotype-associated signal in RING1B and in H3K27me3 measured across the old acetylated region, with a weak H3K27me3 starting level.

Both sites also gain modified CG. In the 43 shared CGs at the first site, the sum of 5mCG and 5hmCG goes from 7.3% to 38.5%, a change of +31.2 percentage points. In the 13 at the second site it goes from 46.6% to 69.7%, a change of +23.1 points. The difference in change is +8.1 points [0.1, 16.2]. The final **5mCG alone** is similar, 31.2% and 31.4%, while the final **5hmCG** fractions are 7.3% and 38.3%. The first site has a larger 5mCG gain and more measured CpGs. These differences make a simple comparison of modified-CG percentages insufficient to explain the GST–MeCP2 signal. The assay measures the binding of a recombinant probe.

[All 16 H2AK119ub sites and public contact intersections](results/zic_summits.tsv) · [Source measurements](results/zic_summit_libraries.tsv.gz) · [Effects and coverage](results/zic_summit_effects.tsv) · [Paired locations in each library](results/zic_summit_comparison.tsv) · [Adult H2AK119ub peaks](results/zic_peaks_ub.tsv) · [Adult RING1B peaks](results/zic_peaks_ring.tsv)

## Which of these sites can be linked to the Zic promoters?

[Riegman et al., reviewed preprint, Figure 1 and supplement](https://doi.org/10.7554/eLife.111003.1) combined two P7 granule precursor promoter-capture Hi-C libraries. At a broad scale the paper depicts three regions contacting Zic1 and Zic4. The [supplementary data](results/zic_riegman.tsv) reveal clusters of neighboring restriction fragments and **two** neighboring promoter baits with Zic transcripts. One bait spans the vM25 gene start for Zic4 at 91,362,412 and the other spans that of Zic1 at 91,365,809. Both published bait annotations list transcripts of both genes. Contact data at these resolutions cannot reliably separate their targets.

The 90.69 Mb region has additional evidence of regulatory potential.

* In the reviewed preprint, fragments 1.1 and 1.2 increased reporter expression in a granule progenitor-derived line. Both overlap the lab ABC interval 90,693,060–90,693,560. The VISTA element hs654 partially overlaps the reporter fragments. [Chen et al., Nature Genetics 2024, Figure 3](https://doi.org/10.1038/s41588-024-01681-2) found that deleting hs654 reduced Zic4 expression in embryonic midbrain by about 34%, with a smaller and statistically uncertain reduction in Zic1. This establishes regulatory function in another tissue and developmental window. Neither experiment tests the consequence of Bap1 loss in adult cerebellum.
* [Ramirez et al., BMC Genomics 2023, Figure 5](https://doi.org/10.1186/s12864-023-09368-4) reported developmental eRNA correlations. An interval mapped by reciprocal liftover to 90,693,084–90,693,374 falls inside the ABC interval. Its correlations with Zic1 and Zic4 are 0.825 and 0.768. [The supplementary table](results/ramirez_zic.tsv) has nine rows per gene, six with raw P < 0.05 each. Those P values match two-sided tests of correlation over 12 ages within 9 × 10⁻¹⁰. The text refers to eight correlations and to adjustment. These exploratory correlations do not establish the targets.
* [Minto et al., Figure 3 and Additional file 4](https://doi.org/10.1186/s12915-024-01989-9) annotate P56 H3K4me3 PLAC-seq and juvenile P22 Hi-C loops. Using anchor coordinates directly, adult loop 11721 links 90,690,000–90,700,000 with the Zic transcription starts in 91,360,000–91,370,000. Some reported gene labels also accompany loops with neither end covering those starts. I used the coordinates for this check. See [adult and young loop annotations](results/zic_minto_loops.tsv) and [independent accessibility and Zic calls](results/zic_external_nearest.tsv).

The exact ub_295 summit is 484 bp away from the ABC center. It lies in a different HindIII fragment from the ABC center, and both have significant promoter contacts. Neither of those individual fragments has the full three-mark annotation in Riegman et al. Other fragments in the cluster do. The 91.964 Mb site falls in a marked fragment. Assigning all properties of a 25 kb contact cluster to one underlying 500 bp element would be misleading.

## Adult Hi-C shows a change in the balance of contacts

Starting at the 5 kb bins containing the two gene starts, I measured contacts with each published P7 cluster in the lab's six P13 and six adult maps. I kept 5 kb bins that overlap a reported fragment and expanded each side of the comparison by one bin. Each contact pixel is normalized by cis ICE and divided by its chromosome-specific expected value at the same distance. I calculated the log₂ of the average observed/expected within each library. The [primary comparison](results/zic_contact_effects.tsv) has these mutant-minus-control effects.

| Independent P7 cluster | Adult change in log₂ observed/expected [95% interval] |
|---|---:|
| 90.684–90.713 Mb, includes the reporter region | −0.488 [−0.667, −0.309] |
| 90.823–90.832 Mb, overlaps the Gm28703 start | −1.763 [−3.157, −0.369] |
| 91.116–91.145 Mb | −0.496 [−0.918, −0.074] |
| 91.547–91.551 Mb, in Gm29478 | −0.373 [−0.583, −0.162] |
| 91.939–91.976 Mb, near Gm31409 | +0.046 [−0.072, +0.164] |

The contact with the 90.69 Mb cluster declined by **0.535 log₂ units relative to the 91.96 Mb cluster** [0.339, 0.731]. The relative change is −0.620 after distance normalization of raw counts and −0.491 using coverage normalization. Separate promoter bins give −0.599 and −0.458. The difference weakens after subtracting changes in neighboring pixels. Shifting both ends together at the same distance gives −0.359 [−0.766, +0.047]. Moving only the partner gives −0.218 [−0.973, +0.538]. Broader contact organization can contribute. The large 90.83 Mb effect is especially uncertain because only 12/20 candidate pixels passed the common filters and the smallest raw total among the six adult maps was 7 pairs.

At 90.69 Mb the P13 estimate is −0.010 [−0.390, +0.370]. The direct adult–P13 change in genotype effect there is −0.478 [−0.825, −0.131]. The corresponding change in the **contrast between the two outer clusters** is −0.363 [−0.746, +0.019]. One can make a stronger case for age dependence of the first contact alone. A shift in relative choice with age remains unresolved.

The original 25 kb loop from 90,675,000 to 91,350,000, using the starts of the bins, shows the same direction under the laboratory’s own count analysis. Its adult log₂ fold is −0.416 (FDR 1.8 × 10⁻⁵) and its P13 log₂ fold is +0.018 (FDR 0.94). In the historical ABC table, the two passing predictions in the 90.69 Mb cluster to Zic1 drop in summed score from 0.049 to 0.017. The three to Zic4 fall from 0.081 to 0.033. Both activity and the adjusted contact term contribute to smaller numerators. Scores for some promoter-proximal regions rise. There are no missing-side restorations in the selected two-gene comparison. ABC reuses chromatin and Hi-C data. It is a model of possible regulation.

[All eight regions including the near-overlapping pair around 92.04 Mb](results/zic_regions_p7.tsv) · [Library measurements](results/zic_contact_libraries.tsv.gz) · [Promoter and neighborhood sensitivities](results/zic_contact_sides.tsv) · [Direct age comparisons](results/zic_contact_interactions.tsv) · [Lab loop calls](results/zic_lab_loops.tsv) · [ABC decomposition](results/zic_abc_by_region.tsv) · [ABC audit](../contacts/abc.md)

## The new peaks at 91.41 Mb are a separate event

An initial coding-only annotation made these two sites appear intergenic. Both are in the first intron of Gm29478, at +1,285 and +5,470 bp from its annotated start. GENCODE vM10 and vM25 agree on the transcript span. The 91,405,758 and 91,409,943 summits map to distinct new H3K27me3 intervals, but **one** 5 kb contact bin. Their P12 H3K27me3 changes are +2.17 and +2.06, their adult changes are +2.92 and +3.03, and RING1B changes are +3.40 and +2.93 on the window scale. Both have negative H3K36me2 changes. The modified-CG changes differ in sign (−4.4 and +8.0 points). There is little basis to describe this as methylation-dependent local trimethylation.

Neither summit falls in a reported P7 Zic promoter contact. Both are close to accessible features. The nearest 501 bp [Sarropoulos et al. atlas](../lineage/methods.md) peaks are 252 and 380 bp away by center. The atlas links them to Zic1 and Zic4 respectively by correlation. The nearest [Minto Zic binding feature](results/zic_external_nearest.tsv) is more than 24 kb away. The shared 5 kb bin has a contact with the Zic promoter region that is weaker in P13 mutants (−0.420 [−0.798, −0.042]) and estimated to be weaker in adults (−0.370 [−0.752, +0.012]). The adult loop that the lab detected at this bin points to a different location, around 91.548 Mb (log₂ fold −0.672, FDR 0.0022). This latter fragment does contact the Zic promoters in the progenitor capture experiment. It is still inside the same long intron of Gm29478. A change in a gene-body contact is a plausible explanation for that loop. The data cannot establish the two summits as enhancers of either Zic gene.

[Gene annotations](results/zic_region_genes.tsv) · [Transcript exons](results/zic_rna_exons.tsv) · [Mutant H3K27me3 intervals](results/zic_epi_me3_mut.tsv) · [Cell-specific accessibility](results/zic_gc_atlas.tsv.gz) · [Frank sites](results/zic_frank.tsv.gz) · [Published Zic peaks](results/zic_minto.tsv.gz)

## Nuclear RNA supports several changes with different timing

I read the strand of the adult libraries using the ISR convention and grouped primary unique alignments by fragment. The Zic1 and Zic4 genes overlap on opposite strands. Keeping only fragments aligned to exons and avoiding the span of every opposite-strand gene, I estimate adult mutant decreases of −0.42 [−0.63, −0.22] and −0.61 [−0.73, −0.49] in log₂ normalized counts. These contrasts use seven controls and seven mutants with fixed effects for recorded age, birth and collection date and sex. The concordant reduction in Zic1 also appears at annotated splice junctions. The smaller number of Zic4 junction reads leaves that comparison unresolved.

| Gene | Early workbook log₂ fold | Adult workbook log₂ fold | Direct adult same-strand body change [95% interval] |
|---|---:|---:|---:|
| Zic1 | −0.05 | −0.43 | −0.42 [−0.55, −0.30] |
| Zic4 | −0.10 | −0.66 | −0.59 [−0.75, −0.43] |
| Gm28703 | −1.14 | −4.18 | −4.14 [−5.10, −3.18] |
| Gm29478 | −0.61 | −0.53 | −0.57 [−1.00, −0.14] |
| Gm31409 | −0.49 | −1.08 | −1.09 [−1.51, −0.68] |

The early estimates are from the methylation analysis's P12 workbook (five libraries per genotype, P11–P12). A direct age-by-genotype test using the recovered joint model gives −0.383 [−0.686, −0.079] for Zic1 and −0.561 [−0.916, −0.206] for Zic4, with BH-adjusted P of 0.164 and 0.045 respectively. That model uses inferred integer counts. The [RNA study](../rna/REPORT.md) describes workbook alternatives, re-quantification and limitations of the age comparison.

The supporting observations have different meanings. At Gm28703 the loss extends to exonic RNA. At Gm29478, on average 180.1 fragments per adult library overlap the gene body but only 2.2 overlap an annotated exon. Much of the signal is intronic. At Gm31409 the gene is called RP24-90N20.1 in vM10. The stable identifier and genomic interval agree with vM25. Gm28652 is a counterexample to an uncritical use of gene labels. The adult workbook has 23.4 inferred fragments on average, while direct counting gives only two sense fragments across all 14 animals and none overlapping an annotated exon. Opposite-strand coverage averages 25.4 fragments and correlates at 0.990 with the workbook across animals. I would avoid attributing those workbook counts to the annotated transcript.

[FANTOM5 CAGE tags](https://epd.expasy.org/mga/mm10/fantom5/fantom5.html) independently support initiation near the annotated starts of Gm29478 and Gm28703. All six P6 and P9 whole-cerebellum samples have positive sense tags within 100 bp of each start. Across 91.362–91.390 Mb, the strongest plus-strand 100 bp bin is 91,368,300–91,368,400 in all six samples, overlapping an alternative start of Zic4. That start and the vM25 Zic1 start share a Hi-C bin. The single P30 CAGE sample has its strongest plus-strand bin elsewhere. CAGE can localize a transcription start. It cannot establish the abundance of full-length mature RNA, a regulatory function or direction of causation.

[RNA assays and intervals](results/zic_rna_other.tsv) · [Fragment class estimates](results/zic_rna_effects.tsv) · [Every library](results/zic_rna_counts.tsv) · [Junctions](results/zic_rna_splice.tsv) · [Strand checks](results/zic_strand_check.tsv) · [CAGE source files](results/cage_sources.tsv) · [CAGE counts](results/zic_cage.tsv) · [Highest signal bins](results/zic_cage_top.tsv)

This case illustrates how regulatory contacts, chromatin shifts and transcript changes can occur together at one locus. The work does not resolve which of the two promoters a given element controls, whether the noncoding transcripts themselves matter, or whether changes in acetylation, trimethylation or spatial contacts are necessary for the RNA response. [Blank et al.](https://pubmed.ncbi.nlm.nih.gov/21307096/) studied perturbation of the Zic genes themselves during development. Their results provide a reason to follow up the locus. The observed changes here are smaller, temporally distinct and occur under a different genetic perturbation.

[Sources for the Riegman calls](results/riegman_sources.tsv) · [Boundary validation](results/riegman_boundaries.tsv) · [Contact calculation](code/zic_contacts.py) · [Multi-assay profiles](code/zic_locus.py) · [Site comparison](code/zic_sites.py) · [Direct transcriptional evidence](code/zic_rna.py) · [Side and annotation sensitivity](code/zic_sides.py)

## Location of the original 3 × 3 loop files

The current laboratory results directory has an additional diffhic component. The original and updated names and identical SHA-256 digests for the unannotated P13 and adult tables are in [the input crosswalk](results/zic_loop_inputs.tsv). The [current program](code/zic_locus.py) verifies the expected size, digest and anchor order at each resolution. Repeating the loop extraction with the new default and a separate directory supplied as DIFFHIC_RESULTS gave exactly the same 87 laboratory and 43 Minto output rows, including all genomic features. This was a change to source location only. [Original code and outputs](earlier/zic_paths/) · [New default run](logs/zic_loop_current.log) · [Override run](logs/zic_loop_override.log) · [Comparison](logs/zic_loop_current_check.txt)

