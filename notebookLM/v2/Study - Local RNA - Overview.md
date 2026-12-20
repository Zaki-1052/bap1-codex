# Study - Local RNA - Overview

<!-- investigations/local_rna/README.md -->
# Local stranded nuclear RNA at sites of normal DNA modification change

## RING1B gain sites with early-only low DNA modification

**The pronounced focal H3K4me3 and ATAC increases at the early-only RING1B gain sites do not coincide with a general accumulation of local strand-specific nuclear RNA in adult mutants.** Mean local RNA decreases. Distal sites with no annotated gene nearby often yield very few fragments. When we detect an increase at a subset of intronic sites, the fragments mostly agree with the host gene's transcriptional orientation, and we find little new splice evidence.

This analysis examines the same DNA-selected sites as the [developmental acquisition investigation](../valleys/README.md). The histone gain result is in the [independent fragment analysis](../valleys/chromatin.md). The adult RNA libraries are the fourteen original STAR BAMs from the [RNA investigation](../rna/README.md). They are rRNA-depleted, first-strand total RNA from bulk cerebellar nuclei. The 7 mutant and 7 control libraries are matched by sample suffix, age, sex and collection date. They are distinct biological samples. The RNA counts measure accumulated relative nuclear RNA and cannot determine the rate of initiation or the cell supplying each transcript.

![Stranded RNA at early-only RING1B gain summits](figures/summit_rna.png)

[PDF](figures/summit_rna.pdf) · [Figure data](results/summit_profiles.tsv.gz) · [Library effects](results/effects.tsv.gz) · [Raw fragment counts](results/counts.tsv.gz) · [Detection counts](results/detection.tsv)

### Local abundance and direction

The core is the 1,000 bp window centered at the RING1B summit. The flanks are the two intervals from 500 to 2,000 bp away. The first comparison uses the 1/1 control definition and the adult original TE size factors. Each library's group mean gives every summit equal weight. RNA fragment effects compare the log₂ group means in metadata-matched pairs. The focal effect compares the log₂ ratio of mean fragment-union aligned bases per bp in the core versus both flanks. Intervals reflect variability across seven matched library contrasts. Fragment counts of zero remain in the denominators.

| Sites | n | Control fragment mean | Mutant fragment mean | Core log₂ effect [95% interval] | Focal log₂ effect |
|---|---:|---:|---:|---:|---:|
| All RING1B gain | 144 | 4.35 | 3.27 | −0.42 [−0.62,−0.23] | −0.00 [−0.21,+0.20] |
| Distal RING1B gain | 100 | 2.73 | 2.11 | −0.39 [−0.68,−0.10] | +0.04 [−0.25,+0.33] |
| Distal gain, all 3 K4 mutants exceed controls | 70 | 2.23 | 1.75 | −0.38 [−0.74,−0.02] | +0.02 [−0.30,+0.34] |
| Distal gain, no gene body within ±2 kb | 48 | 0.19 | 0.14 | −0.41 [−0.91,+0.08] | −0.07 [−1.52,+1.38] |
| Distal RING1B below cutoff | 317 | 5.31 | 4.40 | −0.28 [−0.47,−0.09] | −0.00 [−0.07,+0.07] |

Distal means more than 2 kb from any tested GENCODE and RefSeq transcript start, robust FANTOM5 CAGE peak and CpG island. Restricting distal summits to the historical chromatin visibility score >0.8 retains 99/100 and gives the same estimate. The four overlapping control assignments yield central distal gain effects of −0.39 to −0.50 log₂ units. The focal effects range from +0.04 to +0.08. Using distinct mate start coordinates to reduce possible PCR duplication gives −0.42 [−0.68,−0.16] in the first distal gain group. Raw sequencing depth, mapped-record depth and unique autosomal fragment depth normalization give −0.34, −0.34 and −0.34, respectively. The size-factor normalization is relative, with no spike-in standard. [Normalization sensitivity](results/summit_norm_sensitivity.tsv).

The RING1B gain and below-cutoff groups differ in pre-existing RNA and gene context. We used genomic context, control DNA and control RNA abundance for overlap weighting. Control RNA is observed in the other six control libraries when estimating the weights for a particular held-out matched RNA pair. In the distal comparison effective group sizes in every fit are at least 90 and 195. The weighted extra central effect at the RING1B gains is −0.05 [−0.33,+0.24] log₂ units. The corresponding extra focal effect is +0.07 [−0.27,+0.41]. These are approximate library intervals because the seven fitting sets overlap. They support no specific extra local RNA accumulation at the gain sites compared to the other early-only RING1B peaks. [Matched effects](results/balanced_effects.tsv.gz) · [Pair estimates](results/balanced_pairs.tsv.gz) · [Support and balance](results/balance_diagnostics.tsv.gz).

The intergenic group has a very sparse outward-to-inward base ratio. Matching gives an extra log₂ change of +2.00 [0.20,3.80] at 50 distal gain sites with no gene body overlapping the core, but the corresponding absolute outward-minus-inward effect is +0.009 [−0.006,+0.025] aligned bases/bp. Outward base depth in the unweighted gain group is 0.0106 in controls and 0.0107 in mutants, while inward depth falls from 0.0127 to 0.0083. The ratio is thus sensitive to a very small inward denominator, and we have no direct group-wide increase in outward abundance. At 46 unique-host intronic distal gains, the weighted extra antisense mean-of-log₂(1+count) effect is +0.03 [−0.02,+0.06]. The raw unweighted antisense contrast was +0.04 [0.02,+0.07] because comparators lost antisense RNA. These measurements leave room for small changes at some loci.

### Detection and candidate loci

Among the 100 distal gain sites, 56 controls and 59 mutants yield any core fragment pooled across seven libraries. At least five fragments across three or more libraries occur at 38 control and 41 mutant sites. Thirty-six sites yield zero in both genotypes. Among the 50 distal sites with no GENCODE M25 gene body overlapping the core, we observe 60 control and 56 mutant fragments across all sites and libraries; 33/50 sites have no core fragments in either genotype. Only 2/50 controls and 3/50 mutants meet the five-in-three detection threshold. The 48-site intergenic ±2 kb subset gives 60 and 54 raw fragments. Mutant libraries are generally deeper, favoring detection with the raw cutoff.

In 100 distal RING1B gains, **zero** satisfy an exploratory bidirectional focal rule that requires ≥5 outward fragments across ≥3 mutant libraries on each arm, at least 1.5-fold normalized abundance on the two arms, a directional step on each strand and a rise relative to local flanks. Four satisfy the one-arm version. This geometry is an approximate screen around a chromatin summit, with no exact information about RNA 5′ ends. The individual counts are too sparse to rule out small changes. No distal gain site has a local novel junction (absent from both GENCODE M10 and M25) supported by ≥3 mutant fragments with ≥3 distinct mate start pairs across ≥2 mutant libraries. There are 9 novel junctions across 8 distal gain sites in either genotype, totaling 7 control and 6 mutant junction-fragment observations. The wider window also matters. Among 48 distal gains with no gene within ±2 kb, 24 have zero aligned RNA bases anywhere across the 4 kb neighborhood and 18 across the 10 kb neighborhood, with adult DNA effects −8.13 and −8.05 pp. [Zero coverage by window width](results/RNA_zero_radius.tsv).

The two GENCODE versions and pooled counts are in the [junction tables](results/junctions_core_pooled.tsv.gz) and [frequency summary](results/junction_frequency.tsv).

A targeted first-exon check uses GENCODE M25 models with a start within 500 bp and clips the first exon to the central 2 kb. Seven primary RING1B gain summits qualify. Across those sites, 75 control and 63 mutant fragments overlap the first exons, and 45 versus 37 have a splice junction with a donor at the annotated first-exon boundary. Most are at the Magi2 start, for which the independent gene-level adult RNA estimate decreases. The other cases have very few fragments. [First-exon models](results/first_exon_models.tsv) · [Counts](results/first_exon_counts.tsv.gz).

Several individual examples may warrant finer mapping, but they cover few sites. The nearest gene labels in this table are descriptive and do not establish regulatory targets.

| Site (mm10 summit) | Local context | Adult ΔDNA, pp | Raw C → M core fragments | Interpretation |
|---|---|---:|---:|---|
| chr14:97814285 (r361) | Dach1 intron, minus strand | −15.1 | 3 → 18 | Focal same-strand RNA increases. Dach1 gene RNA log₂ estimate +0.08 [−0.21,+0.37]. Candidate local intronic or processing change, no detected splice endpoint at summit. |
| chr13:113918456 (r744) | Arl15 intron, plus strand | −45.3 | 6 → 16 | Focal host-oriented increase and strong DNA deficit. The plus-strand step moves opposite the predicted direction for initiation at the summit. |
| chr8:93599334 (r38, near Ces5a) | Gm45708 minus-strand intron | −24.3 | 0 → 5 | Four mutant libraries have a same-strand fragment. Transcript host is annotated in M25 and lacks a matching M10 gene-level model. |
| chr19:14416089 (r777, near Tle4) | Intergenic | −25.7 | 3 → 6 | Minus strand alone; three libraries in each group. |
| chr9:118468861 (r30, near Eomes) | Outside bodies, near Eomes neighborhood | −23.2 | 17 → 5 | All minus-strand RNA. [Independent Eomes evidence](../cell_identity/README.md) shows Eomes sense coding RNA and its promoter acetylation fall. |

[Individual cases](results/summit_cases.tsv) and [library counts](results/summit_case_libraries.tsv) include the other examples near transcription-factor genes such as Sox11, Neurod6, Zic1, Sox2, Ebf1 and Otx2. Their inclusion does not imply a common RNA response of TF genes. The systematic denominator is the full summit set.

The negative result concerns detectable relative RNA abundance. Unstable eRNAs and transient polymerase engagement could be missed by these libraries. GRO-cap versus CAGE comparisons in published cell lines and exosome perturbation studies give direct precedents for this distinction. See [literature](literature.md). An initiation-specific experiment would be needed to locate the relevant transcription start sites.

### Equal-depth detection sensitivity

Thinning each library to the smallest unique autosomal fragment depth (50 deterministic-seed binomial simulations) reduces the distal repeated detection comparison from 38 controls versus 41 mutants to mean 35.5 versus 36.6 out of 100. The 48 distal sites with no nearby gene yield 2.0 versus 2.3 repeat-detected sites after thinning. Under a deliberately simple homogeneous Poisson sampling model, a mutant site with zero fragments across all seven libraries has an upper 95% bound of 0.38 expected fragments per unit size-factor library. At a true mean of 0.10 fragments per such library, the probability of observing zero is approximately 45%. Heterogeneity and RNA degradation can further limit inference. [Depth matching](results/summit_depth_match.tsv) · [Illustrative sampling calculation](results/illustrative_zero_count_power.tsv).

## Genome-wide 500 bp window follow-up

The result extends beyond the original RING1B peak set. In the larger control-defined DNA acquisition tail, sites where both RING1B and H3K4me3 rise in mutants have a small relative preservation of central RNA compared with the sites where neither mark rises. Their local RNA does not increase on average after accounting for library depth. The relative core-to-flank and two-strand geometry also lack a general increase. More than half of the net DNA deficit in the intergenic subset occurs at sites with zero aligned core RNA fragments across all fourteen adult libraries.

![Stranded RNA at fixed genomic tiles outside the RING1B peak test set](figures/tile_rna.png)

[PDF](figures/tile_rna.pdf) · [All window effects](results/tile_effects.tsv.gz) · [Individual library summaries](results/tile_libraries.tsv.gz) · [Exact archived arrays](results/tile_arrays/README.md) · [Detection](results/tile_detection.tsv.gz) · [DNA contribution](results/tile_DNA_by_RNA.tsv.gz).

The parent [fixed DNA tile panel](../acquisition/results/windows.parquet) contains 131,550 unique 500 bp autosomal windows in either developmental tail in at least one of four overlapping control assignments. The primary RNA comparisons use the 1/1 split, which selects tiles where normal DNA gains or loses at least 20 percentage points. There are ≥5 common dyads and an artifact-free neighborhood in the supplied panel. The 2/2 and two other assignments are sensitivity comparisons. We use each assignment separately and never define the held-out DNA effects using votes across splits. The positive mark flags require >0.5 log₂ change and ≥10 pooled fragments per increased mark in the central 1 kb. The four RING1B/K4 combinations are disjoint. The H3K27ac loss flag uses <−0.5 log₂ and ≥10 pooled fragments, and is a separate, overlapping grouping. These effect-size screens do not assert a per-tile FDR.

### Does the RNA response differ among chromatin states?

| Normal DNA direction | Chromatin state | n distal, outside tested RING1B peaks | Central 500 bp RNA log₂ effect | Core/flank RNA ratio log₂ effect |
|---|---|---:|---:|---:|
| Gain | Both K4 and RING1B up | 1,517 | −0.061 [−0.218,+0.096] | −0.024 [−0.041,−0.007] |
| Gain | K4 only | 3,483 | +0.023 | +0.000 |
| Gain | RING1B only | 7,969 | −0.080 | +0.019 |
| Gain | Neither | 41,516 | −0.099 | −0.002 |
| Loss | Both K4 and RING1B up | 202 | +0.067 [−0.058,+0.193] | −0.000 [−0.043,+0.042] |
| Loss | K4 only | 1,456 | +0.101 | +0.017 |
| Loss | RING1B only | 525 | −0.039 | −0.002 |
| Loss | Neither | 6,607 | −0.032 | +0.009 |

The library-pair estimates use exact fragment counts inside each disjoint central 500 bp tile and aligned-base density within the central 1 kb versus both flanks from 500 to 2,000 bp. Group log₂ effects are based on the log of each library's mean scaled fragment count or mean base density. The effect at dual-mark distal acquisition sites is −0.010 using raw library depth and −0.015 using unique autosomal depth, instead of −0.061 using TE size factors. Equal 25 kb neighborhood or host-gene weighting gives a similar result. All four assignments give central estimates within −0.06 to −0.04, and focal estimates from −0.024 to −0.013.

Compared with the much larger neither-mark group, after matching on genomic context, independent normal DNA screen, control chromatin and six other control RNA libraries, the dual-mark distal acquisition sites show an extra +0.070 [0.036,+0.104] log₂ core effect. This is less decline in RNA than the comparison population. The effect persists when arithmetic control RNA quantities are also balanced, which makes the held-out group core means essentially equal before the genotype comparison. The extra effect is +0.071 [0.037,+0.105] log₂, or +0.221 [0.106,+0.335] normalized fragments per tile. The per-tile mean-of-log₂(1+count) extra effect is +0.015 [−0.003,+0.034]. The focal ratio effect is −0.019 [−0.044,+0.006], outward ratio +0.013 [−0.026,+0.052] and antisense mean-of-log₂(1+count) −0.001 [−0.007,+0.005]. Effective sample sizes remain above 1,502 and 15,100. [Matched effects](results/tile_balanced_effects.tsv.gz) · [Improved arithmetic RNA balance](results/tile_raw_balanced_effects.tsv) · [Balance diagnostics](results/tile_raw_balance_support.tsv).

The reciprocal normal DNA-loss group has a larger RNA response at dual-mark sites, with the matched extra core effect of +0.131 [0.082,+0.179] and extra outward ratio of +0.073 [0.034,+0.111] under the arithmetic balance. The focal effect remains −0.002 [−0.045,+0.041] and the antisense effect stays near zero. The direct unweighted within-library loss-versus-gain comparison at dual-mark sites gives +0.128 [0.067,+0.190] for central RNA across all seven library pairs, and +0.071 [0.002,+0.140] for the outward ratio. These two DNA populations differ greatly in starting RNA abundance. The group-wide outward signal may reflect changes in host-oriented and local flanking transcription. It is not sufficient to identify independent RNA starts. [Direct direction contrasts](results/tile_direction_contrasts.tsv).

### DNA modification deficits persist in RNA-undetected sites

At the 1,517 distal dual-mark gain tiles outside tested RING1B peaks, 780 control and 795 mutant tiles have ≥5 central fragments distributed over at least three libraries. Equal-depth thinning gives mean 751 and 744 sites, respectively. Among 541 sites far from annotated genes (no GENCODE M25 body within ±2 kb), only 52 controls and 52 mutants meet the same threshold, with equal-depth thinning giving mean 43 and 34. The estimated repeated mutant-only detection frequency is tiny in these populations.

In this far-from-gene subset, **308/541 windows have zero core fragments in all fourteen RNA libraries**. Those windows have a mean adult mutant DNA difference of −6.96 percentage points, compared with −8.02 in 233 windows with any core RNA. The difference is +1.06 [−1.16,+3.27] under a delete-chromosome jackknife. The RNA-undetected windows account for **53.4% [43.2,63.7%] of the net adult decrease** in this subset (55.1% with weighting by common dyads). Across the full 1,517 distal/outside dual-mark gain windows, 394 have no core RNA and contribute 23.4% [17.5,29.2%] of their net decrease. The mean DNA effects are −6.78 versus −7.79 points in those with zero and any detection. These are signed arithmetic contributions inside the chosen groups and descriptive genomic-composition intervals. They constrain accounts requiring appreciable detectable accumulated RNA at every affected site. Using a 4 kb window centered on the same tiles, 170/541 intergenic tiles have zero aligned bases throughout the neighborhood in all fourteen RNA samples. Their adult DNA change is −7.00 [−9.22,−4.78] pp and they contribute 29.7% [19.3,40.0%] of the subset's signed deficit. Across all 1,517 distal/outside dual-mark gain tiles, 196 have zero aligned bases within ±2 kb and account for 12.0% of their net deficit. [Wider zero-coverage sensitivity](results/RNA_zero_radius.tsv). Restricting the broad distal dual-mark gain group to sites without an annotated repeat within 250 bp and >80% historical chromatin visibility gives a central effect −0.126 [−0.286,+0.034] and focal −0.033 [−0.069,+0.003] (1,152 tiles). These are rough context/visibility checks. The RNA measure still requires unique mapping and cannot quantify the contribution of unstable, repetitive or very rare transcripts.

### Are there convincing new local transcripts?

A discovery/verification screen uses RNA pairs 1, 2, 4 and 6 for initial selection, leaving pairs 3, 5 and 7 for a check on the same phenotype in other libraries. Discovery requires ≥8 mutant fragments across ≥3 libraries, ≥2-fold core RNA increase with a 0.25 normalized-count offset and increased central depth relative to flanks. Verification requires ≥4 fragments across ≥2 libraries, ≥1.5-fold increase and increased local depth. This is an exploratory effect-size screen. It does not provide formal per-site significance or independent cohort replication.

Only 11/1,517 distal dual-mark gain sites outside RING1B tests meet both criteria, including 10 unique-host intronic sites and one exonic site, representing 10 host genes. All 11 have almost exclusively host-oriented RNA. None of 566 windows without an overlapping central annotated gene pass the screen. None of the 1,517 pass the more demanding bidirectional focal or held-out antisense screen. In normal DNA-loss sites there are 0/202 accepted focal candidates and one antisense candidate at Astn2.

![Selected local RNA candidates](figures/tile_cases.png)

[PDF](figures/tile_cases.pdf) · [Individual library observations](results/tile_case_libraries.tsv) · [Profiles](results/tile_case_profiles.tsv.gz) · [Case annotations and host RNA](results/tile_cases.tsv.gz) · [Exact splice junctions and STAR comparison](results/tile_case_junctions_pooled.tsv).

- The Csmd2 exon tile at chr4:128412500–128413000 has a clear RNA increase (53→207 central fragments), strong increase of two annotated canonical splice junctions (17→82 and 13→72), and −9.98 pp adult DNA difference. Its host gene's independent transcriptome quantification increases +1.24 [1.08,1.40] log₂ units. A second intronic Csmd2 tile (chr4:128428500–128429000) has 38→103 same-strand fragments and −28.28 pp adult DNA difference. This is evidence of increased host-transcript RNA, with no new splice site at the intronic tile. The source is the same biological RNA cohort as the genomic counts.
- Foxn3 (chr12:99227500–99228000, 36→80) and Shank2 (chr7:144288000–144288500, 38→108) intronic candidates have much stronger local host-strand changes than their modest RNA gene-level estimates. Foxn3 changes −19.83 pp in DNA, Shank2 −6.35 pp. Both merit further transcript-level or precursor-processing analysis. No repeat new splice junction was found near either tile.
- The only recurrent mutant-only exact novel junction among 21 broad candidates is at chr1:176880000–176880500 near/within Sdccag8. The DNA effect is positive (+5.98 pp), there is a nearby annotated start, the inferred minus-strand splice motif is noncanonical TT-TG, and STAR's junction output does not contain the event. This gives weak evidence of a genuine new transcript. It does not support ectopic RNA accompanying under-acquisition.
- One intergenic K4-only tile at chr2:129574000–129574500 gives a rare reproducible local signal, with 18→48 core fragments on the minus strand and −15.54 pp adult DNA difference. It passes the split-library focal screen without RING1B gain. No junction establishes a start or mature transcript. Its peak is slightly to the right (higher genomic coordinate) of the tile center, so the observed coverage is not the predicted minus-left outward pattern from that center.
- The reciprocal-loss Astn2 intronic tile at chr4:65619500–65620000 has 34→98 opposite-strand fragments and 196→225 host-strand fragments. Astn2 gene RNA is approximately unchanged (−0.014 [−0.13,+0.10]). The antisense signal extends over neighboring DNA and the adult total DNA change at this particular site is −3.84 pp. It provides a candidate local antisense abundance change without evidence of a new start.

### The acetylation-loss comparison is much clearer

At distal sites outside the RING1B peak test set, H3K27ac loss is associated with substantially lower relative RNA and a DNA modification increase in both age directions. The unweighted central RNA log₂ effects are −0.512 [−0.660,−0.364] in the 4,271 normal gain tiles and −0.366 [−0.464,−0.269] in 1,571 normal loss tiles. Their adult mutant-minus-control DNA differences are +6.91 and +18.02 pp, respectively, compared with −1.40 and +5.91 pp in tiles outside the acetylation-loss screen.

The RNA difference survives matching on genomic context, normal control modification screen, starting chromatin and control RNA from the six other library pairs. The additional acetylation-loss RNA effect is −0.583 [−0.627,−0.540] for normal gain sites and −0.433 [−0.471,−0.395] for normal loss. All seven pair differences are negative. Host-strand and antisense mean-of-log₂(1+count) both decrease. The relative focal change is small (−0.010 and −0.015), suggesting a broader local abundance shift. [Acetylation-loss matched comparisons](results/ac_balanced_effects.tsv) · [Support](results/ac_balance_support.tsv).

The RNA measurements support an association between reduced local transcription-related activity and a positive net DNA modification difference in this comparison. The causal order, RNA processing effects and the possibility of a shared upstream change in cell state or chromatin remain unresolved.

## Interpretation and reproduction

Together, these data weaken an explanation in which promoter-like H3K4me3 gains routinely produce appreciable new RNA at the DNA under-acquisition sites. They identify rare cases of host-oriented RNA increases, strong annotated splicing at Csmd2, and a rare K4-only intergenic candidate. The distinct response accompanying acetylation loss suggests that the relevant nuclear RNA assay can detect a broad chromatin-associated abundance change when it exists. The assay does not directly capture all transient initiation events. Neither the relative RNA effects nor the independent chromatin assays establish co-occurrence in the same nuclei.

[Methods and reproduction](methods.md) · [Public literature](literature.md) · [Checks and input provenance](index_proposal.md) · [Execution and prediction history](checkpoint.md).
