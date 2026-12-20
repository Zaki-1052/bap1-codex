<!-- reviews/strand_biology/enzymes.md -->
# A DNMT3A reaction also gives a positive coefficient for the DNMT1 score

**The DNMT3A score predicts which strand retains a C in published, linked DNA molecules from a separate DNMT3A assay. It also leaves a reproducible association with a DNMT1 score.** This is a direct check on the biological specificity of the statistical model. A positive partial coefficient alone cannot identify the contributing protein.

The control experiments are in vitro and use artificial sequence libraries. They establish what the measurement and model can produce under those conditions. They do not estimate how often the strands of a neuronal duplex differ.

## What was measured

[Gao et al. (2020), Fig. 1, Methods and Supplementary Table 1](https://doi.org/10.1038/s41467-020-17109-4) provide the primary DNMT3A and DNMT3B flanking scores. The main high-depth CG assays use a hemimethylated substrate. This is relevant to the step that the score might predict. Their [Supplementary Fig. 9](https://pmc-oa-opendata.s3.amazonaws.com/PMC7335073.1/41467_2020_17109_MOESM1_ESM.pdf#page=16) compares NNCGNN profiles using substrates that start with either one strand or neither strand methylated. The reported correlations are .83 for DNMT3A and .91 for DNMT3B without DNMT3L. A preference can therefore transfer to more than one step in a dyad's history.

[Dukatz et al. (2022), Fig. 2 and Table S1](https://doi.org/10.1016/j.jbc.2022.102462) measured DNMT3A substrate preferences in random flanks and studied substitutions affecting them. I used the two WT CG files and the no-enzyme control from [their DaRUS deposit, version 1.0](https://doi.org/10.18419/darus-2993). The published readme describes a connected pair of bisulfite-converted sequences. Both central cytosines were predominantly converted in the no-enzyme file, consistent with starting unmodified on both sides. The laboratory and some authors overlap with the source of the original preferences. These archived files supply a separate assay check and are not independent laboratory replication of the neuronal finding.

I read both halves, verified a central CG and required the 10 flanking bases on either side to agree after accounting for possible C-to-T conversion. The opposite base resolves whether a T originally encoded a C. Each retained sequence pair contributes one central dyad. The no-enzyme and WT data share the same rules. Scores were fixed by the [previously assembled table](../../investigations/nanopore/results/biochemical_scores.tsv.gz). [Plan and chronology](hairpin_plan.md) · [Input files](hairpin_files.tsv) · [Analysis](hairpin.py)

## The favored strand carries most single-sided protection

Orient each pair by the higher DNMT3A score A. The strong group requires at least two single-orientation SDs between the two scores. Same and opposite directions require at least one SD for A and half an SD for the TET score, TM. The strong group can overlap the other two. The gap is the fraction protected on the favored side minus the fraction protected on its partner.

| Reaction and group | Linked pairs | Favored only | Other only | Both | Neither | Gap in points |
|---|---:|---:|---:|---:|---:|---:|
| WT 1, strong | 7,865 | 4,062 | 289 | 1,434 | 2,080 | +47.97 |
| WT 2, strong | 7,942 | 3,696 | 434 | 1,634 | 2,178 | +41.07 |
| Control, strong | 7,236 | 15 | 13 | 0 | 7,208 | +0.03 |
| WT 1, same | 7,754 | 3,361 | 497 | 1,768 | 2,128 | +36.94 |
| WT 2, same | 7,714 | 3,120 | 647 | 1,789 | 2,158 | +32.06 |
| WT 1, opposite | 3,605 | 1,439 | 245 | 945 | 976 | +33.12 |
| WT 2, opposite | 3,650 | 1,318 | 337 | 940 | 1,055 | +26.88 |

Thus among strongly oriented pairs with exactly one protected cytosine, 4,062/4,351 (93.4%) and 3,696/4,130 (89.5%) have it on the favored strand. Both signal directions are positive even when the two scores oppose. Changing the requirement for matching context from ten to three flanking bases on each side gives +47.93 and +41.02 points in the strong group. The two experiments used different conditions. Their dispersion is more useful here than a binomial interval treating every library read as an independent reaction. [All criteria, totals and control results](hairpin/DNMT3A.tsv)

## A caution for the laboratory regression

Using all retained pairs, I regressed left-minus-right C retention in points on the corresponding differences in A, DNMT3B (B), TM, and the DNMT1 ordinal score (D1) with a constant. I used the same score SDs as in the [EM model](../../investigations/em_strands/methods.md). The artificial substrates do not supply a genomic 21-base shift. The two central models therefore omit those columns.

| Assay | Pairs | A | B | TM | D1 |
|---|---:|---:|---:|---:|---:|
| WT 1 | 38,811 | +21.17 | −1.09 | −2.08 | +3.91 |
| WT 2 | 39,116 | +18.55 | −0.69 | −0.67 | +3.57 |
| No enzyme | 34,820 | +0.03 | −0.01 | +0.04 | −0.005 |

The DNMT1 coefficient remains positive with equal weight per eight-base sequence and its reverse complement. It is +3.93 and +3.46 on that analysis. Considering the two read halves separately gives +2.33 to +4.59 over the four fits. The B and TM coefficients change more and sometimes reverse sign under these checks. Adding squared and cubed single-strand A scores as differences, plus a six-base preference from the *other* WT assay, reduces D1 to +1.72 and +1.77. Replacing D1 with the 2023 continuous score below leaves a positive coefficient. These are additional analyses after seeing the original slopes. [Primary](hairpin/fits.tsv) · [Balanced and separate halves](balanced/fits.tsv) · [Nonlinear checks](pure_specificity.tsv)

The experiment was designed to measure the activity of **one** methyltransferase. An extra score can explain variation because the preferred sequence changes between assays, the first score contains measurement error, the relationship is nonlinear, or the second score resembles an unmodeled sequence effect. This is sufficient to defeat the argument that fitting the four scores together makes each coefficient an enzyme-specific measurement. These tests do not quantify how much of the neuronal D1 coefficient arises this way.

## An unresolved discrepancy in the reference

The readme says the left CG was used. Supplemental Table S1 reports 19,273/39,109 and 20,569/39,395 methylated reads for the two WT files. With my strict criteria I find **19,205/38,811 and 17,893/39,116 on the left**. On the right I find 19,140/38,811 and 20,426/39,116. At the nominal unshifted left index in the second file, even counting before filtering, just 19,389 reads contain CG. Among reads with both expected constant boundaries no choice of matched flank length from zero through ten reproduces both published counts. The right half often comes closer. I cannot establish the authors' exact rule, read orientation or whether the release matches their final inputs. [QC comparison](balanced/flank_qc.tsv) · [Read counts before filtering](hairpin_sensitivity.log) · [Publisher supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC9530848.1/mmc1.pdf#page=13)

The random flanks were compositionally unbalanced. For example, the first WT file has 222,806 Cs versus 123,378 Gs on the left outside the target in 38,811 accepted pairs. A higher A score on the left is therefore more common. Fitted intercepts are −10.28 and −15.53 points. Even after giving every observed 8-mer with a measured reverse complement equal weight, left-minus-right means are −12.87 and −18.06 points. I would not use an absolute difference from these substrates to calibrate genomic chemistry.

Several checks constrain the effect of that problem on the sign. Among strongly oriented words, left-half and right-half estimates separately favor the higher A side by +44.25 to +53.84 points after balancing. Using only unique reconstructed 22-mers removes six reads in WT 1 and 22 in WT 2, with <0.01 point change in either strong gap. An alternate predictor built from outer random bases 7–9 positions from each side of the CG has small A coefficients (−0.47 and −0.01) but TM coefficients of +1.99 and +2.18. These distant flanks are still in the assayed substrate and cannot be assumed inert. [Checks](hairpin_sensitivity.py) · [Full results](balanced/fits.tsv)

A secondary six-base sequence preference is [available here](balanced/dnmt3a.tsv). For each word use the average of left protection at that word and right protection at the reverse complement, then average the two experiments. Every word has at least 11 observations per experimental read half. The forward-minus-reverse profiles of the two WT reactions correlate .980 and correlate weakly with the no-enzyme control (−.010 and −.003). The `difference_z` field uses the SD of the 256 single orientations. This is an empirical probability profile. There are missing 8-mers and often only a few reads per observed 8-mer, so I would use the six-base table only as a sensitivity check. [Counts by orientation](hairpin/contexts.tsv) · [Word profiles](balanced/profiles.tsv) · [Comparison to Gao](hairpin/transfer.tsv)

## DNMT1 can respond differently to 5mC and 5hmC on the opposite strand

[Adam et al. (2023), Figs. 1–2 and Data Set 1](https://doi.org/10.1093/nar/gkad465) report DNMT1 methylation for 256 NNCGNN contexts with the complementary cytosine methylated (HM), hydroxymethylated (OH), or unmodified (UM). Averaging their per-context rate ratios gives HM/UM 87.26 and HM/OH 13.96. The latter ranges from 7.28 to 30.42. These are kinetic comparisons for their substrates. The study includes prior HM measurements, and its joint rates are not independent of the [2020 study](https://doi.org/10.1038/s41467-020-17531-8).

Fig. S8 gives the ranks of two substrates labeled as TACGGA and CTCGCG. Those ranks match the workbook, but those are the sequences of the already modified partner in Table S1. The reverse-complement target strands have HM ranks 1 and 254. The HM table correlates more closely with the 2020 ordinal score in the same orientation (.778) than with the reverse (.239). [Workbook audit](maintenance.log) · [Download](https://pmc-oa-opendata.s3.amazonaws.com/PMC10359454.1/gkad465_supplemental_files.zip)

To test which direction the **randomized** experiment supports, I checked a public [DaRUS HM file](https://doi.org/10.18419/darus-3334), accession 195289. Its readme identifies the right half as the target. Among 18,426 retained reads with at least 22 per context, the fraction of protected right targets by context correlates .636 with the log rate in the same direction and .117 in the reverse. Requiring the left partner to retain a C gives .632 and .132. This partial re-read supports the target convention for the rate table. It does not replicate the original kinetic fit or resolve the Fig. S8 labeling. [Assay test](hairpin/DNMT1.tsv)

Use [dnmt1.tsv](dnmt1.tsv) to test the score as a covariate. The directional correlation with the original D1 term is .874 for log HM. Directional HM and OH scores correlate .959, making separation difficult. UM differs more from HM (.586). Use each as an alternate sensitivity. A predictor based on the **partner's state** would have to use that partner's measured composition separately from the target's sequence context. Neither the fitted D1 coefficient nor a positive effect in these biochemical measurements establishes maintenance activity in the cerebellar data.
