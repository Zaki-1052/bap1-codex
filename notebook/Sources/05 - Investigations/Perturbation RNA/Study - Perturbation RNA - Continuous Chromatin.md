<!-- research/investigations/perturbation_rna/CONTINUOUS_CHROMATIN.md -->
# External RNA responses and Bap1 chromatin at the same long genes

The continuous Brd4-perturbation RNA response is associated with Bap1 acetylation, trans-contact preference and DNA modification changes beyond the published selected loss-gene panels. The strongest distinction from Etv1 and Top1/2b appears in adult 5hmCG and 5mCG. The association with DNA modification is already detectable at P12 and strengthens in the adult Bap1 cohort. It persists after conditioning on the measured Bap1 RNA response and after estimating starting Bap1 chromatin and DNA modification states from distinct control libraries.

The observations support a shared component of the RNA-associated gene response across the two studies. External Brd4 RNA is ribosome-associated TRAP, while the external Etv1 and Top1/2b RNA assays are FANS nuclear RNA. These responses can capture different transcriptional, RNA-processing, translational or cellular-state changes. A mechanistic connection to BRD4 protein, binding, or activity in the Bap1 mutants remains unresolved.

![Continuous external RNA and Bap1 chromatin associations](figures/continuous_chromatin.png)

[Vector figure](figures/continuous_chromatin.pdf). Panels A and B show direct estimates and whole-autosome bootstrap 95% intervals, conditional on the available biological libraries. Panel C shows the median and full range across 24 repeated independent-control baseline splits. Those ranges describe sensitivity to the split and are not confidence intervals. The RNA row has no third point in panel C because the adjustment variable is the heldout RNA response itself.

## Population and direct comparisons

The primary population is inherited from the independent [long-gene investigation](../long_genes/), with GENCODE M10 protein-coding genes ≥100 kb, coverage and mappability support, at least 100 common CG observations, adult RNA expression and measurement of the core Bap1 assays. The parent's 1,745 primary genes all map by stable gene ID and exact chromosome/start/end to the external RNA measurements. Of these, 1,599 meet the external control-signal threshold ≥1 in all four exon comparisons (Etv1, Top1/2b, Brd4 and normal TRAP development). Requiring complete independent-context covariates and outcomes at both Bap1 ages leaves 1,491 long genes. There are 1,133 after removing the union of the originally selected Supplementary Table 3 genes and the three published long-transcript contact panels. [Selection counts](results/continuous_chromatin_population.tsv).

The external covariates include genomic span and CG density, independent Sepp granule-cell abundance, stage-specific granule specificity and state transitions, Zhao's independent control RNA starting signal for each perturbation (both exon and FANS body), normal d8/d4 TRAP exon response, normal H3K27ac at d4/d8/d14, P22 WT BRD4 signal, enhancer- and gene-dense trans-contact preference at d8 and d14, and overlap with enhancer-dense domains. The parent used independent normal chromatin measurements in the preceding [selected-set contrast](../long_genes/signatures.py). I used the same types of reference measurements here in the continuous model. The design uses centered standardized covariates and an intercept. I obtained residual RNA and chromatin changes using an SVD projection. Each reported gene-level comparison uses exactly the same genes. All point correlations match NumPy's direct covariance calculation applied to the residualized values. Resampling the same 19 autosomes for all outcomes and panels makes each difference in correlations a direct paired comparison. The whole-autosome interval reflects between-locus heterogeneity conditional on these fixed measurements.

Primary adult residual correlations are below. Positive r means genes with positive external KD RNA effects also tend to have more positive Bap1 mutant-minus-control effects in the named measurement. For 5mCG, the negative r means the converse pattern. These are signed gene-level associations across the entire measured population.

| Bap1 adult outcome | Brd4 r | Etv1 r | Top1/2b r | Direct Brd4 minus Etv1 r [95% chromosome interval] |
|---|---:|---:|---:|---:|
| H3K27ac | .171 | −.024 | −.051 | .194 [.105,.283] |
| Compartment PC1 | .115 | .008 | −.026 | .108 [.034,.177] |
| Enhancer trans preference | .120 | .014 | −.032 | .106 [.008,.198] |
| Gene trans preference | .080 | −.006 | −.033 | .086 [.011,.163] |
| Enhancer relative to gene preference | .063 | .018 | −.009 | .046 [−.029,.120] |
| H2AK119ub | −.112 | .011 | .043 | −.123 [−.209,−.026] |
| RNA | .158 | −.007 | −.022 | .165 [.052,.267] |
| 5mCG | −.200 | .053 | .022 | −.253 [−.346,−.165] |
| 5hmCG | .213 | −.073 | −.037 | .286 [.209,.362] |
| 5hmCG share | .213 | −.065 | −.028 | .278 [.198,.358] |
| 5mCG + 5hmCG | −.095 | .009 | −.002 | −.104 [−.193,−.022] |

The corresponding adult difference from Top1/2b is .221 [.145,.290] for H3K27ac, .152 [.089,.213] for enhancer trans preference, .113 [.024,.198] for gene trans preference and .242 [.177,.307] for 5hmCG share. The preference result is not specific to enhancer-dense contacts. The enhancer-relative-to-gene association is small and its direct interval includes zero. Both the methylation fractions and 5hmCG share indicate stronger relative differences in classified CG composition than in the classified sum.

Replacing both nuclear FANS exon responses with their whole-body RNA responses, which more closely reproduce the originally reported transcript effects, retains the adult Brd4-minus-Etv1 differences in H3K27ac (.210 [.119,.303]), 5hmCG share (.281 [.199,.355]) and 5mCG (−.275 [−.366,−.182]). The same source-compatible feature choice broadens the H2AK119ub contrast (−.180 [−.269,−.090]) and leaves the enhancer trans-preference direct interval crossing zero (.095 [−.002,.177]). [All gene-level models, including unadjusted and both feature choices](results/continuous_chromatin_correlations.tsv).

After excluding the entire original selected gene union, 1,133 genes remain. Brd4's adult residual correlations remain .138 with 5hmCG, −.138 with 5mCG, and .156 with 5hmCG share. The corresponding Etv1 estimates are −.006, .004 and −.004. Direct differences are .144 [.051,.257], −.142 [−.248,−.050], and .160 [.071,.271]. Acetylation and enhancer trans-preference estimates remain positive for the Brd4 response (.095 and .111), but direct Brd4-minus-Etv1 chromosome intervals now include zero. Only 358 of the 1,491 primary genes belong to any of the excluded selected lists. This result therefore extends beyond the published loss panels while emphasizing how much those panels contributed to the stronger aggregate relationships.

## Early and adult collections

The strongest direct change between Bap1 early and adult collections concerns the CG modification composition. The Brd4-minus-Etv1 correlation difference for 5hmCG share is .124 [.056,.200] early and .278 [.198,.358] adult. The direct adult-minus-early difference is .154 [.082,.223]. The corresponding 5mCG change in the contrast is −.162 [−.219,−.096]. The H3K27ac difference is already present early (.163 [.055,.260]) and has no clear age dependence on the correlation scale (adult-minus-early .031 [−.035,.100]). Early Bap1 RNA is P11/P12, chromatin acetylation and DNA modification are P12, and Hi-C is P13. The adult measurements are separate cohorts. Each assay's original normalization and covariate-adjusted genotype contrast were retained.

I also applied fixed continuous external RNA weights to the original Bap1 biological-library measurements. For each external panel, the independent-context residual RNA effect was centered across genes and scaled to sum to one in absolute value. The direct score uses the difference of Brd4 and Etv1 weights. Unlike the chromosome resampling intervals, the score intervals use biological-library uncertainty in the Bap1 assays, conditional on the chosen genes and external weights. The same weights enter both ages. I verified the scores against the weighted sums of the parent genotype effect per gene.

![Bap1 biological-library direct signature scores](figures/continuous_chromatin_libraries.png)

[Vector figure](figures/continuous_chromatin_libraries.pdf). Points are individual library scores centered to the raw control mean within an age. Bars show raw group means. The statistical estimates below retain the parent assay's batch, sex or age covariates where applicable. For Hi-C, n=3 per genotype per age. For H3K27ac, n=4 early and n=5 adult per genotype. For the DNA modifications, n=4 per genotype per age.

| Biological-library direct Brd4-minus-Etv1 score | Early genotype effect | Adult genotype effect | Direct adult-minus-early effect [95% library interval] |
|---|---:|---:|---:|
| H3K27ac, log₂ | +.036 | +.095 | +.059 [.047,.072] |
| Enhancer trans preference, log₂ | +.009 | +.026 | +.017 [.000,.034] |
| 5mCG, percentage points | −.070 | −.696 | −.626 [−.687,−.565] |
| 5hmCG, percentage points | +.051 | +.508 | +.457 [.372,.541] |
| 5hmCG share, percentage points | +.062 | +.655 | +.593 [.493,.693] |
| 5mCG + 5hmCG, percentage points | −.019 | −.188 | −.169 [−.207,−.132] |

Adult direct Brd4-minus-Etv1 estimates on the biological-library score are +.655 [.551,.758] percentage points for 5hmCG share and −.696 [−.760,−.631] for 5mCG. In the 1,133 genes outside all selected sets, these estimates are +.331 [.253,.409] and −.349 [−.416,−.283] points. The scores summarize relative responses across genes, with weights centered to remove any common shift. The cohorts also differ across assays. Their agreement provides orthogonal support at shared genomic coordinates, and within-animal coupling remains unresolved.

## Baseline and Bap1 RNA response sensitivity

To check whether starting Bap1 values account for the associations, I rotated 24 independent control subsets. Each rotation uses approximately half the adult control samples to estimate starting enhancer and gene trans preference, PC1, H3K27ac, accessibility, H2AK119ub, RNA, 5mCG and 5hmCG. Genotype responses are computed from the other controls and a corresponding retained subset of mutants. The group numbering follows the parent's [established split procedure](../long_genes/balance_split.py), with shared partitions for Hi-C and DNA modifications and no assumption of biological pairing. Covariate measurements from the response controls are therefore excluded from baseline estimation. The group numbers preserve the established balanced design, but the split reduces precision and the rotations repeatedly reuse libraries. The median and full range across splits are sensitivity summaries, rather than independent-sample confidence intervals.

For the full long-gene population, the median adult Brd4-minus-Etv1 r difference is .271 for 5hmCG share and −.248 for 5mCG across heldout-response splits with independent external context alone. Adding the disjoint-control Bap1 baseline variables yields .240 (range .229 to .260) and −.211 (−.224 to −.200). With the heldout Bap1 RNA response also included as a covariate, the respective differences are .201 (.175 to .244) and −.163 (−.199 to −.137). Adult H3K27ac attenuates from .193 to .160 to .096 across these three models. Enhancer trans preference attenuates from .106 to .097 to .030, and gene trans preference from .079 to .060 to .020.

Among 1,133 genes outside every selected panel, the median differences after independent baseline plus heldout RNA adjustment are .072 for 5hmCG share (.041 to .101), −.047 for 5mCG (−.079 to −.019), .032 for enhancer trans preference (.010 to .051) and .012 for H3K27ac (−.031 to .049). The stronger full-population effect therefore has a more modest residual component once both selected genes and correlated measured lab responses are removed. H2AK119ub behaves differently depending on selected-gene inclusion. The residual Brd4-minus-Etv1 difference is −.037 across all genes and +.075 outside selected genes in this last split model.

In the fixed complete-case full-library model, adding the independently derived Bap1 Salmon gene effect as a covariate leaves the Brd4-minus-Etv1 differences for adult 5hmCG share .225 [.172,.284], 5mCG −.195 [−.272,−.129], and H3K27ac .110 [.050,.174]. The corresponding trans-contact and PC1 differences approach zero. This is consistent with the Bap1 RNA response accounting for much of the cross-locus contact covariance. The remaining association with the DNA modification response could reflect biology beyond measured RNA abundance, measurement noise in RNA, a common omitted regulatory program, or responses to the external perturbations of different kinds. Conditioning on a response variable cannot establish causal direction or mediation.

The analysis includes related outcomes and multiple analytical specifications. The intervals are exploratory and unadjusted for the full hypothesis search. The public RNA contrasts are condition summaries, and raw per-library validation is ongoing. The Bap1 assay matrices come from the same available laboratory cohorts as the originally selected long-gene tests.

## Audit record

- [Source code](continuous_chromatin.py) and [execution log](logs/continuous_chromatin.log).
- [Input hashes](results/continuous_chromatin_input_checksums.tsv), [common coordinate-joined gene data](results/continuous_chromatin_common.tsv.gz), [residual external weights](results/continuous_chromatin_weights.tsv.gz).
- [All gene-level correlations and direct differences](results/continuous_chromatin_correlations.tsv).
- [Biological-library models](results/continuous_chromatin_library_signature_models.tsv) and [individual library scores](results/continuous_chromatin_library_signatures.tsv.gz).
- [Control-split summary](results/continuous_chromatin_split_summary.tsv), [all rotation results](results/continuous_chromatin_split_rotations.tsv.gz) and [library assignments](results/continuous_chromatin_split_samples.tsv.gz).
- [Figure source](plot_continuous_chromatin.py) and [render log](logs/plot_continuous_chromatin.log). Both raster and vector figures were rendered and the raster figures inspected for clipping and labeling.

The per-library matrices were recreated directly with the parent [assay implementation](../long_genes/evidence.py) and matched the parent's calculated per-gene genotype effects to absolute tolerance 10⁻⁷. These checks establish agreement in assay definition and genotype contrast within the tested data.
