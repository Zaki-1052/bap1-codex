<!-- synthesis/README.md -->
# Read and verify the Phase 2 study

[Biological synthesis](../SYNTHESIS.md) · [Primary measurements and cohorts](../investigations/cohorts/README.md) · [Study register](../memory/hypotheses.md#phase-2-biological-synthesis). These checks use a copy of the research folder. Keep the folder private.

## Integrated figures

Each file below is built by [figures.py](code/figures.py). The source tables keep the original variable names. DNA units are percentage points in each genotype contrast. An omission interval measures genomic variability with the assayed animals fixed. The two batches each have one male and one female pool per genotype. Where we draw four open points, each point compares a mutant pool with its control stratum. The points do not represent independent cohorts or a time course in the same animals.

| Question | Figure | Values and selection |
|---|---|---|
| How can 5hmCG increase while its share decreases? | [PDF](figures/gene_chemistry.pdf) · [SVG](figures/gene_chemistry.svg) · [PNG](figures/gene_chemistry.png) | [A, two ages](data/gene_age.tsv) · [B, classified amounts and shares](data/gene_components.tsv) · [Study and limitations](../investigations/discordance/chemistry.md) |
| Where do the two DNA measurements follow different partners? | [PDF](figures/contact_choice.pdf) · [SVG](figures/contact_choice.svg) · [PNG](figures/contact_choice.png) | [A, strength of P13 contact preference](data/contact_ranges.tsv) · [B, same genes and distance](data/contact_matched.tsv) · [Study](../investigations/gene_contacts/README.md) |
| How much of each response is shared across a gene? | [PDF](figures/gene_scale.pdf) · [SVG](figures/gene_scale.svg) · [PNG](figures/gene_scale.png) | [A, covariance partition](data/between_genes.tsv) · [B, external acetylation ranking](data/activity_extremes.tsv) · [Study](../investigations/gene_contacts/activity.md) |
| Can a central deficit coexist with an outer gain? | [PDF](figures/position.pdf) · [SVG](figures/position.svg) · [PNG](figures/position.png) | [Both comparisons](data/position.tsv) · [A, two matched types of normally gaining sites](../investigations/discordance/cores.md) · [B, contrasting sites with measured changes of one mark](../investigations/discordance/README.md) |

For B of the position figure, the blue and green estimates use the same comparison group. Blue gives the **additional** difference in total modified CG for a large H2AK119ub increase with a small H3K27ac change, compared with sites where both changes are small in the selection data. Green gives the analogous result for large H3K27ac loss. The [other two contrasts](../investigations/discordance/results/effects.tsv.gz) give the comparison in the presence of a large change in the other mark. In panel A both groups were required to gain relative H2AK119ub. They are different genomic populations from panel B.

## A read-only test

Use Python 3.12 with NumPy, SciPy, pandas, PyArrow and scikit-learn. The [executed versions](logs/full_check.log) are recorded. In a copy of `research/`, run the following without Python optimization flags.

~~~bash
python -B synthesis/code/verify.py
~~~

The [check](code/verify.py) uses the [file list and hashes](data/verify.sha256) under this folder, 41 inputs totaling about 400 MB. It recomputes the weighted spatial contrasts, individual pool differences, age interaction, number of recurring signs, components of 5hmCG change, variance partition, within-gene rankings, mirror correlations, selected 19-chromosome refits, Hi-C preferences and the 25 kb separate-donor comparison. It also checks the 300 nested spatial scores against the held error tables. The figure source hashes and plotted numbers have separate checks. The program starts at the regional observations, original weights, contact scores and model inputs. It cannot verify the biological design, raw mapping or sample identities on its own.

[Complete run](logs/full_check.log) · [Clean-copy test](logs/isolated.log). I copied only the manifest, those 41 inputs and the two programs into an isolated temporary directory, removed the laboratory environment variables, repeated the numerical tests and rebuilt the four figures with Matplotlib. The 12 PDF, SVG and PNG files matched byte for byte with these software versions. Deliberately exchanging two column labels in the disposable copy produced the expected failure. In a separate output copy, `python -B synthesis/code/figures.py` rebuilds the figures and their source tables. The AWS replay command from this directory is `bash code/run.sh replay code/isolated.py`. [Clean-copy script](code/isolated.py) · [Figure inputs](data/figure_sources.sha256).

## Additional checks and upstream reproduction

* [Matched elements and regulatory centers](../investigations/discordance/reproduce.md) includes the [measurement models](../investigations/discordance/precision.md) and [independent recount](../reviews/synthesis_recount/methods.md).
* [The same genes and distance-matched peaks](../reviews/synthesis_gene_check/methods.md) · [Normal age bounds](../reviews/synthesis_maturation/reproduce.md) · [Acetylation](../reviews/synthesis_activity/methods.md) · [25 kb models and separate donors](../reviews/synthesis_region_check/methods.md).
* [Gene membership and contacts](../investigations/gene_contacts/methods.md) · [Disjoint gene and pair controls](../reviews/synthesis_partner_check/methods.md). Run `python -B synthesis/code/verify_mutant.py` for the supplementary [12-library check](logs/shared.log). This uses the additional common-mask files and recalculates ranks for every autosome omission.
* [Contact preference at strong Polycomb regions](../reviews/synthesis_contacts/reproduce.md) · [Lab versions](../reviews/synthesis_contacts/versions.md) · [Later 2E analysis](hic/README.md) · [Advice for the three drafts](papers.md).
* [Assays, environments and archived inputs](../REPRODUCE.md) · [Hypothesis and search history](../memory/hypotheses.md#phase-2-biological-synthesis) · [Roles and independent checks](../memory/delegates.md#phase-2-initial-focused-checks). External data are required for regenerating the analyses from initial genomic measurements. The original screen definitions, coordinate fixes, negative findings and software versions remain in the individual studies.

The early smoke tests exercised [the peak and gene calculations](logs/smoke_test.log) and [contact grid](logs/verify_grid.log) during implementation. The [complete check](logs/full_check.log) includes these tests. The first attempt to load Markdown-it in the general Python environment found no package there. Use the separate documented mariner Python for HTML generation.
