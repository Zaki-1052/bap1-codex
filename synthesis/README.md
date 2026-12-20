<!-- synthesis/README.md -->
# Read and verify the Phase 2 study

[Biological synthesis](../SYNTHESIS.md) · [Primary measurements and cohorts](../investigations/cohorts/README.md) · [Study register](../memory/hypotheses.md#phase-2-biological-synthesis). These checks use a copy of the research folder. Keep the folder private.

## Start with the scale comparison

The [searchable reader](../Synthesis.html), [four-page lab brief](../Synthesis.pdf) and [main scientific account](../SYNTHESIS.md) trace how the chemical pattern changes between and within genes. The [local gene viewer](genes.html) contains all 2,922 eligible genes in one HTML file. Search by symbol or Ensembl ID. Switch measurements and age groups, expand the 5 kb positions and select an interval for the sample values. Export a TSV of all positions at both ages for the selected gene. [All gene summaries](data/gene_index.tsv.gz) · [Input identities](data/gene_sources.sha256) · [Methods](../investigations/gene_contacts/scale_methods.md).

For every age and measure the summary table reports the genotype effect in points. The suffixes `high` and `low` denote the highest and lowest fifths inside each gene in the normal P20 acetylation reference. The `all` column averages all eligible 5 kb positions. The `gap` is high minus low. H is 5hmCG, M is 5mCG, F is 100 H / (M + H) and T is total modified CG. The `fifth` column describes the gene’s average normal H3K27ac rank from 1 to 5. RNA estimates unavailable at the threshold for matching annotations remain blank or NA. Examples were chosen after analysis.

## Figures and source data

The first figure uses [contrast_figure.py](code/contrast_figure.py). The other four use [figures.py](code/figures.py). The source tables keep the original variable names. DNA units are percentage points in each genotype contrast. An omission interval measures genomic variability with the assayed animals fixed. The two adult DNA batches each have one male and one female pool per genotype. The open circles in panel A of the first figure are actual DNA pools. The other four-point displays compare each mutant pool with its control stratum. At P12 the suffix joins libraries within sex for display only. Age groups are separate cohorts.

| Question | Figure | Values and selection |
|---|---|---|
| Which normal differences narrow or widen? | [PDF](figures/scale_contrast.pdf) · [SVG](figures/scale_contrast.svg) · [PNG](figures/scale_contrast.png) | [A, individual pools](data/contrast_levels.tsv) · [B, gene groups](data/contrast_fifths.tsv) · [C, ranges and counts](data/contrast_high.tsv) · [Components](data/contrast_terms.tsv) · [Study](../investigations/gene_contacts/scale.md) |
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

## Rebuild the scale study, the reader and the brief

In a copy of the downloaded research folder, set `TMPDIR` to an existing writable scratch directory. Use the Python packages above with Matplotlib, h5py and PyMuPDF. The first command performs the entire scale comparison from the supplied 5 kb measurements, in a new temporary folder. The second uses Firefox and Pillow for two screen sizes. The last builds the printable brief in the output copy.

~~~bash
python -B synthesis/code/replay_scale.py --viewer
python -B synthesis/code/explore_test.py
python -B synthesis/code/brief.py
~~~

[Scale replay](logs/reproduction_scale.log) recovered 37 files including the additional figure, alternate solutions and checks, the numeric data and the viewer. [Viewer test](logs/genes_read.log) checked all 3,003,216 embedded bin percentages and the contents of a test export. The [print program](code/brief.py) reads [nine source tables](data/brief_sources.sha256) and saves the [plotted Hi-C values](data/brief_contacts.tsv). The first attempt required converting a font path to a string. I inspected all pages of the [completed PDF](logs/brief_release.log) after checking bounds and labels. The [reader](code/reader.py) uses [the earlier parser](../code/review/reader.py) and Markdown-it-py 4.0.0 in the private mariner Python. On AWS, from this synthesis folder use `bash code/reader.sh rebuild_reader` in a separate output copy. On another machine with those dependencies installed, `python -B code/reader.py` is sufficient. It reads the current Markdown and the original Phase 1 reader. Keep both HTML files and their relative source folders together. The [four external paths in the original Fable review](earlier/README.md) have local copies here. There is no dependency on an external service when reading the local viewer or the new scientific reader.

The reader incorporates 77 documents. Each points back to its Markdown source. Earlier reports are marked as historical, with links to the current decisions. Some earlier analyses open in the archived `Review.html`. [Reader index and source digests](data/reader.tsv) · [Link and navigation tests](code/reader_test.py) · [Source versions and link mapping](earlier/README.md). The two local readers, the gene viewer and the PDF were checked in the downloaded layout. For the unmodified Phase 1 reader use its original revision, as the live index now includes later studies.

## Additional checks and upstream reproduction

* [Matched elements and regulatory centers](../investigations/discordance/reproduce.md) includes the [measurement models](../investigations/discordance/precision.md) and [independent recount](../reviews/synthesis_recount/methods.md).
* [The same genes and distance-matched peaks](../reviews/synthesis_gene_check/methods.md) · [Normal age bounds](../reviews/synthesis_maturation/reproduce.md) · [Acetylation](../reviews/synthesis_activity/methods.md) · [25 kb models and separate donors](../reviews/synthesis_region_check/methods.md).
* [EM-seq and WGBS at the same sites as evoC](../investigations/gene_contacts/chemistry_check.md). Run `python -B synthesis/code/verify_chemistry.py` from the download. It recovers 144 estimates, including the direct chemistry differences and intervals. The [additional source check](logs/chemistry_source.log) used all four original WGBS coverage files.
* [Gene membership and contacts](../investigations/gene_contacts/methods.md) · [Disjoint gene and pair controls](../reviews/synthesis_partner_check/methods.md). Run `python -B synthesis/code/verify_mutant.py` for the supplementary [12-library check](logs/shared.log). This uses the additional common-mask files and recalculates ranks for every autosome omission.
* [Contact preference at strong Polycomb regions](../reviews/synthesis_contacts/reproduce.md) · [Lab versions](../reviews/synthesis_contacts/versions.md) · [Later 2E analysis](hic/README.md) · [Advice for the three drafts](papers.md).
* [Assays, environments and archived inputs](../REPRODUCE.md) · [Hypothesis and search history](../memory/hypotheses.md#phase-2-biological-synthesis) · [Roles and independent checks](../memory/delegates.md#phase-2-initial-focused-checks). External data are required for regenerating the analyses from initial genomic measurements. The original screen definitions, coordinate fixes, negative findings and software versions remain in the individual studies.

The early smoke tests exercised [the peak and gene calculations](logs/smoke_test.log) and [contact grid](logs/verify_grid.log) during implementation. The [complete check](logs/full_check.log) includes these tests.

## Test the handoff

The [file check](code/files.py) verifies local formats, complete manifest fields, data-file hashes and rendered PDF pages. [First run](logs/inventory_check.log). [Navigation and source checks](code/reader_test.py) use a headless Firefox profile in scratch. In a local Git checkout with the EC2 environments available, [revision.py](code/revision.py) exports the specified snapshot from the local Git database into private temporary storage, reruns both earlier numerical checks and all three principal new checks, rebuilds the reader and brief and tests both HTML tools. The storage guard is for creating a second working copy on the lab volume. It is unnecessary for reading the study. No data are sent to a service.

~~~bash
# From the EC2 workspace root with the local research Git history
source research/code/activate.sh
cd research/synthesis
bash code/run.sh repeat_snapshot code/revision.py "$(git rev-parse HEAD)"
~~~

Use the [separate check](code/replay_scale.py) above to regenerate all the new cross-scale measurements from the small distributed inputs. The [first export check](logs/snapshot.log) tested the report just before the matched EM-seq and WGBS analysis. The [earlier reader](../Review.html) remains a view of the original report. It has no knowledge of subsequent corrections, the Opus audit or the new version of the Hi-C analyses. Use the [current paper notes](papers.md) when preparing figures.
