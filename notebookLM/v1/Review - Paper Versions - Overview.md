# Review - Paper Versions - Overview

<!-- reviews/paper_versions/README.md -->
# Which overlap analysis is in the Hi-C artwork?

**Two versions are present.** The December SVG files and their tables agree in all 110 cells. The assembled September document contains a different analysis. The plotting notebook calls the December 2E export a reference and says the canonical panel is formatted locally. The current Illustrator file remains unidentified. The easiest way to recognize the candidate versions is to look at the 14 × 3 loop matrix.

| Local artwork | TAD and compartment enrichment | Loop enrichment |
|---|---|---|
| [September figure 1](assembled_figure1.png) and [figure 2](assembled_figure2.png) | 1D, with the volcano at 1C | 2H, eight pink cells. Its 2E is a smaller 2 × 4 panel. |
| December 6 exports in the figure directories | 1C, two pink cells | 2E, four pink cells. H3K27ac loss against gained loops is pink. |

## December evidence

[Every dot and its background](svg_matches.tsv) · [Matches to candidate runs](candidate_runs.tsv) · [Copies and hashes](copies.tsv)

Under `/data2/rs_256/hic/cool/paper`, the relevant generators are `Figure1_domain_remodeling/scripts/build_panelC_table.py` and `Figure2_active_cis_loops/scripts/stage_fig2_data.py`. Each figure's plot notebook reads the resulting table in cell 5 or 9, counting from zero. I checked dots in the actual SVG by axis label and position, radius against the overlap percentage, color against the clipped log₂ odds ratio, and background against the adjusted P threshold. I screened 51 combined CSVs under `/data2/rs_256/workdir/overlap/runs` by query and target, counts, log₂ OR, z and adjusted P, plus log₂ fold enrichment for 1C. Some older files lack a query denominator. Their observed counts and odds ratios can still be compared separately.

* **1C.** All 60 upper and eight lower cells match the corrected `261206_TAD_chr1chr2_fix` full-peak and TAD runs. The corresponding November and July output files are byte-identical because those particular tables were regenerated in place. Both earlier folders contain `SUPERSEDED_see_261206.txt`. The missing-chromosome issue has been addressed here.
* **2E.** The 24 mark and ATAC cells match `261101_HM_in_loops/spatial_fullpeak`. None match the log₂ OR from July, October or the November summit alternative. The six RNA cells match `261101_HM_in_loops/DEG_in_loops`. October gives the same RNA counts and ORs but different z or adjusted P values. All 12 lower cells match `261026_loops_diffhic3x3/Fig1_loop_in_cmpt`. The December-updated `SUPP_permutation_methods.md` in that October directory selects these same analyses. The paper's `METHODS_hic_analysis.docx` Table Sx still describes summit windows and log₂ observed/expected for marks at loops.

The two copies of `regioneReloaded.R` differ at the mask path (line 191). The overlap driver sources the helper from the overlap directory. The paper copy of the mask has the same SHA-256 as the [original recorded for the recount](../audit_contacts/checks/inputs.tsv), `3d614aec23df88cec721157612bf32eeea3f05b9f8740d1f39e964efe3362d55`.

[Reconstructed calls](structural_inputs.tsv) and [shared BEDs](shared_beds.tsv) confirm all 4,709 whole TADs, merged anchor sets from the 38,053 current adult loop calls, consensus intervals, and HOMER compartment coordinates. PC1 up/down denotes a signed change with adjusted P below 0.05. Only 2,101 of 19,803 up bins and 1,440 of 27,448 down bins crossed zero before merging or masking.

## What the alternatives establish

The September 2H backgrounds match the July `260720_Fig1_HM_in_structure` tables at 42/42 positions and the December reference at 36/42. Dot-center red minus blue intensity has rank correlation 0.999 with July log₂ OR and 0.891 with December. This strongly favors the [July comparison](september_2H.tsv) for that older artwork. The exact editing history is unknown.

The July heatmap names `regioneR::permTest`, 10,000 draws. The archived CSV has a P floor of 1/10,001. The matching output format in `run_loops_fast.R` uses `randomizeRegions(A, genome=HM_SPACE, mask=NULL)` and `numOverlaps(count.once=TRUE)`. That script was modified in October and its early log says 5,000 draws. The initial `run_fig1.R` instead uses a complement mask and its log ends at query 1 of 12. The records do not identify the exact executed script revision.

The [July numbers](july.tsv) support the same sampling concern as December. All 24 observed counts reproduce, and every saved null mean falls within 2.59 Monte Carlo standard errors of a calculation treating every interval end as the length of a chromosome prefix. The intended July footprint was 164,702,490 bp. Eight July odds ratios have signs opposite to the permutation z, six with adjusted P below 0.05. This does not establish a problem with a separate complement-mask run.

The [eight later November checks](validation.tsv) agree with the [prefix predictions](../audit_contacts/prefix_checks/loops_fullpeak.tsv) to within 1.44 Monte Carlo standard errors. The validation log and table establish agreement on counts and null behavior. I found no corresponding validation driver. In December 2E, seven of 24 displayed mark odds ratios disagree in sign with the stored z. Seven also differ from the proposed within-assay comparison. Only [two cells](signs.tsv) belong to both groups. See the [statistical review](../audit_contacts/panels.md) for the different questions these comparisons answer.

## Reproduction

The laboratory subsequently renamed the edgeR files. In a separate working copy, apply the [current paths](../../paper/reproduce.md) for a replay on the renamed tree. Run `bash research/reviews/paper_versions/run.sh` from the workspace root. [Driver](run.sh) · [versions, input hashes and results](run.log). [trace.py](trace.py) extracts the first two Illustrator PDFs from the EMF records of `paper/Figures.docx`. Both PDFs were created September 4, 2026. The DOCX was last modified September 20. The previews are whole-page Poppler renders. [sources.py](sources.py) checks input intervals and [alternatives.py](alternatives.py) samples backgrounds and centers using the historical 2H labels and grid read visually. The latter also reads the prior review's replacement and expectation tables. [july.py](july.py) counts allowed overlap starts in each repeated prefix by expanding targets leftward by query width minus one. Standard errors use the saved null SD divided by 100. The replay reproduced all nine TSVs and both previews byte for byte.

I searched the local paper, related Hi-C and overlap trees and synchronized project files. This review cannot identify separate local edits, unpublished artwork on other machines, or deleted versions. No laboratory files were changed. Reviewer thread `01a28d5c-073f-7720-9db9-70e3f8387ba4`.
