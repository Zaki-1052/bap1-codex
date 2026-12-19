<!-- verification/README.md -->
# Check the two main results on a laptop

The [download check](check.py) uses 17 files inside this research folder, about 119 MB in total. It reads the two returned DNA archives and recalculates the main age and genotype comparisons. It uses the measured window values, chromatin labels and weights from the original analysis. It does not require access to the lab server, the working directory on EC2 or any online service.

From the downloaded `research` folder, use a Python environment with NumPy, pandas, SciPy and PyArrow. The [executed software versions](../logs/isolated_verification.log) include Python 3.12.16, NumPy 2.3.5, pandas 2.3.3, SciPy 1.18.1 and PyArrow 20.0.0. Run without Python's optimization flag. The check is read only.

~~~bash
python -B verification/check.py
~~~

The [input list](inputs.sha256) gives paths and hashes. To check those separately, use `sha256sum -c verification/inputs.sha256` on Linux or `shasum -a 256 -c verification/inputs.sha256` on macOS. The input archives contain unpublished laboratory data. Keep them private.

I ran [an isolated test](test_download.py) with the program and only these inputs in a fresh directory, no workspace paths in its environment. It reproduced **174 estimates with genomic intervals**, the individual adult pool values of the transferred effects and the main strand contrasts. In the disposable copy, interchanging the EM assignment for one mutant and control pair then caused the expected failure. The actual data were unchanged. See [the test log](../logs/isolated_verification.log).

## What to look for

![Total modification and strand bias in the same reads](same_sites.png)

[PDF](same_sites.pdf) · [Editable SVG](same_sites.svg) · [Sixteen estimates and individual pool contrasts](figure_data.tsv) · [Plot code](figure.py) · [Source table](../reviews/audit_primary/transfer.tsv) · [All assignments](../reviews/audit_primary/assignments.tsv).

The first group comprises 500 bp regions with higher H3K4me3 and RING1B in adult mutants. The second has lower H3K27ac. Both normally gain at least 20 percentage points of total modified CG with age. Membership excludes windows meeting both criteria. Sites must have data for both strands in all 16 evoC libraries and eight EM-seq libraries. Both assays use the same positions in each comparison. The two chromatin groups have **different** sites. The 63–66% of the original matched weight represented on the strand panel is renormalized by group. For each retained window, split its mass evenly over the sampled CpGs.

* **A.** Adult mutant minus control in percentage points, weighting the two strands equally. evoC total includes rare untyped modified calls. EM-seq gives the analogous protected fraction without resolving the two chemical forms. Open symbols show each of the four comparisons averaged over the two alternate P12 screens. Numbers at right are the respective means. The two methods agree closely on these averages. [Measured changes across individual CpGs](../reviews/audit_primary/README.md) agree much less well.
* **B.** Genotype difference in the slope of the plus-minus strand difference on a sequence score. For each CpG, I subtract the score on the minus strand from that on the plus strand. One unit is the SD of the log activity for one orientation in the [biochemical reference](../literature/sequence.md). The positive slope for the total in controls drops in both groups. This is a weaker sequence association. It cannot identify the proportion of single DNA molecules with different modifications on the two sides, the enzyme responsible or a reaction rate. For a directly observable mean gap at strongly oriented sites, open [the separate age analysis](../investigations/evoc_strands/README.md).

With the normal-DNA match, the adult difference in total modified CG between the groups is −13.22 points in the full windows. The common-position estimates here are −13.40 and −13.23 points. Additional adjustment for other chromatin responses reduces these to −5.00 and −4.97 on the common-position data. Under that adjustment both groups have negative mean estimates. The [full comparison](../investigations/regulatory_dna/README.md) and [additional reference and mixture checks](../reviews/integrated/assessment.md) explain why estimates depend on selection.

## What the command verifies

1. The [two study designs](../investigations/cohorts/README.md), control screen and evaluation labels, assignment to adult EM-seq pools, order of the 211,420 CpGs and exact sums of five previously frozen evoC count fields per pool. EM depth and percentage identify an integer count uniquely at these depths.
2. The normal gain labels from the [window DNA matrix](window_dna.parquet), disjoint chromatin groups from [the original per-window data](../investigations/acquisition/results/windows.parquet), the control and outcome means, the direct age interactions and genomic intervals under the two recorded weighting specifications.
3. The separate primary strand fits and the magnitude of the directly oriented total difference. In the explicitly [matched comparison](../reviews/audit_primary/methods.md), the code independently recovers the sequence coefficient by subtracting the part of the reference score linearly explained by the other predictors. The weighted residual against the observed gap gives the desired partial slope. This differs computationally from the original simultaneous least-squares fit. Both use the same target panel and score definition. The tests use the saved [forward minus reverse-complement scores](score_differences.tsv.gz), including biochemical controls and scores shifted 21 bases for the fitted model.
4. Both arm estimates and the direct difference, removing each autosome in turn and renormalizing the fixed weights. The script verifies the transferred means, slopes and four observed adult genotype comparisons. The 174 counts include 126 region estimates and 48 estimates on the two-strand common support. They do not represent independent tests.

The calculation starts **after** genomic mapping, original CpG calling, construction of the window panel, biochemical score standardization, genomic assignment and weight fitting. It does not establish biological replication or validate those upstream choices from scratch. See [the main reproduction guide](../REPRODUCE.md) for earlier stages, [the pool and calibration verification](../reviews/final/dna.md) for refit checks, and the [independent R recovery](../investigations/evoc_strands/methods.md) for sequence and counts. The two compact inputs were exported using [export.py](export.py) and checked against their [actual source identities](../logs/portable_inputs.log). Recreating these two exact exports uses the archived assembly. An identical numeric array encoded in another file format can have a different hash.

To regenerate the figure in a separate copy run `python -B verification/figure.py` with Matplotlib. [Figure checks](../logs/portable_figure_final.log). The audit test on EC2 used `source research/code/activate.sh` followed by `"$PY" -u research/verification/test_download.py` from the workspace root. The first log [used a preliminary verifier](../logs/check_from_download.log). The final code requires the stored interaction row to be present and prints the SciPy version too.
