# Study - Kinetics - Overview

<!-- investigations/kinetics/README.md -->
# A transient intermediate can make 5hmCG look too high for a delayed trajectory

**A lag along a straight line predicts 17.55% 5hmCG at sites that normally lose DNA modification. Adult mutants have 22.33%.** A two-step model that allows 5hmCG to rise and fall predicts 21.57%. Permitting new methylation during the same interval makes an exact fit possible. The number of rates we must assume to draw that last curve makes the ambiguity clear.

This calculation changes how I would interpret the [observed high 5hmCG at less accessible sites](../dyads/README.md). A mutant mean above both control ages excludes a simple mixture of those two endpoint values. It cannot exclude an earlier state that was never measured. Moreover, one common progression fraction is a poor predictor across regions with opposing acetylation responses.

![Alternative paths at the same two ages](figures/paths.png)

[Vector figure](figures/paths.pdf) · [Curves](results/figure_paths.tsv) · [Test predictions](results/heldout.tsv) · [Order of hypotheses](predictions.md) · [Control-defined regions](../acquisition/README.md)

## What is observed?

The 500 bp windows here clear a 4 kb neighborhood of artifacts. The initial age grouping uses only control samples, separate from those that supply the measurements reported here. The normal-loss class comprises 15,601–16,400 windows across four overlapping definitions. The normal-gain class comprises 80,315–84,860. At least five identical CpGs enter every measurement of a window. [Endpoints and depth](results/endpoints.tsv) · [Pools](results/composition_pools.tsv) · [Which windows entered](../acquisition/results/windows.parquet).

In the normal-loss group, 5mCG falls sharply while 5hmCG rises. In adult mutants both estimates exceed controls. Consider the exact identity for group means, with H = 5hmCG, T = 5mCG + 5hmCG and q = H/T. The difference in H equals the average q times the difference in T plus the average T times the difference in q. In this group, the higher amount of typed modified CG contributes **+4.15 points** to the adult 5hmCG difference, while the lower hydroxymethylated share contributes **−1.36**. Together they yield about +2.79. This accounting by itself explains no biochemical reaction.

## Why the same total need not imply the same 5hmCG

For the illustration I assume three well-mixed pools U, M and H. U is everything outside the two typed modifications. It can include untyped modified calls and further oxidation products. Call the age interval one unit so that all parameters represent cumulative hypothetical rates over an interval. The samples are from different mice. These equations describe **mean compositions**. It is unwarranted to assume every cell or genomic position follows them.

* During net loss, first suppose that M feeds H, then H leaves the typed sum. The three derivatives in order M, H and U are −aM, aM − bH and bH. Fit a from the two control M levels, then find b that gives the observed adult control H. For positive control fractions an irreversible trajectory requires declining M and increasing U. In the main loss group the fitted dimensionless values are a = 1.132 and b = 1.489. Starting from the mutant P12 levels and following that curve until it reaches the mutant adult typed total requires a time fraction of 0.740. The predicted 5hmCG is 21.57%, compared with 22.33% observed. Fitting the control endpoints used no adult mutant composition. Selecting the stopping point **did** use the mutant typed total.
* A straight-line trajectory instead multiplies the normal changes in both forms by the ratio of the mutant to control changes in T. Its 5hmCG prediction misses by +4.77 points. If one instead interpolates q linearly, the discrepancy is also smaller than in the straight-line case. Changing the coordinates alone changes the interpretation. [All counterexamples and intervals](results/comparison.tsv.gz)
* During net gain, a different simple chain U → M → H has a declining U and increasing H. It gives a time fraction about 0.92, with an error of −0.15 points on 5hmCG. Applying the loss-group fraction to these sites would underestimate their adult typed sum by over four points. We chose different extreme assumptions for the two directions. The exercise does not imply an absence of concurrent reactions.
* The control endpoints allow many other paths. I added a return step, U → M in normal loss and H → U in normal gain. With a chosen return rate I re-fit the other two parameters to control endpoints. At rates 0, 0.1, 0.25 and 0.5 during loss, reaching the same mutant T gives predicted H of 21.57, 21.97, 22.58 and 23.57. The [scenario table](results/return_flow.tsv) shows all nine choices and any failure to reach the adult mutant total before the control endpoint.
* Finally I used the mutant H itself to select the third parameter. One [exact illustrative solution](results/exact_example.tsv) has the three transition rates U → M, M → H and H → U equal to 0.187, 1.479 and 1.849, respectively, and progression 0.712. This curve uses every endpoint to choose four quantities. Its purpose is to exhibit a possible path. It supplies no independent support for the selected rate, or for a lag at all. The exact gain solution requires 0.895, a different progression fraction.

The overshoot can reflect retention of an intermediate, continued production, a change in cellular proportions or a mix of regulatory histories. [Bachman et al.](https://doi.org/10.1038/nchem.2064) used isotopic labeling and mass spectrometry to show substantial stability of 5hmC in mammalian DNA. The transient interpretation should not be imposed on the entire genome. [Ginno et al.](https://doi.org/10.1038/s41467-020-16354-x) measured turnover using perturbations and a time series in mouse embryonic stem cells. The dividing system and information available to estimate rates differ considerably here. The [Purkinje TET experiment](../tet_reference/README.md) offers a different, cell-type-specific test.

## A prediction without using the target mutant adult

For each assignment I divided chromosomes into five sets and used the opposite sex in the remaining four chromosome sets to estimate a single progression fraction for each normal direction. The test set supplied its measured control age trajectory and its P12 mutant starting position. I predicted both adult species without using the target adult mutant. Thus an average close to the target can be checked across both animals and genomic regions. All fits and tests use age groups selected by the same screening procedure. The assignment switches are repeated analyses of the same small number of samples. None of the prediction errors measures independent cohort variability.

| Group tested | Observed adult H | Predicted H, linear | Predicted H, two steps | Observed T | Predicted T, two steps |
|---|---:|---:|---:|---:|---:|
| Normal loss | 22.33 | 17.54 | 21.56 | 44.91 | 44.92 |
| Normal loss, lower H3K27ac | 25.08 | 16.47 | 20.47 | 52.66 | 43.45 |
| Normal loss, higher H3K27ac | 22.18 | 20.00 | 24.03 | 43.50 | 49.72 |
| Normal gain | 19.48 | 20.06 | 19.63 | 68.89 | 68.90 |
| Normal gain, higher H3K4me3 and RING1B | 17.74 | 19.41 | 18.75 | 50.82 | 58.39 |

The held-out estimates here are 17.54 and 21.56, slightly different from the endpoint-conditioned 17.55 and 21.57 above. [Held-out estimates](results/heldout.tsv) · [Every prediction](results/heldout_predictions.tsv.gz) · [Training sets](results/training.tsv) · [Small and infeasible test groups](results/ineligible.tsv). Under normal loss the two-step H errors are +0.43 to +1.05 across assignments. The corresponding errors for lower H3K27ac are +4.13 to +4.85. Even at a separate stopping point for this subgroup chosen to match T, predicted H is low by about 3.92. At the ATAC-loss peak overlaps without an age requirement, control typed modification falls while mutant typed modification rises. The simple loss path from the mutant starting state never reaches that amount.

A successful prediction at a mean alone could be aided by fitting a control trajectory at the test locations. It does not demonstrate correct behavior of individual CpGs. The disagreement at acetylation-defined subsets cautions against a single timing explanation. A sensitivity assigning the unresolved modified calls entirely to M or H changes the 0.76 point residual in the normal-loss group by <0.01. Using the [control molecule error matrix](../progression/age.md) with opposite allocations of missed 5hmCG gives errors of 0.72–0.76 points. Those transfers assume behavior of spiked controls applies to brain DNA. They are illustrative. [Alternative estimates and coverage](results/by_group.tsv.gz).

## Reproduce and verify

Follow the [age and chromatin analysis](../acquisition/reproduce.md) through readouts and the [control molecule calculation](../progression/calibration.py). Source the private environment. No external data transfers are required once these inputs exist.

~~~bash
source research/code/activate.sh
d="$RESEARCH/investigations/kinetics"
mkdir -p "$d/results" "$d/figures"
"$PY" "$d/validate.py"
"$PY" "$d/groups.py"
"$PY" "$d/evaluate.py"
"$PY" "$d/heldout.py"
"$PY" "$d/circulation.py"
"$PY" "$d/example.py"
~~~

The [two-step solution](flows.py) uses a stable divided difference and a bracketed root for the second rate. The [first validation](../../logs/kinetics_algebra.log) exposed a discrepancy with the triangular matrix exponential in SciPy 1.18.1 at rates differing by about 5 × 10⁻¹⁵ and time 5, where even conservation of total mass failed by 0.00076 point. [The independent integration](../../logs/kinetics_validation.log) agreed with the formula and with a permuted representation of the generator, including the near-degenerate cases and 240 varied combinations of rate and composition. The failed reference calculation was not used to derive the biological results. I retained it in [validate.py](validate.py) as a diagnostic. The three-state fit uses matrix exponentiation and is separately checked by numerical integration.

[Groups and endpoint checks](../../logs/kinetics_endpoints.log) · [Models](../../logs/kinetics_models.log) · [Held-out estimates](../../logs/kinetics_holdouts.log) · [Alternative pathways](../../logs/kinetics_other_flux.log) · [Final inspected figure](../../logs/kinetics_labels.log) · [Earlier exploratory plan](predictions.md). Each model that fails a direction, coverage or feasibility requirement is retained with its reason. Omission intervals use the [19-autosome procedure](../acquisition/methods.md#uncertainty-and-selection).
