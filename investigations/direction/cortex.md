<!-- investigations/direction/cortex.md -->
# What does Dnmt3a loss do in cortex at the two ages?

**The sequence-associated difference between strands grows with age in normal cortical neurons. It is already weaker in Dnmt3a mutants at P0, and the separation widens substantially by P39.** The effect at P39 is clearest at sites where cortical DNA normally acquires modification. The total amount of modification in these regions is also far lower after Dnmt3a deletion.

This is an external genetic control. It asks whether perturbing a specific writer can disrupt the association we measure, in a defined neuronal population. It cannot identify the enzyme responsible for a Bap1 effect. See the [cerebellar Dnmt3a deletion](../cerebellar_dnmt/README.md), [technical issue in a different cortical assay](../sequence/gu_results.md) and [Bap1 data](../evoc_strands/README.md).

## Comparison

The [Li et al.](https://doi.org/10.7554/eLife.66909) methylomes are from male Neurod6-lineage cortical excitatory neurons. [The 12 samples](../valleys/results/li_all_sources.tsv) comprise six P0 controls and two P0 cKO libraries with one contributor each, two P39 control and two P39 cKO pools of two each. All values here come from these **cortical** observations. The first column changes which tissue supplied the independent selection of genomic positions.

| Sites selected for normal T gain | P0 control | P0 cKO | P39 control | P39 cKO | P0 effect | P39 effect | Change in effect |
|---|---:|---:|---:|---:|---:|---:|---:|
| Cortex | +0.306 | −0.167 | +1.133 | −0.057 | −0.473 | −1.190 | **−0.717 [−0.749,−0.685]** |
| Cerebellum | +0.140 | −0.219 | +0.841 | −0.019 | −0.359 | −0.860 | **−0.501 [−0.549,−0.453]** |

Each number is the A coefficient on a within-CpG strand difference in bisulfite protection, in percentage points per single-orientation DNMT3A score SD. The genotype contrast is cKO minus control. I estimated the interaction within a tissue-defined selection on exactly the same sites. The change in the genotype effect is 0.216 points more negative [0.173,0.259] with cortical selection. The cortical gain vs stable interaction difference is −0.449 [−0.481,−0.418]. These are genomic intervals. [Measurements and controls](results/cortical_effects.tsv.gz) · [Contrasts](results/cortical_contrasts.tsv) · [Counts by screen](results/cortical_splits.tsv.gz).

Several qualifications matter.

* At sites of cortical gain the mean T change in controls is +36.54 points, from 35.79% to 72.34%. In mutants it is **−7.51**, from 34.73% to 27.22%. The P39 genotype difference in T is −45.11 [−45.35,−44.87]. Cortical controls and mutants are far apart in amount. Relative to this the strand difference is small. T falls 31.84 points [31.49,32.19] in the P39 genotype comparison using the cerebellar selection. The chemical shifts are not a quantitative replica of the Bap1 phenotype.
* At strong A difference (≥2 single-orientation SD), the strand gap changes by −2.40 [−2.51,−2.30] at P39 in the cortex-defined gains and −1.12 at P0. Preferences for A and TET pointing in opposite directions give −3.29 at P39, and when aligned −1.28. The P39 log₂ odds of a favored-only versus other-only modified call from different strands, formed after summing site probabilities for the strong A rule, fall by 0.231 [0.220,0.242]. This is conditional on apparent discordance. Varying the total can still change which sites enter such a ratio.
* Requiring ≥3 calls for every strand in every sample gives −1.169 in the P39 A coefficient and a −0.694 interaction. Shifting the flanking bases by +21 bp in the original model gives a nonzero interaction of −0.133 [−0.157,−0.108] at depth one. Nearby context is an imperfect negative control. Different sequence effects can be correlated. The [additional basis model](results/flank_basis.tsv.gz) uses the earlier cerebellar labels and a different support rule. The P39 cKO also weakens the part of A carried by additive flank preferences.

## Construction and recovery

For each CpG having the required laboratory coverage I read the Li allC records, restored the two strand positions from the published positive and negative strands and required that their counts add back to the [earlier collapsed files](../ring_dna/results/li_counts.tsv). The [P39](results/files_li_P39.tsv) and [P0](results/files_li_P0.tsv) ledgers include input, parsing and output hashes. These are mm10 data. Use zero-based coordinates of the C on the plus reference.

Use the [cortical classifier](../nanopore/cortex_plan.md) with ≥2 calls at P0 and ≥5 at P39 in all controls, combined across strands. Require five such CpGs in each clean 500 bp window, with the usual flanking exclusions. Estimate the normal difference using one P39 pool and three P0 controls (alternating indices). Use the opposite P39 pool and other three P0 controls for estimation together with the cKO samples. Rotate both choices, retaining ±20 and ±5 point gain, loss and stable rules. The cerebellar labels were defined on the same regions in the original lab study. The two definitions can overlap. The column `tissue` indicates this label source. All outcomes come from Li et al.

For the primary estimate require each strand to be observed in every Li sample on these sites. This gives 805,835–871,766 cortical-gain sites and 613,129–647,273 cerebellar-gain sites. Within a definition all outcomes use the same sites. Fit the linear model in [the EM analysis](../em_strands/methods.md), equalizing the contributions of the two members of a cKO group at the level of per-library fractions. Average over the four overlapping assignments. The chromosome intervals retain all observations of the repeated control pools together. The separate `P39only` comparison relaxes the P0 requirement on outcome measurement only. The assays are cross-sectional, with distinct biological and chronological exposures.

From [the strand preparation](reproduce.md) and [Li reference](../valleys/methods.md), use the private environment and the following commands. The archived contact and alignment conventions are unchanged.

~~~bash
source research/code/activate.sh
d="$RESEARCH/investigations/direction"
"$PY" -u "$d/li_strand.py" P39
"$PY" -u "$d/li_strand.py" P0
"$PY" -u "$d/cortical.py"
"$PY" -u "$d/cortical_check.py"
~~~

[First P0 run and interruption](../../logs/ori_li0_status.tsv) · [Final P0 library after release of staging space](../../logs/li_finish_p0_part1.log) · [Main model](../../logs/cortex_p0_p39_part1.log) · [Checks](../../logs/li_rebuild_status.tsv). The previous stage stops before reusing an incompletely joined archive. The new check recomputes chromosome contrasts with the archived cross-products, then rebuilds the age screens separately with grouped observations in pandas and estimates individual-library coefficients on the two complementary assignments. The [individual samples](results/cortical_libraries.tsv) are available for the complementary 11 and 22 assignments. Each of the 19 autosomes' eligible counts and each group mean agrees with the primary calculation. The P39 cKO A estimates for the two libraries on cortical gains are −0.052 and −0.060 on the first assignment, −0.058 and −0.058 on the second. [Per-chromosome inputs to the fit](results/cortical_design.tsv.gz) · [Oriented numerators](results/cortical_numerators.tsv.gz) · [Implementation](cortical.py) · [Direct check](cortical_check.py).
