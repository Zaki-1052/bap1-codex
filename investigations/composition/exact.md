<!-- investigations/composition/exact.md -->
# Counting all modified CG gives the same mixture result

The [new exact export](../counts/versions.md) includes modified cytosines for which a type could not be assigned. Their inclusion changes the effect at the center of ATAC losses from +12.09 to **+12.13 points**, and the change in the flanks from +4.62 to **+4.63**. At ATAC gains, the center and flank numbers become −2.59 and −0.14. This [new calculation](results/lab_targets_mod.tsv) uses exactly the same 3,782 loss and 8,266 gain peaks as the [earlier study](README.md).

![All modified CG, measured and mixture estimates](figures/adult_mod.png)

[Vector figure](figures/adult_mod.pdf) · [Source data](results/contrast_ranges_mod.tsv) · [Feasible mixtures](results/common_joint_mod.tsv) · [Effects in each DNA library](results/lab_targets_mod.tsv) · [Fitted marker weights](results/granule_fit_mod.tsv)

The difference between the ATAC-loss and ATAC-gain groups is +14.72 points across the centers [14.45, 14.99] and +4.77 across flanks [4.50, 5.05]. These intervals use four sex-by-batch pool differences. The reference set of 391 nuclei has a span of 27.53 points at centers and 3.84 at flanks when comparing classes on the same two groups. Fitting both sets of windows at once, with a common offset and unrestricted exchange of the represented populations, still requires at least **1.12 points** of departure from the laboratory intervals. Using only positions measured in all six well-sampled classes gives 1.48 points, with 1.10 and 0.48 in complementary halves. Reference uncertainty, changes in cell state and unmeasured populations remain important. No fitted mixture is a measurement of the Bap1 cell composition.

The implied change in granule-cell DNA weight is −9.80 points [−13.70,−5.89] when markers include regulatory regions and +0.02 [−2.46,+2.50] when excluding the specified peak neighborhoods. Among tiles with much less modification in reference granule neurons than in five other classes, those overlapping high P63 accessibility show a larger adult genotype effect than quieter comparison tiles by 5.61 and 5.46 points in the two complementary selections. [Transfer results](results/transfer_effects_mod.tsv) · [Sample measurements](results/transfer_libraries_mod.tsv.gz) · [Limits with unrepresented cell types](results/unmeasured_limits_mod.tsv).

## Reproduction and scope

See [the original methods](methods.md), [the exact export](../counts/methods.md) and [support check](../counts/results/composition_support.tsv). Of the 27 dyads absent in at least one new adult library, one occurred in the ATAC-loss flank analysis. None occurred in the 96 marker sets or the five strict common-coverage comparisons. I built all affected windows again using equal locus weights and observed sites in every library. The remaining positions were left missing. For the 2.5 kb transfer test I excluded the 16 entire tiles affected by missingness, and confirmed that all retained positions were measured. The marker comparisons check weights in the original reference halves. Another check, [the independent site script](../counts/exact_sites.py), uses the same input counts with a different implementation and gives the same four adult ATAC differences within 0.00001 point.

On an installation with the prior matrices and markers already prepared, run the following commands. The second command uses the existing reference atlas processing. Supply a different log prefix on a repeat.

~~~bash
source research/code/activate.sh
"$PY" research/investigations/counts/available.py
bash research/investigations/composition/code/exact.sh mixture_mod
~~~

[Support](../../logs/adult_composition_support.log) · [Driver](code/exact.sh) · [All stages](../../logs/mixture_exact_driver.log) · [Lab](../../logs/mixture_mod_lab.log) · [Markers](../../logs/mixture_mod_markers.log) · [Reference](../../logs/mixture_mod_reference.log) · [Mixture fit](../../logs/mixture_mod_mixtures.log) · [Strict support](../../logs/mixture_mod_common_sites.log) · [Sensitivity](../../logs/mixture_mod_stress.log) · [Unmeasured sources](../../logs/mixture_mod_missing.log) · [Transfer](../../logs/mixture_mod_transfer.log) · [Plot](../../logs/mixture_mod_display.log)
