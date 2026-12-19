<!-- investigations/em_strands/local_scale.md -->
# The difference between strands shrinks more than differences between neighboring CpGs

Consider two sampled CpGs in a 500 bp normal-gain window. Denote the difference between strands at one site by D, and the difference between the means of the two CpGs by B. The [independent assessment](../../reviews/em_alternatives/README.md) asked if every observed strand fraction changes by a common scale and offset *within this short region*. Even if the scale is different for every site pair this predicts D_mut × B_ctrl = D_ctrl × B_mut at that pair. Averages over independently oriented differences give a direct test. Reads in one fragment can measure both sites, but no product here uses both factors from the same library.

I repeated each calculation from the returned counts and found the same directional counts and products for all 16 comparisons (eight assignments for each normal direction) at three observations per strand across all eight libraries. In the reviewer's original gain comparison the mutant retained 68.0% of the strand gap and 96.0% of the neighboring difference. The ratio of the product sums was 0.696 [0.674, 0.718]. Product equality predicts one. This result uses 33,317–35,477 consecutive pairs of sampled CpGs per assignment. They need not be adjacent CpGs in the genome. The selectors exclude ties.

**Does choosing the positive direction using the other control create the finding?** I used a different observation to choose which strand is initially higher at site i and which CpG has the higher mean. I evaluated all orientations on the same EM pools as before. External selectors require common coverage in the corresponding assays. These are correlated checks of one genotype effect.

| Who sets the two directions? | Product ratio at gains | With higher H3K4me3 and RING1B | With lower H3K27ac |
|---|---:|---:|---:|
| Other sex, control | .696 | .534 [.421,.647] | 1.176 [.880,1.472] |
| Other sex, mutant | .707 | .512 | 1.074 |
| Other sex, both genotypes | .679 | .473 | 1.084 |
| Unrelated seven-week WGBS | .670 | .301 | 1.118 |
| Unrelated 79-week WGBS | .726 | .530 | 1.196 |
| Unrelated eight-week nanopore | .643 | .413 [.343,.482] | .900 [.724,1.076] |

For each direction, retain CpG i and its neighboring selected CpG j if both pass coverage. Each of the two sites can be selected as i. Under the nanopore selector, average strand gap and neighbor contrast in adult mutant DNA are 64% and 98% of control. This is a statement about sums of products. It cannot estimate how many individual positions respond. The lower-acetylation subset is less decisive. The [separate evoC analysis](../evoc_strands/timing.md) shows that a proportional contraction predicts the T gap especially well for that subset. Here the ratios in the two columns describe separate deviations from one. I also compared the scaling of the larger and smaller of two *strand gaps* within the same pair after ordering them by another profile. The corresponding product differences across normal gains were all compatible with zero over chromosome omissions. These distinct null models should not be conflated.

[Rescaling summaries and all intervals](results/rescaling.tsv.gz) · [Screen-level counts](results/rescaling_screens.tsv.gz) · [Implementation](rescale.py) · [Verification](../../logs/em_rescale.log). Source [the EM preparations](reproduce.md) through the reference join and the [independent local check](../../reviews/em_alternatives/methods.md), then run the following.

~~~bash
source research/code/activate.sh
"$PY" -u "$RESEARCH/investigations/em_strands/rescale.py"
~~~

A study of allele or cell-state variation would need more than this aggregate comparison. The [alternative model assessment](../../reviews/em_alternatives/methods.md) also shows why a change in the mixture of unmeasured conditional probabilities can alter marginal odds without altering conditional odds. Its inferred lower requirement for heterogeneity is a bound for a particular model, conditional on coverage and sampling assumptions.
