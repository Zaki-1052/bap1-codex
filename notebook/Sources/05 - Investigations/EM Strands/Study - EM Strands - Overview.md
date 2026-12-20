<!-- investigations/em_strands/README.md -->
# Bap1 mutants have a smaller difference between the two strands of a CpG

**Across regions where neurons normally gain DNA modification, the two strands differ substantially in adult controls. In Bap1 mutants this difference is smaller.** The direction can be predicted from DNA sequence and from age comparisons in unrelated mice. The reduction is clearest at sites that gain both H3K4me3 and RING1B. It also occurs in regions where total DNA modification *increases* in mutants.

This gives the lab a way to separate two observations at exactly the same CpG. A region can gain or lose modified DNA as a whole. Independently, one of the two strands can account for more of that change. A table adding the strands cannot show how much of each signal there was.

![Paired measurements by sequence and chromatin](figures/strand_change.png)

[Download PDF](figures/strand_change.pdf) · [A, estimates and four pool pairs](results/figure_coefficients.tsv) · [B–C, strand measurements](results/figure_strands.tsv) · [Code](figure.py). [Study design before transfer](../direction/predictions.md#a-small-check-using-existing-material-on-expanse-if-available) · [Verification and methods](methods.md) · [Independent review](../../reviews/em_strands/assessment.md) · [Follow-ups](plan.md).

## A prediction made before seeing these measurements

The [normal cerebellar and pilot results](../direction/README.md) suggested this test. At a reference CpG there are two cytosines, one on each strand. Reversing and complementing the eight-base sequence around one gives the sequence around the other. In [biochemical measurements](../sequence/methods.md), DNMT3A can prefer one of these sequences. We asked whether the corresponding side carries more modified CG in adult cerebellum and **whether the difference is smaller in the mutants**.

I used the [adult deep EM-seq libraries](../cohorts/README.md). Each is a pool of three mice. These are the 24 mice contributing to adult evoC. The four male WGBS pilot mice recur, one in each male pool. No female mouse was in that pilot. The samples are enriched for granule nuclei. They can include several cell states. EM-seq measures combined protection, with no separation here of 5mCG and 5hmCG.

Using different control pools for selection, I classified 500 bp regions by the ordinary P12-to-adult change in total modified CG measured by evoC. A normal gain is at least 20 points. A normal loss is at least 20 points in the opposite direction. Stable means an estimate within five points of zero. A random 15% of CpGs in the tails and a separate 0.5% probability sample across eligible regions were fixed before the transfer. A given position can belong to both samples. I used only the latter for the stable group. Of 211,420 CpGs requested, 208,320 had coverage on both strands of all eight EM libraries. The [archived ZIP](input/cg_strands.zip) is 7.4 MB.

For each library I estimated how strongly its difference between forward and reverse strands followed the difference between the two sequence scores, including other enzyme and shifted sequence scores. The unit is percentage points of modified CG per standard deviation of the score of a **single oriented sequence**, with the scaling fixed across all 4,096 possibilities. Values below refer to this fitted slope. They are not percentages of CpGs with a change.

| Normal change | CpGs per library, range | Control | Mutant | Mutant minus control | M1 | M2 | F1 | F2 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Gain | 93,954–99,726 | 4.065 | 2.581 | **−1.484** | −1.524 | −1.475 | −1.430 | −1.506 |
| Stable | 36,288–37,777 | 0.424 | 0.220 | −0.204 | −0.230 | −0.098 | −0.187 | −0.301 |
| Loss | 18,139–19,152 | 0.758 | 0.547 | −0.211 | −0.056 | −0.189 | −0.317 | −0.281 |

The four columns at right are differences of the matched male or female pools in batches 1 and 2. The two alternative early screens are averaged within each. The **gain-minus-stable difference in effects is −1.280** [−1.398, −1.162] over the four differences, using a t reference with three degrees of freedom. Over chromosomal omissions the interval is [−1.362, −1.198]. For gain alone these intervals are [−1.549, −1.418] and [−1.546, −1.421]. The small number of pools and overlap of screening groups limit population inference.

The observed adult assignment was the most extreme among all 16 exchanges within sex and batch. This included moving the corresponding evoC labels and recomputing the screen on the general probability sample. The smallest attainable tail proportion is 1/16. [All assignments and effects](results/exchanges.tsv) · [Counts](results/exchange_counts.tsv). The prior test was recorded after considerable exploration in other datasets. Only the EM sign and the stronger absolute reduction in gains than in stable windows were specified before transfer.

## Which side changes?

For an intuitive comparison, take sites where the sequence scores differ by at least two SDs. Call the strand with the higher DNMT3A score the favored side. Require at least three observations of *each strand in all eight pools*. The same CpGs enter every library within an assignment. These are raw averages with no fitted enzyme coefficients.

* **In normal gains** (20,797–21,849 CpGs), the favored side goes from 76.83% in controls to 73.26% in mutants. The other side goes from 68.11% to 67.75%. The gap narrows by **3.205 points** [2.985, 3.425] over four matched differences. The changes are −3.57 and −0.37 points. The interval on the latter is [−0.81, +0.07].
* **In normal losses** (3,935–4,144 CpGs), both sides instead increase by 7.22 and 7.42 points. The difference, −0.20 [−0.60, +0.19], is small compared with the change of −3.20 in normal gains. [All selections, measurements and direct contrasts](results/sides.tsv.gz).
* Many individual estimates go the other way. For example, in the first male comparison with early selection 1 and adult selection 2, 12,619 of 20,797 eligible controls have more modification on the favored side, 5,765 less and 2,413 tied. The gap falls by over five points at 9,097 CpGs and rises by that much at 6,908. Across selections the corresponding proportions are 42.8% and 30.3%. Variation in sequencing depth alone can give large individual differences. These are observed counts, not estimates of the fraction of responding sites. [Numerators](results/sides_numerators.tsv.gz) · [One row per comparison](results/sides_observed.tsv.gz).

## Similar changes in strand preference can accompany opposite changes in amount

Within normal gains, I used two [chromatin groups](../direction/mixture.md) that do not overlap. Their cutoffs were chosen in the earlier work on combined modification. Chromatin measurements use both genotypes. They identify the adult response and cannot establish its cause. The following rows are the stronger sequence subset used in B and C of the figure.

| Adult chromatin criterion | CpGs across assignments | Favored side change | Other side change | Change in gap | Change in mean |
|---|---:|---:|---:|---:|---:|
| Higher H3K4me3 and RING1B, excluding the acetylation decrease group | 941–992 | −13.86 | −9.44 | **−4.42** | −11.65 |
| None of the three screens met | 13,337–14,112 | −3.07 | +0.16 | **−3.23** | −1.45 |
| Lower H3K27ac, excluding the joint increases | 1,769–1,823 | +5.37 | +6.61 | **−1.24** | +5.99 |

All numbers are mutant minus control in percentage points. The first minus third comparison is **−17.65** [−18.91, −16.38] on the mean and **−3.18** [−3.85, −2.51] on the gap. With no sequence threshold the corresponding mean difference is −17.84. These are sampled CpG estimates. The [full evoC analysis](../direction/mixture.md) instead gives equal weight to windows. The donors are shared and the chemistry differs.

The smaller difference between strands here has two components. In the first group, most of the reduction is in *which side* carries modification when one sampled call is modified. In the third group the two strands also move closer to full modification, reducing the number of discordant draws. [Diagnostic and limitations](models.md). A general change in the amount of modified DNA misses information carried by comparing the strands.

## How much of this is specific to development?

The larger absolute effect at gains follows in part from an already large control difference. Across the common, depth-three sample the mutant-to-control slope ratios are 0.642 in normal gains, 0.572 in stable windows and 0.696 in normal losses. Their direct differences, gain minus stable +0.070 [−0.006, +0.147] and gain minus loss −0.054 [−0.179, +0.071], do not establish a larger *fractional* drop at gains. However, within normal gains, the ratio is 0.454 in the higher H3K4me3/RING1B group and 0.635 in the lower-acetylation group, difference **−0.181** [−0.249, −0.113]. These are genomic intervals. [Proportional tests](results/ratios.tsv).

This is a broader attenuation of pre-existing strand differences. It persists in the part of the signal left after fitting the exact eight-base sequence. The [comparison with normal aging and Dnmt3a deletion](age.md) shows why a change in one coefficient should not be interpreted as a general acceleration of differentiation or a specific DNMT3A defect. [Model comparison and opposing evidence](models.md) · [Prediction history](plan.md) · [Independent criticism](../../reviews/em_strands/assessment.md).

**Interpretation.** I consider the difference of adult strand measurements well supported. The data do not show how often the two cytosines of an intact duplex differ. Changing cell representation, combinations of latent cellular states, deposition on either strand, oxidation and repair remain potential contributors. This result is associated with the Bap1 conditional genotype in a system where Cre and the deleted allele are linked. Controls for mapping, sequence and coverage cannot separate all effects of genotype. The [targeted evoC measurement](../evoc_strands/README.md) now resolves both ages and separates the measured chemical components. [Local rescaling and competing models](local_scale.md).
