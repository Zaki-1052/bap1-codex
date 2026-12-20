# Review - Synthesis Reading - Overview

<!-- reviews/synthesis_reading/README.md -->
# A lab meeting reading of the Phase 2 draft

**Keep the chemical distinction. Give the exceptions equal prominence.** The amount of modified CG and its hydroxymethylated share describe the tissue response well. One change in how developing cells use regulatory elements could affect both. The deletion also perturbs [BAP1 functions other than ubiquitin removal](../synthesis_mechanism/evidence.md). Neither the spatial differences nor the failed proportional model count the causal pathways.

I reviewed [SYNTHESIS](../../SYNTHESIS.md) and the [paper recommendations](../../synthesis/papers.md) at `2029b69`. The main signs and effect estimates I checked hold. [Targeted recalculations](checks.md) used existing measurements. No new cohort or genome-wide search entered this review.

## Three observations worth presenting together

* **The response outside gain peaks drives the age contrast.** At the 2,351 genes, the adult minus P12 change in the genotype effect on 5hmCG is −1.524 [−1.941, −1.108] points elsewhere and +.189 [−.067, .444] inside, using pool contrasts. The latter is unresolved. Of 783 genes with measurable shares and opposite adult point estimates in the reported direction, 505 lose share on both sides. [Age effects](../synthesis_gene_check/results/development.tsv) · [Counts](../synthesis_gene_check/results/same_gene_share.tsv).
* **Which other CGs matter?** In 645 eligible genes, restricting both parts to ATAC peaks barely moves the average inside (+.453 to +.459) but changes the remainder from −1.636 to +.338. The gap falls from +2.090 to +.121 [−.099, .341 across chromosomes]. Mutant measurements could help define these ATAC peaks. This sensitivity identifies a different population of sites and cannot attribute the contrast to accessibility. [Rows for ATAC](../synthesis_gene_check/results/geography.tsv) · [Definition](../synthesis_gene_check/methods.md).
* **The matched regulatory centers give the converse.** At H3K4me3/RING1B gain and acetylation loss centers, 5hmCG falls in both groups (−2.24 and −1.46 points). The share changes by +.80 [−.06, 1.66] and −5.83 points, respectively. The direct difference, acetylation loss minus H3K4me3/RING1B gain, is −6.63 [−7.74, −5.52] by chromosome omission. Of the +14.81-point difference in total, +14.01 comes from 5mCG. These are [weighted pool summaries](../../investigations/discordance/code/describe.py) on the [original spatial support](../../investigations/discordance/results/effects.tsv.gz), distinct from the narrower external-reference set.

## Changes before manuscript use

1. **Figure 5 RNA counts depend on the actual cutoff.** At five animals per group the draft's 1,099 early versus 884–1,091 adult calls use adjusted P alone. Including the 1.5-fold magnitude in the Figure 5B legend gives 567 early versus 614 adult (565–650), higher in 20 of 21 overlapping subsets. With 10,333 common genes it gives 288 versus 448 (407–470), higher in all 21. These are reanalyses. Keep the evidence for larger recurring changes. [Thresholds and direct comparisons](../final/rna/README.md) · [All counts](../final/rna/call_summary.tsv).
2. **P13 GST bound.** Link the [corrected audit](../opus_audit/gst_young/verify/README.md). The 8–13% divides a P13 upper limit by different adult point estimates on log₂ fragment share. It does not bound specific binding. Runs differ.
3. **Hi-C.** The 1.5-fold criterion in [14,300 comparisons](../../investigations/gene_contacts/README.md#does-the-other-gene-still-have-more-contacts-in-mutants) applies to four means of three libraries. The 53.3% and 47.4% weight focal genes equally. Separately, 7 of 231 eligible strengthened Polycomb pairs join two strongest sites, yet 7 of the 9 eligible pairs joining such sites strengthen. All seven are short. [Reverse denominator](../synthesis_contacts/results/loop_membership.tsv).

**What makes distant folding distinctive?** The 430 strongest H3K27me3 windows and the 8,179 comparators move similarly toward A in adult [mean PC1](../synthesis_contacts/results/marks.tsv), +.119 and +.123. Yet the ratio of their preferences for contacts across chromosomes [falls by 22.3%](../synthesis_contacts/results/contrasts.tsv) [13.0%, 30.6% over libraries]. This gives a direct reason to separate the PC1 and long-range contact observations. The two classes still differ in which partners are available.

**Timing question for the lab.** The [center difference after subtracting outer DNA](../synthesis_maturation/README.md) is already +2.01 points at P12. P21 can test how that difference grows and whether it remains within matched states. If the goal is to order the first changes, are matched granule-lineage preparations at or before P12 available for the missing chromatin and DNA comparison?

Reviewer thread `01a291b9-f46a-7892-87d1-800f4a54ea72`. Findings returned privately to primary Astra.


---

# Review - Synthesis Critique - Assessment

<!-- reviews/synthesis_critique/assessment.md -->
# What the critique changes

[Prompt with numerical evidence](prompt.txt) · [Review](response.md) · [Model record](answer.json) · [Log](../../logs/synthesis_critique.log) · [Invocation](../../code/consult.sh). This was a restricted scientific consultation on December 20. The approved launcher requested `claude-opus-5-5`. The JSON attributes 6,202 output tokens to `claude-opus-4-8` and zero to 5.5. This opinion is from **Opus 4.8**. The command disabled tools and the response reported no permission denials. No additional files were supplied. This repeats routing previously [discussed with Zara](../../memory/communications.md).

I agree that DNA modification and regulatory activity need not be in a single causal sequence. In particular, the samples cannot establish enzyme rates, the amount of histone per nucleus or persistence beyond the sampled adult age. The prompt's word “long-lived” itself goes too far. We can say “in the adult cohort”. The protected CAC measurement combines methylated and hydroxymethylated cytosines.

Four parts of the review changed or needed checking.

1. **Sex.** The prompt abbreviated the long-gene result and did not give all design details. Each adult DNA genotype has equal numbers of male and female pools. The [actual correlations](../../investigations/discordance/results/gene_associations.tsv) in 3,171 long, nonoverlapping genes use the change within sex. CA in males versus total CG in females gives ρ .471, and the reverse gives .596. For the 5hmCG share the figures are .027 and −.002. Comparing sex-balanced batch 1 with batch 2, or the reverse, gives .510 and .565 for the total, .035 and −.008 for the share. This rebuts a simple sex-composition explanation. It still leaves sex-specific magnitude and changes in cellular mixtures. The concern about imbalance by age is more relevant to Hi-C.
2. **What shrinks?** The critic compared +3.43 to +0.75 and +0.81. The first is A minus U for the core relative to outer DNA. The latter are two within-band U contrasts at 1–2 kb. In the [same pairwise refits](../synthesis_recount/results/residual_intervals.tsv) the latter start at +1.19 and +1.49. Matching post-deletion changes can account for a confounder, adjust away a mediator or change support. Attenuation alone cannot identify which. This motivated a specific [test of shared information with CAC](../../investigations/discordance/comparisons.md#a-test-suggested-by-the-restricted-critique).
3. **Selection.** The chromatin groups were chosen after deletion. The higher K4me3 and RING1B phenotype, for example, is guaranteed by this choice. The direction of the held DNA changes is not. Baseline control selection can introduce mean reversion if its observations recur in the difference. Separate pool roles and the [pre-calibration counts](../synthesis_recount/README.md#the-frozen-windows) address that issue for the stated estimands. This remains a large exploratory search, and a new allele or independent cohort is more informative than further subdivisions.
4. **Mixture and timing.** A general mixture is plausible. A mixture specifically among the observed age profiles cannot generate a spatial difference above their range. The [calculation](../synthesis_maturation/README.md) gives that model at most 2.35 points next to the observed 13.36. The broader reference tests have different coverage. Neither those bounds nor measurement at two stages can establish a cell-autonomous defect or a fixed developmental window.

**Outcome of the extra CAC comparison.** Balancing control levels alone leaves +1.18 and +1.29 points extra total CG at 1–2 kb for U versus neither and both versus A. Adding the CAC response leaves +0.22 and −0.48. Both intervals include zero when omitting chromosomes. A contrasts at the center remain positive. The mark changes, especially in the “both” group, differ between these comparisons. [Estimates and counterarguments](../../investigations/discordance/README.md#how-specific-is-the-flanking-association). That limits an independent ubiquitin attribution. It does not establish temporal order.


---

# Review - Synthesis Final Critique - Assessment

<!-- reviews/synthesis_final_critique/assessment.md -->
# Why I checked the mutant contact maps

[Prompt and evidence](prompt.txt) · [Restricted critique](response.md) · [Model receipt](answer.json) · [Launcher](../../code/consult.sh) · [Status](../../logs/synthesis_final_critique.log). The approved route requested claude-opus-5-5. Only claude-opus-4-8 reported output tokens (5,171). This is a second **Opus 4.8 opinion**, separate from the earlier 5.5 study. No tools, external data or file access by the critic. This is judgment based on supplied evidence.

**Where the critique changed the presentation.** I agree that the finding concerns organization of the **measured response**, much of which other animals’ ordinary gene activity and acetylation already predict. A residual association after removing measured predictors is an unsuitable basis for a claim that the change propagates along a contact or gene. The raw and residual observations answer different questions. In particular the difference of advantages shrinks from .320 to .037 in one comparison. The [activity report](../../investigations/gene_contacts/activity.md) shows this prominently.

The reviewer asked whether contacts defined in controls are also present in mutant nuclei at the same positions. That was an important missing sensitivity. I [recorded the question](../../investigations/gene_contacts/plan.md#change-prompted-by-a-late-critique) before making those measurements. When control maps at both ages favor another gene by more than 1.5-fold, the direction persists at 99.0% of gene-weighted comparisons in young and 98.7% in adult mutant maps. [All 12 libraries](../../investigations/gene_contacts/README.md#does-the-other-gene-still-have-more-contacts-in-mutants). Requiring agreement on the magnitude criterion as well leaves the same ordering of 5hmCG share and total. This is new evidence about the observed orientation, not mediation.

**Where I differ.** The manuscript claim criticized at the start of the response is stronger than the one I proposed. The P13 control map identifies a predictor. The adult mutant DNA outcome never selects the more contacted side. The original predictor need not match mutant contact direction to be scientifically useful. An aggregate loss of distant preference among exceptional H3K27me3 sites does not imply a reversal of nearby contacts among intragenic positions. Those are distinct locations and contact ranges.

The critique also transferred the +0.49 log₂ H2AK119ub contrast to P12. That number describes **adult** active versus quiet territory. P12 has a related activity gradient. Likewise, the 75% and 41% partition concerns cross-batch covariance. The [original comparison](../../investigations/gene_contacts/plan.md) and the [analysis choices](../../investigations/gene_contacts/plan.md#definitions-set-before-contact-extraction) specified the 5 kb, ten-CG, 20–500 kb and 1.5-fold tests before reading the contact outcomes **at these triplets**. I knew the earlier 25 kb result and the new distances and chemical results. I spent more time on the 1.5-fold comparison after seeing the choices. The result is exploratory.

The alternative of a changed distribution of neuronal states remains important. The proposed simple shift toward younger tissue is insufficient for a separate [joint core comparison](../synthesis_maturation/README.md). That information was absent from this prompt. An unchanged DNMT3A1 occupancy estimate in one comparison would not decide the issue. One could miss the relevant stage or measure an unchanged occupancy with altered catalytic activity, substrate access or removal. Conversely, detecting more enzyme at a gain peak would still permit activity-dependent recruitment. For a direct reader claim, I favor a [specificity test](../synthesis_mechanism/README.md#the-discriminating-test) as well as measurements during acquisition.


---

# Review - Synthesis Reading - Checks

<!-- reviews/synthesis_reading/checks.md -->
# Checks on the reviewed draft

I checked the [sample manifest](../../investigations/acquisition/results/libraries.tsv) and [measurement definitions](../synthesis_gene_check/methods.md) before recomputing the contrasts below. The adult batches each contain one female and one male pool per genotype. All P12 pools are batch 3. The P12 suffix is an identifier within sex, so I exchanged those pairings as a sensitivity check. With four contrasts per age and independent age groups, the Welch interval was [1.4824, 1.9439] points on the original pairing. Across all four pairings the smallest lower endpoint was 1.4753 and the largest upper endpoint 1.9510. The point estimate remained +1.7132. This check cannot separate genotype-by-age from genotype-by-processing effects.

I also recovered the adult 5hmCG means from [the per-gene table](../synthesis_gene_check/results/direct_regions.parquet), including the change upon restricting to ATAC peaks. For 2,237 genes with shares defined in all adult pools on both sides, 1,297 have negative point estimates for the share on both sides. Among 783 with higher 5hmCG inside gains and lower elsewhere, 505 have both share estimates negative. These are signs of means over all four contrasts. The separate 502-gene count requires the 5hmCG directions to recur in both batches.

Reproduce from the workspace root with the existing Astra environment. This listing includes explicit gene alignment and RNA count checks.

```bash
source research/code/activate.sh
"$PY" - <<'PY'
from itertools import product
from pathlib import Path
import numpy as np
import pandas as pd
import pyarrow as pa
from scipy.stats import ttest_ind

pa.set_cpu_count(1)
pa.set_io_thread_count(1)
r = Path("research/reviews")
cols = ["gene", "test", "arm"] + [f"{k}{i}" for k in ("PH", "H", "M") for i in range(8)]
d = pd.read_parquet(r / "synthesis_gene_check/results/direct_regions.parquet",
                    columns=cols, filters=[("test", "in", ["all", "ATAC", "outside_ATAC"])])

def rates(test, mark, genes=None):
    q = d[d.test == test]
    parts = [q[q.arm == a].set_index("gene").sort_index() for a in ("inside", "rest")]
    assert parts[0].index.is_unique and parts[0].index.equals(parts[1].index)
    ids = parts[0].index if genes is None else genes
    return np.stack([x.loc[ids, [f"{mark}{p}" for p in range(8)]] for x in parts])

def change(arr):
    return arr[:, :, 4:] - arr[:, :, :4]

h = rates("all", "H")
adult = change(h).mean(axis=1)
early = rates("all", "PH").mean(axis=1)
for f, m in product((0, 1), repeat=2):
    young = early[:, [4+f, 5-f, 6+m, 7-m]] - early[:, :4]
    x, y = adult[0] - adult[1], young[0] - young[1]
    print(f, m, x.mean() - y.mean(), ttest_ind(x, y, equal_var=False).confidence_interval())

for test in ("all", "ATAC", "outside_ATAC"):
    print(test, change(rates(test, "H")).mean(axis=(1, 2)))
ids = d.loc[(d.test == "ATAC") & (d.arm == "inside"), "gene"]
print("Same genes before restriction", change(rates("all", "H", ids)).mean(axis=(1, 2)))

s = h + rates("all", "M")
ok = (s > 0).all(axis=(0, 2))
share = change(h[:, ok] / s[:, ok]).mean(axis=2)
opposed = (change(h)[0, ok].mean(1) > 1e-10) & (change(h)[1, ok].mean(1) < -1e-10)
loss = (share < 0).all(axis=0)
print(ok.sum(), loss.sum(), opposed.sum(), (loss & opposed).sum())

rna = pd.read_csv(r / "final/rna/equal_n.tsv", sep="\t")
for key, g in rna[(rna.model == "adjusted") & (rna.per_group == 5)].groupby(["scope", "criterion"]):
    e = g.loc[g.id == "early", "n"].item()
    a = g.loc[g.id.str.startswith("adult_"), "n"]
    assert len(a) == 21
    print(key, e, a.min(), a.median(), a.max(), (a > e).sum())
PY
```

For the core comparison, filter [effects](../../investigations/discordance/results/effects.tsv.gz) to `windows / raw_U / frozen / core` and inspect `adult_T`, `adult_H`, `adult_M` and `adult_share`. The source column `KR_vs_Ac` has the opposite orientation to the developmental comparison. Reverse both the signs and the order of confidence limits. The [gene-count comparison](../final/rna/README.md) uses the magnitude rule from line 313 of `repos/astra-sources/research/bap1-paper.md`. Figure 5C has no separate threshold in its caption.
