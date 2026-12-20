# Review - Mixture Critique - Technical

<!-- reviews/mixture_critique/technical.md -->
# How much room is there for mixture?

[Summary](README.md) · [Test history](plan.md) · [Public DNA](sources.md) · [Reproduction](reproduce.md)

## What was measured

I compared the same two disjoint panels as the [original report](../../investigations/direction/mixture.md). Both normally gain at least 20 points by the control screen. A requires increased H3K4me3 and RING1B. B requires decreased H3K27ac. Tiles meeting both chromatin screens are excluded. Independent of the DNA screen, these chromatin labels use genotype effects. I kept the original count threshold ≥10 and absolute log₂ ratio >0.5 in the specified direction. Units are 500 bp autosomal mm10 tiles, using the forward C coordinate of a CpG dyad. Within each tile I average dyad percentages equally, followed by equal weighting of supported tiles and libraries. Only the amount of modified CG is at issue. The evoC numerator includes modified calls of uncertain type. Both strands contribute to a reference dyad's fraction before that dyad receives its equal weight.

Each assignment uses one pair of control pools per stage to select windows. P12 assignment uses suffix and adult assignment uses batch. I evaluated the changes in the other pools, retaining sex. A contributing mouse yields no separate evoC observation. [The animal links](../../investigations/cohorts/README.md) identify three contributors per pool and overlap with both male pilot pairs. The pilot changes chemistry and revisits one donor from each male pool. The four genomic assignments reuse the same four measured sex-by-batch pairs. The reference half-splits and omitted source units do not identify independent source mice.

Define Δ as adult mutant minus control and d as the percentage modified in A minus that in B. I use D = ΔB − ΔA, the positive magnitude of the reported negative interaction between panel and genotype. The age-by-genotype interaction in the original report is a different quantity. All bootstrap intervals here resample 19 autosomes with replacement, using 5,000 draws and seed 986412, and keep measurements, rankings and selections fixed. These intervals measure sensitivity to the sampled chromosomes and local genomic dependence. They cannot establish reproducibility across animals or account for exploratory choices.

[Pool measurements](results/pools.tsv) · [Per-pair bounds](results/fold_bounds.tsv) · [Selection and support](results/selected.tsv) · [Value checks](logs/core.log)

## Total variation without an atlas

Let p and q be weights of DNA sources in the control and mutant. Their total variation distance T is half the sum of absolute weight differences. It also equals the sum of the positive changes. Under fixed methylation profiles and the same weights at every site, the largest possible shift of a single mean in [0,100] is 100T points. The largest shift in d is 200T since d lies in [−100,100]. The second bound still holds if an additive genotype offset is identical in A and B. Thus

    100T ≥ max(|ΔA|, |ΔB|)                   without an offset
    100T ≥ |ΔB − ΔA| / 2                     allowing a common offset

Both statements hold for the average of the cell-weight distances when we average measured effects across library strata or assignments with different underlying weights. No reference coverage or linear developmental trajectory enters these arguments. T counts the fraction of effective DNA mass shifted between sources. If a source changes profile, these bounds apply to a hypothetical redistribution between fixed states. They cannot establish whether the cells themselves changed in number. The inequalities are exact for underlying means. Evaluating them at estimated means gives sensitivity thresholds, with sampling and measurement error still possible.

I ranked the tiles in each panel in the DNA batch used to select the adult end of the normal change. The score is control minus mutant for A and mutant minus control for B, with equal sex weights. Retain ceil(n × fraction), breaking ties by coordinate. Evaluate on the opposite adult batch. This deliberately selects reproducible large changes and can also select reproducible technical biases. Neither score uses the evaluation libraries within its assignment. The other assignment exchanges the roles of the batches. The upper tenth was specified before inspecting its outcome. The full, half, fifth and twentieth subsets show sensitivity. The 5% subset alone has D = 60.45 [58.44, 62.33] points. A mixture that explains the whole distribution has to explain the large responses as well as the averages.

[Selections](results/ranks.tsv.gz) · [Conditional bounds](results/bounds.tsv) · [All split and sex estimates](results/split_results.tsv) · [Physical calculation](heldout.py) · [Rank verification and test signs](results/rank_check.tsv)

## A state that was also present at P12

Suppose a fraction f of unaltered adult control DNA is replaced by one population, or a fixed blend of populations, with mean profile X. Suppose there is no offset. In each panel, C and M are the adult measured control and mutant means. Then

    X = C + (M − C) / f
    f ≥ max(0, (C − M) / C, (M − C) / (100 − C))

Use the larger bound across A and B. This is stronger than arbitrary source exchange because the displaced DNA is representative of the control. A selective loss of one control subpopulation violates that assumption. In the averaged analysis f is common across the assignments. The split-specific results do not require a common f across batches.

If the same profile accounts for fraction h of P12 control DNA with observed mean P, its contributions to modified and unmodified calls obey hX ≤ P and h(100−X) ≤ 100−P in both panels. The rest of P12 DNA can have arbitrary rates. Even if this state accounts for some adult control DNA as well, it must supply at least f of the adult mutant DNA. The lower bound on f/h is nondecreasing in f. Its terms are ratios of fX = fC + Δ and f(100−X) = f(100−C) − Δ to P and 100−P. For example, in the highest tenth, even at the minimum feasible replacement the new material must be at least 2.51 times as prevalent in adult mutants as at P12. This is a hypothetical requirement under unaltered chemistry and the same component profile. An unmeasured state specific to other ages need not have contributed to P12 at all.

[Derivation checks](occupancy.py) · [All occupancy thresholds](results/occupancy.tsv)

## Unknown components added to the measured classes

For fixed reference profiles, let S be their span in d. Shifting DNA only among these profiles gives D ≤ TS. A uniform genotype offset cancels. In the seven-class analysis S = 7.026 and D = 17.249. Suppose a new fraction at most u in each condition can carry any profile. Unknown control and mutant material may come from different populations. The sharp upper bound on the contrast, allowing complete redistribution, is

    D ≤ (1−u) S + 200u.

Set all unknown control material to (A,B) = (100,0), and all unknown mutant material to (0,100). Allocate the rest to the two measured endpoints. Equality follows. For unknown material in mutants only, replace 200−S as the coefficient of u by 100 + min(d). If the unmeasured class occurs in both groups with identical profile, only its net change matters. The opposite unknown profiles achieving 5.30% are therefore a particularly permissive example. It requires replacing all measured control classes and adding an offset of −2.46 points to reproduce both individual effects. It does not fit the absolute four levels, much less the observed distribution.

I also solved the two-effect linear program with limits on the offset, an illustrative 70% floor on represented granule DNA, caps on total variation, and errors on each genotype effect. The optional bounded model restricts each unmeasured population's two rates to the rectangle spanned by measured P12 and adult control means, allowing the two rates to vary independently. With no offset and a 30% total variation cap the bounded model cannot match both measured changes in the seven-class analysis even with no granule floor. Allowing arbitrary omitted profiles does fit with 8.00% unknown DNA per group. The table gives one witness for each optimum. The weights are sensitivity examples.

A second linear program fits the held-out highest tenth and its complement as four disjoint groups. Each fit uses one assignment. Missing material may have a separate value in every group, but its fraction is common. Let c and m be vectors of measured-class weights and r and s the unassigned fractions in controls and mutants. For each measured vector v, with shared offset b,

    −100r ≤ Δ − vᵀ(m−c) − b ≤ 100s.

The bounds expand by the indicated tolerance. Distinct unknown profiles achieve these limits. To restrict total variation, require total shared mass of at least 1−T among measured classes. The program treats all unassigned mass as different between conditions. An unchanged omitted component can be replaced in both groups by common measured material without affecting the fitted differences. This is valid for unrestricted profiles and difference targets. The joint program reproduces the first solver's full-panel limits with an independent formulation. With an offset, complete redistribution and three points of error per effect, matching the disjoint subsets requires 9.05–9.24% unknown DNA in at least one condition, versus 12.59–12.81% for the exact differences. With a 30% cap these become 21.21–22.95% and 24.73–26.55%.

[Missing-profile LP](adversarial.py) · [Results and solutions](results/missing_profiles.tsv.gz) · [Joint LP](joint.py) · [Disjoint means](results/joint_profiles.tsv) · [All joint fits](results/joint_missing.tsv)

## Sparse and heterogeneous references

The two conditions can have different compositions in each sex and batch. Averaging the within-assignment spans is more permissive than taking a single span of the averaged reference profiles. The seven-class estimates are identical because the same two classes are extremal in every fold. For twelve classes the mean of spans is 8.30 rather than 8.13. [Comparison](results/allowed_variation.tsv). The twelve-class reference is particularly sensitive to source and support restrictions. Replacing granule cells with five dissection groups and retaining twelve original cell identities leaves as few as 79 versus 154 windows. Every one of those four point estimates is within its measured range. The same split in the seven-class panel retains at least 1,173 versus 2,519 windows and falls short by 7.77–10.77 points. These are changes in support and reference granularity together.

I removed each of 14 preparation labels and each of five dissections in turn, then rebuilt common support. I also replaced the granule average by three atlas cluster groups or five separate dissections. These check source dependence within the measured atlas. In the full laboratory panels a missing atlas call for a cell class at any CpG can be allowed any value in [0,100]. A given missing value is the same in control and mutant under a fixed-profile model. The range is maximized over different endpoint classes. The intermediate condition allows only one absent class per dyad. The missing-weight diagnostic bounds the weighted mean in the missing portion of each class and panel at a specified distance from its observed, weighted mean, truncated to [0,100]. No neighboring CpG imputation is assumed. These are bounds on expected unsampled values conditional on the supplied measurements. They leave sampling error at measured CpGs unresolved.

I pooled both strands within each of the 391 nuclei, calculated d over observed dyads within each covered window and compared it with the corresponding laboratory d on the identical sites. Each nucleus has different covered sites. A spread of these residuals is not an atlas span. Odd and even chromosome residuals after centering within class correlated 0.162, or 0.241 among granule nuclei alone. Ranking granule nuclei on odd chromosomes and comparing the lowest and highest ten gave a separation of 8.45 points on the ranking chromosomes and 0.79 on the others. Reversing the roles gave 9.01 and 0.93. Subtle or unmeasured states remain possible.

[Reference implementation](coverage.py) · [Support limits](results/coverage_limits.tsv) · [Class-specific support](results/coverage_profiles.tsv.gz) · [Sensitivity to imputation](results/missing_dyads.tsv) · [Nucleus summaries](results/nucleus_summary.tsv) · [Scores](results/nucleus_scores.tsv) · [Chromosome split](results/nucleus_crosscheck.tsv)

## Two kinds of differential recovery

### Cell types recovered differently across the two panels

Allow the recovered DNA weights p in A to differ from q in B. Within each genotype, constrain the ratio of the largest pᵢ/qᵢ to the smallest to be at most R on the positive support. A missing cell class must be absent from both panels for finite R. Equivalently, the relative recovery of one cell type against another can differ by up to R between A and B. Controls and mutants can use completely different mixtures and even reverse the direction of bias.

For fixed minimum ratio t, a pair of weights can be written as nonnegative masses on the two rays (t,1) and (Rt,1). The two unit-sum constraints allow a linear objective to attain its optimum with at most two positive masses. Thus, for each ordered class pair i,j, set the weight of i in B to x, that in A to Rx/(1+(R−1)x), and put all other weight on j. Maximizing d over this interval requires checking the pure-class endpoints and, for positive differences a = Aᵢ−Aⱼ and b = Bᵢ−Bⱼ, the stationary point

    x = (√(Ra/b)−1)/(R−1).

Repeating with sign reversed finds the lowest achievable d. Root finding yields the smallest R that spans the target, with a common additive genotype offset allowed. Numerical checks include a two-class example with a closed form and randomly generated feasible compositions.

The seven-class full-panel solution requires R = 4.88. It places 71.4% Golgi DNA in control A and 33.9% in control B, with Bergmann glia supplying the rest. It then exchanges the two identities in mutants. This is a capacity calculation. Adding P12 bulk lowers R to 2.58. At the strongest tenth the seven adult class means alone still fall short by 4.82 points if each group receives arbitrary weights. The chromosome interval [−0.58,8.51] crosses zero, so that comparison is inconclusive. The R calculation assumes one set of weights *within* each group. If each CpG has its own weights, the reference means need not constrain recovery in this way.

[Ratio solver](adversarial.py) · [All bounds](results/recovery_ratios.tsv) · [Strongest tenth](results/independent_recovery.tsv)

### Preferential recovery of modified or unmodified molecules

Under no biological difference, a change in recovery that multiplies the modified-to-unmodified odds by r maps a source fraction p to rp/(1−p+rp). Its maximum absolute shift over p for r between 1/R and R is (√R−1)/(√R+1). Thus a remaining gap of G points after allowing some mixture change requires this shift to be at least G/400 if both genotypes and both panels may be distorted independently. If only mutant recovery is distorted, it must be at least G/200. For G = 10.22, R needs to be **at least** 1.11 or 1.23. These weak necessary bounds do not show that those biases suffice. Similarly, each reference value in the two extreme cell classes and in A and B would have to be allowed at least G/4 = 2.56 points of systematic error to eliminate the gap with a complete exchange. For lower TV, the necessary reference shift rises. [Error thresholds](results/measurement_sensitivity.tsv)

A sharper check is possible for the pure recovery explanation with no composition or biological change. For r > 1 the transformed fraction is concave in p, for r < 1 convex. Even allowing variable preferences across sites, the largest allowed odds shift must at least equal the change in odds evaluated at the two measured arithmetic means. This would require opposite preferences in A and B. Per held-out adult stratum and assignment the factors for the full panels average 1.52 against modified molecules in A and 1.42 in favor in B. In the upper tenth the corresponding averages are 3.16 and 2.99.

I also tested the simple model in which mutants selectively lose only modified A and unmodified B molecules on top of a common scaling. Here we can check a count ratio. The hypothetical unaffected molecules, unmodified A and modified B, should have the same relative mutant/control depth. Their ratio ranges from 1.086 to 1.113 across the full adult comparisons. More flexible class-specific recoveries can reproduce these aggregate depths. For example, divide each of the four mutant/control call ratios by the largest in that comparison. Across assignments the resulting putative retentions average 67.3%, 100%, 90.8%, and 63.2% for modified A, unmodified A, modified B and unmodified B. This construction fits the class totals exactly by design. It does not reproduce the full dyad-level distribution or establish an assay artifact.

For depth and call counts I divide by the number of CpGs per window before averaging windows. Library normalizers are each pool's total calls divided by total CpGs over the 1,486,012 clean windows with ≥5 shared CpGs. The ratio comparing the two groups cancels this normalization. I measured flanks by averaging individual 500 bp windows at center distances 0.5–1.5 kb and 2–5 kb, dropping dirty windows and other targets in the union of the two panels. A flank can be used for several target windows. In the depth-restricted subset I required normalized mutant/control mean depth per window between 0.9 and 1.1 within the same held-out pair. The other restriction requires every measured dyad in the window to have at least five calls in all 16 lab libraries. Comparable total recovery can conceal different recovery by allele, modification, cell state or strand.

[Depth implementation](depth.py) · [Pair contrasts](results/depth_contrasts.tsv) · [Counts](results/depth_by_pool.tsv) · [Library normalizers](results/global_depth.tsv)
