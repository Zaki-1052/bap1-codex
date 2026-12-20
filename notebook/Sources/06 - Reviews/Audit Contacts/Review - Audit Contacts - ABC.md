<!-- reviews/audit_contacts/abc.md -->
# ABC summaries after restoring missing values

**Two summaries need relabeling or recomputation.** The negative relation of activity to H2AK119ub and positive relationship of summed activity × contact to RNA survive. The changes matter especially for locus selection. [Executable analysis](abc.py) · [Source hashes, versions and checks](abc.log)

### Which link is strongest?

In `repos/mariner_hi-c/abc/scripts/step7_rnaseq_integration.py` lines 81–94, the script chooses each gene's link with the largest absolute change in **normalized** ABC. It reports the change in the unnormalized product from that same link as `max_delta_unnorm`. Lines 322–348 call this the strongest unnormalized signal. Each quantity has a different ranking. If the intended comparison uses the very same link, rename the product column to `product_at_max_abs_delta_abc`. To ask about the largest absolute product change, choose the index separately.

I reconstructed the 13,749 original rows from `delta_abc_with_rnaseq.tsv`, checking the two estimates, the top start and the joint selection flag. A strictly larger absolute product change is available for **3,291/13,749** genes, including 598/1,895 with adjusted RNA P < 0.05. After applying the [validated historical pair repair](../../investigations/contacts/abc.md), 212/13,749 genes change their top normalized ABC coordinate. The joint screen remains 957 genes using |ΔABC| > 0.01, RNA adjusted P < 0.05 and |RNA log₂ fold change| > 0.5. ABC cutoffs here concern effect size.

| Predictor and adult RNA log₂ change | Original 13,749 genes | Restored 13,749 genes |
|---|---:|---:|
| ΔABC at largest absolute ΔABC | 0.086 | 0.096 |
| Product change at that same link | 0.190 | 0.199 |
| Product change at largest absolute product change | 0.290 | 0.301 |
| Sum of product changes | 0.343 | 0.360 |

Values are descriptive Spearman correlations on a fixed candidate cohort. These differences do not by themselves distinguish the role of contact from activity or distance. [All gene sets and agreement counts](abc_checks/rna.tsv) · [Recomputed summaries](abc_checks/genes.tsv.gz). The column `delta_unnorm` is still the product at the top normalized link, while `product_max` gives the separately chosen value. Printed-score ties retain the first source row.

### Does a given element have one measured activity in each genotype?

`step10_k119ub_abc_correlation.R` lines 165–182 takes the first target's activity for a whole element, assuming the value is shared. But lines 106–119 of `step6_delta_abc.py` fill zero after joining above-threshold target tables. This makes activity vary by target for **8,195/37,431** elements. Applying the saved correction to the 179,709 links restores both activities in every case. I verified all restored values against both original ABC Neighborhoods tables. The number of elements with target-dependent activity becomes zero.

The Step 10 table is the version joined by greatest interval overlap to `abc/K119ub_allATAC_diffbind_results_summit_appended_ap.txt`. It is distinct from the older bigWig example in `abc/docs/step10-k119ub-abc-correlation.md` and from the primary H2AK119ub peak universe used in the manuscript checks. I reproduced all original activity and product summaries and selected Fold values. Correcting the ABC element starts for the one-based IRanges operation did not alter the 35,777 selected elements or their matched peaks. These represent 35,255 different H2AK119ub regions.

| Step 10 metric against H2AK119ub Fold | Original | Restored |
|---|---:|---:|
| Activity change | −0.208 | −0.233 |
| Mean ABC score change | −0.155 | −0.184 |
| Mean product change | −0.248 | −0.266 |

Of the 35,777 matched elements, 7,894 have conflicting activities across targets in the original rows. Restoring the activity changes the first-row estimate at 3,184 using the numerical tolerance in the [script](abc.py) and **reverses its sign at 1,265**. Restricting to 25,636 non-promoter elements gives −0.277 after repair. [Full table](abc_checks/activity.tsv) · [Recomputed elements](abc_checks/elements.tsv.gz). The latter contains original BED coordinates and the selected zero-based source row index `peak` after reading the header. Recalculate downstream stratifications using restored values before selecting examples. The analysis preserves the historical inclusion set. It does not recover never-selected pairs or identify causal enhancer targets.
