<!-- reviews/tet_legacy/README.md -->
# Set aside the 3–9% TET comparison

Section 26 of the laboratory analysis describes Bap1 deletion as reproducing about 3% of the absolute or 9% of the relative 5hmCG-share shift of a published Tet triple knockout. It classifies the knockout response as largely binary. **Both conclusions depend on a threshold that zeroed most of the knockout estimates.** This issue affects interpretation of the cross-experiment comparison. It does not change the primary Bap1 measurements.

[Independent arithmetic check](denominator.py) · [Result](diagnostic.tsv) · [Source hashes and log](../../logs/tet_denominator_review.log) · [Follow-up in the original Purkinje tracks](../../investigations/tet_reference/)

I inspected the original `mariner_hi-c/biomodal/downstream/` sources, including the [study being compared](https://doi.org/10.7554/eLife.66973). The specific claims are in `docs/results/section_22_26_tet_dnmt3a_mechanism.md`, lines 108–119. In `scripts/preprocess_tet_ko_bigwig.R`, lines 155–176, the gene measure is based on coverage with the BigWig score as weight divided by the width of the region. Bases without coverage have zero weight. The result therefore depends on how many positions are reported per base. Lines 201–214 divide the 5hmCG quantity by the summed signal, then replace the entire ratio when the sum is below 0.01. Section 26 further divides the change by the WT ratio bounded below by 0.01. The cited GSE166423 is from Stoyanova and colleagues, 2021.

The [TET delegate](../../investigations/tet_reference/) identified the issue. I reproduced the 20,851-symbol intersection and calculation from the archived tables separately. The rounded sum is below 0.01 in 19,916 knockout and 5,630 control rows. A few are very close to the cutoff. Of 14,292 exact relative losses of −1, **14,077 have positive knockout 5hmCG signal**. The saved median difference is −0.259673. Simply dividing the saved numerators by the saved denominators with no floor gives a median of +0.002090 in 20,623 finite rows. This is a diagnostic of sensitivity. It should not replace the previous biological estimate. Site coverage, chemistry and the different cerebellar lineage still matter.

To reproduce the calculation, use `source research/code/activate.sh` and `"$PY" research/reviews/tet_legacy/denominator.py` from the workspace.
