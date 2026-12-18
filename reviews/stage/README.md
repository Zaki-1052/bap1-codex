<!-- reviews/stage/README.md -->
# Rechecking the age comparison

I independently parsed the four original regional DMR files and compared control and mutant means. Of 20,971 common genomic records, 1,019 passed the laboratory cutoff for both forms at both ages. 509 kept the predominant young combination while 278 went from that combination to its opposite.

The [program](verify.py) separately checks the mm10 coding gene intervals against GENCODE vM25 and removes intervals touching either artifact list. It uses the primary analysis's eligibility list for the 20-CpG threshold, then directly queries the original P20 H3K27ac BigWig with exact interval means. The resulting [five groups](quintiles.tsv) reproduce all 1,221 genes and their response counts. I also checked eight randomly chosen genes per fifth against all 32 5mCG and 5hmCG library BigWigs. An inner join of the dyads measured in all libraries gives the original common-CpG count in each of the 40 genes. All 160 stage-by-modification effects agree within 0.000003 percentage points. [Details](cpg_check.tsv) · [Execution log](../../logs/independent_switch.log).

These checks address implementation. They do not validate whether a fitted DMR p-value is adequately calibrated or whether the mutation acts in a specific cell type. See [the model comparison](../../investigations/assay_model/README.md) and [the second acetylation reference](../../investigations/progression/README.md).

To repeat, use `source research/code/activate.sh` then `"$PY" research/reviews/stage/verify.py` from the workspace once the [main analysis](../../investigations/progression/methods.md) has produced its gene tables.
