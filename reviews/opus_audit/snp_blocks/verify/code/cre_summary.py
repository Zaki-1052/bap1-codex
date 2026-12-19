# research/reviews/opus_audit/snp_blocks/verify/code/cre_summary.py
"""Normalise the verifier's Cre recount (results/cre_recount.tsv) per M autosomal, per M unmapped and per 1,000 chrY reads,
and compare with the auditor's counts. Usage: python cre_summary.py  (run from the verify folder)"""
import pandas as pd
C = pd.read_csv("results/cre_recount.tsv", sep="\t").set_index("lib")
C["per_M_autosomal"] = C.cre_unmapped / C.autosomal_mapped * 1e6
C["per_M_unmapped"] = C.cre_unmapped / C.unmapped_records * 1e6
C["per_k_chrY"] = C.cre_unmapped / C.chrY_mapped * 1e3
oth = [f"ATACmut{i}" for i in range(2, 7)]
print(C.round(4).to_string())
for col in ["per_M_autosomal", "per_M_unmapped", "per_k_chrY"]:
    print(f"{col}: ATACmut1 {C.loc['ATACmut1', col]:.3f}; ATACmut2-6 median {C.loc[oth, col].median():.3f} range {C.loc[oth, col].min():.3f}-{C.loc[oth, col].max():.3f}; ratio to median {C.loc['ATACmut1', col] / C.loc[oth, col].median():.3f}")
A = pd.read_csv("/data2/codex/research/reviews/opus_audit/snp_blocks/results/flox_cre_atac.tsv", sep="\t").set_index("lib")
print("auditor cre_reads vs verifier:", {l: (int(A.loc[l, 'cre_reads']), int(C.loc[l, 'cre_unmapped'])) for l in C.index})
C.to_csv("results/cre_recount_normalised.tsv", sep="\t", float_format="%.5g")
