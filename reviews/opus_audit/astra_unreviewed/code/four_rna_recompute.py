# research/reviews/opus_audit/astra_unreviewed/code/four_rna_recompute.py
"""Blind recomputation of the four-group RNA contrast (-0.126) from salmon normalized counts.
Definition (four_dna/methods.md): score each RNA library with log2(normalized count + 0.5) per
gene, weighted mean over genes in each arm with the gene-panel original weights; regress the
library scores on genotype plus age/sex/collection strata. Adult outcome libraries are 3,5,6,7
per genotype (1,2,4 supplied the control RNA baseline used in the weights). P11/P12 uses all 10.
"""
import numpy as np, pandas as pd, statsmodels.api as sm
R = "/data2/codex/research/investigations"
OUT = "/data2/codex/research/reviews/opus_audit/astra_unreviewed/results"
meta = pd.read_csv(f"{R}/rna/tables/public_rnaseq_biology.tsv", sep="\t")
cnt = pd.read_csv(f"{R}/rna/tables/salmon_joint_unadjusted_normalized_counts.tsv", sep="\t").set_index("gene_id")
keys = pd.read_csv(f"{R}/polycomb/results/methyl_keys_genes.tsv", sep="\t")
w = pd.read_parquet(f"{R}/four_dna/results/genes_original_weights.parquet")
w = w[(w.train == 1) & (w.policy == "all")].merge(keys[["landmark", "id10", "gene"]], on="landmark")
missing = (~w.id10.isin(cnt.index)).sum()
print("genes", len(w), "missing from count table", missing)
w = w[w.id10.isin(cnt.index)]
ARMS = ["lowM_lowK", "lowM_highK", "highM_lowK", "highM_highK"]
L = np.log2(cnt.loc[w.id10].values + 0.5)  # genes x libraries
scores = {}
for arm in ARMS:
    ww = w[arm].values / w[arm].values.sum()
    scores[arm] = ww @ L
S = pd.DataFrame(scores, index=cnt.columns)
S["discordant"] = S.lowM_highK - S.highM_lowK
S["concordant"] = S.highM_highK - S.lowM_lowK
meta["idx"] = meta.public_name.str.extract(r"(\d+)$").astype(int)
meta["stratum"] = meta.age_days.astype(str) + meta.sex + meta.collection_date
meta = meta.set_index("accession").loc[S.index]
def fit(sub, col):
    X = pd.get_dummies(sub.stratum, drop_first=True).astype(float)
    X.insert(0, "mut", (sub.condition == "mut").astype(float))
    X = sm.add_constant(X)
    m = sm.OLS(S.loc[sub.index, col], X).fit()
    lo, hi = m.conf_int().loc["mut"]
    return m.params["mut"], lo, hi, m.df_resid
rows = []
sets = {"adult_held_3567": meta[(meta.stage == "adult") & meta.idx.isin([3, 5, 6, 7])],
        "adult_all_7": meta[meta.stage == "adult"],
        "adult_training_124": meta[(meta.stage == "adult") & meta.idx.isin([1, 2, 4])],
        "P11_P12_all": meta[meta.stage == "p12"]}
for name, sub in sets.items():
    for col in ARMS + ["discordant", "concordant"]:
        b, lo, hi, df = fit(sub, col)
        rows.append(dict(set=name, contrast=col, estimate=b, lo=lo, hi=hi, df=df, n=len(sub)))
res = pd.DataFrame(rows)
res.to_csv(f"{OUT}/four_rna_L1.tsv", sep="\t", index=False, float_format="%.5f")
print(res.round(4).to_string())
a = res[(res.set == "adult_held_3567") & (res.contrast == "discordant")].estimate.item()
p = res[(res.set == "P11_P12_all") & (res.contrast == "discordant")].estimate.item()
print("adult held minus early (discordant):", round(a - p, 4))
