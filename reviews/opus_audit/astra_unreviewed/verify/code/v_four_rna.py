# research/reviews/opus_audit/astra_unreviewed/verify/code/v_four_rna.py
"""Verifier's recomputation of the four-group discordant RNA contrast (-0.225 adult held,
-0.099 P11/P12, difference -0.126).

Differences from the auditor's route: gene weights taken from polycomb/results/methyl_keys_genes.tsv
(the original weight columns written by the polycomb analysis), not from four_dna's
genes_original_weights.parquet; the genotype coefficient is solved with numpy least squares on a
hand-built design (genotype + age/sex/collection strata); the adult value is also given as a plain
mean of within-stratum pair differences. Also checks that the RNA libraries used for gene_control in
the weight fit (polycomb/code/methyl_disjoint.py: vals[:,[0,1,3]] with LIBS = Ctrl1..7, Mut1..7)
are disjoint from the held outcome libraries (window_rna_test.HELD = [2,4,5,6,9,11,12,13]).
"""
import numpy as np, pandas as pd

R = "/data2/codex/research/investigations"
OUT = "/data2/codex/research/reviews/opus_audit/astra_unreviewed/verify/results"
ARMS = ["lowM_lowK", "lowM_highK", "highM_lowK", "highM_highK"]

LIBS = [f"RNAseqLate{gt}{r}" for gt in ("Ctrl", "Mut") for r in range(1, 8)]
gene_control_libs = {LIBS[i] for i in (0, 1, 3)}
held_libs = {LIBS[i] for i in (2, 4, 5, 6, 9, 11, 12, 13)}
print("gene_control libraries:", sorted(gene_control_libs))
print("held outcome libraries:", sorted(held_libs))
print("overlap:", gene_control_libs & held_libs)

meta = pd.read_csv(f"{R}/rna/tables/public_rnaseq_biology.tsv", sep="\t").set_index("public_name")
cnt = pd.read_csv(f"{R}/rna/tables/salmon_joint_unadjusted_normalized_counts.tsv", sep="\t").set_index("gene_id")
keys = pd.read_csv(f"{R}/polycomb/results/methyl_keys_genes.tsv", sep="\t")
keys = keys[keys.in_760 == 1]
print("genes in panel:", len(keys), "; unique id10:", keys.id10.nunique(), "; missing in counts:", (~keys.id10.isin(cnt.index)).sum())
L = np.log2(cnt.loc[keys.id10, meta.accession].values + 0.5)  # genes x libraries (public_name order)
lib_scores = {}
for arm in ARMS:
    w = keys[arm].values
    lib_scores[arm] = (w / w.sum()) @ L
S = pd.DataFrame(lib_scores, index=meta.index)
S["discordant"] = S.lowM_highK - S.highM_lowK
S["concordant"] = S.highM_highK - S.lowM_lowK

# compare with four_dna gene weights (train 1, policy all)
g4 = pd.read_parquet(f"{R}/four_dna/results/genes_original_weights.parquet")
g4 = g4[(g4.train == 1) & (g4.policy == "all")].set_index("landmark").loc[keys.landmark]
print("max |polycomb keys weight - four_dna genes_original weight|:",
      max(np.max(np.abs(g4[a].values - keys[a].values)) for a in ARMS))


def coef(names, col):
    sub = meta.loc[names]
    strata = (sub.age_days.astype(str) + sub.sex + sub.collection_date).values
    levels = sorted(set(strata))
    X = np.column_stack([(sub.condition == "mut").astype(float).values] +
                        [(strata == lv).astype(float) for lv in levels])
    y = S.loc[names, col].values
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    df = len(y) - np.linalg.matrix_rank(X)
    return beta[0], df


rows = []
held = [f"RNAseqLate{g}{i}" for g in ("Ctrl", "Mut") for i in (3, 5, 6, 7)]
early = [n for n in meta.index if n.startswith("RNAseqEarly")]
for col in ARMS + ["discordant", "concordant"]:
    a, dfa = coef(held, col)
    e, dfe = coef(early, col)
    pair = np.mean([S.loc[f"RNAseqLateMut{i}", col] - S.loc[f"RNAseqLateCtrl{i}", col] for i in (3, 5, 6, 7)])
    rows.append(dict(contrast=col, adult_held=a, adult_df=dfa, adult_pair_mean=pair, P11_P12=e, early_df=dfe, adult_minus_early=a - e))
res = pd.DataFrame(rows)
res.to_csv(f"{OUT}/four_rna_check.tsv", sep="\t", index=False)
print(res.round(5).to_string())
