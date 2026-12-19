# research/reviews/opus_audit/astra_unreviewed/code/perturbation_variant.py
"""Post hoc (run 19:56:34Z): after seeing my context-model Brd4 r = .136 vs the study's .1304, try two
baseline transforms (log2(x+1), and dropping each external baseline in turn) to locate the
specification difference. Exploratory; recorded for transparency."""
import numpy as np, pandas as pd
R = "/data2/codex/research/investigations/perturbation_rna"
d = pd.read_csv(f"{R}/results/stages/TRAP_KD/full_exon_joint_gene_effects.tsv.gz", sep="\t")
cov = ["P7_diff2_vs_GCP_logFC", "P14_defined_vs_diff2_logFC", "adult_vs_P14_defined_logFC",
       "P7_all_GC_specificity", "P14_all_GC_specificity", "adult_GC_defined_specificity"]
g = d[d.stage == "adult"].dropna(subset=["bap1", "etv1", "top1_2b", "brd4"] + cov)
def pc(Zcols):
    Z = np.column_stack([np.ones(len(g))] + Zcols + [g[c].values for c in cov])
    r = lambda y: y - Z @ np.linalg.lstsq(Z, y, rcond=None)[0]
    rb = r(g.bap1.values)
    return {k: round(np.corrcoef(rb, r(g[k].values))[0, 1], 4) for k in ["brd4", "etv1", "top1_2b"]}
L = lambda x: np.log(x); L2 = lambda x: np.log2(x + 1)
print("n", len(g))
print("ln all", pc([L(g.length), L(g.baseline), L(g.etv1_baseline), L(g.top1_2b_baseline), L(g.brd4_baseline)]))
print("log2(x+1) baselines", pc([L(g.length), L2(g.baseline), L2(g.etv1_baseline), L2(g.top1_2b_baseline), L2(g.brd4_baseline)]))
print("no top1 baseline", pc([L(g.length), L(g.baseline), L(g.etv1_baseline), L(g.brd4_baseline)]))
print("no brd4 baseline", pc([L(g.length), L(g.baseline), L(g.etv1_baseline), L(g.top1_2b_baseline)]))
print("no etv1/top baselines (FANS shared?)", pc([L(g.length), L(g.baseline), L(g.brd4_baseline)]))
