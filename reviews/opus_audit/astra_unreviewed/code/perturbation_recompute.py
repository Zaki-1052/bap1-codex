# research/reviews/opus_audit/astra_unreviewed/code/perturbation_recompute.py
"""Blind L1 recomputation of perturbation_rna headline numbers from the joint gene table
(results/stages/TRAP_KD/full_exon_joint_gene_effects.tsv.gz). Definitions from CORE_BRD4.md:
- common population: autosomal protein-coding genes, Bap1 baseline count >= 10, all three
  external control CPM >= 1 (baseline columns), complete Sepp covariates and effects.
- independent-context partial correlation of Bap1 LFC with each external LFC, controlling for
  log gene span, log Bap1 baseline, log external baselines, three normal state-transition LFCs
  and three granule specificities. (The pooled-normal TRAP covariate is not in this table, so the
  headline .139/.018 model is out of reach here; the context-only model has README values
  adult Brd4 r = .130 and Brd4 - Etv1 = .106.)
- direction counts: raw Brd4 LFC <= -0.585 -> adult Bap1 sign counts (README 249/455 negative).
- crude enrichment: Brd4 LRT q < .01 and LFC < 0 vs others; Bap1 q < .05 and LFC < 0
  (README matched-strata counts 27/68 vs 429/5,944).
"""
import numpy as np, pandas as pd
R = "/data2/codex/research/investigations/perturbation_rna"
OUT = "/data2/codex/research/reviews/opus_audit/astra_unreviewed/results"
d = pd.read_csv(f"{R}/results/stages/TRAP_KD/full_exon_joint_gene_effects.tsv.gz", sep="\t")
print(d.stage.value_counts().to_dict(), d.biotype.value_counts().head(3).to_dict())
cov = ["P7_diff2_vs_GCP_logFC", "P14_defined_vs_diff2_logFC", "adult_vs_P14_defined_logFC",
       "P7_all_GC_specificity", "P14_all_GC_specificity", "adult_GC_defined_specificity"]
rows = []
for stage, g in d.groupby("stage"):
    auto = g.chrom.isin([f"chr{i}" for i in range(1, 20)])
    pop = g[auto & (g.biotype == "protein_coding") & (g.baseline >= 10) &
            (g[["etv1_baseline", "top1_2b_baseline", "brd4_baseline"]] >= 1).all(1)].dropna(
        subset=["bap1", "etv1", "top1_2b", "brd4"] + cov)
    Z = np.column_stack([np.ones(len(pop)), np.log(pop.length), np.log(pop.baseline),
                         np.log(pop.etv1_baseline), np.log(pop.top1_2b_baseline), np.log(pop.brd4_baseline)]
                        + [pop[c].values for c in cov])
    def resid(y):
        b = np.linalg.lstsq(Z, y, rcond=None)[0]; return y - Z @ b
    rb = resid(pop.bap1.values)
    r = {k: np.corrcoef(rb, resid(pop[k].values))[0, 1] for k in ["brd4", "etv1", "top1_2b"]}
    sel = pop.brd4 <= -0.585
    sig_b = (pop.brd4_q < .01) & (pop.brd4 < 0)
    bap_dn = (pop.q < .05) & (pop.bap1 < 0)
    rows.append(dict(stage=stage, n=len(pop), r_brd4=r["brd4"], r_etv1=r["etv1"], r_top=r["top1_2b"],
                     diff_brd4_etv1=r["brd4"] - r["etv1"],
                     n_brd4_le=int(sel.sum()), bap1_neg=int((pop.bap1[sel] < 0).sum()), bap1_pos=int((pop.bap1[sel] > 0).sum()),
                     bap1_le_m025=int((pop.bap1[sel] <= -.25).sum()), mean_bap1=pop.bap1[sel].mean(), median_bap1=pop.bap1[sel].median(),
                     brd4_loss_sig=int(sig_b.sum()), bap1_down_in_sig=int((sig_b & bap_dn).sum()),
                     background=int((~sig_b).sum()), bap1_down_in_bg=int((~sig_b & bap_dn).sum())))
res = pd.DataFrame(rows)
res.to_csv(f"{OUT}/perturbation_L1.tsv", sep="\t", index=False, float_format="%.4f")
print(res.T.to_string())
