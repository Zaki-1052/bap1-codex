# research/reviews/opus_audit/astra_unreviewed/code/perturbation_brd4_population.py
"""Second attempt (run 19:52:00Z) at the Brd4-panel direction counts and crude enrichment, after the
first attempt showed that the 455 and 68 come from a Brd4-only population, not the 7,750-gene
three-perturbation population. Population guess written before computing: autosomal
protein-coding genes with Bap1 baseline >= 10 and an estimate, and Brd4 control CPM >= 1 with an
estimate (raw exon edgeR LRT; public_de/brd4_effects.tsv.gz). Bap1 adult exon-compatible effects
are taken from the joint table's 'adult' stage where available, else from results/bap1_effects.
"""
import numpy as np, pandas as pd
R = "/data2/codex/research/investigations/perturbation_rna"
OUT = "/data2/codex/research/reviews/opus_audit/astra_unreviewed/results"
b4 = pd.read_csv(f"{R}/results/public_de/brd4_effects.tsv.gz", sep="\t")
b4["gid"] = b4.gene_id.str.replace(r"\.\d+$", "", regex=True)
bp = pd.read_csv(f"{R}/results/bap1_effects.tsv.gz", sep="\t")
jt = pd.read_csv(f"{R}/results/stages/TRAP_KD/full_exon_joint_gene_effects.tsv.gz", sep="\t")
# which Bap1 source does bap1_effects correspond to?
for st in ["adult", "adult_salmon"]:
    m = jt[jt.stage == st][["gid", "bap1"]].merge(bp[bp.stage == "adult"][["gid", "bap1"]], on="gid", suffixes=("_jt", "_bp"))
    print(st, "max |diff| vs bap1_effects adult:", np.nanmax(np.abs(m.bap1_jt - m.bap1_bp)), "n", len(m))
rows = []
for st in ["adult", "p12"]:
    b = bp[(bp.stage == st) & bp.chrom.isin([f"chr{i}" for i in range(1, 20)]) & (bp.biotype == "protein_coding") & (bp.baseline >= 10)].dropna(subset=["bap1", "q"])
    m = b.merge(b4[b4.control_CPM >= 1][["gid", "logFC", "FDR"]], on="gid")
    loss = m.logFC <= -0.585; gain = m.logFC >= 0.585
    sel = (m.FDR < .01) & (m.logFC < 0)
    dn = (m.q < .05) & (m.bap1 < 0)
    rows.append(dict(stage=st, population=len(m), n_loss=int(loss.sum()), loss_bap1_neg=int((m.bap1[loss] < 0).sum()),
                     loss_mean=m.bap1[loss].mean(), loss_median=m.bap1[loss].median(), n_gain=int(gain.sum()),
                     gain_mean=m.bap1[gain].mean(), fdr01_loss=int(sel.sum()), fdr01_loss_bap1_down=int((sel & dn).sum()),
                     background=int((~sel & ~((m.FDR < .01) & (m.logFC > 0))).sum()),
                     background_bap1_down=int((~sel & ~((m.FDR < .01) & (m.logFC > 0)) & dn).sum())))
res = pd.DataFrame(rows)
res.to_csv(f"{OUT}/perturbation_brd4_population.tsv", sep="\t", index=False, float_format="%.4f")
print(res.T.to_string())
