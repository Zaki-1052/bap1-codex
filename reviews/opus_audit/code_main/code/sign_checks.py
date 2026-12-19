# research/reviews/opus_audit/code_main/code/sign_checks.py
"""Direction of imported quantities used by the map_* scripts.
1. PC1 table: is adult_change == adult_mut - adult_ctrl (and P13_change == P13_mut - P13_ctrl)?
2. Adult RNA table (salmon_adult_adjusted_genes.tsv): log2FoldChange sign for genes with a known
   direction in Astra's record (Eomes down, Dnmt1 up; investigations/rna/REPORT.md).
3. Red-team scripts that read temporal_order outputs: do they use P12 or ctrl_dev columns?"""
import re
import numpy as np, pandas as pd
pc = pd.read_parquet("/data2/codex/work/retained/contacts/pc1_bins.parquet", columns=["adult_ctrl", "adult_mut", "adult_change", "P13_ctrl", "P13_mut", "P13_change"])
for s in ["adult", "P13"]:
    d = pc[f"{s}_change"] - (pc[f"{s}_mut"] - pc[f"{s}_ctrl"])
    print(f"1. {s}_change - ({s}_mut - {s}_ctrl): max abs {float(np.nanmax(np.abs(d))):.3g}; corr with (ctrl - mut) {np.corrcoef(pc[f'{s}_change'], pc[f'{s}_ctrl'] - pc[f'{s}_mut'])[0, 1]:.3f}")
G = pd.read_csv("/data2/codex/research/investigations/rna/tables/salmon_adult_adjusted_genes.tsv", sep="\t")
name_col = [c for c in G.columns if c.lower() in ("gene_name", "gene_symbol", "symbol", "name", "gene")]
print("2. RNA columns:", list(G.columns)[:14])
nc = name_col[0]
print(G[G[nc].isin(["Eomes", "Dnmt1", "Bap1"])][[nc, "log2FoldChange", "padj"]].to_string(index=False))
for f in ["/data2/codex/research/reviews/opus_redteam/code/count_all.py", "/data2/codex/research/reviews/opus_redteam/code/claim2_activity.py"]:
    txt = open(f).read()
    hits = sorted(set(re.findall(r"p12_\w+|ctrl_dev_\w+|adult_ub\b|adult_ac\b|ctrl_adult_\w+|base_ok", txt)))
    print("3.", f.split("/")[-1], "columns referenced:", hits)
