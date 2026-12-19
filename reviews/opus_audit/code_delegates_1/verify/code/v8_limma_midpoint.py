# research/reviews/opus_audit/code_delegates_1/verify/code/v8_limma_midpoint.py
"""Verifier step V8a: write midpoint-share region matrices (per million readable midpoints) in the
column order Ctrl1..6, Mut1..6 for an independent limma run (v8_limma_midpoint.R)."""
import numpy as np, pandas as pd
V = "/data2/codex/work/scratch/opus_audit/code_delegates_1_verify"
lib = pd.read_csv("/data2/codex/research/reviews/opus_audit/code_delegates_1/verify/results/v1_library_stats.tsv", sep="\t")
lib["genotype"] = np.where(lib.public_name.str.contains("Mut"), "mut", "ctrl")
lib = lib.sort_values(["collection_date", "genotype", "public_name"]).reset_index(drop=True)  # v2 column order
names = lib.public_name.str.replace("H2AK119ubLate", "", regex=False).tolist()
order = [f"Ctrl{i}" for i in range(1, 7)] + [f"Mut{i}" for i in range(1, 7)]
meta = pd.DataFrame({"lib": names, "date": lib.collection_date}).set_index("lib").loc[order]
meta.to_csv(f"{V}/limma/meta.tsv", sep="\t")
for st in ["me3late", "me3ctrl", "pcgenes", "quietwin"]:
    x = np.load(f"{V}/v2_counts_{st}.npy") / (lib.n_readable_mid.to_numpy() / 1e6)
    d = pd.DataFrame(x, columns=names)[order]
    d.to_csv(f"{V}/limma/{st}.tsv.gz", sep="\t", index=False)
print(meta)
