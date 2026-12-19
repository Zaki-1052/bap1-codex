# research/reviews/opus_audit/meth_result4/code/crosscheck.py
"""Cross-checks: (1) gene-body pool models here vs Astra's independent run on the same exact counts
(investigations/counts/results/genes_sex_batch_models.tsv.gz); (2) CpG coverage inside tested CGIs and
TSS regions; (3) share of all calls in gene bodies + shores + shelves under each model."""
from pathlib import Path
import numpy as np, pandas as pd
HERE = Path(__file__).resolve().parent.parent; RES = HERE / "results"
pm = pd.read_csv(RES / "pool_models.tsv.gz", sep="\t")
a = pd.read_csv("/data2/codex/research/investigations/counts/results/genes_sex_batch_models.tsv.gz", sep="\t")
mine = pm[(pm.context == "genes") & (pm.chrom_class == "auto")]
rows = []
for m in ["mc", "hmc", "modc"]:
    for meth in ["edgeR", "asin", "percent"]:
        x = mine[(mine.mark == m) & (mine.method == meth)].reset_index(drop=True)
        y = a[(a.mark == m) & (a.method == meth)].sort_values("source_idx").reset_index(drop=True)
        ok = len(x) == len(y)
        rows.append(dict(mark=m, method=meth, n_here=len(x), n_astra=len(y),
                         delta_max_abs_diff=float(np.max(np.abs(x.delta_pp.to_numpy() - y.delta.to_numpy()))) if ok else np.nan,
                         calls_here=int((x.q < .05).sum()), calls_astra=int((y.q < .05).sum()),
                         call_disagreements=int(((x.q < .05).to_numpy() != (y.q < .05).to_numpy()).sum()) if ok else np.nan))
cc = pd.DataFrame(rows); cc.to_csv(RES / "crosscheck_astra_genes.tsv", sep="\t", index=False); print(cc.to_string())
u = pd.read_csv(RES / "annotated_vs_tested.tsv.gz", sep="\t")
cov = u.groupby(["context", "tested"]).agg(ref=("ref_cpgs", "sum"), used=("used_cpgs", "sum"), n=("ref_cpgs", "size")).reset_index()
cov["used_pct"] = 100 * cov.used / cov.ref
cov.to_csv(RES / "cpg_use_by_context.tsv", sep="\t", index=False, float_format="%.4g"); print(cov.to_string())
s = pd.read_csv(RES / "context_summary.tsv", sep="\t").set_index("context")
three = ["genes", "shores", "shelves"]
sh = []
for m in ["mc", "hmc"]:
    for col in [f"lab_{m}_sig_allchrom", f"lab_{m}_sig_auto", f"edgeR_{m}_sig_auto", f"asin_{m}_sig_auto"]:
        sh.append(dict(mark=m, count=col, total=int(s[col].sum()), genes_shores_shelves=int(s.loc[three, col].sum()),
                       share_pct=100 * s.loc[three, col].sum() / s[col].sum()))
sh = pd.DataFrame(sh); sh.to_csv(RES / "three_context_share.tsv", sep="\t", index=False, float_format="%.4g"); print(sh.to_string())
