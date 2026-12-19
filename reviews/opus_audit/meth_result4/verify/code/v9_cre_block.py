# research/reviews/opus_audit/meth_result4/verify/code/v9_cre_block.py
# Note-level check of R4-7 with LAB binomial calls (autosomal re-BH) from the
# archived BEDs: call rate of features overlapping chr8:30,000,000-43,000,000.
import glob, datetime
import pandas as pd
from statsmodels.stats.multitest import multipletests
print("start", datetime.datetime.utcnow().isoformat(), "UTC")
RES = "/data2/codex/repos/mariner_hi-c/biomodal/downstream/modality/outputs/run-5/outputs_CG/Results"
D = {"genes": "genes.annotation/DMR_20260402_191818", "shores": "cpg_shores.annotation/DMR_20260402_191531",
     "shelves": "cpg_shelves.annotation/DMR_20260402_191227", "promoters": "promoters.annotation/DMR_20260402_192045"}
rows = []
for ctx, d in D.items():
    df = pd.read_csv(glob.glob(f"{RES}/gencode.vM25.mouse.{d}/DMR_mc_control__mutant_*.bed")[0], sep="\t", dtype={"Chromosome": str})
    df = df[df.Chromosome.isin([str(i) for i in range(1, 20)])].copy()
    df["sig"] = multipletests(df.dmr_pvalue, method="fdr_bh")[1] < 0.05
    inb = (df.Chromosome == "8") & (df.End > 30_000_000) & (df.Start < 43_000_000)
    rows.append(dict(context=ctx, n_block=int(inb.sum()), pct_block=round(100 * df.sig[inb].mean(), 1),
                     pct_elsewhere=round(100 * df.sig[~inb].mean(), 1)))
out = pd.DataFrame(rows); print(out.to_string())
out.to_csv("/data2/codex/research/reviews/opus_audit/meth_result4/verify/results/v9_cre_block_lab.tsv", sep="\t", index=False)
print("end", datetime.datetime.utcnow().isoformat(), "UTC")
