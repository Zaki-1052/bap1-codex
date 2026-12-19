# research/reviews/opus_audit/meth_result4/code/untested.py
"""Why are annotated features absent from the tested DMR tables? (autosomes)

For every annotated feature (archived mm10 annotation BEDs used by modality) count the reference
CpGs (Astra's CG grid, work/retained/cg) and the CpGs passing the depth rule (mean over 8 pools of
modC + C >= 10, which reproduces the tested num_contexts). Compares tested and untested features.
"""
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent.parent
RES = HERE / "results"
ANNOT = Path("/data2/codex/repos/mariner_hi-c/biomodal/downstream/modality/mm10")
FILES = {"genes": "genes", "promoters": "promoters", "tss": "tss_region", "cgi": "cpg_islands",
         "shores": "cpg_shores", "shelves": "cpg_shelves"}
AUTO = [str(i) for i in range(1, 20)]
ann = {c: pd.read_csv(ANNOT / f"gencode.vM25.mouse.{f}.annotation.bed.gz", sep="\t", dtype={"Chromosome": str})
       for c, f in FILES.items()}
tested = {c: pd.read_csv(RES / f"counts_{c}.tsv.gz", sep="\t", dtype={"Chromosome": str}, usecols=["Chromosome", "Start", "End"])
          for c in FILES}
rows = []
for chrom in AUTO:
    with np.load(f"/data2/codex/work/retained/quant/adult/chr{chrom}.npz") as h:
        raw = h["raw"]
    with np.load(f"/data2/codex/work/retained/cg/chr{chrom}.npz") as h:
        pos = h["pos"]
    depth = (raw[:, :, 2] + raw[:, :, 3]).mean(axis=1)
    use = depth >= 10
    cum_all = np.concatenate([[0], np.cumsum(np.ones(len(pos), int))])
    cum_use = np.concatenate([[0], np.cumsum(use.astype(int))])
    cum_dep = np.concatenate([[0], np.cumsum(depth)])
    for c, a in ann.items():
        s = a[a.Chromosome.eq(chrom)].copy()
        i = np.searchsorted(pos, s.Start.to_numpy()); j = np.searchsorted(pos, s.End.to_numpy())
        s["ref_cpgs"] = cum_all[j] - cum_all[i]
        s["used_cpgs"] = cum_use[j] - cum_use[i]
        s["mean_depth_all_cpgs"] = np.divide(cum_dep[j] - cum_dep[i], s.ref_cpgs, out=np.full(len(s), np.nan), where=s.ref_cpgs > 0)
        key = set(map(tuple, tested[c][tested[c].Chromosome.eq(chrom)][["Start", "End"]].to_numpy()))
        s["tested"] = [(x, y) in key for x, y in zip(s.Start, s.End)]
        s["context"] = c
        rows.append(s[["context", "Chromosome", "Start", "End", "ref_cpgs", "used_cpgs", "mean_depth_all_cpgs", "tested"]])
d = pd.concat(rows, ignore_index=True)
d.to_csv(RES / "annotated_vs_tested.tsv.gz", sep="\t", index=False, float_format="%.4g")
summ = d.groupby(["context", "tested"]).agg(n=("ref_cpgs", "size"), median_ref_cpgs=("ref_cpgs", "median"),
                                            median_used_cpgs=("used_cpgs", "median"), zero_used=("used_cpgs", lambda x: int((x == 0).sum())),
                                            median_depth=("mean_depth_all_cpgs", "median")).reset_index()
summ.to_csv(RES / "annotated_vs_tested_summary.tsv", sep="\t", index=False, float_format="%.4g")
print(summ.to_string())
# Is "tested" exactly "at least one used CpG"?
print(pd.crosstab([d.context, d.tested], d.used_cpgs > 0))
