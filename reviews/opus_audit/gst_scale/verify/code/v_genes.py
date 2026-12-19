# research/reviews/opus_audit/gst_scale/verify/code/v_genes.py
"""Build the section 65e gene-body set independently: run-5 gene-body DMR table (gencode vM25), one row per
gene with the smallest q value (as dedup_by_gene in _shared_config.R), autosomes chr1-19.
Coordinates kept exactly as in the DMR BED (treated as BED half-open for bigWig sums and samtools bedcov).
Output: scratch genes.bed (chr, start, end, gene, meth_status)."""
from pathlib import Path
import numpy as np, pandas as pd
DMR = ("/data2/codex/repos/mariner_hi-c/biomodal/downstream/modality/outputs/run-5/outputs_CG/Results/"
       "gencode.vM25.mouse.genes.annotation/DMR_20260402_191818/DMR_mc_control__mutant_20260402_191818.bed")
SCR = Path("/data2/codex/work/scratch/opus_audit/gst_scale_verify")
d = pd.read_csv(DMR, sep="\t")
print(d.columns.tolist()[:14], len(d))
d.columns = ["chr", "start", "end", "nctx", "cov", "m1", "m2", "fc", "mod_difference", "stat", "p", "q", "annot", "gene"] + list(d.columns[14:])
d["chr"] = d.chr.astype(str).str.replace("^chr", "", regex=True).radd("chr")
d = d.sort_values(["q"], kind="stable").drop_duplicates("gene")
d = d[d.chr.isin([f"chr{i}" for i in range(1, 20)])]
d["meth_status"] = np.where(d.q < 0.05, np.where(d.mod_difference > 0, "hyper", "hypo"), "ns")
d = d.sort_values(["chr", "start"])
print("genes", len(d), d.meth_status.value_counts().to_dict(), "length median", int((d.end - d.start).median()))
d[["chr", "start", "end", "gene", "meth_status"]].to_csv(SCR / "genes.bed", sep="\t", header=False, index=False)
