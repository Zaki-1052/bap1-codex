# research/reviews/opus_audit/meth_result5/verify/code/verify_pairs.py
"""Per-pair (sex x batch matched pool) Active vs Repressed mean 5mC change,
with this verifier's own state labels, for MR5-2.
Gene bodies: Astra's adult count release (counts / total C per pool).
Promoters: run-5 modality per-sample regional fractions (Extract_..._190513).
Usage: python verify_pairs.py <verify results dir>
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

RES = Path(sys.argv[1])
ROOT = Path("/data2/codex")
PAIRS = ["F", "M", "F-B2", "M-B2"]
EX = ROOT / ("repos/mariner_hi-c/biomodal/downstream/modality/outputs/run-5/outputs_CG/Results/"
             "gencode.vM25.mouse.promoters.annotation/Extract_20260402_190513/Extract_mc_regional-frac_20260402_190513.tsv.gz")
gs = pd.read_csv(RES / "gene_states_reimplemented.tsv", sep="\t")
cnt = pd.read_csv(ROOT / "research/investigations/counts/results/adult_genes_records.tsv.gz", sep="\t")
j = gs.merge(cnt, left_on=["chr", "start", "end", "gene"], right_on=["chrom", "start", "end", "name"])
print("gene bodies joined:", len(j), "of", len(gs))
for s in ("Active_Promoter", "Repressed_Promoter"):
    t = j[j.state == s]
    v = [100 * (t[f"evoC-Bap1-mut-{p}_mc"] / t[f"evoC-Bap1-mut-{p}_total_c"]
                - t[f"evoC-Bap1-ctrl-{p}_mc"] / t[f"evoC-Bap1-ctrl-{p}_total_c"]).mean() for p in PAIRS]
    print(f"gene body {s} n={len(t)} per-pair mean d5mC pp:", np.round(v, 2))
# promoter states: rebuild from the promoter DMR file the same way as verify.py
sys.path.insert(0, str(Path(__file__).parent))
pr = pd.read_csv(ROOT / ("repos/mariner_hi-c/biomodal/downstream/modality/outputs/run-5/outputs_CG/Results/"
                 "gencode.vM25.mouse.promoters.annotation/DMR_20260402_192045/DMR_mc_control__mutant_20260402_192045.bed"), sep="\t")
ps = pd.read_csv(RES / "promoter_states_reimplemented.tsv", sep="\t")
ex = pd.read_csv(EX, sep="\t")
ex["chr"] = "chr" + ex["Chromosome"].astype(str)
ex = ex.drop_duplicates(["chr", "Start", "End"])
k = ps.merge(ex, left_on=["chr", "start", "end"], right_on=["chr", "Start", "End"])
print("promoters joined:", len(k), "of", len(ps))
for s in ("Active_Promoter", "Repressed_Promoter"):
    t = k[k.state == s]
    v = []
    for p in PAIRS:
        c, m = t[f"evoC-Bap1-ctrl-{p}_num_mc_region_frac"], t[f"evoC-Bap1-mut-{p}_num_mc_region_frac"]
        ok = c.notna() & m.notna()
        v.append(100 * (m[ok] - c[ok]).mean())
    print(f"promoter {s} n={len(t)} per-pair mean d5mC pp:", np.round(v, 2))
