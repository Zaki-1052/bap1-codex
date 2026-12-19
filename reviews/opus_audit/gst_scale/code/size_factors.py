# research/reviews/opus_audit/gst_scale/code/size_factors.py
"""Per-library size factors for the adult GST DiffBind windows under alternative scales; exports DESeq2 inputs.

Libraries: the 14 that reproduce MeCP2_annotated.txt (250724 x4, 250917 x10; diffbind_provenance.py), plus the
260404 adult pair, P12 (260404) and P13 (260226) for held-out comparisons.
Scales (size factor s_i; counts / s_i is the normalized signal; all scaled to geometric mean 1 within a run):
  diffbind_full   MAPQ>=15 records / 2, genome-wide (DiffBind 3.16 default 'full library')
  aut_q15         MAPQ>=15 autosomal proper fragments (removes chrM, chrX, non-proper reads)
  share_q30u      MAPQ>=30 unique autosomal fragments (Opus share scale)
  background      MAPQ>=15 autosomal fragments outside every window (aut_q15 - reads in windows)
  rle_peaks       DESeq2 median-of-ratios on window counts (computed in R)
  percentile      lab track scale: bam_mapped x nf (rnorm = RPKM / nf; RPKM uses mapped reads)
Output: work/scratch/.../deseq_counts_<set>.tsv.gz, results/size_factors.tsv
"""
from pathlib import Path
import numpy as np, pandas as pd

RES = Path(__file__).resolve().parents[1] / "results"
SCR = Path("/data2/codex/work/scratch/opus_audit/gst_scale")
lib = pd.read_csv(RES / "lib_table.tsv", sep="\t", dtype={"batch": str}).set_index("track")
nf = pd.read_csv(RES / "percentile_factors.tsv", sep="\t").set_index("track").nf_obs
C = pd.read_parquet(SCR / "peak_counts_q15.parquet").set_index("peak_id")

lib["in_windows_q15"] = C.sum(axis=0).reindex(lib.index)
lib["sf_diffbind_full"] = lib.diffbind_libsize
lib["sf_aut_q15"] = lib.frag_q15
lib["sf_share_q30u"] = lib.frag_q30u
lib["sf_background"] = lib.frag_q15 - lib.in_windows_q15
lib["sf_percentile"] = lib.bam_mapped * nf.reindex(lib.index)
lib["frip_q15"] = lib.in_windows_q15 / lib.frag_q15
out = lib[["stage", "batch", "genotype", "replicate", "in_windows_q15", "frip_q15"] + [c for c in lib.columns if c.startswith("sf_")]]
out.to_csv(RES / "size_factors.tsv", sep="\t")

sets = {
    "fall2025": lib[(lib.stage == "adult") & lib.batch.isin(["250724", "250917"])].index,
    "b250917": lib[(lib.stage == "adult") & (lib.batch == "250917")].index,
}
for name, tr in sets.items():
    M = C[list(tr)]
    M.to_csv(SCR / f"deseq_counts_{name}.tsv.gz", sep="\t", compression="gzip")
    out.loc[tr].to_csv(SCR / f"deseq_coldata_{name}.tsv", sep="\t")
    print(name, M.shape, flush=True)

# within-batch log2 mutant/control offset of each scale relative to diffbind_full
rows = []
for (stage, batch), s in out.groupby(["stage", "batch"]):
    if set(s.genotype) != {"ctrl", "mut"}:
        continue
    for col in [c for c in out.columns if c.startswith("sf_")] + ["frip_q15"]:
        rel = np.log2(s[col] / s.sf_diffbind_full) if col.startswith("sf_") else np.log2(s[col])
        rows.append(dict(stage=stage, batch=batch, scale=col, n_ctrl=int((s.genotype == "ctrl").sum()),
                         n_mut=int((s.genotype == "mut").sum()),
                         mean_log2_mut_minus_ctrl=float(rel[s.genotype == "mut"].mean() - rel[s.genotype == "ctrl"].mean())))
R = pd.DataFrame(rows)
R.to_csv(RES / "size_factor_offsets.tsv", sep="\t", index=False)
pd.set_option("display.width", 200)
print(out.round(4).to_string())
print(R.pivot_table(index="scale", columns=["stage", "batch"], values="mean_log2_mut_minus_ctrl").round(3).to_string())
