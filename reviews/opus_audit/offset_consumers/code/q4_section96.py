# research/reviews/opus_audit/offset_consumers/code/q4_section96.py
"""Q4. Lab early-modality viz_sections/section_96_escaper_histone_vs_rna.R: at the 113 B-compartment
'escaper' H3K27ac peaks, delta = mean(mut track) - mean(ctrl track) over the 401 bp peak (merged SDSC tracks
in HISTONE_BIGWIGS / MECP2_FILES), Spearman with RNA log2FC (one peak per gene, nearest TSS; lines 170-206),
plus the mean delta per mark (panel 96 'gain/loss' reading).
Linear deltas move by (f-1)*mut under a mutant-only factor f. Offset-removed: mut / 2^offset, with offsets
from the autosomal totals of the exact merged files (results/offsets_by_mark.tsv).
Inputs: the section's cached signal table (tables/96_escaper_histone_signal.tsv) and escapers_FINAL.csv.
"""
import numpy as np, pandas as pd
from scipy import stats
from pathlib import Path
from datetime import datetime, timezone
HERE = Path(__file__).resolve().parents[1]
EM = Path("/data2/codex/repos/early-modality")
print("start", datetime.now(timezone.utc).isoformat(), flush=True)
sig = pd.read_csv(EM / "plots/visualizations/tables/96_escaper_histone_signal.tsv", sep="\t")
esc = pd.read_csv(EM / "escapers_FINAL.csv")
rep = pd.read_csv(EM / "plots/visualizations/tables/96_escaper_histone_rna_correlations.tsv", sep="\t").set_index("delta_col")
O = pd.read_csv(HERE / "results/offsets_by_mark.tsv", sep="\t")
FILE = {"H3K27ac": "H3K27acMut", "H3K27me3": "H3K27me3Mut", "H2AK119ub": "H2AK119ubMut", "ATAC": "ATACmut",
        "H3K4me3": "H3K4me3Mut", "H3K36me3": "H3K36me3Mut", "H3K27me1": "H3K27me1Mut", "MeCP2": "MeCP2Mut"}
off = {k: O.loc[O.mark.eq(f"bigwigs/{v}.bw"), "offset_log2"].item() for k, v in FILE.items()}
m = sig.merge(esc[["peak_chrom", "peak_start", "peak_end", "gene_symbol", "peak_dist_to_TSS", "RNA_log2FC_KOvWT"]],
              on=["peak_chrom", "peak_start", "peak_end", "gene_symbol"], how="left")
g = m[m.gene_symbol.notna() & (m.gene_symbol != "") & m.RNA_log2FC_KOvWT.notna()].copy()
g["absd"] = g.peak_dist_to_TSS.abs()
g = g.sort_values(["gene_symbol", "absd"], kind="stable").groupby("gene_symbol", as_index=False).head(1)
rows = []
for mark, o in off.items():
    for scale in ["lab", "depth"]:
        mut = g[f"{mark}_mut"] / (2 ** o if scale == "depth" else 1.0)
        d = mut - g[f"{mark}_ctrl"]
        ok = d.notna()
        r = stats.spearmanr(g.RNA_log2FC_KOvWT[ok], d[ok])
        allmut = sig[f"{mark}_mut"] / (2 ** o if scale == "depth" else 1.0)
        alld = allmut - sig[f"{mark}_ctrl"]
        rows.append(dict(mark=mark, scale=scale, offset=o, n_genes=int(ok.sum()), spearman_rho=r.statistic, p=r.pvalue,
                         reported_rho=rep.loc[f"{mark}_delta", "rho"], n_peaks=len(sig),
                         peaks_delta_pos=int((alld > 0).sum()), peaks_delta_neg=int((alld < 0).sum()),
                         mean_delta=float(alld.mean()), median_log2_ratio=float(np.median(np.log2((allmut + .01) / (sig[f"{mark}_ctrl"] + .01))))))
R = pd.DataFrame(rows)
R.to_csv(HERE / "results/q4_section96.tsv", sep="\t", index=False, float_format="%.5g")
print(R.to_string(), flush=True)
print("end", datetime.now(timezone.utc).isoformat(), flush=True)
