# research/reviews/opus_audit/genotype_sweep_chromatin/fastq_compare.py
"""260812 libraries (only three were processed before /data/fastq was emptied at 20:01:35 UTC):
no same-mark partner exists within 260812 for any of them, so compare each with the adult
cohort of the same mark (public realigned parquets: H2AK119ub 6v6, H3K27ac 5v5, H3K27me3 4v4;
same lab index and counting rules, collapsed fragments) and with the P12 lab BAMs. Descriptive:
tissue and age of 260812 are unrecorded and the count source differs."""
from pathlib import Path
import pandas as pd
from scipy.stats.contingency import odds_ratio
OUT = Path(__file__).resolve().parent
f = pd.read_csv(OUT / "fastq_counts.tsv", sep="\t")
d = pd.read_csv(OUT / "genotype_chromatin_full.tsv", sep="\t")
rows = []
for r in f.itertuples():
    mark = r.library.split("_")[0]
    for refname, sel in [("adult_ctrl", (d["mark"] == mark) & (d.stage == "adult") & (d.label == "ctrl") & ~d.excluded_from_reference),
                         ("adult_mut", (d["mark"] == mark) & (d.stage == "adult") & (d.label == "mut") & ~d.excluded_from_reference),
                         ("P12_ctrl", (d["mark"] == mark) & (d.stage == "P12") & (d.label == "ctrl")),
                         ("P12_mut", (d["mark"] == mark) & (d.stage == "P12") & (d.label == "mut"))]:
        ref = d[sel]
        if not len(ref):
            continue
        for fl, cols in [("A", ["Ldist", "prom", "R"]), ("B", ["Ldist", "R"])]:
            k, n = r.col_core, sum(getattr(r, f"col_{c}") for c in cols)
            K, N = int(ref.core.sum()), int(sum(ref[c].sum() for c in cols))
            o = odds_ratio([[int(k), int(n)], [K, N]])
            lo, hi = o.confidence_interval(0.95)
            rows.append({"library": r.library, "reference": refname, "n_ref": len(ref), "flank": fl, "core": k,
                         "flank_n": n, "ref_core": K, "ref_flank": N, "odds_ratio": (k / n) / (K / N), "lo": lo, "hi": hi})
df = pd.DataFrame(rows)
df.to_csv(OUT / "fastq_compare.tsv", sep="\t", index=False, float_format="%.4g")
pd.set_option("display.width", 200)
print(f[["library", "total_pairs", "cre_pairs", "cre_per_10M", "flowcell_lane", "col_core", "col_Ldist", "col_prom",
         "col_R", "col_chrY", "chrY_per_flank"]].to_string(index=False, float_format=lambda x: f"{x:.3g}"))
print(df.to_string(index=False, float_format=lambda x: f"{x:.3g}"))
