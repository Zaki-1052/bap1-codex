# research/reviews/opus_audit/gst_scale/code/diffbind_provenance.py
"""Which libraries produced MeCP2_annotated.txt (202,650 adult GST DiffBind windows, Feb 2026)?

Recounted fragments (MAPQ>=15, duplicates kept) per 401 bp window are normalized as DiffBind 3.16 does with
its defaults (DESeq2, normalize=lib, library=full): count / (libsize / mean libsize), libsize = MAPQ>=15
records / 2. Conc_<group> = log2(mean normalized count in group). Compared with the file's Conc_ctrl and
Conc_mut for candidate library sets. Also compares the file's Fold with the unshrunk group difference.
Output: results/diffbind_provenance.tsv
"""
from pathlib import Path
import numpy as np, pandas as pd

RES = Path(__file__).resolve().parents[1] / "results"
SCR = Path("/data2/codex/work/scratch/opus_audit/gst_scale")
lib = pd.read_csv(RES / "lib_table.tsv", sep="\t", dtype={"batch": str}).set_index("track")
pk = pd.read_csv(RES / "peak_windows.tsv.gz", sep="\t")
C = pd.read_parquet(SCR / "peak_counts_q15.parquet")
assert (C.peak_id.values == pk.peak_id.values).all()

adult = lib[lib.stage == "adult"]
cands = {
    "fall2025_14": adult[adult.batch.isin(["250724", "250917"])].index,
    "batch250917_10": adult[adult.batch == "250917"].index,
    "adult_all_16": adult.index,
    "batch250724_4": adult[adult.batch == "250724"].index,
}
rows = []
for name, tr in cands.items():
    L = lib.loc[tr, "diffbind_libsize"]
    nf = L / L.mean()
    X = C[list(tr)].astype(float) / nf.values
    g = lib.loc[tr, "genotype"].values
    out = {}
    for geno in ("ctrl", "mut"):
        out[geno] = np.log2(X.loc[:, g == geno].mean(axis=1) + 1e-9)
    allc = np.log2(X.mean(axis=1) + 1e-9)
    ok = (C[list(tr)].sum(axis=1) > 0).values
    for col, mine in (("Conc_ctrl", out["ctrl"]), ("Conc_mut", out["mut"]), ("Conc", allc)):
        d = (mine[ok] - pk.loc[ok, col])
        rows.append(dict(candidate=name, n_libs=len(tr), column=col, n_windows=int(ok.sum()),
                         pearson=float(np.corrcoef(mine[ok], pk.loc[ok, col])[0, 1]),
                         median_diff=float(d.median()), mad_diff=float((d - d.median()).abs().median()),
                         frac_abs_diff_lt_0p1=float((d.abs() < 0.1).mean())))
    diff = (out["mut"] - out["ctrl"])[ok]
    rows.append(dict(candidate=name, n_libs=len(tr), column="Fold_vs_unshrunk_mut_minus_ctrl",
                     n_windows=int(ok.sum()), pearson=float(np.corrcoef(diff, pk.loc[ok, "Fold"])[0, 1]),
                     median_diff=float((diff - pk.loc[ok, "Fold"]).median()), mad_diff=np.nan, frac_abs_diff_lt_0p1=np.nan))
R = pd.DataFrame(rows)
R.to_csv(RES / "diffbind_provenance.tsv", sep="\t", index=False)
pd.set_option("display.width", 200)
print(R.to_string())
# file-level summary of the lab table
print("file Fold>0 & FDR<0.05:", int(((pk.FDR < 0.05) & (pk.Fold > 0)).sum()),
      " Fold<0 & FDR<0.05:", int(((pk.FDR < 0.05) & (pk.Fold < 0)).sum()), "(autosomal windows)")
print("file Conc_mut - Conc_ctrl vs Fold: pearson",
      float(np.corrcoef(pk.Conc_mut - pk.Conc_ctrl, pk.Fold)[0, 1]),
      "median (Conc_mut-Conc_ctrl) - Fold", float(((pk.Conc_mut - pk.Conc_ctrl) - pk.Fold).median()))
