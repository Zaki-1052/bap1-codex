# research/reviews/opus_audit/crossmark_diffbind/code/filter_and_labstats.py
# Added post hoc on advisor review.
# (1) DiffBind's default filter (filter = 1, filterFun = max) is applied to a score, by default
#     DBA_SCORE_NORMALIZED. Test whether the maximum full-library-normalized count (raw x mean(lib)/lib,
#     no-MAPQ-filter counts) separates the 145 dropped autosomal non-blacklisted K27me3_inK27ac peaks
#     from the kept ones better than the raw maximum does.
# (2) Bulk statistics from the lab's own tables (no recount): fraction Fold > 0, median Fold,
#     median dConc = Conc_mut - Conc_ctrl, all rows and autosomes.
import sys
from pathlib import Path
import numpy as np
import pandas as pd
RES = Path(__file__).resolve().parents[1] / "results"
SCR = Path("/data2/codex/work/scratch/opus_audit/crossmark_diffbind")
DPA = Path("/data2/rs_256/workdir/DPA")
AUTOS = [f"chr{i}" for i in range(1, 20)]
TABS = {"K27me3_inK27ac": "in_K27ac/K27me3_inK27ac_Bap1_adult/K27me3_inK27ac_Bap1_adult_diffbind_results.txt",
        "K27ac_inK27me3": "in_K27me3/K27ac_inK27me3_Bap1_adult/K27ac_inK27me3_Bap1_adult_diffbind_results.txt",
        "ATAC_inK27ac": "in_K27ac/ATAC_inK27ac_Bap1/ATAC_inK27ac_Bap1_diffbind_results.txt",
        "ATAC_inK27me3": "in_K27me3/ATAC_inK27me3_Bap1/ATAC_inK27me3_Bap1_diffbind_results.txt"}

def main():
    fc = pd.read_csv(RES / "K27me3_inK27ac_filter_check.tsv.gz", sep="\t").set_index("peak_id")  # non-blacklisted autosomal
    lib = pd.read_csv(RES / "library_sizes.tsv", sep="\t")
    me3 = lib[lib["mark"] == "H3K27me3"]
    c0 = pd.read_csv(SCR / "counts_inK27ac_mapq0.tsv.gz", sep="\t").set_index("peak_id").loc[fc.index, me3["sample"]]
    ls = me3.frag_autosomal_all.to_numpy(float)
    norm = c0.to_numpy(float) * (ls.mean() / ls)[None, :]
    fc["max_raw_q0"] = c0.max(axis=1).to_numpy(); fc["max_norm_q0"] = norm.max(axis=1)
    for col, thr in (("max_raw_q0", 1), ("max_norm_q0", 1)):
        pred_drop = fc[col] < thr
        tab = pd.crosstab(fc.in_lab, pred_drop, rownames=["kept_in_lab"], colnames=[f"{col}<{thr}"])
        print(tab.to_string(), "\n")
    for thr in (1, 2, 3):
        pred_drop = fc.max_raw_q0 <= thr - 1 + 1e-9 if False else fc.max_raw_q0 < thr
        print(f"raw max < {thr}: dropped {int((~fc.in_lab & pred_drop).sum())}/{int((~fc.in_lab).sum())}, kept {int((fc.in_lab & pred_drop).sum())}")
    print("dropped peaks max_norm_q0 quantiles", fc.loc[~fc.in_lab, "max_norm_q0"].quantile([0, .5, .9, 1]).round(3).tolist())
    print("kept peaks with max_norm_q0 < 1:", int((fc.in_lab & (fc.max_norm_q0 < 1)).sum()), "; < 1.5:", int((fc.in_lab & (fc.max_norm_q0 < 1.5)).sum()))
    rows = []
    for name, p in TABS.items():
        t = pd.read_csv(DPA / p, sep="\t"); t["dConc"] = t.Conc_mut - t.Conc_ctrl
        for scope, d in (("all", t), ("autosomes", t[t.seqnames.isin(AUTOS)])):
            rows.append(dict(table=name, scope=scope, n=len(d), frac_Fold_pos=round(float((d.Fold > 0).mean()), 4),
                             median_Fold=round(float(d.Fold.median()), 4), median_dConc=round(float(d.dConc.median()), 4),
                             frac_dConc_pos=round(float((d.dConc > 0).mean()), 4)))
    out = pd.DataFrame(rows); out.to_csv(RES / "lab_table_bulk.tsv", sep="\t", index=False); print(out.to_string(index=False))

if __name__ == "__main__":
    sys.exit(main())
