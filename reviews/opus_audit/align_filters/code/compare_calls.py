# research/reviews/opus_audit/align_filters/code/compare_calls.py
"""Validate the DiffBind emulation against a lab run, then compare calls across read filters.

1. Count validation: for each library, my count at setting Q15 against the lab's normalized count
   (lab normalized = raw / size factor, so an exact emulation gives one constant ratio per library).
   Reports Pearson r and the fraction of sites whose ratio is within 0.5% of the library median.
2. Call validation: emulated FDR<0.05 calls at Q15 against the lab's FDR<0.05 calls (by coordinates).
3. Filter effects: for each setting, calls, up/down, overlap with the Q15 emulation and with the lab
   calls, sign agreement of log2FC with Q15 among sites called in both, and Spearman of log2FC.
Usage: python compare_calls.py PREFIX LIBTABLE LAB_RESULTS LAB_NORMCOUNTS|- OUT_PREFIX [SETTINGS REF [DESEQ_PREFIX]]
  SETTINGS comma list (default Q0,...,Q30D), REF the reference setting (default Q15),
  DESEQ_PREFIX where the *_deseq_<setting>.tsv.gz files are (default PREFIX)
"""
import sys

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr

prefix, libtable, lab_res, lab_norm, outp = sys.argv[1:6]
libs = pd.read_csv(libtable, sep="\t")
SET = sys.argv[6].split(",") if len(sys.argv) > 6 else ["Q0", "Q10", "Q15", "Q30", "Q0D", "Q15D", "Q30D"]
REF = sys.argv[7] if len(sys.argv) > 7 else "Q15"
DPREF = sys.argv[8] if len(sys.argv) > 8 else prefix
lines = []


def say(x):
    print(x)
    lines.append(str(x))


# site coordinates in emulation order
if lab_norm != "-":
    nc = pd.read_csv(lab_norm)
    sites = pd.DataFrame({"site": np.arange(len(nc)), "chrom": nc.seqnames, "start": nc.start, "end": nc.end})
    q15 = pd.read_csv(f"{prefix}_counts_Q15.tsv.gz", sep="\t").set_index("site").reindex(sites.site)
    say(f"sites counted: {int(q15.iloc[:, 0].notna().sum())} of {len(sites)} (unplaced-contig sites dropped)")
    rows = []
    for col in libs.column:
        mine, labv = q15[col].to_numpy(float), nc[col].to_numpy(float)
        ok = mine > 0
        okr = ~np.isnan(mine)
        mine, labv, ok = mine[okr], labv[okr], ok[okr]
        ratio = labv[ok] / mine[ok]
        med = np.median(ratio)
        rows.append({"column": col, "pearson_r": pearsonr(mine, labv)[0], "median_ratio": med,
                     "implied_size_factor": 1 / med, "frac_within_0.5pct": np.mean(np.abs(ratio / med - 1) < 0.005),
                     "frac_within_5pct": np.mean(np.abs(ratio / med - 1) < 0.05),
                     "frac_sites_zero_mine": 1 - ok.mean()})
    v = pd.DataFrame(rows)
    lsz = pd.read_csv(f"{prefix}_libsizes.tsv", sep="\t")
    l15 = lsz[lsz.setting == "Q15"].set_index("column").libsize_reads_div2
    v["libsize_Q15"] = v.column.map(l15)
    v["emulated_size_factor"] = v.libsize_Q15 / v.libsize_Q15.mean()
    v.round(5).to_csv(f"{outp}_count_validation.tsv", sep="\t", index=False)
    say(v.round(4).to_string())
else:
    sites = None

lab = pd.read_csv(lab_res, sep="\t")
key = ["chrom", "start", "end"]
lab = lab.rename(columns={"seqnames": "chrom"})
if sites is None:
    raise SystemExit("site table required")
lab = sites.merge(lab[key + ["Fold", "FDR"]], on=key, how="left")
if lab.FDR.isna().any():
    say(f"WARNING: {int(lab.FDR.isna().sum())} count-table sites absent from the lab results table: "
        f"{lab[lab.FDR.isna()][key].to_dict('records')}; treated as not called")
    lab["FDR"] = lab.FDR.fillna(1.0)
    lab["Fold"] = lab.Fold.fillna(0.0)
lab_call = np.where(lab.FDR < 0.05, np.sign(lab.Fold), 0)
say(f"lab: {len(lab)} sites, {int((lab_call != 0).sum())} FDR<0.05 ({int((lab_call > 0).sum())} up, {int((lab_call < 0).sum())} down)")
say(f"lab calls on uncounted (unplaced-contig) sites: {int(((lab_call != 0) & ~sites.chrom.str.match(r'^chr([0-9]+|X|Y|M)$')).sum())}")

res = {}
for s in SET:
    d = pd.read_csv(f"{DPREF}_deseq_{s}.tsv.gz", sep="\t").set_index("site").reindex(sites.site)
    res[s] = d
ref = res[REF]
ref_call = np.where(ref.padj < 0.05, np.sign(ref.log2FC), 0)
rows = []
for s in SET:
    d = res[s]
    call = np.where(d.padj < 0.05, np.sign(d.log2FC), 0)
    both_ref = (call != 0) & (ref_call != 0)
    both_lab = (call != 0) & (lab_call != 0)
    rows.append({"setting": s, "n_calls": int((call != 0).sum()), "n_up": int((call > 0).sum()), "n_down": int((call < 0).sum()),
                 "calls_shared_with_ref": int(both_ref.sum()),
                 "jaccard_vs_ref": both_ref.sum() / ((call != 0) | (ref_call != 0)).sum(),
                 "sign_disagree_vs_ref": int((both_ref & (call != ref_call)).sum()),
                 "calls_shared_with_lab": int(both_lab.sum()),
                 "jaccard_vs_lab": both_lab.sum() / ((call != 0) | (lab_call != 0)).sum(),
                 "sign_disagree_vs_lab": int((both_lab & (call != lab_call)).sum()),
                 "lost_vs_ref": int(((ref_call != 0) & (call == 0)).sum()),
                 "gained_vs_ref": int(((ref_call == 0) & (call != 0)).sum()),
                 "spearman_lfc_vs_ref": spearmanr(d.log2FC, ref.log2FC, nan_policy="omit")[0],
                 "spearman_lfc_vs_labFold": spearmanr(d.log2FC, lab.Fold, nan_policy="omit")[0],
                 "median_abs_lfc_change_vs_ref": float(np.nanmedian(np.abs(d.log2FC - ref.log2FC)))})
t = pd.DataFrame(rows)
t.round(4).to_csv(f"{outp}_calls_by_setting.tsv", sep="\t", index=False)
say(t.round(3).to_string())
open(f"{outp}_compare.log", "w").write("\n".join(lines) + "\n")
