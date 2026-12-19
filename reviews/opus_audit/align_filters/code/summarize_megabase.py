# research/reviews/opus_audit/align_filters/code/summarize_megabase.py
"""1 Mb quiet-chromatin mutant/control maps under read filters (definition copied from
investigations/ub_composition/specific/code/regional_maps.py: quiet = label classes 0+1, Math1-Cre
artifact regions and the lab blacklist excluded; per pair, log2 of pooled mutant/control quiet
fragments per Mb over readable totals with a 0.5 pseudocount, minus the pair's own quiet shift;
megabases with >= 200 kb of quiet territory; mean over pairs).

Questions:
  * does the Opus Q30D map (MAPQ>=30, duplicates collapsed) change under the lab settings
    (F0: all MAPQ, duplicates kept) or DiffBind's Q15?
  * in the low-mappability loss tail (the 20 and 100 most negative Opus megabases) and in
    chr8 30-43 Mb (the 'Math1cre haplotype block', a segregating non-B6 region), does MAPQ
    filtering create or remove signal?
  * do mutants carry a different low-MAPQ fraction per Mb (L30/F0)?
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr

HERE = Path("/data2/codex/research/reviews/opus_audit/align_filters")
CNT = Path("/data2/codex/work/scratch/opus_audit/align_filters/counts")
OPUS = Path("/data2/codex/research/investigations/ub_composition/specific/results/regional_maps_1mb_by_date.tsv.gz")
LABELS = Path("/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz")
EXCL = [Path("/data2/codex/repos/mariner_hi-c/tads/cre_artifact_blacklist.bed"),
        Path("/data2/rs_256/workdir/Func_annotation_v2/250123blacklist.bed")]
BIN, MB = 50, 1_000_000
CHROMS = [f"chr{i}" for i in range(1, 20)]
SETTINGS = ["F0", "Q10", "Q15", "Q30", "D", "Q30D"]


def quiet_bp():
    z = np.load(LABELS)
    rows = []
    for c in CHROMS:
        lab = z[f"lab_{c}"]
        q = (lab == 0) | (lab == 1)
        for p in EXCL:
            b = pd.read_csv(p, sep="\t", header=None, usecols=[0, 1, 2])
            for cc, s, e in b.itertuples(index=False):
                if cc == c:
                    q[s // BIN:(e - 1) // BIN + 1] = False
        n = lab.size * BIN // MB + 1
        rows.append(pd.DataFrame({"chrom": c, "mb": np.arange(n),
                                  "quiet_bp": np.bincount(np.flatnonzero(q) * BIN // MB, minlength=n)[:n] * BIN}))
    return pd.concat(rows).set_index(["chrom", "mb"]).quiet_bp


def load(mark, libs):
    out = []
    for r in libs[libs.mark == mark].itertuples(index=False):
        f = CNT / f"mb_{r.lib}.tsv.gz"
        if not f.exists():
            continue
        d = pd.read_csv(f, sep="\t")
        d["genotype"], d["pair"] = r.genotype, r.pair
        out.append(d)
    return pd.concat(out, ignore_index=True) if out else pd.DataFrame()


def maps(d, qbp, readable_from=None):
    """Return {setting: DataFrame index (chrom,mb), columns pairs} of lr."""
    res = {}
    for s, ds in d.groupby("setting"):
        cols = {}
        tot_src = d[d.setting == readable_from] if readable_from else ds
        for pair, dp in ds.groupby("pair"):
            if set(dp.genotype) != {"mut", "ctrl"}:
                continue
            g = {gt: dp[dp.genotype == gt].groupby(["chrom", "mb"]).quiet.sum() for gt in ("mut", "ctrl")}
            T = {gt: tot_src[(tot_src.pair == pair) & (tot_src.genotype == gt)].readable.sum() for gt in ("mut", "ctrl")}
            m, c = g["mut"], g["ctrl"]
            shift = np.log2((m.sum() / T["mut"]) / (c.sum() / T["ctrl"]))
            cols[pair] = np.log2(((m + 0.5) / T["mut"]) / ((c + 0.5) / T["ctrl"])) - shift
        df = pd.DataFrame(cols)
        df = df[qbp.reindex(df.index).fillna(0).to_numpy() >= 200_000]
        res[s] = df
    return res


def main():
    libs = pd.read_csv(HERE / "code/libraries.tsv", sep="\t")
    qbp = quiet_bp()
    lines = []
    say = lambda x: (print(x), lines.append(x))
    # ---- adult H2AK119ub: reproduce Opus Q30D map, then compare settings
    d = load("H2AK119ubLate", libs)
    M = maps(d, qbp)
    op = pd.read_csv(OPUS, sep="\t")
    op = op[(op.mark == "H2AK119ubLate") & (op.quiet_bp >= 200_000)].pivot_table(index=["chrom", "mb"], columns="date", values="lr")
    mine = M["Q30D"].reindex(op.index)
    say(f"reproduction of Opus Q30D map: max |diff| over {op.size} date-megabase values = {np.nanmax(np.abs(mine.to_numpy() - op.to_numpy())):.2e}")
    ref = op.mean(axis=1)
    lo20, lo100 = ref.sort_values().index[:20], ref.sort_values().index[:100]
    hi20 = ref.sort_values().index[-20:]
    chr8blk = [i for i in ref.index if i[0] == "chr8" and 30 <= i[1] <= 42]
    rows = []
    for s in SETTINGS:
        mm = M[s].reindex(ref.index).mean(axis=1)
        rows.append({"mark": "H2AK119ubLate", "setting": s, "n_mb": int(mm.notna().sum()),
                     "r_with_Q30D": pearsonr(mm, ref)[0], "sd": mm.std(),
                     "mean_20_loss": mm[lo20].mean(), "mean_100_loss": mm[lo100].mean(), "mean_20_gain": mm[hi20].mean(),
                     "mean_chr8_30_43": mm[chr8blk].mean(), "n_chr8_blk": len(chr8blk),
                     "max_abs_change_vs_Q30D": (mm - ref).abs().max(),
                     "between_pair_r_min": M[s].reindex(ref.index).corr().where(~np.eye(M[s].shape[1], dtype=bool)).min().min()})
    # low-MAPQ-only map normalized by F0 readable totals
    lowd = d[d.setting.isin(["L30", "F0"])]
    L = maps(lowd, qbp, readable_from="F0")["L30"].reindex(ref.index).mean(axis=1)
    rows.append({"mark": "H2AK119ubLate", "setting": "L30_only(F0 totals)", "n_mb": int(L.notna().sum()),
                 "r_with_Q30D": pearsonr(L, ref)[0], "sd": L.std(), "mean_20_loss": L[lo20].mean(),
                 "mean_100_loss": L[lo100].mean(), "mean_20_gain": L[hi20].mean(), "mean_chr8_30_43": L[chr8blk].mean(),
                 "n_chr8_blk": len(chr8blk), "max_abs_change_vs_Q30D": np.nan, "between_pair_r_min": np.nan})
    tab = pd.DataFrame(rows)
    tab.round(4).to_csv(HERE / "results/megabase_ub_filters.tsv", sep="\t", index=False)
    say(tab.round(3).to_string())
    # low-MAPQ fraction per Mb, genotype difference, per pair: log2(mut L30/F0) - log2(ctrl L30/F0)
    fr = {}
    for pair, dp in d.groupby("pair"):
        g = {}
        for gt in ("mut", "ctrl"):
            x = dp[dp.genotype == gt]
            low = x[x.setting == "L30"].groupby(["chrom", "mb"]).quiet.sum()
            allf = x[x.setting == "F0"].groupby(["chrom", "mb"]).quiet.sum()
            g[gt] = (low + 0.5) / (allf + 1)
        fr[pair] = np.log2(g["mut"] / g["ctrl"])
    fr = pd.DataFrame(fr).reindex(ref.index)
    frm = fr.mean(axis=1)
    say(f"genotype log2 ratio of low-MAPQ (<30) fraction per quiet Mb: mean over pairs {frm.mean():+.3f}; "
        f"at 20 loss Mb {frm[lo20].mean():+.3f}; at 100 loss Mb {frm[lo100].mean():+.3f}; at 20 gain Mb {frm[hi20].mean():+.3f}; "
        f"chr8 30-43 {frm[chr8blk].mean():+.3f}; Spearman with Q30D map {spearmanr(frm, ref, nan_policy='omit')[0]:+.3f}")
    say("between-pair r of that low-MAPQ-fraction difference: " + ", ".join(
        f"{a}~{b}:{fr[a].corr(fr[b]):.2f}" for i, a in enumerate(fr.columns) for b in fr.columns[i + 1:]))
    F0m = M["F0"].reindex(ref.index).mean(axis=1)
    chg = (F0m - ref).sort_values()
    say("largest F0 - Q30D map changes (Mb): " + ", ".join(f"{c}:{m}({v:+.2f}; Q30D {ref[(c, m)]:+.2f})" for (c, m), v in pd.concat([chg.head(5), chg.tail(5)]).items()))
    # chr8 30-43 Mb is excluded from the quiet map (Cre haplotype block); use readable whole-bin counts
    blk = []
    for s in SETTINGS + ["L30"]:
        x = d[(d.setting == s) & (d.chrom == "chr8") & d.mb.between(30, 42)]
        tot = d[d.setting == s].groupby(["pair", "genotype"]).readable.sum()
        v, per = [], {}
        for pair, dp in x.groupby("pair"):
            n = dp.groupby("genotype").readable.sum()
            if set(n.index) != {"mut", "ctrl"}:
                continue
            v.append(np.log2((n["mut"] / tot[(pair, "mut")]) / (n["ctrl"] / tot[(pair, "ctrl")])))
            per[f"pair_{pair}"] = v[-1]
        blk.append({"setting": s, "chr8_30_43_readable_log2_mut_ctrl_mean": np.mean(v), "min": np.min(v), "max": np.max(v), "n_pairs": len(v), **per})
    blk = pd.DataFrame(blk)
    blk.round(4).to_csv(HERE / "results/megabase_chr8_block.tsv", sep="\t", index=False)
    say(blk.round(3).to_string())
    pd.DataFrame({"Q30D_opus": ref, "F0": F0m, "Q15": M["Q15"].reindex(ref.index).mean(axis=1), "L30_only": L,
                  "lowfrac_mut_vs_ctrl": frm}).round(4).to_csv(HERE / "results/megabase_ub_maps.tsv.gz", sep="\t")
    # ---- other marks: r(F0 map, Q30D map) and largest changes
    rows = []
    for mark in sorted(libs.mark.unique()):
        dd = load(mark, libs)
        if dd.empty:
            continue
        MM = maps(dd, qbp)
        if "Q30D" not in MM or MM["Q30D"].shape[1] == 0:
            continue
        q = MM["Q30D"].mean(axis=1)
        for s in SETTINGS:
            x = MM[s].reindex(q.index).mean(axis=1)
            rows.append({"mark": mark, "setting": s, "n_pairs": MM[s].shape[1], "n_mb": int(x.notna().sum()),
                         "r_with_Q30D": pearsonr(x, q)[0], "sd_map": x.std(), "mean_abs_change": (x - q).abs().mean(),
                         "p99_abs_change": (x - q).abs().quantile(0.99),
                         "mean_at_ub_20_loss": x.reindex(lo20).mean(), "Q30D_at_ub_20_loss": q.reindex(lo20).mean()})
    o = pd.DataFrame(rows)
    o.round(4).to_csv(HERE / "results/megabase_all_marks_filters.tsv", sep="\t", index=False)
    say(o.round(3).to_string())
    (HERE / "logs/summarize_megabase.log").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
