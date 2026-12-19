# research/reviews/opus_audit/ring1b_propagation/code/heldout.py
"""Non-circular checks of the adult RING1B pairs.

1. Pooled p1+p2 Bap1 floxed-core test (the two pairs whose mutant shows no detectable deletion), with exact
   conditional intervals, on all fragments, duplicate-collapsed fragments and lab BAM reads; and the same intervals
   widened by the control-to-control overdispersion (phi from deletion_retention_overdispersed.tsv).
2. Held-out replication: peaks called from p1+p2 alone (DESeq2 paired, RLE and library-size factors) evaluated in
   p3 and p4; peaks called from p3+p4 alone evaluated in p1 and p2. Only these directions avoid re-using the
   libraries that defined a call (the lab 3rep call used p1-p3; only p4 is held out from it).
3. Duplicate sensitivity: per-peak fragment counts recomputed from Astra's polycomb fragment parquets with
   duplicates collapsed (same left end and span), then the genotype-axis correlations and H2AK119ub-site means
   (genotype_axis.py tests 1-3) recomputed.
"""
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy.stats.contingency import odds_ratio

H = Path(__file__).resolve().parents[1]
RES = H / "results"
DB = RES / "diffbind"
FR = Path("/data2/codex/work/retained/polycomb/bam_fragments")
LAB = Path("/data2/rs_256/workdir/DPA/fin_forfigures/260929_adult_Ring1B_3rep/260929_adult_Ring1B_3rep_diffbind_results_ap.txt")
RD = Path("/data2/codex/research/investigations/ring_dna/results")
NAMES = {"ctrl1": "Ring1Bctrl1", "mut1": "Ring1Bmut1", "ctrl2": "Ring1Bctrl2", "mut2": "Ring1Bmut2",
         "ctrl3": "Ring1Bctrl3", "mut3": "Ring1Bmut3", "ctrl4": "Ring1Bctrl4", "mut4": "Ring1Bmut4"}
PAIRS = {"p1": ("mut1", "ctrl1"), "p2": ("mut2", "ctrl2"), "p3": ("mut3", "ctrl3"), "p4": ("mut4", "ctrl4")}
CHR = {f"chr{i}": i for i in range(1, 20)}
CHR.update({"chrX": 20, "chrY": 21})


def pooled_deletion():
    d = pd.read_csv(RES / "deletion_counts_dedup.tsv", sep="\t").set_index("library")
    b = pd.read_csv(H.parent / "settle_ctrl3" / "ring1b_bam_bap1_counts.tsv", sep="\t", skiprows=1)
    b["lib"] = ["Ring1Bctrl1", "Ring1Bmut1", "Ring1Bctrl2", "Ring1Bmut2", "Ring1Bctrl3", "Ring1Bmut3", "Ring1Bctrl4", "Ring1Bmut4"]
    assert all(f"_index_{i}_" in s for i, s in zip([1, 2, 3, 4, 5, 6, 9, 10], b.bam))
    b = b.set_index("lib")
    od = pd.read_csv(RES / "deletion_retention_overdispersed.tsv", sep="\t")
    rows = []
    for label, muts, ctrls in [("p1+p2 (undetected)", ["Ring1Bmut1", "Ring1Bmut2"], ["Ring1Bctrl1", "Ring1Bctrl2"]),
                               ("p3+p4 (detected)", ["Ring1Bmut3", "Ring1Bmut4"], ["Ring1Bctrl3", "Ring1Bctrl4"])]:
        for src, core, flank, tab, phi_key in [("fragments_all", "core_all", "flank_all", d, ("all", "flank")),
                                              ("fragments_dedup", "core_dedup", "flank_dedup", d, ("dedup", "flank")),
                                              ("bam_reads_both_mates", "q30_core", "q30_flank", b, ("all", "flank"))]:
            mc, mf = int(tab.loc[muts, core].sum()), int(tab.loc[muts, flank].sum())
            cc, cf = int(tab.loc[ctrls, core].sum()), int(tab.loc[ctrls, flank].sum())
            r = odds_ratio([[mc, mf], [cc, cf]])
            lo, hi = r.confidence_interval(0.95)
            phi = od[(od.fragments == phi_key[0]) & (od.flank_def == phi_key[1])].phi_controls.iloc[0]
            lor = np.log(r.statistic) if r.statistic > 0 else np.nan
            se = np.sqrt(1 / mc + 1 / mf + 1 / cc + 1 / cf) if min(mc, mf, cc, cf) > 0 else np.nan
            rows.append({"pairs": label, "counts": src, "mut_core": mc, "mut_flank": mf, "ctrl_core": cc, "ctrl_flank": cf,
                         "odds_ratio": r.statistic, "exact_lo": lo, "exact_hi": hi, "phi_controls": phi,
                         "wald_overdisp_lo": np.exp(lor - 1.96 * se * np.sqrt(phi)),
                         "wald_overdisp_hi": np.exp(lor + 1.96 * se * np.sqrt(phi)),
                         "excludes_full_recombination_0.35": lo > .35,
                         "excludes_one_allele_0.6": lo > .6 or hi < .6})
    P = pd.DataFrame(rows)
    P.to_csv(RES / "pooled_deletion_test.tsv", sep="\t", index=False, float_format="%.4f")
    print(P.round(3).to_string(index=False))


def peaks():
    lab = pd.read_csv(LAB, sep="\t")
    lab["source_row"] = np.arange(1, len(lab) + 1)
    lab["call"] = np.where(lab.FDR < .05, np.where(lab.Fold > 0, "gain", "loss"), "other")
    lab["dec"] = pd.qcut(lab.Conc_ctrl, 10, labels=False)
    lab["key"] = lab.Peak_Chr + " " + lab.Peak_Start.astype(str) + " " + lab.Peak_End.astype(str)
    return lab


def dedup_counts(lab):
    """Fragments overlapping each full peak (1-based closed Peak_Start..Peak_End -> 0-based [s-1, e)), with
    fragment MAPQ (minimum of mates) >= 15, the DiffBind mapQCth in force for the lab run (logs/inspect_counts.log)."""
    out = {}
    for short, lib in NAMES.items():
        pf = pq.ParquetFile(FR / f"{lib}.parquet")
        cnt = np.zeros(len(lab), dtype=np.int64)
        cnt_all = np.zeros(len(lab), dtype=np.int64)
        for rg in range(pf.metadata.num_row_groups):
            t = pf.read_row_group(rg, columns=["ch", "left", "span", "mapq"]).to_pandas()
            for ch, g in t.groupby("ch"):
                name = [k for k, v in CHR.items() if v == ch]
                if not name:
                    continue
                sel = np.flatnonzero(lab.Peak_Chr.to_numpy() == name[0])
                if not len(sel):
                    continue
                g = g[g.mapq >= 15]
                for dedup, store in [(False, cnt_all), (True, cnt)]:
                    x = g.drop_duplicates(["left", "span"]) if dedup else g
                    left = np.sort(x.left.to_numpy(np.int64))
                    end = np.sort(x.left.to_numpy(np.int64) + x.span.to_numpy(np.int64))
                    s = lab.Peak_Start.to_numpy()[sel] - 1
                    e = lab.Peak_End.to_numpy()[sel]
                    store[sel] += np.searchsorted(left, e, "left") - np.searchsorted(end, s, "right")
        out[short] = cnt
        out[short + "_withdup"] = cnt_all
        print(lib, "dedup total in peaks", int(cnt.sum()), "with dups", int(cnt_all.sum()), flush=True)
    return pd.DataFrame(out)


def centered(lab, lc, m, c):
    v = lc[m] - lc[c]
    med = v[lab.call == "other"].groupby(lab.dec[lab.call == "other"]).median()
    return v - lab.dec.map(med)


def axis_tests(lab, cnt, suffix, libsize):
    lc = pd.DataFrame({k: np.log2((cnt[k + suffix] + .5) / libsize[k] * 1e6) for k in NAMES})
    ax4 = centered(lab, lc, "mut4", "ctrl4")
    six = ["ctrl1", "mut1", "ctrl2", "mut2", "ctrl3", "mut3"]
    mean6 = lc[six].mean(axis=1)
    rows = []
    for lib in six:
        dev = lc[lib] - mean6
        med = dev[lab.call == "other"].groupby(lab.dec[lab.call == "other"]).median()
        dev = dev - lab.dec.map(med)
        rows.append({"test": "projection_on_p4_axis", "item": lib, "value": np.corrcoef(dev, ax4)[0, 1]})
    for p, (m, c) in PAIRS.items():
        if p != "p4":
            rows.append({"test": "pair_corr_with_p4", "item": p, "value": np.corrcoef(centered(lab, lc, m, c), ax4)[0, 1]})
    for a, b in combinations(["ctrl1", "ctrl2", "ctrl3"], 2):
        rows.append({"test": "pair_corr_with_p4", "item": f"null {b}-{a}", "value": np.corrcoef(centered(lab, lc, b, a), ax4)[0, 1]})
    rows.append({"test": "pair_corr_with_p4", "item": "null mut2-mut1", "value": np.corrcoef(centered(lab, lc, "mut2", "mut1"), ax4)[0, 1]})
    a = pd.read_csv(RD / "anchors.tsv.gz", sep="\t", usecols=["panel", "ring_source_row", "ub_direction"])
    a = a[a.panel == "ring"].dropna(subset=["ring_source_row"])
    gain_rows = set(a[a.ub_direction == "gain"].ring_source_row.astype(int))
    g = lab.source_row.isin(gain_rows)
    for p, (m, c) in list(PAIRS.items()) + [("null ctrl2-ctrl1", ("ctrl2", "ctrl1")), ("null ctrl3-ctrl1", ("ctrl3", "ctrl1")),
                                            ("null ctrl3-ctrl2", ("ctrl3", "ctrl2")), ("null mut2-mut1", ("mut2", "mut1"))]:
        rows.append({"test": "mean_clfc_at_ub_gain_summit_peaks", "item": p, "value": centered(lab, lc, m, c)[g].mean()})
    T = pd.DataFrame(rows)
    T["counts"] = "dedup" if suffix == "" else "with_duplicates"
    return T, lc


def replication(lab, lc, label):
    R = pd.read_csv(DB / "deseq2_refits.tsv.gz", sep="\t")
    normkey = lambda k: " ".join([k.split()[0]] + [str(int(float(v))) for v in k.split()[1:]])
    R["key"] = R.key.map(normkey)
    rows = []
    for design, test_pairs in [("undeleted_p1p2_paired", ["p3", "p4"]), ("deleted_p3p4_paired", ["p1", "p2"])]:
        for norm in ["rle", "lib"]:
            r = R[(R.design == design) & (R.norm == norm) & (R.counts == "frag")].set_index("key").reindex(lab.key)
            for direction, sg in [("up", 1), ("down", -1)]:
                sel = ((r.padj < .05) & (sg * r.log2FC > 0)).to_numpy()
                for p in test_pairs:
                    m, c = PAIRS[p]
                    v = centered(lab, lc, m, c)
                    rows.append({"counts_for_eval": label, "call_design": design, "norm": norm, "direction": direction,
                                 "n_calls": int(sel.sum()), "eval_pair": p,
                                 "frac_same_dir": float((sg * v[sel] > 0).mean()) if sel.any() else np.nan,
                                 "mean_signed_clfc": float((sg * v[sel]).mean()) if sel.any() else np.nan,
                                 "frac_same_dir_noncalled_ref": float((sg * v[~sel & (lab.call == 'other').to_numpy()] > 0).mean())})
    return pd.DataFrame(rows)


def main():
    pd.set_option("display.width", 240)
    print("== 1. pooled Bap1 core test")
    pooled_deletion()
    lab = peaks()
    print("== 3. recount from fragment parquets (MAPQ>=15)")
    cnt = dedup_counts(lab)
    cnt.insert(0, "key", lab.key)
    cnt.to_csv(RES / "counts8_fragments_dedup_and_dup.tsv.gz", sep="\t", index=False)
    # library size: total MAPQ>=15 fragments genome-wide (dedup or not), from the parquets
    libsize = {}
    for suffix, dd in [("", True), ("_withdup", False)]:
        ls = {}
        for short, lib in NAMES.items():
            t = pq.read_table(FR / f"{lib}.parquet", columns=["left", "span", "mapq", "ch"]).to_pandas()
            t = t[t.mapq >= 15]
            ls[short] = float(len(t.drop_duplicates(["ch", "left", "span"])) if dd else len(t))
        libsize[suffix] = ls
        print("library sizes", "dedup" if dd else "with dups", ls, flush=True)
    out = []
    lcs = {}
    for suffix in ["_withdup", ""]:
        T, lc = axis_tests(lab, cnt, suffix, libsize[suffix])
        out.append(T)
        lcs[suffix] = lc
    T = pd.concat(out)
    T.to_csv(RES / "dedup_axis_tests.tsv", sep="\t", index=False, float_format="%.4f")
    print(T.pivot_table(index=["test", "item"], columns="counts", values="value").round(3).to_string())
    print("== 2. held-out replication of pair-subset calls")
    Rp = pd.concat([replication(lab, lcs["_withdup"], "fragments_with_duplicates"), replication(lab, lcs[""], "fragments_dedup")])
    Rp.to_csv(RES / "heldout_replication.tsv", sep="\t", index=False, float_format="%.4f")
    print(Rp.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
