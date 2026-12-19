# research/reviews/opus_audit/code_delegates_2/verify/code/v2_ring1b_recount.py
"""Verifier recount of RING1B class shares from fragment parquets (CD2-3 and CD2-5).

Independent of the auditor's and other_assays code paths except for the shared 50 bp label array
(labels_50bp.npz: lab_chrN class codes, 7 = unreadable; ovl_chrN 1 = DiffBind ub-up, 2 = ub-down, 3 = invariant)
and the Hox coordinates (other_assays/results/hox_regions.tsv, GENCODE Hox spans +/- 10 kb).

Rule: MAPQ >= 30; collapse duplicates on (ch, left, span) with np.unique on a packed int64 key;
midpoint bin = (left + span // 2) // 50 (clamped to the label length); readable denominator = fragments
whose midpoint bin is not unreadable. Two overlay conventions are reported:
  ov_all : overlay count over all fragments / readable denominator (as in other_assays, per the auditor)
  ov_rd  : overlay count over readable fragments only / readable denominator.
Territory: class bins * 50 / readable bins * 50; overlay territory both over all bins and over readable bins.

Outputs (verify/results): v2_ring1b_shares.tsv (per library, full and half files),
v2_ring1b_pooled.tsv (each 260810 mutant vs mean of the three same-date controls, and vs each control),
v2_half_vs_full.tsv (raw pair effects from half vs full files).
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

OUT = Path("/data2/codex/research/reviews/opus_audit/code_delegates_2/verify/results")
LABELS = "/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz"
HOX = "/data2/codex/research/investigations/ub_composition/other_assays/results/hox_regions.tsv"
FULL = Path("/data2/codex/work/retained/polycomb/bam_fragments")
HALF = Path("/data2/codex/work/retained/opus/fragments")
CLASSES = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only", "unreadable"]
# sample -> (full file stem, half file stem, genotype, date, pair)
LIBS = {
    "Ring1Bctrl1": ("Ring1Bctrl1", "RING1B_260810_1_ctrl", "ctrl", "260810", "p1"),
    "Ring1Bmut1": ("Ring1Bmut1", "RING1B_260810_2_mut", "mut", "260810", "p1"),
    "Ring1Bctrl2": ("Ring1Bctrl2", "RING1B_260810_3_ctrl", "ctrl", "260810", "p2"),
    "Ring1Bmut2": ("Ring1Bmut2", "RING1B_260810_4_mut", "mut", "260810", "p2"),
    "Ring1Bctrl3": ("Ring1Bctrl3", "RING1B_260810_5_ctrl", "ctrl", "260810", "p3"),
    "Ring1Bmut3": ("Ring1Bmut3", "RING1B_260810_6_mut", "mut", "260810", "p3"),
    "Ring1Bctrl4": ("Ring1Bctrl4", "RING1B_260430_9_ctrl", "ctrl", "260430", "p4"),
    "Ring1Bmut4": ("Ring1Bmut4", "RING1B_260430_10_mut", "mut", "260430", "p4"),
}


def log(*a):
    print(pd.Timestamp.utcnow().isoformat(), *a, file=sys.stderr, flush=True)


def load():
    z = np.load(LABELS)
    lab = {k: z[f"lab_chr{k}"] for k in range(1, 20)}
    ovl = {k: z[f"ovl_chr{k}"] for k in range(1, 20)}
    hox = np.zeros(0)
    hoxmask = {k: np.zeros(lab[k].size, bool) for k in range(1, 20)}
    for r in pd.read_csv(HOX, sep="\t").itertuples():
        hoxmask[r.ch][r.start // 50:(r.end - 1) // 50 + 1] = True
    return lab, ovl, hoxmask


def territory(lab, ovl, hoxmask):
    readable = sum(int((lab[k] != 7).sum()) for k in lab)
    allbins = sum(lab[k].size for k in lab)
    t = {c: sum(int((lab[k] == i).sum()) for k in lab) / readable for i, c in enumerate(CLASSES) if c != "unreadable"}
    t["quiet"] = t["quiet_inter"] + t["quiet_genic"]
    for j, o in [(1, "ov_up"), (2, "ov_down"), (3, "ov_invariant")]:
        n_all = sum(int((ovl[k] == j).sum()) for k in lab)
        n_rd = sum(int(((ovl[k] == j) & (lab[k] != 7)).sum()) for k in lab)
        t[f"{o}_terr_over_readable_allbins"] = n_all / readable   # numerator all bins, denominator readable
        t[f"{o}_terr_rd"] = n_rd / readable
        t[f"{o}_terr_frac_allbins"] = n_all / allbins
    t["hox"] = sum(int((hoxmask[k] & (lab[k] != 7)).sum()) for k in lab) / readable
    return t


def count(path, lab, ovl, hoxmask):
    t = pq.read_table(path, columns=["ch", "left", "span", "mapq"]).to_pandas()
    n_rows = len(t)
    t = t[t.mapq >= 30]
    key = (t.ch.to_numpy().astype(np.int64) << 44) | (t.left.to_numpy().astype(np.int64) << 16) | t.span.to_numpy().astype(np.int64)
    key = np.unique(key)
    ch = (key >> 44).astype(np.int64)
    left = (key >> 16) & ((1 << 28) - 1)
    span = key & 0xFFFF
    mid = (left + span // 2) // 50
    rec = {"n_rows": n_rows, "n_unique": len(key)}
    cls = np.zeros(8, np.int64)
    ov_all = np.zeros(4, np.int64)
    ov_rd = np.zeros(4, np.int64)
    nhox = 0
    for k in range(1, 20):
        s = ch == k
        m = np.minimum(mid[s], lab[k].size - 1)
        lb = lab[k][m]
        cls += np.bincount(lb, minlength=8)
        ov_all += np.bincount(ovl[k][m], minlength=4)
        ov_rd += np.bincount(ovl[k][m][lb != 7], minlength=4)
        nhox += int((hoxmask[k][m] & (lb != 7)).sum())
    rd = int(cls[:7].sum())
    rec["readable"] = rd
    for i, c in enumerate(CLASSES[:7]):
        rec[f"s_{c}"] = cls[i] / rd
    rec["s_quiet"] = (cls[0] + cls[1]) / rd
    for j, o in [(1, "ov_up"), (2, "ov_down"), (3, "ov_invariant")]:
        rec[f"s_{o}_all"] = ov_all[j] / rd
        rec[f"s_{o}_rd"] = ov_rd[j] / rd
    rec["s_hox"] = nhox / rd
    return rec


def adj(sm, sc, t, sq_m, sq_c, tq):
    R = (sm - t) / (sc - t)
    Rq = (sq_m - tq) / (sq_c - tq)
    return np.log2(R / Rq) if (R > 0 and Rq > 0) else np.nan, R, Rq


def main():
    log("start")
    lab, ovl, hoxmask = load()
    T = territory(lab, ovl, hoxmask)
    log("territory", {k: round(v, 6) for k, v in T.items()})
    rows = []
    for s, (full, half, gt, date, pair) in LIBS.items():
        for kind, path in [("full", FULL / f"{full}.parquet"), ("half", HALF / f"{half}.parquet")]:
            r = count(path, lab, ovl, hoxmask)
            r.update(sample=s, kind=kind, genotype=gt, date=date, pair=pair, path=str(path))
            rows.append(r)
            log(s, kind, r["n_rows"], r["n_unique"])
    S = pd.DataFrame(rows)
    S.to_csv(OUT / "v2_ring1b_shares.tsv", sep="\t", index=False, float_format="%.6g")
    pd.Series(T).to_csv(OUT / "v2_territory.tsv", sep="\t", header=False, float_format="%.6g")

    # CD2-3: each 260810 mutant vs pooled controls (mean shares) and vs each control (full files)
    F = S[(S.kind == "full") & (S.date == "260810")].set_index("sample")
    ctrls = ["Ring1Bctrl1", "Ring1Bctrl2", "Ring1Bctrl3"]
    cells = {"ov_up": ("s_ov_up_all", "ov_up_terr_over_readable_allbins"), "ov_down": ("s_ov_down_all", "ov_down_terr_over_readable_allbins"),
             "hox": ("s_hox", "hox"), "me3_only": ("s_me3_only", "me3_only"), "active": ("s_active", "active"),
             "bivalent": ("s_bivalent", "bivalent")}
    out = []
    for m in ["Ring1Bmut1", "Ring1Bmut2", "Ring1Bmut3", "Ring1Bctrl1", "Ring1Bctrl2", "Ring1Bctrl3"]:
        refsets = [("pooled_mean_shares", [c for c in ctrls if c != m])] + [(c, [c]) for c in ctrls if c != m]
        for refname, refs in refsets:
            sc_q = F.loc[refs, "s_quiet"].mean()
            row = {"library": m, "reference": refname}
            Rq = (F.loc[m, "s_quiet"] - T["quiet"]) / (sc_q - T["quiet"])
            row["R_quiet"] = Rq
            for cell, (col, tk) in cells.items():
                sc = F.loc[refs, col].mean()
                a, R, _ = adj(F.loc[m, col], sc, T[tk], F.loc[m, "s_quiet"], sc_q, T["quiet"])
                row[f"adj_{cell}"] = a
                row[f"raw_{cell}"] = np.log2(F.loc[m, col] / sc)
            row["enrich_ov_up"] = F.loc[m, "s_ov_up_all"] / T["ov_up_terr_over_readable_allbins"]
            row["enrich_ov_down"] = F.loc[m, "s_ov_down_all"] / T["ov_down_terr_over_readable_allbins"]
            out.append(row)
    P = pd.DataFrame(out)
    P.to_csv(OUT / "v2_ring1b_pooled.tsv", sep="\t", index=False, float_format="%.4f")

    # CD2-5: raw pair effects (log2 mut/ctrl share) from half vs full files, per class and overlay
    cols = ["s_quiet_inter", "s_quiet_genic", "s_flank", "s_ub_other", "s_active", "s_bivalent", "s_me3_only", "s_quiet",
            "s_ov_up_all", "s_ov_down_all", "s_hox"]
    hv = []
    for pair, g in S.groupby("pair"):
        for kind in ["full", "half"]:
            gg = g[g.kind == kind].set_index("genotype")
            for c in cols:
                hv.append(dict(pair=pair, kind=kind, share=c, effect=np.log2(gg.loc["mut", c] / gg.loc["ctrl", c])))
    H = pd.DataFrame(hv).pivot_table(index=["pair", "share"], columns="kind", values="effect").reset_index()
    H["half_minus_full"] = H["half"] - H["full"]
    H.to_csv(OUT / "v2_half_vs_full.tsv", sep="\t", index=False, float_format="%.5f")
    M = H.groupby("share")[["full", "half"]].mean()
    M["diff"] = M.half - M.full
    pd.set_option("display.width", 250)
    print("territory:", {k: round(v, 6) for k, v in T.items()})
    print(S[["sample", "kind", "n_rows", "n_unique", "readable", "s_quiet", "s_me3_only", "s_ov_up_all", "s_ov_up_rd", "s_ov_down_all", "s_hox"]].round(5).to_string(index=False))
    print(P.round(3).to_string(index=False))
    print("half vs full, max |pair diff| =", H.half_minus_full.abs().max().round(4))
    print(M.round(4).to_string())
    S2 = S.pivot_table(index="sample", columns="kind", values=["n_rows", "n_unique"])
    print((S2["n_rows"]["half"] / S2["n_rows"]["full"]).round(4).to_string(), "\n", (S2["n_unique"]["half"] / S2["n_unique"]["full"]).round(4).to_string())
    log("done")


if __name__ == "__main__":
    main()
