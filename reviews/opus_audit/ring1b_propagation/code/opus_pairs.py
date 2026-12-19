# research/reviews/opus_audit/ring1b_propagation/code/opus_pairs.py
"""Task 4. Restate Opus's adult RING1B class effects separately for the two pairs whose mutant
library shows Bap1 deletion (p3 = 260810 idx5/6, p4 = 260430 idx9/10) and the two whose labelled
mutant does not (p1 = idx1/2, p2 = idx3/4), with a within-genotype null.

Inputs (read-only, produced by investigations/ub_composition/other_assays and /code):
  other_assays/results/library_shares.tsv   per-library class shares (unique fragments, 'pairs' route)
  other_assays/results/territory_shares.tsv readable-territory share of each class
  other_assays/results/hox_library_shares.tsv per-library Hox share and enrichment
  ub_composition/compartment/counts_ring1b.tsv.gz + territory_bins.tsv (compartment-matched contrast)

Quantities (same definitions as other_assays/code/snr_diagnostic.py and hox.py):
  raw_c = log2(s_c,B / s_c,A)                       (B = 'mutant' side of the pairing)
  R_c   = (s_c,B - t_c) / (s_c,A - t_c);  adj_c = log2(R_c / R_quiet)
Null pairings: every ordered-free pairing of two libraries of the same label within prep 260810
(ctrl-ctrl: 3; mut-mut: 3). Under 'no genotype effect' these should scatter around 0 with the spread
of technical/biological noise. We also report deleted-mutant (mut3) vs undeleted-mutant (mut1, mut2)
pairings, the direct within-label 'deletion contrast'.
"""
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

OA = Path("/data2/codex/research/investigations/ub_composition/other_assays/results")
UC = Path("/data2/codex/research/investigations/ub_composition/compartment")
OUT = Path(__file__).resolve().parents[1] / "results"
OUT.mkdir(exist_ok=True)
CLASSES = ["quiet", "active", "bivalent", "me3_only", "ov_up", "ov_down", "ov_invariant", "ub_other", "hox"]
DELETED = {"260810_p3", "260430_p4"}
UNDELETED = {"260810_p1", "260810_p2"}


def load():
    s = pd.read_csv(OA / "library_shares.tsv", sep="\t", dtype={"date": str, "pair": str})
    s = s[(s.assay == "RING1B_adult") & (s.dedup == "unique") & (s.route == "pairs")].copy()
    assert len(s) == 8, len(s)
    t = pd.read_csv(OA / "territory_shares.tsv", sep="\t", header=None, index_col=0)[1].to_dict()
    h = pd.read_csv(OA / "hox_library_shares.tsv", sep="\t")
    h = h[h.assay == "RING1B_adult"].set_index("sample")
    s = s.set_index("sample")
    s["s_hox"] = h.loc[s.index, "s_hox"]
    # e_hox is stored rounded; the implied territory share agrees to <1e-4 relative across libraries
    t_hox = (h.s_hox / h.e_hox)
    assert (t_hox.max() - t_hox.min()) / t_hox.median() < 1e-4, t_hox
    t["hox"] = float(t_hox.median())
    return s, t


def contrast(a, b, s, t):
    """b relative to a (b plays the 'mutant')."""
    r = {}
    for k in CLASSES:
        sa, sb = s.loc[a, f"s_{k}"], s.loc[b, f"s_{k}"]
        r[f"raw_{k}"] = np.log2(sb / sa)
        r[f"R_{k}"] = (sb - t[k]) / (sa - t[k])
    for k in CLASSES:
        r[f"adj_{k}"] = np.log2(r[f"R_{k}"] / r["R_quiet"]) if r[f"R_{k}"] > 0 and r["R_quiet"] > 0 else np.nan
    return r


def main():
    s, t = load()
    rows = []
    # labelled pairs as in library_enrichment.tsv
    for p, (c, m) in {"260810_p1": ("Ring1Bctrl1", "Ring1Bmut1"), "260810_p2": ("Ring1Bctrl2", "Ring1Bmut2"),
                      "260810_p3": ("Ring1Bctrl3", "Ring1Bmut3"), "260430_p4": ("Ring1Bctrl4", "Ring1Bmut4")}.items():
        assert s.loc[c, "pair"] == p and s.loc[m, "pair"] == p
        rows.append({"kind": "labelled_pair", "unit": p, "deleted": p in DELETED, "A": c, "B": m, **contrast(c, m, s, t)})
    ctrls = ["Ring1Bctrl1", "Ring1Bctrl2", "Ring1Bctrl3"]
    for a, b in combinations(ctrls, 2):
        rows.append({"kind": "null_ctrl_ctrl", "unit": f"{a}->{b}", "deleted": np.nan, "A": a, "B": b, **contrast(a, b, s, t)})
    rows.append({"kind": "null_mut_mut_undeleted", "unit": "Ring1Bmut1->Ring1Bmut2", "deleted": np.nan,
                 "A": "Ring1Bmut1", "B": "Ring1Bmut2", **contrast("Ring1Bmut1", "Ring1Bmut2", s, t)})
    for a in ["Ring1Bmut1", "Ring1Bmut2"]:
        rows.append({"kind": "deleted_vs_undeleted_mut", "unit": f"{a}->Ring1Bmut3", "deleted": np.nan,
                     "A": a, "B": "Ring1Bmut3", **contrast(a, "Ring1Bmut3", s, t)})
    D = pd.DataFrame(rows)
    D.to_csv(OUT / "opus_pair_contrasts.tsv", sep="\t", index=False, float_format="%.4f")
    show = ["R_quiet"] + [f"raw_{k}" for k in ["me3_only", "ov_up", "ov_down", "hox"]] + \
           [f"adj_{k}" for k in ["me3_only", "active", "bivalent", "ov_up", "ov_down", "hox"]]
    pd.set_option("display.width", 260)
    print(D[["kind", "unit"] + show].round(3).to_string(index=False))
    lab = D[D.kind == "labelled_pair"]
    summ = pd.DataFrame({
        "all4": lab[show].mean(),
        "deleted_p3_p4": lab[lab.deleted == True][show].mean(),
        "undeleted_p1_p2": lab[lab.deleted == False][show].mean(),
        "null_ctrl_ctrl_mean_abs": D[D.kind == "null_ctrl_ctrl"][show].abs().mean(),
        "null_ctrl_ctrl_max_abs": D[D.kind == "null_ctrl_ctrl"][show].abs().max(),
        "mut3_vs_mut1_mut2_mean": D[D.kind == "deleted_vs_undeleted_mut"][show].mean(),
    })
    summ.to_csv(OUT / "opus_pair_summary.tsv", sep="\t", float_format="%.4f")
    print(summ.round(3).to_string())

    # compartment-matched domain-minus-quiet (compartment_matched.py), per unit
    C = pd.read_csv(UC / "counts_ring1b.tsv.gz", sep="\t", dtype={"unit": str})
    C = C[(C.cls != "unreadable") & (C.pc_ref == "adultPC1") & (C.pcq >= 0)]
    T = pd.read_csv(UC / "territory_bins.tsv", sep="\t")
    tot = C.groupby("name").n.sum()
    C["cls2"] = C.cls.replace({"quiet_inter": "quiet", "quiet_genic": "quiet"})
    g = C.groupby(["name", "unit", "genotype", "cls2", "pcq", "dist"]).n.sum().reset_index()
    g["l"] = np.log2((g.n + 0.5) / g.name.map(tot))
    m = g.groupby(["unit", "genotype", "cls2", "pcq", "dist"]).l.mean().unstack("genotype").dropna()
    m["eff"] = m.mut - m.ctrl
    e = m.eff.unstack("cls2")
    T["cls2"] = T.cls.replace({"quiet_inter": "quiet", "quiet_genic": "quiet"})
    TT = T.groupby(["cls2", "pcq", "dist"]).bins.sum()
    out = []
    for focal in ["me3_only", "active"]:
        d = (e[focal] - e["quiet"]).dropna().reset_index()
        d["w"] = [TT.get((focal, q, sd), 0) for q, sd in zip(d.pcq, d.dist)]
        d = d[d.w > 0]
        for pc, sel in [("all", d.pcq >= 0), ("B(q0-1)", d.pcq <= 1), ("A(q3-4)", d.pcq >= 3)]:
            for u, z in d[sel].groupby("unit"):
                out.append({"focal": focal, "pc": pc, "unit": u, "contrast": np.average(z[0], weights=z.w)})
    O = pd.DataFrame(out)
    unitmap = {"260810_pair1": "260810_p1", "260810_pair2": "260810_p2", "260810_pair3": "260810_p3",
               "260430_pair5": "260430_p4"}
    assert set(O.unit) == set(unitmap), set(O.unit)
    O["pair"] = O.unit.map(unitmap)
    O["deleted"] = O.pair.isin(DELETED)
    O.to_csv(OUT / "compartment_matched_by_pair.tsv", sep="\t", index=False, float_format="%.4f")
    W = O.pivot_table(index=["focal", "pc"], columns="pair", values="contrast")
    W["mean_all4"] = W[list(unitmap.values())].mean(axis=1)
    W["deleted_p3_p4"] = W[sorted(DELETED)].mean(axis=1)
    W["undeleted_p1_p2"] = W[sorted(UNDELETED)].mean(axis=1)
    print(W.round(3).to_string())
    W.to_csv(OUT / "compartment_matched_by_pair_wide.tsv", sep="\t", float_format="%.4f")


if __name__ == "__main__":
    main()
