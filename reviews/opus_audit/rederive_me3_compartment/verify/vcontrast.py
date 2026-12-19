# research/reviews/opus_audit/rederive_me3_compartment/verify/vcontrast.py
"""Verifier's computation of (a) and (b) from vcount.py outputs, plus comparison with Opus and the auditor.

(a) adult H3K27me3: share = cell count / readable total (classes 0-3); effect = log2(mut/ctrl) per
    numbered pair; also swapped 2025-04-01 pairing, the 2025-04-01 date unit (geometric means 2 v 2),
    and the exact-midpoint (no 50 bp binning) definition.
(b) per unit and (distance stratum, PC1 quintile) cell: d = [mean_mut l_me3 - mean_ctrl l_me3] -
    [mean_mut l_quiet - mean_ctrl l_quiet], with l = log2((n + 0.5) / tot), tot = classes 0-3 with PC1;
    mean over libraries of a genotype within the unit (zero counts kept). Combined over cells with
    me3_only and quiet territory > 0 by a mean weighted by me3_only territory (50 bp bins) in the cell.
    Sides: all quintiles, B = q0-1, A = q3-4. Conventions: qu (Opus) and qt (territory-weighted).
    Also a control-fragment-weighted variant (weights = summed control me3_only counts in the cell).
Usage: python vcontrast.py LABELS.npz COUNTDIR OUTDIR
"""
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

CH = [f"chr{i}" for i in range(1, 20)]
HERE = Path(__file__).resolve().parent
AUD = HERE.parent / "results"
OPUS = Path("/data2/codex/research/investigations/ub_composition/compartment/matched_contrasts.tsv")


def territory(labfile):
    z = np.load(labfile)
    out = {}
    for q in ["qu", "qt"]:
        t = np.zeros(180, np.int64)
        for c in CH:
            t += np.bincount((z[f"cls__{c}"].astype(np.int64) * 6 + z[f"dist__{c}"]) * 6 + z[f"{q}__{c}"], minlength=180)
        out[q] = t.reshape(5, 6, 6)
    return out


def part_a(L, C, out):
    x = L[L.assay == "me3_adult"].copy()
    rec = []
    for r in x.itertuples():
        ka = C[r.id]["ka"].reshape(5, 4)
        ex = C[r.id]["ex"]
        tot = ka[:4].sum()
        rec.append(dict(name=r.name, unit=r.unit, genotype=r.genotype, readable=tot, n_up=ka[2, 1], n_none=ka[2, 0],
                        s_up=ka[2, 1] / tot, s_none=ka[2, 0] / tot, ex_tot=ex[0], ex_up=ex[1], ex_none=ex[4],
                        sx_up=ex[1] / ex[0], sx_none=ex[4] / ex[0]))
    S = pd.DataFrame(rec)
    S.to_csv(out / "a_library_shares.tsv", sep="\t", index=False)
    S["num"] = S.name.str[-1]
    ctrl = S[S.genotype == "ctrl"].set_index("num")
    mut = S[S.genotype == "mut"].set_index("num")
    rows = []
    for pairing, pairs in [("numbered", [("1", "1"), ("2", "2"), ("3", "3"), ("4", "4")]),
                           ("swapped_2025-04-01", [("1", "1"), ("2", "2"), ("3", "4"), ("4", "3")])]:
        for cn, mn in pairs:
            for kind, a, b in [("bin", "s_up", "s_none"), ("exact_midpoint", "sx_up", "sx_none")]:
                rows.append(dict(pairing=pairing, unit=f"Ctrl{cn}/Mut{mn}", definition=kind,
                                 up=np.log2(mut.loc[mn, a] / ctrl.loc[cn, a]), none=np.log2(mut.loc[mn, b] / ctrl.loc[cn, b])))
    for kind, a, b in [("bin", "s_up", "s_none"), ("exact_midpoint", "sx_up", "sx_none")]:
        g = lambda df, col: np.mean(np.log2(df.loc[["3", "4"], col]))
        rows.append(dict(pairing="date_2025-04-01", unit="Ctrl3+4/Mut3+4", definition=kind,
                         up=g(mut, a) - g(ctrl, a), none=g(mut, b) - g(ctrl, b)))
    R = pd.DataFrame(rows)
    R["up_minus_none"] = R.up - R.none
    R.to_csv(out / "a_effects.tsv", sep="\t", index=False, float_format="%.6f")
    # comparison with Opus's class_overlay_pair_effects and the auditor's table
    op = pd.read_csv("/data2/codex/research/investigations/ub_composition/other_assays/results/class_overlay_pair_effects.tsv", sep="\t")
    op = op[op.assay == "H3K27me3_adult"].sort_values("pair")
    au = pd.read_csv(AUD / "a_me3_up_vs_none_effects.tsv", sep="\t")
    au = au[(au.definition == "bin_active3_up_vs_none") & (au.pairing == "numbered")]
    mine = R[(R.pairing == "numbered") & (R.definition == "bin")].reset_index(drop=True)
    cmp = pd.DataFrame({"unit": mine.unit, "verifier_up": mine.up, "opus_up": op.active__up.to_numpy(),
                        "auditor_up": au.up.to_numpy(), "verifier_none": mine.none, "opus_none": op.active__none.to_numpy(),
                        "auditor_none": au.none.to_numpy()})
    cmp.to_csv(out / "a_compare.tsv", sep="\t", index=False, float_format="%.6f")
    print("\n(a) per-library shares\n", S.drop(columns=["num"]).to_string(index=False))
    print("\n(a) effects\n", R.round(4).to_string(index=False))
    print("\n(a) comparison (numbered pairs, bin-level)\n", cmp.round(5).to_string(index=False))
    print("max |verifier-opus| up/none:", np.abs(cmp.verifier_up - cmp.opus_up).max(), np.abs(cmp.verifier_none - cmp.opus_none).max())
    print("means numbered bin: up %.4f none %.4f" % (mine.up.mean(), mine.none.mean()))


def part_b(L, C, T, out):
    rows = []
    for assay in ["ub_adult", "ring1b_half", "ring1b_full", "me3_p12_half", "me3_p12_full", "me1_adult", "me3_adult"]:
        x = L[L.assay == assay]
        for q in ["qu", "qt"]:
            key = "kbu" if q == "qu" else "kbt"
            lg = {}
            for r in x.itertuples():
                k = C[r.id][key].reshape(5, 6, 6)
                tot = k[:4, :, :5].sum()
                lg[r.id] = np.log2((k[[0, 1], :, :5] + 0.5) / tot)          # (quiet, me3) x dist x q
            terr_me3 = T[q][1, :, :5].astype(float)
            terr_q = T[q][0, :, :5]
            for unit, ux in x.groupby("unit"):
                eff = (np.mean([lg[i] for i in ux[ux.genotype == "mut"].id], 0)
                       - np.mean([lg[i] for i in ux[ux.genotype == "ctrl"].id], 0))
                d = eff[1] - eff[0]                                           # dist x q
                cw = sum(C[i][key].reshape(5, 6, 6)[1, :, :5] for i in ux[ux.genotype == "ctrl"].id).astype(float)
                ok = (terr_me3 > 0) & (terr_q > 0)
                for side, qs in [("all", [0, 1, 2, 3, 4]), ("B", [0, 1]), ("A", [3, 4])]:
                    msk = ok.copy()
                    msk[:, [i for i in range(5) if i not in qs]] = False
                    for wname, W in [("territory", terr_me3), ("ctrl_fragments", cw)]:
                        rows.append(dict(assay=assay, quintiles=q, weights=wname, side=side, unit=unit,
                                         value=float(np.sum(d[msk] * W[msk]) / np.sum(W[msk])), n_cells=int(msk.sum())))
    R = pd.DataFrame(rows)
    R.to_csv(out / "b_per_unit.tsv", sep="\t", index=False, float_format="%.6f")
    M = R.groupby(["assay", "quintiles", "weights", "side"]).value.agg(mean="mean", n_units="size",
                                                                         n_neg=lambda v: int((v < 0).sum())).reset_index()
    M.to_csv(out / "b_means.tsv", sep="\t", index=False, float_format="%.6f")
    print("\n(b) means\n", M.round(4).to_string(index=False))
    # comparison with Opus means (O3 used half-pair RING1B / P12 me3 files) and the auditor's per-unit values
    op = pd.read_csv(OPUS, sep="\t")
    op = op[op.focal == "me3_only"]
    amap = {"ub_adult": ("ub", "adult"), "ring1b_half": ("ring1b", "adult"), "me3_p12_half": ("me3", "P12"), "me1_adult": ("me1", "adult")}
    smap = {"all": "all", "B": "B(q0-1)", "A": "A(q3-4)"}
    cm = []
    for a, (mk, age) in amap.items():
        for s, ps in smap.items():
            o = op[(op.mark == mk) & (op.age == age) & (op.pc == ps)]
            v = M[(M.assay == a) & (M.quintiles == "qu") & (M.weights == "territory") & (M.side == s)]
            vt = M[(M.assay == a) & (M.quintiles == "qt") & (M.weights == "territory") & (M.side == s)]
            cm.append(dict(assay=a, side=s, opus_mean=o["mean"].iloc[0], verifier_opus_spec=v["mean"].iloc[0],
                           verifier_territory_quintiles=vt["mean"].iloc[0], opus_n_neg=int(o.n_neg.iloc[0]),
                           verifier_n_neg=int(v.n_neg.iloc[0])))
    CM = pd.DataFrame(cm)
    CM["diff_opus_spec"] = CM.verifier_opus_spec - CM.opus_mean
    CM["diff_territory_vs_opus"] = CM.verifier_territory_quintiles - CM.opus_mean
    CM.to_csv(out / "b_compare_opus_means.tsv", sep="\t", index=False, float_format="%.6f")
    print("\n(b) vs Opus matched_contrasts means\n", CM.round(4).to_string(index=False))
    # auditor per-unit values
    au = pd.read_csv(AUD / "b_spec_comparison_wide.tsv", sep="\t")
    au_map = {("ub", "adult"): "ub_adult", ("ring1b", "adult"): "ring1b_half", ("me3", "P12"): "me3_p12_half", ("me1", "adult"): "me1_adult"}
    au["assay"] = [au_map.get((m, a)) for m, a in zip(au.mark, au.age)]
    au["side2"] = au.side.replace({"pooled": "all"})
    U = R[(R.weights == "territory")].pivot_table(index=["assay", "side", "unit"], columns="quintiles", values="value").reset_index()
    print("auditor wide-table units:", sorted(au.unit.unique()))
    return R, M, CM, U, au


def main(labfile, countdir, outdir):
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    print("start", datetime.now(timezone.utc).isoformat())
    L = pd.read_csv(HERE / "libraries.tsv", sep="\t", dtype=str)
    C = {i: dict(np.load(Path(countdir) / f"{i}.npz")) for i in L.id}
    T = territory(labfile)
    part_a(L, C, out)
    R, M, CM, U, au = part_b(L, C, T, out)
    # unit-level comparison with auditor (Opus-replica and blind primary columns)
    def unit_key(assay, u):
        return u          # the auditor's wide table uses the same unit labels (e.g. 260430_pair5)
    U["akey"] = [unit_key(a, u) for a, u in zip(U.assay, U.unit)]
    au["akey"] = au.unit.astype(str)
    J = U.merge(au[["assay", "side2", "akey", "replica_opus", "blind_primary"]], left_on=["assay", "side", "akey"],
                right_on=["assay", "side2", "akey"], how="inner")
    J["d_qu_vs_auditor_opus_replica"] = J.qu - J.replica_opus
    J["d_qt_vs_auditor_blind_primary"] = J.qt - J.blind_primary
    J.to_csv(out / "b_compare_auditor_units.tsv", sep="\t", index=False, float_format="%.6f")
    print("\n(b) unit comparison with auditor: n =", len(J),
          "max |qu - auditor Opus replica| =", J.d_qu_vs_auditor_opus_replica.abs().max(),
          "max |qt - auditor blind primary| =", J.d_qt_vs_auditor_blind_primary.abs().max())
    print(J[["assay", "side", "unit", "qu", "replica_opus", "qt", "blind_primary"]].round(4).to_string(index=False))
    # F1: full minus half under Opus spec, per unit
    F = R[(R.quintiles == "qu") & (R.weights == "territory")]
    rows = []
    for a in ["ring1b", "me3_p12"]:
        h = F[F.assay == f"{a}_half"].set_index(["side", "unit"]).value.rename("half")
        f = F[F.assay == f"{a}_full"].set_index(["side", "unit"]).value.rename("full")
        d = pd.concat([h, f], axis=1, join="inner").reset_index()
        assert len(d) == len(h) == len(f)
        d["full_minus_half"] = d.full - d.half
        d["assay"] = a
        rows.append(d)
    F1 = pd.concat(rows)
    F1.to_csv(out / "f1_full_minus_half.tsv", sep="\t", index=False, float_format="%.6f")
    print("\nF1 full minus half (Opus spec, per unit)\n", F1.round(4).to_string(index=False))
    print("max |full-half| per unit:", F1.full_minus_half.abs().max(), "n beyond 0.03:", int((F1.full_minus_half.abs() > 0.03).sum()), "of", len(F1))
    print("end", datetime.now(timezone.utc).isoformat())


if __name__ == "__main__":
    main(*sys.argv[1:4])
