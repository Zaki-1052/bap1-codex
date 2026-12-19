# research/investigations/ub_composition/code/figure_polycomb.py
"""Second figure: Polycomb-related class shares across assays, and the H3K27me3 peak-selection check.

Panels A-E: log2 mutant/control share per class; dots = numbered same-date pairs (RING1B: same-run pairs);
bars = mean of pairs. Classes are control-defined (labels_50bp.npz) plus the adult DiffBind H2AK119ub
up/down overlays and the Hox clusters (GENCODE Hox spans +/-10 kb). Sources:
  adult H2AK119ub: results/library_shares.tsv (this study) and other_assays/results/hox_pair_effects.tsv
  others: other_assays/results/unit_effects.tsv (route pairs, unique fragments, pair units) and hox_pair_effects.tsv
Panel F: H3K27me3 domain-minus-quiet by region set and collection date (results/me3_selection_check.tsv).

Revised after the Opus closing audit (December 19, 2026, final render 21:45 UTC; research/reviews/opus_audit/docfix/):
panel C (adult RING1B) uses the three 260810 same-run pairs that the PI designated (research/memory/pi_notes.md).
The 260430 pair is drawn as open markers and left out of the mean bar. Raw RING1B shares follow a signal-fraction
difference between pairs (ring1b_propagation), so raw RING1B losses should not be read as Bap1 effects.
Sensitivity rows in figure_polycomb_data.tsv are labelled "Sensitivity: ..." so that panel "C " rows stay unique.
Labels and captions changed; no input or class definition changed.
"""
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
R = "/data2/codex/research/investigations/ub_composition/"
BLUE, ORANGE, AQUA, GRAY, INK, INK2 = "#257de0", "#f47230", "#00b894", "#9a9a9a", "#191919", "#666666"
plt.rcParams.update({"font.size": 8, "axes.edgecolor": "#bdbdbd", "axes.spines.top": False, "axes.spines.right": False,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.labelcolor": INK})
CLS = [("me3_only", "H3K27me3-only domains"), ("hox", "Hox clusters"), ("ov_down", "DiffBind H2AK119ub down"),
       ("ov_up", "DiffBind H2AK119ub up"), ("active", "Control active sites"), ("quiet", "Quiet chromatin")]
hox = pd.read_csv(R + "other_assays/results/hox_pair_effects.tsv", sep="\t")
U = pd.read_csv(R + "other_assays/results/unit_effects.tsv", sep="\t", dtype={"unit": str})
U = U[(U.route == "pairs") & (U.dedup == "unique") & (U.unit_type == "pair")]

def adult_ub():
    L = pd.read_csv(R + "results/library_shares.tsv", sep="\t", dtype={"date": str})
    L = L[L["mark"] == "H2AK119ubLate"].copy()
    L["idx"] = L.public_name.str.extract(r"(\d+)$")[0]
    out = {}
    for c in ["me3_only", "ov_down", "ov_up", "active", "quiet"]:
        vals = []
        for i, g in L.groupby("idx"):
            m, k = g[g.genotype == "mut"], g[g.genotype == "ctrl"]
            vals.append(float(np.log2(m[f"s_{c}"].iloc[0] / k[f"s_{c}"].iloc[0])))
        out[c] = np.array(vals)
    out["hox"] = hox[hox.assay == "H2AK119ub_adult_reference"].log2_share_ratio.to_numpy()
    return out

def other(assay, keep=None):
    """Pair values per class. keep: optional unit-name prefix (e.g. '260810_'); returns (kept, dropped)."""
    s = U[U.assay == assay].sort_values("unit")
    h = hox[hox.assay == assay].sort_values("pair")
    cls = ["me3_only", "ov_down", "ov_up", "active", "quiet"]
    if keep is None:
        out = {c: s[c].to_numpy(dtype=float) for c in cls}
        out["hox"] = h.log2_share_ratio.to_numpy()
        return out
    sk, sd = s[s.unit.str.startswith(keep)], s[~s.unit.str.startswith(keep)]
    hk, hd = h[h.pair.str.startswith(keep)], h[~h.pair.str.startswith(keep)]
    assert list(sk.unit) == list(hk.pair) and list(sd.unit) == list(hd.pair), "unit and Hox pair names differ"
    kept = {c: sk[c].to_numpy(dtype=float) for c in cls}; kept["hox"] = hk.log2_share_ratio.to_numpy()
    drop = {c: sd[c].to_numpy(dtype=float) for c in cls}; drop["hox"] = hd.log2_share_ratio.to_numpy()
    return kept, drop, list(sk.unit), list(sd.unit)

ring_kept, ring_drop, ring_units, ring_other = other("RING1B_adult", keep="260810_")
assert len(ring_units) == 3 and ring_other == ["260430_p4"], (ring_units, ring_other)

panels = [("A  Adult H2AK119ub (6 pairs, raw shares)", adult_ub(), BLUE), ("B  P12 H2AK119ub (4 pairs, raw shares)", other("H2AK119ub_P12"), BLUE),
          ("C  Adult RING1B (3 260810 pairs, raw shares)", ring_kept, AQUA), ("D  Adult H3K27me3 (4 pairs, raw shares)", other("H3K27me3_adult"), ORANGE),
          ("E  P12 H3K27me3 (4 pairs, raw shares)", other("H3K27me3_P12"), ORANGE)]
fig, ax = plt.subplots(2, 3, figsize=(11.5, 6.8))
rows = []
for k, (title, data, col) in enumerate(panels):
    a = ax.flat[k]
    for i, (c, lab) in enumerate(CLS):
        v = data[c]
        a.scatter(v, np.full(v.size, i), s=13, color=col, alpha=0.5, linewidths=0, zorder=3)
        a.plot([v.mean()] * 2, [i - 0.25, i + 0.25], color=col, lw=2.5, zorder=4)
        rows.append({"panel": title, "class": lab, "mean": v.mean(), "min": v.min(), "max": v.max(), "n_units": v.size})
        if data is ring_kept:  # 260430 pair as a sensitivity: open markers, not in the mean
            w = ring_drop[c]
            a.scatter(w, np.full(w.size, i), s=16, facecolors="none", edgecolors=col, linewidths=0.9, zorder=3)
            rows.append({"panel": "Sensitivity: adult RING1B 260430 pair (panel C open markers, not in the mean)", "class": lab,
                         "mean": w.mean(), "min": w.min(), "max": w.max(), "n_units": w.size})
    if data is ring_kept:
        a.text(0.01, -0.235, "Filled: 260810 pairs (bar = their mean). Open: 260430 pair.\n"
               "Raw RING1B shares follow a signal-fraction difference between pairs;\n"
               "raw losses should not be read as Bap1 effects. Robust: gain at H2AK119ub-up sites after scaling.",
               transform=a.transAxes, fontsize=6, color=INK2, va="top")
    a.axvline(0, color=GRAY, lw=0.8)
    a.set_yticks(range(len(CLS)), [l for _, l in CLS] if k % 3 == 0 else [""] * len(CLS))
    a.invert_yaxis()
    a.set_xlim(-1.45, 1.15)
    a.set_title(title, loc="left", fontsize=9, color=INK)
    a.set_xlabel("log2 mutant / control share")
# F
S = pd.read_csv(R + "results/me3_selection_check.tsv", sep="\t")
names = {"ctrl_adult": "Adult control peaks", "me3late2022": "2022 peak regions", "p12_ctrl": "P12 control peaks", "mut_adult": "Mutant-defined peaks (mirror)"}
f = ax.flat[5]
for i, (k_, lab) in enumerate(names.items()):
    v = S[S["set"] == k_].domain_minus_quiet.to_numpy()
    f.scatter(v, np.full(v.size, i), s=16, color=ORANGE, alpha=0.6, linewidths=0, zorder=3)
    f.plot([v.mean()] * 2, [i - 0.25, i + 0.25], color=ORANGE, lw=2.5)
f.axvline(0, color=GRAY, lw=0.8)
f.set_yticks(range(4), list(names.values()))
f.yaxis.tick_right(); f.spines["right"].set_visible(False)
f.invert_yaxis()
f.set_xlim(-0.6, 0.1)
f.set_xlabel("H3K27me3 domains minus quiet (log2)")
f.set_title("F  Adult H3K27me3 domain share by region set", loc="left", fontsize=9, color=INK)
f.text(0.01, -0.235, "Dots: 3 collection dates", transform=f.transAxes, fontsize=6.5, color=INK2)
fig.text(0.01, 0.005, "Classes defined from adult control peaks; DiffBind overlays from adult H2AK119ub calls. Shares are relative to each library's readable fragments; no absolute scale.",
         fontsize=6.5, color=INK2)
fig.tight_layout(rect=(0, 0.02, 1, 1), h_pad=3.4, w_pad=1.2)
for ext in ["pdf", "png"]:
    fig.savefig(R + f"figures/polycomb_classes.{ext}", dpi=200)
pd.DataFrame(rows).to_csv(R + "results/figure_polycomb_data.tsv", sep="\t", index=False)
print(pd.DataFrame(rows).round(3).to_string(index=False))
