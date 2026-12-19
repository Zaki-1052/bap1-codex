# research/reviews/opus_audit/gst_scale/verify/code/v_heldout.py
"""Independent scale-free enrichment test (GS3) and per-batch no-sig aggregate (GS2), from my own window counts
(v_wincov.sh: MAPQ>=30 reads overlapping each of the 199,515 autosomal lab windows; not fragments).

Window sets
  A. 250917-selected (my rule, written before looking at held-out batches): per window, log2 share
     y = log2((count + 0.5) / library MAPQ>=30 autosomal reads * 1e6) in the 10 250917 libraries;
     Welch t-test mut vs ctrl; UP = p < 0.001 and mean difference > 0.5; DOWN = p < 0.001 and < -0.5;
     NS = p > 0.5. Windows with mean 250917 count < 5 excluded from selection.
  C. (added after the first run, to match the auditor's set size of 6,755 UP) 250917-selected by BH < 0.05 on the
     same Welch p values (eligible windows), sign of the mean difference; and D. the 6,755 eligible windows with
     positive mean difference and smallest Welch p.
  B. Lab sets (FDR < 0.05; selected on 250724 + 250917, so 250724 is in-sample; P12, P13, 260404 held out).
  Matched NS control for each UP set: for every UP window, the NS window (same set definition) with the closest
     control mean count in the selecting libraries (250917 controls for A; lab Conc_ctrl for B), sampled
     without replacement within 50 quantile strata of that control level (seed 1).
Per library: E_set = log2(reads in set / reads in all windows). A per-library factor cancels.
Contrast per batch: mean E (mut) - mean E (ctrl), with each group's range.
Per-batch no-sig aggregate: log2 of (sum of reads in lab NS windows / library total), mut minus ctrl means.
Outputs: verify/results/v_heldout_contrasts.tsv, v_heldout_libraries.tsv, v_ns_aggregate.tsv
"""
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats

OUT = Path(__file__).resolve().parents[1] / "results"
SCR = Path("/data2/codex/work/scratch/opus_audit/gst_scale_verify")
lib = pd.read_csv("/data2/codex/research/reviews/opus_audit/gst_scale/results/lib_table.tsv", sep="\t", dtype={"batch": str})
lib["grp"] = lib.stage + "_" + lib.batch
ann = pd.read_csv("/data2/codex/repos/mariner_hi-c/peaks/mecp2/MeCP2_annotated.txt", sep="\t", quoting=3,
                  usecols=["seqnames", "Conc_ctrl", "Fold", "FDR"])
C, TOT = {}, {}
for t in lib.track:
    w = pd.read_csv(SCR / f"wincov_{t}.tsv", sep="\t", header=None, names=["row", "n"])
    C[t] = w.set_index("row").n
    TOT[t] = float(pd.read_csv(SCR / f"wintotal_{t}.tsv", sep="\t", header=None)[1].iloc[0])
C = pd.DataFrame(C)
assert len(C) == 199515 and C.index.is_unique
ann = ann.loc[C.index]
print("windows", len(C))

# --- set A: selected on 250917 only
s917 = lib[(lib.stage == "adult") & (lib.batch == "250917")]
c917 = list(s917[s917.genotype == "ctrl"].track); m917 = list(s917[s917.genotype == "mut"].track)
Y = np.log2((C[c917 + m917] + 0.5) / pd.Series({t: TOT[t] for t in c917 + m917}) * 1e6)
t_, p_ = stats.ttest_ind(Y[m917], Y[c917], axis=1, equal_var=False)
d_ = Y[m917].mean(1) - Y[c917].mean(1)
elig = C[c917 + m917].mean(1) >= 5
upA = elig & (p_ < 0.001) & (d_ > 0.5); dnA = elig & (p_ < 0.001) & (d_ < -0.5); nsA = elig & (p_ > 0.5)
print("set A (250917): UP", int(upA.sum()), "DOWN", int(dnA.sum()), "NS", int(nsA.sum()))

from scipy.stats import false_discovery_control
pe = pd.Series(np.nan, index=C.index); pe[elig] = false_discovery_control(np.asarray(p_)[elig.to_numpy()], method="bh")
upC = elig & (pe < 0.05) & (d_ > 0); dnC = elig & (pe < 0.05) & (d_ < 0)
cand = pd.Series(np.asarray(p_), index=C.index)[elig & (d_ > 0)].sort_values()
upD = pd.Series(False, index=C.index); upD.loc[cand.index[:6755]] = True
print("set C (250917, BH<0.05): UP", int(upC.sum()), "DOWN", int(dnC.sum()), "; set D top-6,755 UP", int(upD.sum()))
lab_up = (ann.FDR < 0.05) & (ann.Fold > 0); lab_dn = (ann.FDR < 0.05) & (ann.Fold < 0); lab_ns = ann.FDR >= 0.05
print("set B (lab): UP", int(lab_up.sum()), "DOWN", int(lab_dn.sum()), "NS", int(lab_ns.sum()))
print("overlap A-UP with lab UP:", int((upA & lab_up).sum()))

rng = np.random.default_rng(1)


def matched(up, ns, level):
    """For each UP window draw one NS window from the same quantile stratum of the control level."""
    q = pd.qcut(level[up | ns], 50, labels=False, duplicates="drop")
    qu = q[up[up | ns].to_numpy()]; qn = q[ns[up | ns].to_numpy()]
    pick = []
    for k, n_need in qu.value_counts().items():
        pool = qn[qn == k].index.to_numpy()
        pick.extend(rng.choice(pool, size=min(n_need, len(pool)), replace=False))
    m = pd.Series(False, index=up.index); m.loc[pick] = True
    return m


ctrl917 = C[c917].mean(1)
mA = matched(upA, nsA, np.log2(ctrl917 + 0.5))
mB = matched(lab_up, lab_ns, ann.Conc_ctrl)
print("matched NS sizes A", int(mA.sum()), "B", int(mB.sum()))
print("control level, UP vs matched NS (A, 250917 ctrl mean count): %.1f vs %.1f" % (ctrl917[upA].median(), ctrl917[mA].median()))
print("control level, UP vs matched NS (B, Conc_ctrl): %.2f vs %.2f" % (ann.Conc_ctrl[lab_up].median(), ann.Conc_ctrl[mB].median()))

mC = matched(upC, nsA, np.log2(ctrl917 + 0.5)); mD = matched(upD, nsA, np.log2(ctrl917 + 0.5))
sets = {"C_up": upC, "C_down": dnC, "C_matchedNS": mC, "D_up": upD, "D_matchedNS": mD, "A_up": upA, "A_down": dnA, "A_matchedNS": mA, "B_up": lab_up, "B_down": lab_dn, "B_matchedNS": mB}
allw = C.sum(0)
L = []
for t in lib.track:
    r = lib[lib.track == t].iloc[0]
    row = dict(track=t, grp=r.grp, genotype=r.genotype, frip_all_windows=np.log2(allw[t] / TOT[t]))
    for k, m in sets.items():
        row[f"E_{k}"] = np.log2(C.loc[m.to_numpy(), t].sum() / allw[t])
    row["NS_aggregate_share"] = np.log2(C.loc[lab_ns.to_numpy(), t].sum() / TOT[t])
    L.append(row)
L = pd.DataFrame(L)
L.to_csv(OUT / "v_heldout_libraries.tsv", sep="\t", index=False)
cols = [c for c in L.columns if c.startswith("E_")] + ["frip_all_windows", "NS_aggregate_share"]
rows = []
for g, s in L.groupby("grp"):
    row = dict(grp=g, n_ctrl=int((s.genotype == "ctrl").sum()), n_mut=int((s.genotype == "mut").sum()))
    for c in cols:
        a = s[s.genotype == "ctrl"][c]; b = s[s.genotype == "mut"][c]
        row[c] = b.mean() - a.mean()
        row[c + "_disjoint"] = bool(b.min() > a.max() or b.max() < a.min())
    rows.append(row)
R = pd.DataFrame(rows)
R.to_csv(OUT / "v_heldout_contrasts.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print(R[["grp", "n_ctrl", "n_mut"] + cols].round(3).to_string())
print(R[["grp"] + [c + "_disjoint" for c in cols]].to_string())
