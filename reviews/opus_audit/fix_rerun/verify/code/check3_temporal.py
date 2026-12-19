# research/reviews/opus_audit/fix_rerun/verify/code/check3_temporal.py
"""Checks 2 and 3 (temporal): recount from the fragment parquets with independent code and reproduce
  - P12 H2AK119ub and H3K27ac effects at canonical elements (mean/min/max over 36 adult splits),
  - held-out control developmental change (canonical and 'neither'), and the all-controls version,
  - level_strata H3K27ac-level deciles (held-out, new) and the old non-held-out version,
asserting that selection, measurement and developmental-change libraries are disjoint in every split.

Does NOT read peak_counts.tsv.gz, libraries.tsv or element_effects.tsv.gz. Shared inputs with the original
(definitions, not results): the K27ac_ctrl.bed peaks, labels_50bp.npz (readable = label < 7), the public
metadata (names, dates, run accessions) and the fragment parquets themselves.
Counting rule (the original's definition): MAPQ >= 30, unique (ch, left, span), midpoint = left + span // 2,
a fragment counts in a peak if start <= midpoint < end (peaks verified non-overlapping, so each midpoint is
assigned to at most one peak with a point-to-interval lookup instead of the original interval-to-points count);
readable total = fragments whose 50 bp midpoint bin has label < 7. CPM = (count + 0.5) / readable * 1e6.
Usage: python check3_temporal.py OUTDIR [reuse]   (reuse = reload my_peak_counts.tsv.gz / my_readable.tsv from OUTDIR)
"""
import itertools
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

OUTD = Path(sys.argv[1]); OUTD.mkdir(parents=True, exist_ok=True)
PEAKS = "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/K27ac_ctrl.bed"
LAB = "/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz"
META = "/data2/codex/research/investigations/fragments/results/public_metadata.tsv"
PUB, OWN = "/data2/codex/work/retained/fragments/", "/data2/codex/work/retained/opus/fragments/"
TOL = 0.002  # fixed before computing


def log(*a):
    print(datetime.now(timezone.utc).strftime("%H:%M:%S"), *a, flush=True)


m = pd.read_csv(META, sep="\t", dtype=str)
m = m[m.public_name.str.match(r"^(H2AK119ub|H3K27ac)(Late|Early)(Ctrl|Mut)\d$")]
L = pd.DataFrame({"name": m.public_name, "date": m.collection_date,
                  "mark": np.where(m.public_name.str.startswith("H2AK119ub"), "ub", "ac"),
                  "age": np.where(m.public_name.str.contains("Late"), "adult", "P12"),
                  "geno": np.where(m.public_name.str.contains("Mut"), "mut", "ctrl")})
L["path"] = np.where(L.age == "adult", PUB + m.run_accession + ".parquet", OWN + m.public_name + ".parquet")
L = L.sort_values("name").reset_index(drop=True)
assert len(L) == 38, len(L)

pk = pd.read_csv(PEAKS, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"])
pk = pk[pk.chrom.isin([f"chr{i}" for i in range(1, 20)])].reset_index(drop=True)
pk["id"] = pk.chrom + ":" + pk.start.astype(str) + "-" + pk.end.astype(str)
pk["ch"] = pk.chrom.str[3:].astype(int)
lab = np.load(LAB)
byc = {}
for c, g in pk.groupby("ch"):
    g = g.sort_values("start")
    assert (g.start.to_numpy()[1:] >= g.end.to_numpy()[:-1]).all()
    byc[c] = (g.start.to_numpy(), g.end.to_numpy(), g.index.to_numpy(), lab[f"lab_chr{c}"])

REUSE = len(sys.argv) > 2 and sys.argv[2] == "reuse"  # reload counts written by an earlier run of this script
counts, readable = {}, {}
for r in ([] if REUSE else L.itertuples()):
    t = pq.read_table(r.path, columns=["ch", "left", "span", "mapq"]).to_pandas()
    t = t[t.mapq >= 30]
    key = (t.ch.to_numpy(np.uint64) << np.uint64(48)) | (t.left.to_numpy(np.uint64) << np.uint64(16)) | t.span.to_numpy(np.uint64)
    key = np.unique(key)
    ch = (key >> np.uint64(48)).astype(np.int64)
    left = ((key >> np.uint64(16)) & np.uint64(0xFFFFFFFF)).astype(np.int64)
    span = (key & np.uint64(0xFFFF)).astype(np.int64)
    mid = left + span // 2
    cnt = np.zeros(len(pk), np.int64); rd = 0
    for c, (s, e, idx, lb) in byc.items():
        mm = mid[ch == c]
        rd += int((lb[np.minimum(mm // 50, lb.size - 1)] < 7).sum())
        j = np.searchsorted(s, mm, side="right") - 1
        ok = (j >= 0) & (mm < e[np.clip(j, 0, None)])
        cnt += np.bincount(idx[j[ok]], minlength=len(pk))
    counts[r.name], readable[r.name] = cnt, rd
    log(r.name, "unique_q30", key.size, "readable", rd, "in_peaks", int(cnt.sum()))
if REUSE:
    C = pd.read_csv(OUTD / "my_peak_counts.tsv.gz", sep="\t", index_col=0)
    Rd = pd.read_csv(OUTD / "my_readable.tsv", sep="\t", index_col=0).readable_total
    assert list(C.index) == list(pk.id) and set(C.columns) == set(L.name)
else:
    C = pd.DataFrame(counts, index=pk.id)
    Rd = pd.Series(readable)
    C.to_csv(OUTD / "my_peak_counts.tsv.gz", sep="\t")
    Rd.rename("readable_total").to_csv(OUTD / "my_readable.tsv", sep="\t")
cpm = (C + 0.5) / Rd * 1e6


def libs(mark, age, dates=None, geno=None):
    s = L[(L.mark == mark) & (L.age == age)]
    if dates is not None:
        s = s[s.date.isin(dates)]
    if geno is not None:
        s = s[s.geno == geno]
    return s


def eff(sub):
    v = []
    for d, g in sub.groupby("date"):
        if set(g.geno) != {"ctrl", "mut"}:
            continue
        v.append(np.log2(cpm[list(g[g.geno == "mut"].name)].mean(axis=1)) - np.log2(cpm[list(g[g.geno == "ctrl"].name)].mean(axis=1)))
    return pd.concat(v, axis=1).mean(axis=1)


def dev(mark, dates=None):
    a = libs(mark, "adult", dates, "ctrl"); p = libs(mark, "P12", None, "ctrl")
    return np.log2(cpm[list(a.name)].mean(axis=1)) - np.log2(cpm[list(p.name)].mean(axis=1)), set(a.name)


base_ok = (C[list(libs("ub", "adult").name)].sum(axis=1) >= 60) & (C[list(libs("ac", "adult").name)].sum(axis=1) >= 60)
log("base_ok", int(base_ok.sum()))
ubd = sorted(libs("ub", "adult").date.unique()); acd = sorted(libs("ac", "adult").date.unique())
p12_ub, p12_ac = eff(libs("ub", "P12")), eff(libs("ac", "P12"))
dev_all = {k: dev(k)[0] for k in ["ub", "ac"]}
rows, disjoint_log = [], []
for su in itertools.combinations(ubd, 2):
    hu = [d for d in ubd if d not in su]
    for sa in [*itertools.combinations(acd, 1), *itertools.combinations(acd, 2)]:
        ha = [d for d in acd if d not in sa]
        S_ub, S_ac, H_ub, H_ac = libs("ub", "adult", su), libs("ac", "adult", sa), libs("ub", "adult", hu), libs("ac", "adult", ha)
        sel_ub, sel_ac, hold_ub, hold_ac = eff(S_ub), eff(S_ac), eff(H_ub), eff(H_ac)
        dub, dub_names = dev("ub", hu); dac, dac_names = dev("ac", ha)
        # disjointness: selection libraries vs measurement and dev-change libraries
        a1 = set(S_ub.name).isdisjoint(set(H_ub.name)) and set(S_ub.name).isdisjoint(dub_names)
        a2 = set(S_ac.name).isdisjoint(set(H_ac.name)) and set(S_ac.name).isdisjoint(dac_names)
        assert a1 and a2, (su, sa)
        disjoint_log.append({"ub_sel": "|".join(su), "ac_sel": "|".join(sa), "sel_ub_libs": ",".join(S_ub.name),
                             "dev_ub_adult_ctrls": ",".join(sorted(dub_names)), "sel_ac_libs": ",".join(S_ac.name),
                             "dev_ac_adult_ctrls": ",".join(sorted(dac_names)), "disjoint": a1 and a2})
        grp = {"canonical": (sel_ub >= 0.5) & (sel_ac <= -0.5), "ubUp_acFlat": (sel_ub >= 0.5) & (sel_ac.abs() < 0.15),
               "acDown_ubFlat": (sel_ac <= -0.5) & (sel_ub.abs() < 0.15), "neither": (sel_ub.abs() < 0.15) & (sel_ac.abs() < 0.15)}
        for gname, mk in grp.items():
            mk = mk & base_ok
            rows.append({"ub_sel": "|".join(su), "ac_sel": "|".join(sa), "group": gname, "n": int(mk.sum()),
                         "adult_ub_heldout": hold_ub[mk].mean(), "adult_ac_heldout": hold_ac[mk].mean(),
                         "p12_ub": p12_ub[mk].mean(), "p12_ac": p12_ac[mk].mean(),
                         "dev_ub_heldout": dub[mk].mean(), "dev_ac_heldout": dac[mk].mean(),
                         "dev_ub_allctrl": dev_all["ub"][mk].mean(), "dev_ac_allctrl": dev_all["ac"][mk].mean()})
R = pd.DataFrame(rows)
R.to_csv(OUTD / "my_heldout_groups.tsv", sep="\t", index=False)
pd.DataFrame(disjoint_log).to_csv(OUTD / "my_split_libraries.tsv", sep="\t", index=False)
S = R.drop(columns=["ub_sel", "ac_sel"]).groupby("group").agg(["mean", "min", "max"])
print(S.round(4).T.to_string())
S.to_csv(OUTD / "my_heldout_summary.tsv", sep="\t")

# --- level_strata (check 2): H3K27ac-level deciles, held-out (new) vs all-controls (old)
E = base_ok[base_ok].index
cp = cpm.loc[E]
ubA, ubB = ["2023-09-27", "2024-07-25"], ["2024-01-03", "2025-05-14"]
new_rows, lvl_log = [], []
for sel, hold in [(ubA, ubB), (ubB, ubA)]:
    e_ub = eff(libs("ub", "adult", hold)).loc[E]
    for dsel in acd:
        lv_l = libs("ac", "adult", [dsel], "ctrl"); ef_l = libs("ac", "adult", [d for d in acd if d != dsel])
        assert set(lv_l.name).isdisjoint(set(ef_l.name)) and set(lv_l.date).isdisjoint(set(ef_l.date))
        lvl_log.append({"ub_hold": "|".join(hold), "level_libs": ",".join(lv_l.name), "ac_effect_libs": ",".join(ef_l.name)})
        lv = np.log2(cp[list(lv_l.name)].mean(axis=1))
        q = pd.qcut(lv, 10, labels=False)
        new_rows.append(pd.DataFrame({"q": q, "ub": e_ub, "ac": eff(ef_l).loc[E]}).groupby("q").mean().assign(split=f"{'|'.join(sel)}|{dsel}"))
NEW = pd.concat(new_rows).groupby(level=0)[["ub", "ac"]].mean()
# old (pre-fix) definition: level from all adult ac controls, ac effect from all ac dates
lv_old = np.log2(cp[list(libs("ac", "adult", None, "ctrl").name)].mean(axis=1))
q_old = pd.qcut(lv_old, 10, labels=False)
old_rows = []
for sel, hold in [(ubA, ubB), (ubB, ubA)]:
    old_rows.append(pd.DataFrame({"q": q_old, "ub": eff(libs("ub", "adult", hold)).loc[E], "ac": eff(libs("ac", "adult")).loc[E]}).groupby("q").mean())
OLD = sum(old_rows) / 2
pd.DataFrame(lvl_log).to_csv(OUTD / "my_level_libraries.tsv", sep="\t", index=False)
LS = pd.concat({"new_heldout": NEW, "old_allctrl": OLD}, axis=1)
LS.to_csv(OUTD / "my_level_strata.tsv", sep="\t")
print(LS.round(4).to_string())
log("done")
