# research/reviews/opus_audit/fix_rerun/verify/code/check3_classes.py
"""Check 3 (classes): recompute from fragment parquets with independent code
  (a) matched domains-minus-quiet and active-minus-quiet (control PC1 quintile x distance-to-H3K27ac cells,
      weighted by focal-class territory) for RING1B (new opus parquets), P12 H3K27me3 (new opus parquets) and,
      as an implementation control on unchanged data, adult H2AK119ub (public parquets);
  (b) Hox after signal-fraction scaling, log2(R_hox / R_quiet), for RING1B from the NEW opus parquets
      (the reported -0.343 was computed from work/retained/polycomb parquets via other_assays).
Does NOT read compartment/counts_*.tsv.gz, territory_bins.tsv, other_assays/results/* or hox_regions.tsv.
Shared inputs (definitions): labels_50bp.npz (classes 0-6, 7 = unreadable), pc1_bins.parquet (adult_ctrl;
quintiles over chr1-19 rows), K27ac_ctrl.bed (merged), GENCODE vM25 gene BED (Hox spans +/- 10 kb), metadata.
Distance: bin centre to nearest merged H3K27ac interval edge, 0 inside; strata <1 (in peak), <5 kb, <20 kb,
<100 kb, <500 kb, >=500 kb. Computed with a single sorted edge array (parity test for inside), not the
original's start/end lookup. Cells with zero fragments are absent (no pseudocount cell); log share uses +0.5.
Usage: python check3_classes.py OUTDIR
"""
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

OUTD = Path(sys.argv[1]); OUTD.mkdir(parents=True, exist_ok=True)
LAB = "/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz"
PC1 = "/data2/codex/work/retained/contacts/pc1_bins.parquet"
AC = "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/K27ac_ctrl.bed"
GENES = "/data2/codex/repos/mariner_hi-c/biomodal/downstream/modality/mm10/gencode.vM25.mouse.genes.annotation.bed.gz"
META = "/data2/codex/research/investigations/fragments/results/public_metadata.tsv"
PUB, OWN = "/data2/codex/work/retained/fragments/", "/data2/codex/work/retained/opus/fragments/"
EDGES = np.array([1, 5000, 20000, 100000, 500000])
NQ, ND = 6, 6  # pcq codes 0-4 plus 5 = unassigned; 6 distance strata


def log(*a):
    print(datetime.now(timezone.utc).strftime("%H:%M:%S"), *a, flush=True)


z = np.load(LAB)
pc = pd.read_parquet(PC1, columns=["chrom", "start", "end", "adult_ctrl"])
pc = pc[pc.chrom.isin([f"chr{i}" for i in range(1, 20)])].copy()
pc["q"] = pd.qcut(pc.adult_ctrl, 5, labels=False)
ac = pd.read_csv(AC, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"])
ANN = {}
for i in range(1, 20):
    c = f"chr{i}"
    lab = z[f"lab_{c}"].astype(np.int64)
    nb = lab.size
    b = np.arange(nb)
    # PC1 quintile per 50 bp bin: the 25 kb row whose [start//50, end//50) contains b
    p = pc[pc.chrom == c].sort_values("start")
    j = np.searchsorted(p.start.to_numpy() // 50, b, side="right") - 1
    ok = (j >= 0) & (b < (p.end.to_numpy() // 50)[np.clip(j, 0, None)])
    q = np.where(ok, p.q.to_numpy()[np.clip(j, 0, None)], 5).astype(np.int64)
    # distance from bin centre to nearest merged interval edge
    iv = ac[ac.chrom == c].sort_values(["start", "end"])
    ms, me = [], []
    for s, e in zip(iv.start, iv.end):
        if ms and s <= me[-1]:
            me[-1] = max(me[-1], e)
        else:
            ms.append(s); me.append(e)
    edges = np.empty(2 * len(ms), np.int64); edges[0::2] = ms; edges[1::2] = me
    cen = b * 50 + 25
    k = np.searchsorted(edges, cen, side="right")
    inside = (k % 2) == 1
    dl = np.where(k > 0, cen - edges[np.clip(k - 1, 0, None)], 10**12)
    dr = np.where(k < edges.size, edges[np.clip(k, None, edges.size - 1)] - cen, 10**12)
    d = np.where(inside, 0, np.minimum(dl, dr))
    ds = np.searchsorted(EDGES, d, side="right")
    ANN[i] = (lab, q, ds)
log("annotations built")
# territory per (cls, q, ds)
terr = np.zeros((8, NQ, ND), np.int64)
for i, (lab, q, ds) in ANN.items():
    np.add.at(terr, (lab, q, ds), 1)


def hox_regions():
    g = pd.read_csv(GENES, sep="\t")
    g = g[g.Name.str.fullmatch(r"Hox[abcd]\d+")]
    return pd.DataFrame([{"cluster": f"Hox{k.upper()}", "ch": int(s.Chromosome.iloc[0]), "start": int(s.Start.min()) - 10000,
                          "end": int(s.End.max()) + 10000, "n": len(s)} for k, s in g.groupby(g.Name.str[3])])


HOX = hox_regions()
HOX.to_csv(OUTD / "my_hox_regions.tsv", sep="\t", index=False)
readable_bins = sum(int((a[0] != 7).sum()) for a in ANN.values())
t_quiet = sum(int(((a[0] == 0) | (a[0] == 1)).sum()) for a in ANN.values()) / readable_bins
hox_bins = 0
for r in HOX.itertuples():
    lb = ANN[r.ch][0][r.start // 50:(r.end - 1) // 50 + 1]
    hox_bins += int((lb != 7).sum())
t_hox = hox_bins / readable_bins
log("t_quiet", t_quiet, "t_hox", t_hox)

# libraries
libs = []
for f in sorted(Path(OWN).glob("RING1B_*.parquet")):
    _, run, idx, g = f.stem.split("_")
    pair = {"1": "260810_p1", "2": "260810_p1", "3": "260810_p2", "4": "260810_p2", "5": "260810_p3", "6": "260810_p3",
            "9": "260430_p4", "10": "260430_p4"}[idx]
    libs.append(("ring1b", f.stem, str(f), pair, g))
m = pd.read_csv(META, sep="\t", dtype=str)
for r in m.itertuples():
    n = r.public_name
    if pd.Series([n]).str.match(r"^H3K27me3Early(Ctrl|Mut)\d$")[0]:
        libs.append(("me3_P12", n, OWN + n + ".parquet", r.collection_date, "mut" if "Mut" in n else "ctrl"))
    if pd.Series([n]).str.match(r"^H2AK119ubLate(Ctrl|Mut)\d$")[0]:
        libs.append(("ub_adult", n, PUB + r.run_accession + ".parquet", r.collection_date, "mut" if "Mut" in n else "ctrl"))
LIB = pd.DataFrame(libs, columns=["assay", "name", "path", "unit", "geno"])
cells, hoxrows = {}, []
for r in LIB.itertuples():
    t = pq.read_table(r.path, columns=["ch", "left", "span", "mapq"]).to_pandas()
    t = t[t.mapq >= 30]
    key = np.unique((t.ch.to_numpy(np.uint64) << np.uint64(48)) | (t.left.to_numpy(np.uint64) << np.uint64(16)) | t.span.to_numpy(np.uint64))
    ch = (key >> np.uint64(48)).astype(np.int64)
    mid = ((key >> np.uint64(16)) & np.uint64(0xFFFFFFFF)).astype(np.int64) + (key & np.uint64(0xFFFF)).astype(np.int64) // 2
    arr = np.zeros((8, NQ, ND), np.int64)
    n_read = n_quiet = n_hox = 0
    for i, (lab, q, ds) in ANN.items():
        mm = mid[ch == i]
        bb = np.minimum(mm // 50, lab.size - 1)
        np.add.at(arr, (lab[bb], q[bb], ds[bb]), 1)
        rd = lab[bb] != 7
        n_read += int(rd.sum()); n_quiet += int((rd & (lab[bb] <= 1)).sum())
        for h in HOX[HOX.ch == i].itertuples():
            n_hox += int((rd & (mm >= h.start) & (mm < h.end)).sum())
    cells[r.name] = arr
    hoxrows.append({"assay": r.assay, "name": r.name, "unit": r.unit, "geno": r.geno, "unique_q30": key.size,
                    "n_readable": n_read, "s_quiet": n_quiet / n_read, "s_hox": n_hox / n_read, "n_hox": n_hox})
    log(r.name, hoxrows[-1])
H = pd.DataFrame(hoxrows)
H.to_csv(OUTD / "my_library_shares.tsv", sep="\t", index=False)

# (a) matched contrasts
CLS2 = {0: "quiet", 1: "quiet", 2: "flank", 3: "ub_other", 4: "active", 5: "bivalent", 6: "me3_only"}
recs = []
for name, arr in cells.items():
    a = arr[:7, :5, :]  # readable classes, assigned quintiles
    tot = a.sum()
    comb = {}
    for ci in range(7):
        comb.setdefault(CLS2[ci], np.zeros((5, ND), np.int64))
        comb[CLS2[ci]] += a[ci]
    for c2, mat in comb.items():
        for qi in range(5):
            for di in range(ND):
                if mat[qi, di] > 0:
                    recs.append((name, c2, qi, di, np.log2((mat[qi, di] + 0.5) / tot)))
G = pd.DataFrame(recs, columns=["name", "cls2", "q", "d", "l"]).merge(LIB[["name", "assay", "unit", "geno"]], on="name")
M = G.groupby(["assay", "unit", "cls2", "q", "d", "geno"]).l.mean().unstack("geno").dropna()
M["eff"] = M.mut - M.ctrl
E = M.eff.unstack("cls2")
TT = {}
for ci in range(7):
    TT.setdefault(CLS2[ci], np.zeros((NQ, ND), np.int64))
    TT[CLS2[ci]] += terr[ci]
out = []
for focal in ["me3_only", "active"]:
    dd = (E[focal] - E["quiet"]).dropna().reset_index().rename(columns={0: "diff"})
    dd["w"] = [TT[focal][q, d] for q, d in zip(dd.q, dd.d)]
    dd = dd[dd.w > 0]
    for lab_, sel in [("all", dd.q >= 0), ("B(q0-1)", dd.q <= 1), ("A(q3-4)", dd.q >= 3)]:
        x = dd[sel]
        for (assay, unit), g in x.groupby(["assay", "unit"]):
            out.append({"focal": focal, "pc": lab_, "assay": assay, "unit": unit, "value": np.average(g["diff"], weights=g.w)})
U = pd.DataFrame(out)
U.to_csv(OUTD / "my_matched_units.tsv", sep="\t", index=False)
summ = []
for (focal, pcab, assay), g in U.groupby(["focal", "pc", "assay"]):
    summ.append({"focal": focal, "pc": pcab, "assay": assay, "units": "all", "mean": g.value.mean(), "n_neg": int((g.value < 0).sum()), "n": len(g)})
    if assay == "ring1b":
        h = g[g.unit.str.startswith("260810")]
        summ.append({"focal": focal, "pc": pcab, "assay": assay, "units": "260810", "mean": h.value.mean(), "n_neg": int((h.value < 0).sum()), "n": len(h)})
SM = pd.DataFrame(summ)
SM.to_csv(OUTD / "my_matched_summary.tsv", sep="\t", index=False)
print(SM.round(4).to_string(index=False))
print(U[U.assay == "ring1b"].round(4).to_string(index=False))

# (b) Hox scaled, RING1B pairs
hx = []
for unit, g in H[H.assay == "ring1b"].groupby("unit"):
    c, mu = g[g.geno == "ctrl"].iloc[0], g[g.geno == "mut"].iloc[0]
    Rh = (mu.s_hox - t_hox) / (c.s_hox - t_hox); Rq = (mu.s_quiet - t_quiet) / (c.s_quiet - t_quiet)
    hx.append({"unit": unit, "raw_log2_hox": np.log2(mu.s_hox / c.s_hox), "R_hox": Rh, "R_quiet": Rq, "adj_hox": np.log2(Rh / Rq)})
HX = pd.DataFrame(hx)
HX.to_csv(OUTD / "my_hox_scaled_ring1b.tsv", sep="\t", index=False)
print(HX.round(4).to_string(index=False))
print("mean adj all", round(HX.adj_hox.mean(), 4), "260810", round(HX[HX.unit.str.startswith("260810")].adj_hox.mean(), 4),
      "mean raw", round(HX.raw_log2_hox.mean(), 4))
log("done")
