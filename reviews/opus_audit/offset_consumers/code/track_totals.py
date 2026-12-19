# research/reviews/opus_audit/offset_consumers/code/track_totals.py
"""Autosomal signal totals of every lab chromatin track used by the consumers audited here.

Why: a percentile-scaled track = depth-normalized coverage x one scale factor per library.
Depth-normalized coverage (RPKM/CPM from bamCoverage) has the same autosomal total in every
library, so log2(total_mut / total_ctrl) estimates the genotype-dependent multiplicative offset
that the percentile rule adds relative to read depth (method of Opus O1, lab_trace).

Inputs
  - Astra's 50 bp repacks of the 194 manifest tracks: /data2/codex/work/retained/signal/<track>.h5
    (attrs 'qc' hold per-autosome n_bins and mean; total = sum(n_bins*mean)*50).
  - Merged/representative tracks read directly with pyBigWig (repos/sdsc/bigwigs,
    /data2/rs_256/hic/ref_bigwigs), totals = sum over autosomal intervals of (end-start)*value.
Outputs (in ../results/)
  - track_totals.tsv : one row per track, autosomal total.
  - offsets_by_mark.tsv : per stage/mark/batch log2(mean mut total / mean ctrl total), plus the
    genotype-mean over batches; for merged pairs, log2(mut/ctrl).
Collection dates for the numbered adult plotting tracks come from Astra's public metadata
(fragments/results/public_metadata.tsv), as in Opus p99_other_marks.py.
"""
import sys, glob, h5py, numpy as np, pandas as pd, pyBigWig
from pathlib import Path
from datetime import datetime, timezone

OUT = Path(__file__).resolve().parents[1] / "results"
OUT.mkdir(exist_ok=True)
MAN = pd.read_csv("/data2/codex/research/manifests/chromatin_tracks.tsv", sep="\t", dtype={"batch": str})
SIG = Path("/data2/codex/work/retained/signal")
META = pd.read_csv("/data2/codex/research/investigations/fragments/results/public_metadata.tsv", sep="\t", dtype=str)
AUTO = [f"chr{i}" for i in range(1, 20)]
print("start", datetime.now(timezone.utc).isoformat(), flush=True)

rows = []
for r in MAN.itertuples():
    f = SIG / f"{r.track}.h5"
    if not f.exists():
        raise FileNotFoundError(f)
    with h5py.File(f, "r") as h:
        cols = h.attrs["qc_columns"].split(",")
        qc = np.asarray(h.attrs["qc"])
        assert cols[1] == "n_intervals" and cols[2] == "n_bins" and cols[3] == "mean", cols
        keys = list(h.keys())
        assert sorted(keys) == sorted(AUTO), keys
        # qc array omits the 'chrom' column: qc[:,0]=n_intervals, qc[:,1]=n_bins, qc[:,2]=mean.
        # (Attempts 1-2 indexed qc by the qc_columns string, which includes 'chrom', and failed the check below.)
        tot = float((qc[:, 1] * qc[:, 2]).sum()) * 50.0
        # direct check on one chromosome from the stored arrays; qc rows follow chr1..chr19 order (bin_tracks.py)
        v = h["chr19"][:]
        i19 = AUTO.index("chr19")
        assert len(v) == qc[i19, 1] and abs(v.astype("f8").mean() - qc[i19, 2]) < 1e-5 * max(1, qc[i19, 2]), (r.track, v.mean(), qc[i19, 2])
    rows.append(dict(track=r.track, stage=r.stage, mark=r.mark, condition=r.condition, batch=r.batch,
                     replicate=r.replicate, role=r.role, path=r.path, autosomal_total=tot, source="h5"))

def bw_total(p):
    b = pyBigWig.open(p)
    t = 0.0
    for c in AUTO:
        if c not in b.chroms():
            continue
        iv = b.intervals(c)
        if iv is None:
            continue
        a = np.asarray(iv, dtype="f8")
        t += float(((a[:, 1] - a[:, 0]) * a[:, 2]).sum())
    b.close()
    return t

merged = []
for d in ["/data2/codex/repos/sdsc/bigwigs", "/data2/rs_256/hic/ref_bigwigs"]:
    for p in sorted(glob.glob(d + "/*.bw")):
        n = Path(p).name
        if "PC1" in n or "dK27me3" in n or "dPC1" in n or "DNAmethylation" in n or n.startswith("RNA") or n == "CTCF.bw":
            continue
        merged.append(p)
for p in merged:
    rows.append(dict(track=Path(p).parent.name + "/" + Path(p).name, stage="merged", mark=Path(p).stem, condition="",
                     batch="", replicate="", role="merged", path=p, autosomal_total=bw_total(p), source="bigwig"))
    print("bw", p, rows[-1]["autosomal_total"], flush=True)

T = pd.DataFrame(rows)
# attach collection dates for numbered adult plotting tracks
pub = {"ub": "H2AK119ubLate{G}{i}", "ac": "H3K27acLate{G}{i}", "me3": "H3K27me3Late{G}{i}", "atac": "ATAC{g}{i}"}
M = META.set_index("public_name")
date = []
for r in T.itertuples():
    d = ""
    if r.stage == "adult" and r.mark in pub and r.batch == "all":
        G = "Ctrl" if r.condition == "ctrl" else "Mut"
        name = pub[r.mark].format(G=G, g=r.condition, i=r.replicate)
        if name in M.index:
            d = M.loc[name, "collection_date"]
    date.append(d)
T["date"] = date
T.to_csv(OUT / "track_totals.tsv", sep="\t", index=False)

off = []
lab = T[T.source == "h5"].copy()
lab["pairkey"] = np.where(lab.date != "", lab.date, lab.batch)
for (stage, mark, role), g in lab.groupby(["stage", "mark", "role"]):
    per = []
    for k, s in g.groupby("pairkey"):
        c, m = s[s.condition == "ctrl"], s[s.condition == "mut"]
        if len(c) and len(m):
            o = np.log2(m.autosomal_total.mean() / c.autosomal_total.mean())
            per.append(o)
            off.append(dict(stage=stage, mark=mark, role=role, pairkey=k, n_ctrl=len(c), n_mut=len(m), offset_log2=o))
    c, m = g[g.condition == "ctrl"], g[g.condition == "mut"]
    if len(c) and len(m):
        off.append(dict(stage=stage, mark=mark, role=role, pairkey="ALL_pooled", n_ctrl=len(c), n_mut=len(m),
                        offset_log2=np.log2(m.autosomal_total.mean() / c.autosomal_total.mean())))
        off.append(dict(stage=stage, mark=mark, role=role, pairkey="ALL_meanlog", n_ctrl=len(c), n_mut=len(m),
                        offset_log2=np.log2(m.autosomal_total).mean() - np.log2(c.autosomal_total).mean()))
    if per:
        off.append(dict(stage=stage, mark=mark, role=role, pairkey="MEAN_of_paired", n_ctrl=len(per), n_mut=len(per),
                        offset_log2=float(np.mean(per))))
mg = T[T.source == "bigwig"].set_index("track").autosomal_total
for k in mg.index:
    base = k.replace("Mut", "Ctrl").replace("mut", "ctrl")
    if k != base and base in mg.index:
        off.append(dict(stage="merged", mark=k, role="merged", pairkey=base, n_ctrl=1, n_mut=1,
                        offset_log2=float(np.log2(mg[k] / mg[base]))))
O = pd.DataFrame(off)
O.to_csv(OUT / "offsets_by_mark.tsv", sep="\t", index=False)
print(O.to_string(), flush=True)
print("end", datetime.now(timezone.utc).isoformat(), flush=True)
