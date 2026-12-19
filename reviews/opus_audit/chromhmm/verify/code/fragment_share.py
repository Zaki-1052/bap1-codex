# research/reviews/opus_audit/chromhmm/verify/code/fragment_share.py
"""Depth-scale genotype effect inside the 251230 ChromHMM states from raw fragments (no bigWig, no percentile).

Independent route for CH-1: the 12 adult H2AK119ub libraries realigned by Astra from the public FASTQs
(work/retained/fragments/SRR*.parquet; Bowtie 2.5.4, lab mm10 index; autosomes only).
Filters: both-mate MAPQ>=30 (stored min MAPQ), duplicates collapsed on (chrom, left, span).
Each fragment is assigned by its midpoint (left + span//2).
  seg  : midpoint inside a state segment (chr1-19).
  win  : number of +-5 kb windows around segment centres covering the midpoint (deepTools-like weighting).
Denominators (per library): all autosomal fragments; minus the three Cre artifact regions
(tads/cre_artifact_blacklist.bed); readable-only (Opus labels_50bp class<7; sensitivity, not independent).
Effects: log2(mean mutant share / mean control share), pooled 6v6, 4v4 (Ctrl1-4/Mut1-4),
per collection date, and without Ctrl3 (Cre-positive Bap1-intact control).
Usage: python -I fragment_share.py OUTDIR
"""
import os
import sys
import time

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

OUT = sys.argv[1]
FRAG = "/data2/codex/work/retained/fragments"
META = "/data2/codex/research/investigations/fragments/results/public_metadata.tsv"
LAB = "/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz"
SD = "/data/rs_256/genomewide_plots"
STATES = {"S2": "251230-Challana-EmissionState2-facultativeheterochromatin.bed",
          "S3": "251230-Challana-EmissionState3-bivalent.bed",
          "S12": "251230-Challana-EmissionState12-activeenhancer.bed",
          "S14": "251230-Challana-EmissionState12-activepromoter.bed"}
CRE = [("chr6", 64725000, 64735000), ("chr8", 49660000, 49835000), ("chr8", 30000000, 43000000)]
AUTO = [f"chr{i}" for i in range(1, 20)]
HALF = 5000


def log(msg):
    print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), msg, flush=True)


def load_states():
    st = {}
    for k, fn in STATES.items():
        df = pd.read_csv(os.path.join(SD, fn), sep="\t", header=None, usecols=[0, 1, 2], names=["c", "s", "e"])
        df = df[df.c.isin(AUTO)].sort_values(["c", "s"])
        d = {}
        for c, g in df.groupby("c"):
            s, e = g.s.to_numpy(np.int64), g.e.to_numpy(np.int64)
            if np.any(s[1:] < e[:-1]):
                sys.exit(f"{fn}: overlapping segments on {c}")
            d[c] = (s, e, np.sort((s + e) // 2))
        st[k] = d
        log(f"{k}: {len(df)} autosomal segments")
    return st


def main():
    os.makedirs(OUT, exist_ok=True)
    meta = pd.read_csv(META, sep="\t", dtype=str)
    meta = meta[meta.public_name.str.match(r"^H2AK119ubLate(Ctrl|Mut)\d$")].copy()
    if len(meta) != 12:
        sys.exit(f"expected 12 libraries, got {len(meta)}")
    st = load_states()
    z = np.load(LAB)
    rows = []
    for _, r in meta.sort_values("public_name").iterrows():
        t = pq.read_table(f"{FRAG}/{r.run_accession}.parquet", columns=["ch", "left", "span", "mapq"]).to_pandas()
        n_all = len(t)
        t = t[t.mapq >= 30].drop_duplicates(["ch", "left", "span"])
        rec = dict(public_name=r.public_name, srr=r.run_accession, date=r.collection_date,
                   genotype="mut" if "Mut" in r.public_name else "ctrl", n_all=n_all, n_q30u=len(t),
                   tot_auto=0, tot_nocre=0, tot_readable=0)
        for k in st:
            rec[f"{k}_seg"] = 0
            rec[f"{k}_win"] = 0
        for ch, sub in t.groupby("ch"):
            c = f"chr{int(ch)}"
            mid = sub.left.to_numpy(np.int64) + sub.span.to_numpy(np.int64) // 2
            rec["tot_auto"] += mid.size
            cre = np.zeros(mid.size, bool)
            for cc, a, b in CRE:
                if cc == c:
                    cre |= (mid >= a) & (mid < b)
            rec["tot_nocre"] += int((~cre).sum())
            lab = z[f"lab_{c}"]
            rec["tot_readable"] += int((lab[np.minimum(mid // 50, lab.size - 1)] < 7).sum())
            for k, d in st.items():
                if c not in d:
                    continue
                s, e, cen = d[c]
                i = np.searchsorted(s, mid, side="right") - 1
                inside = (i >= 0) & (mid < e[np.maximum(i, 0)])
                rec[f"{k}_seg"] += int(inside.sum())
                w = np.searchsorted(cen, mid + HALF, side="right") - np.searchsorted(cen, mid - HALF, side="right")
                rec[f"{k}_win"] += int(w.sum())
        rows.append(rec)
        log(f"{r.public_name} {r.run_accession} q30u={len(t)} S3_seg={rec['S3_seg']}")
    D = pd.DataFrame(rows)
    D.to_csv(os.path.join(OUT, "fragment_counts.tsv"), sep="\t", index=False)
    res = []
    for k in st:
        for reg in ["seg", "win"]:
            for den in ["tot_auto", "tot_nocre", "tot_readable"]:
                sh = D[f"{k}_{reg}"] / D[den]
                d = D.assign(share=sh)

                def eff(x):
                    return np.log2(x[x.genotype == "mut"].share.mean() / x[x.genotype == "ctrl"].share.mean())
                num = D.public_name.str.extract(r"(\d)$")[0].astype(int)
                dated = {dt: eff(g) for dt, g in d.groupby("date")}
                res.append(dict(state=k, region=reg, denominator=den, depth_pooled_6v6=eff(d),
                                depth_4v4=eff(d[num <= 4]), depth_no_ctrl3=eff(d[d.public_name != "H2AK119ubLateCtrl3"]),
                                depth_dated_mean=np.mean(list(dated.values())),
                                dates_negative=sum(v < 0 for v in dated.values()),
                                dated=";".join(f"{a}:{b:+.4f}" for a, b in sorted(dated.items()))))
    pd.DataFrame(res).to_csv(os.path.join(OUT, "fragment_share_effects.tsv"), sep="\t", index=False, float_format="%.4f")
    log("done")


if __name__ == "__main__":
    main()
