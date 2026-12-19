# research/reviews/opus_audit/rederive_offsets_background/code/offsets.py
"""Blind re-derivation, part (a): track identity, date pairing and lab-scale offsets.

1. Identity. On chr19, correlate each plotted track's 1 kb signal with each public
   fragment library's 1 kb unique-fragment counts (same mark), after log1p of
   mean-scaled values. Each track is assigned to its best-correlated library; the
   assignment must be one-to-one and agree in genotype.
2. Dates. Collection dates come from the public metadata of the assigned library.
3. Offsets. For each date, offset = mean(log2 total, mutants) - mean(log2 total, controls)
   (geometric) and, as a variant, log2(sum mutants / sum controls) with equal
   numbers (arithmetic). Mean over dates. Totals over readable autosomal bins
   (primary) and over all autosomal bins (variant). Also pooled (not date-paired)
   offsets: log2(mean mut total / mean ctrl total).
"""
import argparse
import glob
import sys
import time

import numpy as np
import pandas as pd


def log(msg):
    print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), msg, flush=True)


MARK_PREFIX = {"ub": "H2AK119ubLate", "ac": "H3K27acLate", "me3": "H3K27me3Late"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--scratch", required=True)
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args()
    tt = pd.concat([pd.read_csv(f, sep="\t") for f in sorted(glob.glob(f"{a.outdir}/shards/track_totals_*.tsv"))])
    if len(tt) != 30:
        raise ValueError(f"expected 30 tracks, got {len(tt)}")
    cnt = pd.concat([pd.read_csv(f, sep="\t") for f in sorted(glob.glob(f"{a.outdir}/shards/counts_*.tsv"))])
    tk = {}
    for f in sorted(glob.glob(f"{a.scratch}/track_chr19_1kb_*.npz")):
        z = np.load(f)
        tk.update({k: z[k] for k in z.files})
    fk = {}
    for f in sorted(glob.glob(f"{a.scratch}/frag_chr19_1kb_*.npz")):
        z = np.load(f)
        fk.update({k: z[k] for k in z.files})

    ident_rows = []
    mapping = {}
    for mark, pre in MARK_PREFIX.items():
        tracks = sorted(k for k in tk if k.startswith(mark + "_"))
        libs = sorted(k for k in fk if k.startswith(pre))
        n = min(min(v.size for v in (tk[t] for t in tracks)), min(fk[l].size for l in libs))
        def tr(x):
            x = x[:n].astype(float)
            return np.log1p(x / x.mean())
        T = np.array([tr(tk[t]) for t in tracks]); F = np.array([tr(fk[l]) for l in libs])
        C = np.corrcoef(np.vstack([T, F]))[: len(tracks), len(tracks):]
        best = C.argmax(axis=1)
        if len(set(best)) != len(tracks):
            raise ValueError(f"{mark}: assignment not one-to-one")
        for i, t in enumerate(tracks):
            srt = np.sort(C[i])[::-1]
            lib = libs[best[i]]
            mapping[t] = lib
            ident_rows.append(dict(mark=mark, track=t, best_library=lib, r_best=srt[0], r_second=srt[1],
                                   genotype_agrees=(("ctrl" in t) == ("Ctrl" in lib))))
    ident = pd.DataFrame(ident_rows)
    ident.to_csv(f"{a.outdir}/track_identity.tsv", sep="\t", index=False)
    log("identity:\n" + ident.to_string())
    if not ident.genotype_agrees.all():
        raise ValueError("genotype disagreement in identity")

    meta = cnt.set_index("name")[["date", "sex", "accession"]]
    tt["key"] = tt["mark"] + "_" + tt["cond"] + tt["rep"].astype(str)
    tt["library"] = tt.key.map(mapping)
    tt["date"] = tt.library.map(meta.date)
    tt["sex"] = tt.library.map(meta.sex)
    tt["numbering_matches"] = [lib.endswith(("Ctrl" if c == "ctrl" else "Mut") + str(r))
                               for lib, c, r in zip(tt.library, tt.cond, tt.rep)]
    tt.drop(columns="path").to_csv(f"{a.outdir}/track_totals_annotated.tsv", sep="\t", index=False)

    rows = []
    for mark in MARK_PREFIX:
        d = tt[tt.mark == mark]
        for col in ("total_readable", "total_all"):
            per = []
            for date, g in d.groupby("date"):
                c = g[g.cond == "ctrl"][col].values; m = g[g.cond == "mut"][col].values
                if len(c) == 0 or len(m) == 0:
                    continue
                geo = np.log2(m).mean() - np.log2(c).mean()
                ari = np.log2(m.mean() / c.mean())
                per.append(geo)
                rows.append(dict(mark=mark, total=col, unit=date, n_ctrl=len(c), n_mut=len(m),
                                 offset_geometric=geo, offset_arithmetic=ari))
            rows.append(dict(mark=mark, total=col, unit="mean_of_dates", n_ctrl=np.nan, n_mut=np.nan,
                             offset_geometric=np.mean(per),
                             offset_arithmetic=np.mean([r["offset_arithmetic"] for r in rows
                                                        if r["mark"] == mark and r["total"] == col
                                                        and r["unit"] not in ("mean_of_dates", "pooled")])))
            c = d[d.cond == "ctrl"][col].values; m = d[d.cond == "mut"][col].values
            rows.append(dict(mark=mark, total=col, unit="pooled", n_ctrl=len(c), n_mut=len(m),
                             offset_geometric=np.log2(m).mean() - np.log2(c).mean(),
                             offset_arithmetic=np.log2(m.mean() / c.mean())))
    off = pd.DataFrame(rows)
    off.to_csv(f"{a.outdir}/offsets.tsv", sep="\t", index=False)
    log("offsets:\n" + off.to_string())
    log("tracks:\n" + tt.drop(columns=["path"]).to_string())


if __name__ == "__main__":
    sys.exit(main())
