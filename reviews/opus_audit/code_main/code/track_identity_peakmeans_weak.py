# research/reviews/opus_audit/code_main/code/track_identity_peakmeans_weak.py  (first attempt; peak means do not discriminate libraries, superseded by track_identity_chr19.py)
"""Do the plotted lab tracks /data/rs_256/genomewide_plots/H3K27ac{Ctrl,Mut}N.bw and H3K27me3{ctrl,mut}N.bw
carry the same numbering as the public libraries H3K27acLate{Ctrl,Mut}N and H3K27me3Late{Ctrl,Mut}N?
p99_other_marks.py assumes so when it assigns collection dates to tracks and computes date-paired offsets
(H3K27ac +0.155, H3K27me3 +0.236). Only H2AK119ub was verified (lab_trace chr19_mapping.tsv).

Method: per control consensus peak (K27ac_ctrl.bed for H3K27ac, K27me3_ctrl.bed for H3K27me3, autosomes),
mean track signal (pyBigWig stats) vs unique MAPQ>=30 fragment-midpoint counts per public library.
Pearson correlation of log1p values for every track x library; the best-matching library per track is reported.
Usage: python track_identity.py OUT.tsv
"""
import sys
from datetime import datetime, timezone

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import pyBigWig

CH = [f"chr{i}" for i in range(1, 20)]
EPI = "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/"
META = pd.read_csv("/data2/codex/research/investigations/fragments/results/public_metadata.tsv", sep="\t", dtype=str)
SETS = [("H3K27ac", "K27ac_ctrl.bed", "H3K27ac{G}{i}.bw", ["Ctrl", "Mut"], range(1, 6), "H3K27acLate",
         "/data2/codex/work/retained/fragments/{srr}.parquet"),
        ("H3K27me3", "K27me3_ctrl.bed", "H3K27me3{g}{i}.bw", ["ctrl", "mut"], range(1, 5), "H3K27me3Late",
         "/data2/codex/work/retained/opus/fragments_me3_adult/{srr}.parquet")]


def frag_counts(path, peaks):
    t = pq.read_table(path, columns=["ch", "left", "span", "mapq"]).to_pandas()
    t = t[t.mapq >= 30].drop_duplicates(["ch", "left", "span"])
    out = np.zeros(len(peaks))
    for c in CH:
        sub = t[t.ch == int(c[3:])]
        mid = np.sort(sub.left.to_numpy(np.int64) + sub.span.to_numpy(np.int64) // 2)
        idx = np.nonzero((peaks.chrom == c).to_numpy())[0]
        p = peaks.iloc[idx]
        out[idx] = np.searchsorted(mid, p.end.to_numpy(), "left") - np.searchsorted(mid, p.start.to_numpy(), "left")
    return out


rows = []
for mark, bed, pat, gs, idxs, pub, fpat in SETS:
    peaks = pd.read_csv(EPI + bed, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"])
    peaks = peaks[peaks.chrom.isin(CH)].reset_index(drop=True)
    libs = META[META.public_name.str.startswith(pub)]
    cnt = {r.public_name: np.log1p(frag_counts(fpat.format(srr=r.run_accession), peaks)) for _, r in libs.iterrows()}
    for g in gs:
        for i in idxs:
            f = "/data/rs_256/genomewide_plots/" + pat.format(G=g, g=g, i=i)
            bw = pyBigWig.open(f)
            sig = np.array([bw.stats(c, int(s), int(e), type="mean")[0] or 0.0 for c, s, e in zip(peaks.chrom, peaks.start, peaks.end)])
            bw.close()
            ls = np.log1p(sig)
            r = {n: float(np.corrcoef(ls, v)[0, 1]) for n, v in cnt.items()}
            best = max(r, key=r.get)
            second = sorted(r.values())[-2]
            expect = f"{pub}{'Ctrl' if g.lower() == 'ctrl' else 'Mut'}{i}"
            rows.append({"mark": mark, "track": f.split("/")[-1], "assumed_public": expect, "best_public": best,
                         "r_best": r[best], "r_second": second, "r_assumed": r[expect], "matches_assumption": best == expect,
                         "assumed_date": META.set_index("public_name").loc[expect, "collection_date"],
                         "best_date": META.set_index("public_name").loc[best, "collection_date"], "n_peaks": len(peaks)})
            print(datetime.now(timezone.utc).isoformat(), rows[-1], flush=True)
pd.DataFrame(rows).to_csv(sys.argv[1], sep="\t", index=False)
