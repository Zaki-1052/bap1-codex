# research/reviews/opus_audit/code_main/code/track_identity_chr19.py
"""Track numbering check for the plotted H3K27ac and H3K27me3 tracks (and H2AK119ub as a positive control),
with the same method as lab_trace/code/trace_rnorm.py: Pearson correlation on chr19 between each plotted
50 bp track and the 50 bp fragment coverage (every fragment adds 1 to each bin it overlaps; all fragments,
no MAPQ or duplicate filter) of every public library of the same mark.

p99_other_marks.py assigns collection dates to the plotted tracks by assuming track N = public library N.
If that fails, its date-paired offsets (H3K27ac +0.155, H3K27me3 +0.236) pair the wrong libraries.
Usage: python track_identity_chr19.py OUT_PREFIX
"""
import sys
from datetime import datetime, timezone

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import pyBigWig

BIN = 50
CHR = "chr19"
META = pd.read_csv("/data2/codex/research/investigations/fragments/results/public_metadata.tsv", sep="\t", dtype=str)
SETS = [("H2AK119ub", "H2AK119ub{G}{i}.bw", ["Ctrl", "Mut"], range(1, 7), "H2AK119ubLate", "/data2/codex/work/retained/fragments/{srr}.parquet"),
        ("H3K27ac", "H3K27ac{G}{i}.bw", ["Ctrl", "Mut"], range(1, 6), "H3K27acLate", "/data2/codex/work/retained/fragments/{srr}.parquet"),
        ("H3K27me3", "H3K27me3{g}{i}.bw", ["ctrl", "mut"], range(1, 5), "H3K27me3Late", "/data2/codex/work/retained/opus/fragments_me3_adult/{srr}.parquet")]


def coverage(path, nb):
    t = pq.read_table(path, columns=["ch", "left", "span"]).to_pandas()
    t = t[t.ch == int(CHR[3:])]
    b0 = t.left.to_numpy(np.int64) // BIN
    b1 = np.minimum((t.left.to_numpy(np.int64) + t.span.to_numpy(np.int64) - 1) // BIN + 1, nb)
    diff = np.bincount(b0, minlength=nb + 1)[: nb + 1] - np.bincount(b1, minlength=nb + 1)[: nb + 1]
    return np.cumsum(diff[:nb]).astype(np.float64)


def track(path, nb):
    bw = pyBigWig.open(path)
    a = np.array(bw.intervals(CHR), dtype=np.float64)
    bw.close()
    s, e, v = a[:, 0].astype(np.int64), a[:, 1].astype(np.int64), a[:, 2]
    n = (e - s + BIN - 1) // BIN
    idx = np.repeat(s // BIN, n) + (np.arange(n.sum()) - np.repeat(np.cumsum(n) - n, n))
    out = np.zeros(nb)
    out[np.minimum(idx, nb - 1)] = np.repeat(v, n)
    return out


rows, mats = [], []
for mark, pat, gs, idxs, pub, fpat in SETS:
    first = "/data/rs_256/genomewide_plots/" + pat.format(G=gs[0], g=gs[0], i=1)
    bw = pyBigWig.open(first); nb = bw.chroms(CHR) // BIN + 1; bw.close()
    libs = META[META.public_name.str.startswith(pub)].sort_values("public_name")
    cov = {r.public_name: coverage(fpat.format(srr=r.run_accession), nb) for _, r in libs.iterrows()}
    M = {}
    for g in gs:
        for i in idxs:
            f = "/data/rs_256/genomewide_plots/" + pat.format(G=g, g=g, i=i)
            x = track(f, nb)
            r = {n: float(np.corrcoef(x, v)[0, 1]) for n, v in cov.items()}
            M[f.split("/")[-1]] = r
            best = max(r, key=r.get)
            expect = f"{pub}{'Ctrl' if g.lower() == 'ctrl' else 'Mut'}{i}"
            dates = META.set_index("public_name").collection_date
            rows.append({"mark": mark, "track": f.split("/")[-1], "assumed_public": expect, "best_public": best,
                         "r_best": r[best], "r_second": sorted(r.values())[-2], "r_assumed": r[expect],
                         "matches_assumption": best == expect, "assumed_date": dates[expect], "best_date": dates[best]})
            print(datetime.now(timezone.utc).isoformat(), {k: (round(v, 4) if isinstance(v, float) else v) for k, v in rows[-1].items()}, flush=True)
    mats.append(pd.DataFrame(M).T.assign(mark=mark))
pd.DataFrame(rows).to_csv(f"{sys.argv[1]}.tsv", sep="\t", index=False)
pd.concat(mats).to_csv(f"{sys.argv[1]}_matrix.tsv", sep="\t")
