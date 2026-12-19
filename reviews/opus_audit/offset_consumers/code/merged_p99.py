# research/reviews/opus_audit/offset_consumers/code/merged_p99.py
"""Were the merged/representative ctrl and mut files scaled to a common 99th percentile (the lab rule)?
For each merged pair in repos/sdsc/bigwigs and /data2/rs_256/hic/ref_bigwigs, compute the 99th percentile of
non-zero 50 bp bins on chr1-19 + chrX (bin-weighted quantile over bigWig intervals; the lab's manual mask and
union-of-nonzero rule are not applied, so this is an approximate test). Equal p99 within a pair (to ~1%) is
consistent with joint percentile scaling; unequal p99 means the pair's total ratio cannot be read as that rule's
offset and should be treated as within depth-total noise unless provenance is found.
Also reports, as a reference, the same statistic for two numbered pairs known to be rule-scaled.
"""
import numpy as np, pandas as pd, pyBigWig, glob
from pathlib import Path
from datetime import datetime, timezone
HERE = Path(__file__).resolve().parents[1]
CH = [f"chr{i}" for i in range(1, 20)] + ["chrX"]
print("start", datetime.now(timezone.utc).isoformat(), flush=True)

def p99(path):
    b = pyBigWig.open(path)
    vals, wts = [], []
    for c in CH:
        if c not in b.chroms():
            continue
        iv = b.intervals(c)
        if not iv:
            continue
        a = np.asarray(iv, dtype="f8")
        s, e, v = a[:, 0], a[:, 1], a[:, 2]
        n = np.ceil(e / 50) - np.floor(s / 50)  # bins touched (approximate weight)
        k = v > 0
        vals.append(v[k]); wts.append(n[k])
    b.close()
    v = np.concatenate(vals); w = np.concatenate(wts)
    o = np.argsort(v); v, w = v[o], w[o]
    cw = np.cumsum(w) / w.sum()
    return float(v[np.searchsorted(cw, 0.99)])

pairs = []
for d in ["/data2/codex/repos/sdsc/bigwigs", "/data2/rs_256/hic/ref_bigwigs"]:
    for m in sorted(glob.glob(d + "/*[Mm]ut*.bw")):
        c = m.replace("Mut", "Ctrl").replace("mut", "ctrl")
        if Path(c).exists() and not any(t in Path(m).name for t in ["PC1", "RNA", "DNAmethylation"]):
            pairs.append((c, m))
pairs += [("/data/rs_256/genomewide_plots/H2AK119ubCtrl1.bw", "/data/rs_256/genomewide_plots/H2AK119ubMut1.bw"),
          ("/data/rs_256/genomewide_plots/ATACctrl1.bw", "/data/rs_256/genomewide_plots/ATACmut1.bw")]
rows = []
for c, m in pairs:
    pc, pm = p99(c), p99(m)
    rows.append(dict(ctrl=c, mut=m, p99_ctrl=pc, p99_mut=pm, log2_mut_over_ctrl=np.log2(pm / pc)))
    print(rows[-1], flush=True)
R = pd.DataFrame(rows)
R.to_csv(HERE / "results/merged_p99.tsv", sep="\t", index=False, float_format="%.5g")
print(R.to_string(), flush=True)
print("end", datetime.now(timezone.utc).isoformat(), flush=True)
