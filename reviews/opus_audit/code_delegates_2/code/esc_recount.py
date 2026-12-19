# research/reviews/opus_audit/code_delegates_2/code/esc_recount.py
"""Independent base-resolution recount of the ESC positive-control contrasts (no 50 bp bin painting, no mask).

For each Conway E14 EV library (Astra's aligned parquets, all retained autosomal fragments), the fragment midpoint
(left + (span - 1) // 2, the esc_control convention) is classified at base resolution:
  me3_only = inside a WT H3K27me3 peak and not inside a WT H3K27ac peak
  active   = inside an H3K27ac peak and not inside an H3K27me3 peak
  quiet    = farther than 5,000 bp from every WT H3K27me3, H3K27ac and H2AK119ub1 peak
Peaks: the non-vector WT GSM4958808 (H3K27me3), GSM4958814 (H3K27ac), GSM4958805 (H2AK119ub1).
Reports log2 KO/WT of me3_only/quiet and active/quiet per submission pair, to compare with esc_control/results/contrasts.tsv
(mode all, mask esc). Differences come from bin painting (+/- 50 bp at edges) and the readable mask.
"""
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

CONWAY = Path("/data2/codex/work/retained/polycomb/conway")
OUT = Path("/data2/codex/research/reviews/opus_audit/code_delegates_2/results")
PEAKS = {"me3": "GSM4958808", "ac": "GSM4958814", "ub": "GSM4958805"}
PAIRS = {"ub": [("rep1", "SRR13204627", "SRR13204628"), ("rep2", "SRR14552222", "SRR14552192")],
         "tri": [("rep1", "SRR13204631", "SRR13204632"), ("rep2", "SRR14552223", "SRR14552193")]}


def merged(df, pad=0):
    out = {}
    for c, g in df.groupby("chrom"):
        s = np.sort(np.stack([g.start.to_numpy() - pad, g.end.to_numpy() + pad], 1), axis=0)
        s = s[np.argsort(s[:, 0])]
        st, en = [s[0, 0]], [s[0, 1]]
        for a, b in s[1:]:
            if a <= en[-1]:
                en[-1] = max(en[-1], b)
            else:
                st.append(a); en.append(b)
        out[c] = (np.array(st), np.array(en))
    return out


def inside(iv, chrom, pos):
    if chrom not in iv:
        return np.zeros(pos.size, bool)
    st, en = iv[chrom]
    j = np.searchsorted(st, pos, side="right") - 1
    return (j >= 0) & (pos < en[np.maximum(j, 0)])


def main():
    beds = {}
    for k, g in PEAKS.items():
        d = pd.read_csv(CONWAY / "peaks" / f"{g}.bed.gz", sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"],
                        comment="#", dtype={0: str})
        beds[k] = d[d.chrom.isin([f"chr{i}" for i in range(1, 20)])]
    me3, ac = merged(beds["me3"]), merged(beds["ac"])
    near = merged(pd.concat(beds.values()), pad=5000)
    rows = []
    for mark, pairs in PAIRS.items():
        for rep, wt, ko in pairs:
            for gt, run in [("WT", wt), ("KO", ko)]:
                d = pq.read_table(CONWAY / "full" / "aligned" / f"{run}.parquet", columns=["ch", "left", "span"]).to_pandas()
                n = dict(me3_only=0, active=0, quiet=0, total=len(d))
                for c in range(1, 20):
                    s = d[d.ch == c]
                    mid = s.left.to_numpy(np.int64) + (s.span.to_numpy(np.int64) - 1) // 2
                    chrom = f"chr{c}"
                    a, b = inside(me3, chrom, mid), inside(ac, chrom, mid)
                    n["me3_only"] += int((a & ~b).sum()); n["active"] += int((b & ~a).sum())
                    n["quiet"] += int((~inside(near, chrom, mid)).sum())
                rows.append(dict(mark=mark, rep=rep, genotype=gt, run=run, **n))
    D = pd.DataFrame(rows)
    D.to_csv(OUT / "esc_recount_counts.tsv", sep="\t", index=False)
    eff = []
    for (mark, rep), g in D.groupby(["mark", "rep"]):
        w, k = g[g.genotype == "WT"].iloc[0], g[g.genotype == "KO"].iloc[0]
        eff.append(dict(mark=mark, rep=rep,
                        me3_only_minus_quiet=np.log2(k.me3_only / k.quiet) - np.log2(w.me3_only / w.quiet),
                        active_minus_quiet=np.log2(k.active / k.quiet) - np.log2(w.active / w.quiet)))
    E = pd.DataFrame(eff)
    orig = pd.read_csv("/data2/codex/research/investigations/ub_composition/esc_control/results/contrasts.tsv", sep="\t")
    orig = orig[(orig["mode"] == "all") & (orig["mask"] == "esc")]
    for c, col in [("me3_only-quiet", "me3_only_minus_quiet"), ("active-quiet", "active_minus_quiet")]:
        o = orig[orig.contrast == c].set_index(["mark", "pair"]).estimate
        E[f"orig_{col}"] = [o.get((m, r), np.nan) for m, r in zip(E.mark, E.rep)]
    E.to_csv(OUT / "esc_recount_contrasts.tsv", sep="\t", index=False, float_format="%.4f")
    print(D.to_string(index=False))
    print(E.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
