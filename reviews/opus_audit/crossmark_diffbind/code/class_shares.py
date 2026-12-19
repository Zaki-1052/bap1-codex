# research/reviews/opus_audit/crossmark_diffbind/code/class_shares.py
# Signal-to-noise check behind the cross-mark calls. For each library, split MAPQ>=15 autosomal
# fragments into: the mark's own control peaks, the other mark's control peaks, and "quiet"
# 15 kb bins that lie >= 15 kb from any peak of either set (bin midpoint counts). If a mutant
# library simply carried more non-specific background, quiet chromatin and the other mark's
# peaks would gain share by similar amounts. Effects are log2 (mutant share / control share),
# averaged over collection dates (mean of within-date log2 ratios of genotype-mean shares).
import sys
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parents[1]
RES = HERE / "results"
SCR = Path("/data2/codex/work/scratch/opus_audit/crossmark_diffbind")
AUTOS = [f"chr{i}" for i in range(1, 20)]
BIN = 15000
LEN = dict(zip(AUTOS, [195471971, 182113224, 160039680, 156508116, 151834684, 149736546, 145441459,
                       129401921, 124595110, 130694993, 122082543, 120129022, 120421639, 124902244,
                       104043685, 98207768, 94987271, 90702639, 61431566]))


def quiet_mask() -> np.ndarray:
    """True for bins whose +-1 bin neighbourhood contains no peak of either set."""
    masks = []
    peaks = pd.concat([pd.read_csv(RES / f"counts_{k}.tsv.gz", sep="\t", usecols=["chrom", "start", "end"])
                       for k in ("inK27ac", "inK27me3")])
    for chrom in AUTOS:
        nb = LEN[chrom] // BIN + 1
        hit = np.zeros(nb, bool)
        p = peaks[peaks.chrom == chrom]
        for s, e in zip(p.start.values, p.end.values):
            hit[max(0, s // BIN - 1):min(nb, e // BIN + 2)] = True
        masks.append(~hit)
    return np.concatenate(masks)


def main():
    lib = pd.read_csv(RES / "library_sizes.tsv", sep="\t")
    bins = pd.read_csv(SCR / "bins_15kb.tsv.gz", sep="\t")
    q = quiet_mask()
    if len(q) != len(bins):
        raise RuntimeError(f"bin mask length {len(q)} != bins {len(bins)}")
    lib["quiet"] = [int(bins[s].to_numpy()[q].sum()) for s in lib["sample"]]
    lib["share_inK27ac"] = lib.in_inK27ac_q15 / lib.frag_autosomal_q15
    lib["share_inK27me3"] = lib.in_inK27me3_q15 / lib.frag_autosomal_q15
    lib["share_quiet"] = lib.quiet / lib.frag_autosomal_q15
    rows = []
    for mark, g in lib.groupby("mark"):
        for cls in ("share_inK27ac", "share_inK27me3", "share_quiet"):
            per_date = []
            for d, h in g.groupby("date"):
                m = h[h.genotype == "mut"][cls].mean(); c = h[h.genotype == "ctrl"][cls].mean()
                per_date.append(np.log2(m / c))
            rows.append(dict(mark=mark, cls=cls.replace("share_", ""), n_dates=len(per_date),
                             ctrl_mean_share=round(g[g.genotype == "ctrl"][cls].mean(), 4),
                             mut_mean_share=round(g[g.genotype == "mut"][cls].mean(), 4),
                             log2_mut_over_ctrl_mean_of_dates=round(float(np.mean(per_date)), 3),
                             per_date=";".join(f"{x:+.3f}" for x in per_date)))
    out = pd.DataFrame(rows)
    out.to_csv(RES / "class_shares.tsv", sep="\t", index=False)
    lib[["sample", "mark", "genotype", "date", "frag_autosomal_q15", "in_inK27ac_q15", "in_inK27me3_q15", "quiet",
         "share_inK27ac", "share_inK27me3", "share_quiet"]].to_csv(RES / "class_shares_libraries.tsv", sep="\t", index=False)
    print(f"quiet bins: {int(q.sum())} of {len(q)} ({q.mean():.3f})")
    print(out.to_string(index=False))


if __name__ == "__main__":
    sys.exit(main())
