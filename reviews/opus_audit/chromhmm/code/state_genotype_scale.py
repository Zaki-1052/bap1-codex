# research/reviews/opus_audit/chromhmm/code/state_genotype_scale.py
"""Genotype effect inside each 251230 ChromHMM state, on the lab percentile scale and on a depth scale.

Panels 1I, 1L, 2C, 4E, 4F, 4J aggregate the lab's percentile-normalized adult tracks
(/data/rs_256/genomewide_plots/{H2AK119ub,H3K27ac,H3K27me3}{Ctrl,Mut}N.bw; matrix headers checked)
over state segments, +-5 kb around each segment centre. The state calls come from wild-type animals
(see README), so they do not select on Bap1 outcomes; the remaining scale question is the
percentile rule, which shifts every mutant library by one factor (Opus O1).

For each library we sum signal over readable autosomal 50 bp bins (Opus label array, class < 7):
  region "segments": bins inside the state segments;
  region "deeptools_windows": bins weighted by the number of +-5 kb centre windows covering them,
      which equals the deepTools reference-point aggregate mean up to a constant (missing = 0).
Effects (log2 mutant / control):
  lab_pooled   = log2(mean mutant sum / mean control sum)                (lab percentile scale)
  depth_pooled = log2(mean mutant share / mean control share), share = region sum / readable total
  lab_dated, depth_dated = the same within collection date, then averaged over dates.
Inputs: Astra's 50 bp repacks of the lab tracks (research/code/core/bin_tracks.py), read-only.
"""
import os
import sys

import h5py
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import state_overlap as so  # noqa: E402

OUT = sys.argv[1] if len(sys.argv) > 1 else "results"
SIG = "/data2/codex/work/retained/signal"
LAB = "/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz"
META = "/data2/codex/research/investigations/ub_composition/results/p99_other_marks.tsv"  # track -> date
AUTO = [f"chr{i}" for i in range(1, 20)]
B = 50
HALF = 5000
TRACKS = {"H2AK119ub": ("ub", 6, 6, "H2AK119ub{G}{i}.bw"), "H3K27ac": ("ac", 5, 5, "H3K27ac{G}{i}.bw"),
          "H3K27me3": ("me3", 4, 4, "H3K27me3{g}{i}.bw")}
PANELS = {("H2AK119ub", "S12_active_enhancer"): "1I", ("H2AK119ub", "S3_bivalent"): "1L",
          ("H3K27ac", "S12_active_enhancer"): "2C", ("H3K27me3", "S12_active_enhancer"): "4E",
          ("H3K27me3", "S14_active_promoter(file_says_12)"): "4F", ("H3K27ac", "S3_bivalent"): "4J",
          ("H2AK119ub", "S2_facultative_heterochromatin"): "heatmap exists (not a cited panel)",
          ("H3K27ac", "S2_facultative_heterochromatin"): "heatmap exists (not a cited panel)",
          ("H3K27me3", "S2_facultative_heterochromatin"): "heatmap exists (not a cited panel)",
          ("H3K27me3", "S3_bivalent"): "heatmap exists (not a cited panel)",
          ("H2AK119ub", "S14_active_promoter(file_says_12)"): "heatmap exists (not a cited panel)",
          ("H3K27ac", "S14_active_promoter(file_says_12)"): "heatmap exists (not a cited panel)"}


def weights(sizes, z):
    """Per state: (segment mask, window-coverage weights) on the 50 bp grid, autosomes, readable only."""
    out = {}
    for sname, fn in so.STATES.items():
        df = so.read_bed(os.path.join(so.STATE_DIR, fn), keep_name=True)
        seg, win = {}, {}
        for c in AUTO:
            n = z[f"lab_{c}"].size
            rd = z[f"lab_{c}"] < 7
            sub = df[df.chrom == c]
            d = np.zeros(n + 1, np.int64)
            np.add.at(d, (sub.start.values // B).clip(0, n), 1)
            np.add.at(d, ((sub.end.values - 1) // B + 1).clip(0, n), -1)
            seg[c] = (np.cumsum(d[:-1]) > 0) & rd
            cen = (sub.start.values + sub.end.values) // 2
            d = np.zeros(n + 1, np.int64)
            np.add.at(d, ((cen - HALF) // B).clip(0, n), 1)
            np.add.at(d, ((cen + HALF - 1) // B + 1).clip(0, n), -1)
            win[c] = np.cumsum(d[:-1]).astype(np.float64) * rd
        out[sname] = (seg, win)
    return out


def main():
    os.makedirs(OUT, exist_ok=True)
    z = np.load(LAB)
    meta = pd.read_csv(META, sep="\t").set_index("track")
    W = weights(None, z)
    rows = []
    for mark, (abbr, nc, nm, pat) in TRACKS.items():
        for geno, n in [("ctrl", nc), ("mut", nm)]:
            for i in range(1, n + 1):
                name = f"adult_{abbr}_{geno}_all_{i}"
                f = h5py.File(f"{SIG}/{name}.h5", "r")
                src = os.path.basename(f.attrs["input"])
                tot = 0.0
                sums = {s: [0.0, 0.0] for s in W}
                for c in AUTO:
                    v = f[c][:].astype(np.float64)
                    lab = z[f"lab_{c}"]
                    if v.size != lab.size:
                        sys.exit(f"{name} {c}: {v.size} bins vs label {lab.size}")
                    v = np.nan_to_num(v)
                    tot += v[lab < 7].sum()
                    for s, (seg, win) in W.items():
                        sums[s][0] += v[seg[c]].sum()
                        sums[s][1] += (v * win[c]).sum()
                f.close()
                for s in W:
                    rows.append(dict(mark=mark, track=src, genotype=geno, date=meta.loc[src, "date"], state=s,
                                     readable_total=tot, seg_sum=sums[s][0], win_sum=sums[s][1]))
                so.log(f"{mark} {src}")
    D = pd.DataFrame(rows)
    D.to_csv(os.path.join(OUT, "state_genotype_library_sums.tsv"), sep="\t", index=False, float_format="%.6g")
    res = []
    for (mark, s), g in D.groupby(["mark", "state"]):
        for region, col in [("segments", "seg_sum"), ("deeptools_windows", "win_sum")]:
            g = g.assign(share=g[col] / g.readable_total)
            c, m = g[g.genotype == "ctrl"], g[g.genotype == "mut"]
            lab = np.log2(m[col].mean() / c[col].mean())
            dep = np.log2(m.share.mean() / c.share.mean())
            dl, dd, nd = [], [], 0
            for d, gd in g.groupby("date"):
                cd, md = gd[gd.genotype == "ctrl"], gd[gd.genotype == "mut"]
                if len(cd) and len(md):
                    dl.append(np.log2(md[col].mean() / cd[col].mean()))
                    dd.append(np.log2(md.share.mean() / cd.share.mean()))
                    nd += 1
            res.append(dict(mark=mark, state=s, panel=PANELS.get((mark, s), ""), region=region,
                            n_ctrl=len(c), n_mut=len(m), lab_pooled=lab, depth_pooled=dep,
                            offset_pooled=lab - dep, n_dates=nd, lab_dated=np.mean(dl), depth_dated=np.mean(dd),
                            depth_dated_min=np.min(dd), depth_dated_max=np.max(dd),
                            depth_dates_negative=int(np.sum(np.array(dd) < 0))))
    R = pd.DataFrame(res)
    R.to_csv(os.path.join(OUT, "state_genotype_scale.tsv"), sep="\t", index=False, float_format="%.4f")
    so.log("done")


if __name__ == "__main__":
    main()
