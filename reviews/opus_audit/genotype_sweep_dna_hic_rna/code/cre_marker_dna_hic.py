# research/reviews/opus_audit/genotype_sweep_dna_hic_rna/code/cre_marker_dna_hic.py
"""Math1-Cre transgene markers in the genomic DNA assays (independent of the Bap1 deletion).

The Math1-Cre transgene carries Atoh1 enhancer sequence (lab blacklist
repos/mariner_hi-c/tads/cre_artifact_blacklist.bed: Atoh1_locus chr6:64,725,000-64,735,000;
insertion site chr8:49,660,000-49,835,000). Cre carriers therefore have extra reads at the
Atoh1 window.
  evoC (16 pools): density of per-CpG num_total in the Atoh1 window / density in the
    1 Mb on either side (excluding the window), per CpG row.
  Hi-C (12 libraries): (a) contact ends at the Atoh1 window bins (1 kb, partners within
    10 Mb outside the window) per bin, over the same quantity in 1 Mb either side;
    (b) trans contacts between the Atoh1 window (+/- 10 kb) and the chr8 insertion window
    (+/- 100 kb), per million cis+trans contacts of the Atoh1 window rows, a direct
    transgene-insertion junction signature.
A control pool with one Cre-positive mouse should sit about one-third of the way from the
control to the mutant level on the Atoh1 density ratio.
"""
import argparse
import os
import sys
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

ATOH1 = ("chr6", 64725000, 64735000)
INS = ("chr8", 49660000, 49835000)
PAD = 1_000_000


def evoc(out):
    import pysam
    meta = pd.read_csv("/data2/codex/research/manifests/evoc_samples.tsv", sep="\t",
                       usecols=["sample_id", "condition", "stage"])
    src = {"adult": Path("/data2/codex/repos/quant_CG_adult"), "P12": Path("/data2/codex/repos/bigwig/quant_CG")}
    rows = []
    for r in meta.itertuples():
        tbx = pysam.TabixFile(str(src[r.stage] / f"{r.sample_id}.genome.modc_quant.tsv.gz"))
        c, s, e = ATOH1
        tot_in = n_in = tot_bg = n_bg = 0
        for line in tbx.fetch(c[3:], s - PAD, e + PAD):
            b = line.split("\t")
            pos0, v = int(b[1]) - 1, int(b[6])
            if s <= pos0 < e:
                tot_in += v; n_in += 1  # noqa: E702
            else:
                tot_bg += v; n_bg += 1  # noqa: E702
        rows.append({"assay": "evoC_CG", "stage": r.stage, "library": r.sample_id, "label": r.condition,
                     "atoh1_calls": tot_in, "atoh1_cpg_rows": n_in, "bg_calls": tot_bg, "bg_cpg_rows": n_bg,
                     "atoh1_ratio": (tot_in / n_in) / (tot_bg / n_bg)})
    d = pd.DataFrame(rows)
    d.to_csv(out / "cre_marker_evoc.tsv", sep="\t", index=False, float_format="%.4g")
    return d


def hic(out):
    import hicstraw
    dirs = {"adult": "/data2/rs_256/hic/GENOVA/hic/adult_reps", "P13": "/data2/rs_256/hic/GENOVA/hic/P13_reps"}
    rows = []
    for stage, d in dirs.items():
        for lib in ["ctrl_M1", "ctrl_M2", "ctrl_M3", "mut_M1", "mut_M2", "mut_M3"]:
            h = hicstraw.HiCFile(f"{d}/{lib}.hic")
            c, s, e = ATOH1
            mzd = h.getMatrixZoomData("chr6", "chr6", "observed", "NONE", "BP", 1000)
            lo, hi = s - PAD, e + PAD
            nb = (hi - lo) // 1000
            ends = np.zeros(nb)
            for r in mzd.getRecords(lo, hi - 1, lo - 10_000_000, hi + 10_000_000 - 1):
                x, y, v = r.binX, r.binY, r.counts
                for a, b in ((x, y), (y, x)):
                    if lo <= a < hi and abs(b - a) >= 20000:
                        ends[(a - lo) // 1000] += v
                    if x == y:
                        break
            starts = lo + np.arange(nb) * 1000
            win = (starts >= s) & (starts < e)
            ratio = ends[win].mean() / ends[~win].mean()
            tz = h.getMatrixZoomData("chr6", "chr8", "observed", "NONE", "BP", 5000)
            tr = tz.getRecords(s - 10000, e + 10000 - 1, INS[1] - 100000, INS[2] + 100000 - 1)
            trans = float(sum(r.counts for r in tr if not np.isnan(r.counts)))
            ctl = tz.getRecords(s - 10000 - 2_000_000, s - 2_000_000 + 30000 - 1, INS[1] - 100000, INS[2] + 100000 - 1)
            trans_ctl = float(sum(r.counts for r in ctl if not np.isnan(r.counts)))
            rows.append({"assay": "HiC", "stage": stage, "library": lib,
                         "label": "control" if lib.startswith("ctrl") else "mutant",
                         "atoh1_ends_per_kb": ends[win].mean(), "bg_ends_per_kb": ends[~win].mean(),
                         "atoh1_ratio": ratio, "trans_atoh1_x_chr8ins": trans,
                         "trans_ctrlwindow_x_chr8ins": trans_ctl})
            print(stage, lib, rows[-1], flush=True)
    d = pd.DataFrame(rows)
    d.to_csv(out / "cre_marker_hic.tsv", sep="\t", index=False, float_format="%.4g")
    return d


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--part", choices=["evoc", "hic"], required=True)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    d = evoc(a.out) if a.part == "evoc" else hic(a.out)
    pd.set_option("display.width", 250)
    print(d.to_string(index=False, float_format=lambda x: f"{x:.3f}"))


if __name__ == "__main__":
    sys.exit(main())
