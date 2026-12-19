# research/reviews/opus_audit/align_filters/code/compare_recall.py
"""Compare peak sets re-called under read filters (peak_recall.sh) with the F0 re-call and with the
lab's own peak file for the same library (blacklist-subtracted, as used in the DiffBind sheets).

Metrics per library and setting: number of peaks; base-pair Jaccard with F0; fraction of F0 peaks
overlapped by >=1 bp by the setting's peaks and vice versa; and, for F0 only, the same against
the lab file (after subtracting the lab blacklist from my F0 peaks, to put both on one footing).
Usage: python compare_recall.py OUT_TSV
"""
import sys
from pathlib import Path

import bioframe as bf
import pandas as pd

R = Path("/data2/codex/work/scratch/opus_audit/align_filters/recall")
BLACK = "/data2/rs_256/workdir/Func_annotation_v2/250123blacklist.bed"
LAB = {
    "RING1B_260810_5_ctrl": "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/sorted_260810_index_5_Bap1Math1_adult_ctrl_RING1B_S13_aligned_reads_treat.stringent.sort_subtracted.bed",
    "RING1B_260810_6_mut": "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/sorted_260810_index_6_Bap1Math1_adult_mut_RING1B_S14_aligned_reads_treat.stringent.sort_subtracted.bed",
    "P12ub_ctrl1": "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/P12/230815index7P12ctrl1H2AK119ub_S11_L004_aligned_reads_treat.stringent.sort_subtracted.bed",
    "P12ub_mut1": "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/P12/230815index8P12mut1H2AK119ub_S12_L004_aligned_reads_treat.stringent.sort_subtracted.bed",
    "MeCP2adult_S1ctrl1": "/data/rs_256/workdir/blklist_subtract/subtracted_bedfiles/250917_index_1_Bap1_Math1_adult_ctrl1_GST-MeCP2_S1_L005_aligned_reads_peaks_subtracted.bed",
    "MeCP2adult_S2mut1": "/data/rs_256/workdir/blklist_subtract/subtracted_bedfiles/250917_index_2_Bap1_Math1_adult_mut1_GST-MeCP2_S2_L005_aligned_reads_peaks_subtracted.bed",
}


def read(path):
    d = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"], comment="#")
    return d[d.chrom.str.match(r"^chr(\d+|X|Y)$")].reset_index(drop=True)


def peaks(lib, setting, tag="macs2"):
    s = R / f"{lib}_{setting}.seacr.stringent.bed"
    m = R / f"{lib}_{setting}.{tag}_peaks.{'broadPeak' if tag == 'macs2broad' else 'narrowPeak'}"
    if tag != "macs2":
        s = Path("/nonexistent")
    if s.exists():
        return read(s)
    if m.exists():
        return read(m)
    return None


def bp(df):
    return int((bf.merge(df).eval("end - start")).sum()) if len(df) else 0


def compare(a, b):
    inter = bf.overlap(bf.merge(a), bf.merge(b), how="inner", return_overlap=True)
    ib = int((inter["overlap_end"] - inter["overlap_start"]).sum()) if len(inter) else 0
    jac = ib / (bp(a) + bp(b) - ib) if (bp(a) + bp(b)) else float("nan")
    fa = bf.count_overlaps(a, b)["count"].gt(0).mean()
    fb = bf.count_overlaps(b, a)["count"].gt(0).mean()
    return jac, fa, fb


def main(out):
    black = read(BLACK)
    rows = []
    for lib, tag in [(l, "macs2") for l in LAB] + [(l, "macs2q0.1") for l in LAB if l.startswith("MeCP2")] + [(l, "macs2broad") for l in LAB if l.startswith("MeCP2")]:
        f0 = peaks(lib, "F0", tag)
        if f0 is None:
            continue
        lab = read(LAB[lib])
        f0s = bf.subtract(f0, black)
        j, fa, fb = compare(f0s, lab)
        rows.append({"lib": lib, "caller": "SEACR" if not lib.startswith("MeCP2") else tag, "setting": "F0 vs lab file", "n_peaks": len(f0s), "n_ref": len(lab), "bp_jaccard": j,
                     "frac_setting_peaks_hit_ref": fa, "frac_ref_peaks_hit_setting": fb})
        for s in ["Q10", "D", "Q10D"]:
            p = peaks(lib, s, tag)
            if p is None:
                continue
            j, fa, fb = compare(p, f0)
            rows.append({"lib": lib, "caller": "SEACR" if not lib.startswith("MeCP2") else tag, "setting": f"{s} vs F0", "n_peaks": len(p), "n_ref": len(f0), "bp_jaccard": j,
                         "frac_setting_peaks_hit_ref": fa, "frac_ref_peaks_hit_setting": fb})
    t = pd.DataFrame(rows)
    t.round(4).to_csv(out, sep="\t", index=False)
    print(t.round(3).to_string())


if __name__ == "__main__":
    main(sys.argv[1])
