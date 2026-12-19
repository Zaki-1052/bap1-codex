# research/reviews/opus_audit/code_delegates_1/code/c5_quiet_selection_bias.py
"""Audit check C5: is the 'quiet' class selected on the outcome libraries?

The class labels exclude +-5 kb around control H2AK119ub consensus peaks (Epi/K119ub_ctrl.bed). Every one of
its 33,265 intervals overlaps the union of the six adult control libraries' own SEACR peaks (see log), i.e.
the comparator class was defined from the same control libraries whose shares are then compared.
This check rebuilds the quiet class with H2AK119ub peaks from ONE control library at a time (per-library SEACR
stringent peaks, blacklist-subtracted, from Func_annotation_v2/subtracted_bedfiles), keeping the other marks'
control consensus peaks and the readable mask exactly as in composition.py. For each outcome date d it compares
the quiet share shift log2(mut/ctrl) when the peak source is a control library OF date d (in-sample) against a
control library of another date (out-of-sample). me3_only is unaffected (it has priority over ub).
Pooled counts within genotype within date; denominators = readable totals, as in specific.py.
Read-only on originals."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, "/data2/codex/research/investigations/ub_composition/code")
import composition as CP  # noqa: E402  (read_bed, paint, PEAKS, BIN, FLANK, CHROMS)

OUT = Path("/data2/codex/research/reviews/opus_audit/code_delegates_1/results")
BINS = Path("/data2/codex/work/scratch/opus/specific/bins")
SUB = Path("/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles")
LIBS = {"Mut1": ("SRR37101568", "mut", "2023-09-27"), "Ctrl1": ("SRR37101575", "ctrl", "2023-09-27"),
        "Mut2": ("SRR37101567", "mut", "2024-01-03"), "Ctrl2": ("SRR37101574", "ctrl", "2024-01-03"),
        "Mut3": ("SRR37101566", "mut", "2024-07-25"), "Mut4": ("SRR37101565", "mut", "2024-07-25"),
        "Ctrl3": ("SRR37101573", "ctrl", "2024-07-25"), "Ctrl4": ("SRR37101572", "ctrl", "2024-07-25"),
        "Mut5": ("SRR37101564", "mut", "2025-05-14"), "Mut6": ("SRR37101563", "mut", "2025-05-14"),
        "Ctrl5": ("SRR37101570", "ctrl", "2025-05-14"), "Ctrl6": ("SRR37101569", "ctrl", "2025-05-14")}
DATES = ["2023-09-27", "2024-01-03", "2024-07-25", "2025-05-14"]
SRC = {  # per-library control SEACR peak files -> collection date
    "230927_i_3_BAP1_P56_ctrl_H2AK119ub_S5_aligned_reads_treat.stringent.sort_subtracted.bed": "2023-09-27",
    "240103_index_1_BAP1_P68_ctrl_1_H2AK119ub_S10_L001_aligned_reads_treat.stringent.sort_subtracted.bed": "2024-01-03",
    "240725-index-1-BAP1-P51-ctrl-1-H2AK119ub_S1_L007_aligned_reads_treat.stringent.sort_subtracted.bed": "2024-07-25",
    "240725-index-3-BAP1-P51-ctrl-2-H2AK119ub_S3_L007_aligned_reads_treat.stringent.sort_subtracted.bed": "2024-07-25",
    "250514_index_33_Bap1_P60_ctrl1_H2AK119ub_S5_L002_aligned_reads_treat.stringent.sort_subtracted.bed": "2025-05-14",
    "250514_index_35_Bap1_P60_ctrl2_H2AK119ub_S7_L002_aligned_reads_treat.stringent.sort_subtracted.bed": "2025-05-14",
}


def log(*a):
    print(*a, file=sys.stderr, flush=True)


def dilate(core, w):
    cs = np.concatenate([[0], np.cumsum(core.astype(np.int32))])
    idx = np.arange(core.size)
    return (cs[np.clip(idx + w + 1, 0, core.size)] - cs[np.clip(idx - w, 0, core.size)]) > 0


def main():
    z = np.load(CP.Path("/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz"))
    other = {k: CP.read_bed(v) for k, v in CP.PEAKS.items() if k != "ub"}
    srcs = {f: CP.read_bed(SUB / f) for f in SRC}
    srcs["CONSENSUS_K119ub_ctrl"] = CP.read_bed(CP.PEAKS["ub"])
    pools = {(g, d): {} for d in DATES for g in ("mut", "ctrl")}
    readable_tot = {k: 0 for k in pools}
    quiet_cnt = {(s, k): 0 for s in srcs for k in pools}
    me3_cnt = {k: 0 for k in pools}
    orig_quiet_cnt = {k: 0 for k in pools}
    quiet_bins = {s: 0 for s in srcs}
    w = CP.FLANK // CP.BIN
    libarr = {n: np.load(BINS / f"{srr}.npz") for n, (srr, g, d) in LIBS.items()}
    for chrom in CP.CHROMS:
        lab = z[f"lab_{chrom}"]
        nb = lab.size
        readable = lab != 7
        m = {}
        for k, df in other.items():
            m[k] = np.zeros(nb, bool)
            dd = df[df.chrom == chrom]
            CP.paint(m[k], dd.start.to_numpy(np.int64), dd.end.to_numpy(np.int64))
        core_other = m["me3"] | m["ac"] | m["k4"] | m["atac"]
        pc = {}
        for (g, d) in pools:
            arr = np.zeros(nb, np.int64)
            for n, (srr, gg, dd_) in LIBS.items():
                if gg == g and dd_ == d:
                    arr += libarr[n][chrom]
            pc[(g, d)] = arr
            readable_tot[(g, d)] += int(arr[readable].sum())
            me3_cnt[(g, d)] += int(arr[lab == 6].sum())
            orig_quiet_cnt[(g, d)] += int(arr[(lab == 0) | (lab == 1)].sum())
        for s, df in srcs.items():
            ub = np.zeros(nb, bool)
            dd = df[df.chrom == chrom]
            CP.paint(ub, dd.start.to_numpy(np.int64), dd.end.to_numpy(np.int64))
            quiet = readable & ~dilate(core_other | ub, w)
            quiet_bins[s] += int(quiet.sum())
            for k in pools:
                quiet_cnt[(s, k)] += int(pc[k][quiet].sum())
        log(chrom, "done")
    rows = []
    for s in srcs:
        for d in DATES:
            Nm, Nc = readable_tot[("mut", d)], readable_tot[("ctrl", d)]
            qs = np.log2((quiet_cnt[(s, ("mut", d))] / Nm) / (quiet_cnt[(s, ("ctrl", d))] / Nc))
            ms = np.log2((me3_cnt[("mut", d)] / Nm) / (me3_cnt[("ctrl", d)] / Nc))
            oq = np.log2((orig_quiet_cnt[("mut", d)] / Nm) / (orig_quiet_cnt[("ctrl", d)] / Nc))
            rows.append(dict(peak_source=s, source_date=SRC.get(s, "all6"), outcome_date=d,
                             relation=("consensus_all6" if s not in SRC else ("in_sample" if SRC[s] == d else "out_of_sample")),
                             quiet_mb=quiet_bins[s] * 50 / 1e6, quiet_shift=qs, me3_shift=ms, me3_minus_quiet=ms - qs,
                             orig_label_quiet_shift=oq))
    r = pd.DataFrame(rows)
    r.to_csv(OUT / "c5_quiet_selection_bias.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    print(r.round(4).to_string(index=False))
    s = r.groupby(["outcome_date", "relation"]).agg(n=("quiet_shift", "size"), quiet_shift=("quiet_shift", "mean"),
                                                    me3_minus_quiet=("me3_minus_quiet", "mean"), quiet_mb=("quiet_mb", "mean")).reset_index()
    print(s.round(4).to_string(index=False))
    piv = s[s.relation != "consensus_all6"].pivot(index="outcome_date", columns="relation", values="quiet_shift")
    piv["in_minus_out"] = piv.in_sample - piv.out_of_sample
    print(piv.round(4).to_string())
    print("mean over dates in_minus_out:", round(float(piv.in_minus_out.mean()), 4))
    s.to_csv(OUT / "c5_quiet_selection_bias_summary.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
