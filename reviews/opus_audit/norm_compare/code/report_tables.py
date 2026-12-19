# research/reviews/opus_audit/norm_compare/code/report_tables.py
"""Markdown tables for the README, generated from results/ (so every number in the README traces to a file).
Writes results/report_tables.md."""
import numpy as np
import pandas as pd
from scipy import stats

from config import UNIT

RES = UNIT / "results"
FAM = ["M2a_lab_tracks", "M2b_lab_rule_fragments", "M3_tmm_peaks", "M1_depth", "M9b_invariant_heldout",
       "M9a_invariant_heldout", "M7_csif", "M5_median_ratio_bins10k", "M4a_tmm_bins10k", "M0_ecoli_carryover",
       "M6a_unmarked_far100", "M4b_tmm_bins10k_peakfree", "M6b_unmarked_far100_noDB", "M8_bound_IgG1_q0.005",
       "M8_bound_IgG1_q0.01", "M8_bound_IgG1_q0.05", "M8_bound_IgG2_q0.01", "M8_bound_territory_q0.01"]


def md(df, floatfmt="{:+.3f}"):
    cols = list(df.columns)
    out = ["| " + " | ".join(cols) + " |", "|" + "|".join("---" if i == 0 else "---:" for i in range(len(cols))) + "|"]
    for _, r in df.iterrows():
        cells = []
        for c in cols:
            v = r[c]
            if isinstance(v, (float, np.floating)):
                cells.append("" if np.isnan(v) else floatfmt.format(v))
            else:
                cells.append(str(v))
        out.append("| " + " | ".join(cells) + " |")
    return "\n".join(out)


def adult_table(ad, mark):
    d = ad[ad.mark == mark]
    rows = []
    for m in FAM:
        s = d[d.method == m].sort_values("unit")
        if s.empty:
            continue
        n = len(s)
        mean = s.S.mean()
        if n > 1 and s.S.std(ddof=1) > 0:
            h = stats.t.ppf(0.975, n - 1) * s.S.std(ddof=1) / np.sqrt(n)
            ci = f"{mean - h:+.2f} to {mean + h:+.2f}"
        else:
            ci = ""
        r = {"method": m, "mean S": mean, "95% t interval (dates)": ci}
        for u, v in zip(s.unit, s.S):
            r[u] = v
        rows.append(r)
    return pd.DataFrame(rows)


def main():
    ad = pd.read_csv(RES / "adult_offsets_by_date.tsv", sep="\t", dtype={"unit": str})
    parts = []
    for mark in ["H2AK119ub", "H3K27ac", "H3K27me3"]:
        parts.append(f"### Adult {mark}: genotype offset S by collection date\n\n" + md(adult_table(ad, mark)))
    eb = pd.read_csv(RES / "esc_benchmark.tsv", sep="\t")
    k36 = pd.read_csv(RES / "esc_null_control_k36.tsv", sep="\t")
    eb = pd.concat([eb, k36[["mark", "method", "unit", "S", "S_true"]]])
    w = eb.pivot_table(index="method", columns=["mark", "unit"], values="S")
    w.columns = [f"{a} {b}" for a, b in w.columns]
    w = w.reset_index()
    parts.append("### ESC benchmark: S per submission pair (row a_true = fly ChIP-Rx)\n\n" + md(w))
    ce = pd.read_csv(RES / "class_effects_summary.tsv", sep="\t")
    ce = ce[(ce.system == "adult") & (ce.mark == "H2AK119ub")].set_index("method")
    cols = ["readable_total", "active", "ov_up", "ub_other", "flank", "quiet_inter", "quiet_genic", "me3_only", "ov_down", "hox", "far100"]
    t = ce.loc[[m for m in FAM if m in ce.index], cols].reset_index()
    parts.append("### Adult H2AK119ub class effects (log2 mutant/control, mean of 4 dates)\n\n" + md(t))
    frames = []
    for mark in ["H2AK119ub", "H3K27ac", "H3K27me3"]:
        p = RES / f"peak_calls_{mark}.tsv"
        if p.exists():
            frames.append(pd.read_csv(p, sep="\t"))
    if frames:
        pc = pd.concat(frames)
        pw = pc.pivot_table(index="method", columns=["mark", "design"], values=["up", "down"], aggfunc="first")
        pw.columns = [f"{mk} {de} {ud}" for ud, mk, de in pw.columns]
        keep = [c for c in pw.columns if " genotype " in c and "unit_" not in c]
        pw = pw[sorted(keep)].reset_index()
        parts.append("### edgeR calls on the fixed consensus peaks (FDR < 0.05; design ~ genotype)\n\n" + md(pw, "{:.0f}"))
    (RES / "report_tables.md").write_text("\n\n".join(parts) + "\n")
    print("\n\n".join(parts))


if __name__ == "__main__":
    main()
