# research/reviews/opus_audit/code_delegates_2/verify/code/v4_esc_and_homogeneity.py
"""Verifier checks for CD2-4 (ESC ChIP-Rx input term) and CD2-1 (homogeneity of date contrasts).

CD2-4: from the raw mouse/fly read counts in polycomb/results/conway_ev_scales.tsv, rebuild
  rx_factor = 1e6 * fly(input) / (fly(IP) * mouse_only(input))
and the KO/WT log2 ratio of rx factors for each mark and replicate, split into the IP-fly term
log2(fly_IP_WT / fly_IP_KO) and the input term log2[(fly/mouse)_input_KO / (fly/mouse)_input_WT].
Then rebuild the H3K27me3 domain values: share change + depth term + rx term, from esc_control/results/pair_effects.tsv
(n_wt, n_ko, share_wt, share_ko), and the IP-fly-only variant.

CD2-1: are the four adult H2AK119ub date contrasts (domains - quiet) more homogeneous than the within-date
replicate scatter predicts? Q = sum_j (d_j - dbar_w)^2 / v_j with v_j = s2_pe (1/nc + 1/nm); F = (Q/3) on (3, 4) df;
report the lower-tail probability (small = unusually homogeneous).
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

OUT = Path("/data2/codex/research/reviews/opus_audit/code_delegates_2/verify/results")
SC = "/data2/codex/research/investigations/polycomb/results/conway_ev_scales.tsv"
PE = "/data2/codex/research/investigations/ub_composition/esc_control/results/pair_effects.tsv"
LS = "/data2/codex/research/investigations/ub_composition/results/library_shares.tsv"


def esc():
    s = pd.read_csv(SC, sep="\t")
    s["rx_rebuilt"] = np.nan
    inp = s[s.mark == "input"].set_index("gsm")
    for i, r in s.iterrows():
        ri = inp.loc[r.input_gsm]
        s.loc[i, "rx_rebuilt"] = 1e6 * ri.fly_only / (r.fly_only * ri.mouse_only)
    s["rx_abs_diff"] = (s.rx_rebuilt - s.rx_factor).abs()
    rows = []
    for (mark, rep), g in s[s.mark != "input"].groupby(["mark", "rep"]):
        w = g[g.cell == "vec_wt"].iloc[0]
        k = g[g.cell == "vec_ko"].iloc[0]
        iw, ik = inp.loc[w.input_gsm], inp.loc[k.input_gsm]
        rows.append(dict(mark=mark, rep=rep, wt=w.gsm, ko=k.gsm,
                         log2_rx_ratio=np.log2(k.rx_rebuilt / w.rx_rebuilt),
                         ip_fly_term=np.log2(w.fly_only / k.fly_only),
                         input_term=np.log2((ik.fly_only / ik.mouse_only) / (iw.fly_only / iw.mouse_only)),
                         fly_per_mouse_ip_wt=w.fly_only / w.mouse_only, fly_per_mouse_ip_ko=k.fly_only / k.mouse_only))
    R = pd.DataFrame(rows)
    pe = pd.read_csv(PE, sep="\t")
    d = pe[(pe.mark == "tri") & (pe["mode"] == "all") & (pe["mask"] == "esc") & (pe.group == "me3_only")].copy()
    out = []
    for r in d.itertuples():
        rr = R[(R.mark == "tri") & (R.rep == int(r.pair[-1]))].iloc[0]
        # readable totals implied by n/share
        tot_w, tot_k = r.n_wt / r.share_wt, r.n_ko / r.share_ko
        depth = np.log2(tot_k / tot_w)
        out.append(dict(pair=r.pair, log2_share=np.log2(r.share_ko / r.share_wt), depth_term=depth,
                        rx_with_input=np.log2(r.share_ko / r.share_wt) + depth + rr.log2_rx_ratio,
                        ip_fly_only=np.log2(r.share_ko / r.share_wt) + depth + rr.ip_fly_term,
                        reported_log2_rx=r.log2_rx, reported_log2_fly=r.log2_fly))
    return s[["gsm", "cell", "mark", "rep", "rx_factor", "rx_rebuilt", "rx_abs_diff"]], R, pd.DataFrame(out)


def homogeneity():
    d = pd.read_csv(LS, sep="\t", dtype={"date": str})
    d = d[d["mark"] == "H2AK119ubLate"].copy()
    d["L"] = np.log2(d.n_me3_only / (d.n_quiet_inter + d.n_quiet_genic))
    ss, df = 0.0, 0
    for _, g in d.groupby(["date", "genotype"]):
        if len(g) > 1:
            ss += ((g.L - g.L.mean()) ** 2).sum()
            df += len(g) - 1
    s2 = ss / df
    dj, vj = [], []
    for _, g in d.groupby("date"):
        nc, nm = (g.genotype == "ctrl").sum(), (g.genotype == "mut").sum()
        dj.append(g.loc[g.genotype == "mut", "L"].mean() - g.loc[g.genotype == "ctrl", "L"].mean())
        vj.append(s2 * (1 / nc + 1 / nm))
    dj, vj = np.array(dj), np.array(vj)
    dbar = (dj / vj).sum() / (1 / vj).sum()
    Q = ((dj - dbar) ** 2 / vj).sum()
    F = Q / (len(dj) - 1)
    p_low = stats.f.cdf(F, len(dj) - 1, df)
    sd_dates = dj.std(ddof=1)
    return pd.DataFrame([dict(pure_error_sd=np.sqrt(s2), pure_error_df=df, date_contrasts=",".join(f"{x:+.4f}" for x in dj),
                              expected_sd_each=",".join(f"{np.sqrt(v):.3f}" for v in vj), observed_sd_dates=sd_dates,
                              Q=Q, F=F, F_df=f"{len(dj) - 1},{df}", lower_tail_p=p_low)])


def main():
    print(pd.Timestamp.utcnow().isoformat(), "start", file=sys.stderr)
    s, R, D = esc()
    H = homogeneity()
    s.to_csv(OUT / "v4_esc_rx_rebuilt.tsv", sep="\t", index=False, float_format="%.6g")
    R.to_csv(OUT / "v4_esc_rx_terms.tsv", sep="\t", index=False, float_format="%.5f")
    D.to_csv(OUT / "v4_esc_me3_domains.tsv", sep="\t", index=False, float_format="%.5f")
    H.to_csv(OUT / "v4_date_homogeneity.tsv", sep="\t", index=False, float_format="%.5g")
    pd.set_option("display.width", 250)
    print("max |rx_rebuilt - rx_factor| =", s.rx_abs_diff.max())
    print(R.round(4).to_string(index=False))
    print(D.round(4).to_string(index=False))
    print(H.round(4).to_string(index=False))
    print(pd.Timestamp.utcnow().isoformat(), "done", file=sys.stderr)


if __name__ == "__main__":
    main()
