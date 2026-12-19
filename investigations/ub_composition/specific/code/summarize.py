# research/investigations/ub_composition/specific/code/summarize.py
"""Summaries of the held-out sizing (specific.py v2, down_peaks.py, regional_maps.py) for the README.

Every summary averages the 6 two-vs-two date splits with equal weight and reports the range over
splits. Splits share dates (three complementary pairs), so ranges are not independent replicates.
"""
from pathlib import Path

import numpy as np
import pandas as pd

RES = Path("/data2/codex/research/investigations/ub_composition/specific/results")
OUT = RES / "summary"


def agg(df, keys, col):
    g = df.groupby(keys)[col]
    return pd.DataFrame({"mean": g.mean(), "min": g.min(), "max": g.max()})


def tails_summary(T):
    """Peaks vs primary (T-matched quiet windows), binomial and same-width nulls; per split differences."""
    keys = ["universe", "subset", "tmin", "cre", "ref", "rank", "tail", "direction"]
    pk = T[T.null == "peaks"]
    nulls = {"quiet": T[(T.null == "primary") & (T.weighting == "Tmatched")],
             "binom": T[T.null == "binomial"], "samewidth": T[T.null == "samewidth"]}
    s = pk.groupby(keys).agg(n_selected=("n_selected", "mean"), ctrl_share=("ctrl_frag_share_held", "mean"),
                             insample=("insample_set_excess", "mean"), held=("held_set_excess", "mean"),
                             held_min=("held_set_excess", "min"), held_max=("held_set_excess", "max"),
                             held_median=("held_median_excess", "mean"))
    for nm, N in nulls.items():
        s[f"{nm}_insample"] = N.groupby(keys).insample_set_excess.mean()
        s[f"{nm}_held"] = N.groupby(keys).held_set_excess.mean()
    # per-split, per-held-date differences peaks minus quiet null and fragment mass beyond each band
    m = pk.merge(nulls["quiet"], on=keys + ["sel", "held"], suffixes=("", "_q"))
    m = m.merge(nulls["binom"][keys + ["sel", "held", "held_set_excess"]], on=keys + ["sel", "held"], suffixes=("", "_b"))
    m["diff_q"] = m.held_set_excess - m.held_set_excess_q
    m["diff_q_d1"] = m.held_excess_date1 - m.held_excess_date1_q
    m["diff_q_d2"] = m.held_excess_date2 - m.held_excess_date2_q
    sign = np.where(m.direction == "loss", -1, 1)
    m["mass_vs_quiet"] = m.ctrl_frag_share_held * np.where(
        m.direction == "loss", 1 - 2.0 ** m.diff_q, 2.0 ** m.diff_q - 1)
    d_b = m.held_set_excess - m.held_set_excess_b
    m["mass_vs_binom"] = m.ctrl_frag_share_held * np.where(m.direction == "loss", 1 - 2.0 ** d_b, 2.0 ** d_b - 1)
    m["n_dates_beyond_quiet"] = ((sign * m.diff_q_d1 > 0).astype(int) + (sign * m.diff_q_d2 > 0).astype(int))
    g = m.groupby(keys)
    s["diff_vs_quiet"] = g.diff_q.mean()
    s["diff_vs_quiet_min"] = g.diff_q.min()
    s["diff_vs_quiet_max"] = g.diff_q.max()
    s["held_dates_beyond_quiet_of_12"] = g.n_dates_beyond_quiet.sum()
    s["mass_vs_quiet"] = g.mass_vs_quiet.mean()
    s["mass_vs_binom"] = g.mass_vs_binom.mean()
    return s.reset_index()


def band_summary(B):
    keys = ["universe", "subset", "tmin", "cre", "band", "ref", "direction"]
    return B.groupby(keys).agg(n_peaks=("n_peaks", "mean"), unclassifiable=("n_peaks_unclassifiable", "mean"),
                               n_called=("n_called", "mean"), frac_peaks=("frac_peaks", "mean"),
                               null_frac=("null_frac", "mean"), net_frac_peaks=("net_frac_peaks", "mean"),
                               net_frac_min=("net_frac_peaks", "min"), net_frac_max=("net_frac_peaks", "max"),
                               ctrl_frag_frac=("ctrl_frag_frac", "mean"), null_ctrl_frag_frac=("null_ctrl_frag_frac", "mean"),
                               net_ctrl_frag_frac=("net_ctrl_frag_frac", "mean"),
                               net_ctrl_min=("net_ctrl_frag_frac", "min"), net_ctrl_max=("net_ctrl_frag_frac", "max"),
                               held_excess_called=("held_set_excess_called", "mean")).reset_index()


def cov_summary(Cv):
    keys = ["universe", "subset", "tmin", "cre", "ref", "null", "weighting"]
    s = Cv.groupby(keys).agg(cov=("cov", "mean"), cov_min=("cov", "min"), cov_max=("cov", "max"),
                             corr=("corr", "mean"), var_A=("var_A", "mean")).reset_index()
    s["sd_reproducible"] = np.sqrt(s["cov"].clip(lower=0))
    return s


def dens_summary(D):
    D = D.dropna(subset=["held_set_excess"])
    keys = ["universe", "subset", "ref", "set", "decile"]
    return D.groupby(keys).agg(n=("n", "mean"), held=("held_set_excess", "mean"), held_min=("held_set_excess", "min"),
                               held_max=("held_set_excess", "max"), insample=("insample_set_excess", "mean"),
                               ctrl_share=("ctrl_frag_share_held", "mean"), dens_lo=("dens_lo", "mean")).reset_index()


def diffbind_summary(H):
    keys = ["tmin", "ref", "rank", "direction", "null"]
    cols = dict(n_selected=("n_selected", "mean"), insample=("insample_set_excess", "mean"),
                held=("held_set_excess", "mean"), held_min=("held_set_excess", "min"), held_max=("held_set_excess", "max"),
                ctrl_share=("ctrl_frag_share_held", "mean"))
    if "precision_vs_set" in H:
        cols |= dict(precision=("precision_vs_set", "mean"), recall=("recall_of_set", "mean"))
    return H.groupby(keys).agg(**cols).reset_index()


def main():
    OUT.mkdir(exist_ok=True)
    T = pd.read_csv(RES / "heldout_tails.tsv.gz", sep="\t")
    tails_summary(T).to_csv(OUT / "tails_summary.tsv", sep="\t", index=False, float_format="%.4f")
    band_summary(pd.read_csv(RES / "band_calls.tsv.gz", sep="\t")).to_csv(OUT / "band_summary.tsv", sep="\t", index=False, float_format="%.4f")
    cov_summary(pd.read_csv(RES / "crosspair_cov.tsv.gz", sep="\t")).to_csv(OUT / "crosspair_summary.tsv", sep="\t", index=False, float_format="%.4f")
    dens_summary(pd.read_csv(RES / "density_strata.tsv.gz", sep="\t")).to_csv(OUT / "density_summary.tsv", sep="\t", index=False, float_format="%.4f")
    diffbind_summary(pd.read_csv(RES / "diffbind_heldout_sized.tsv", sep="\t")).to_csv(OUT / "diffbind_heldout_summary.tsv", sep="\t", index=False, float_format="%.4f")
    ins = pd.read_csv(RES / "diffbind_insample_excess.tsv", sep="\t")
    ins.pivot_table(index=["ref", "set", "n"], columns="date", values="set_excess").assign(
        mean=lambda x: x.mean(1)).reset_index().to_csv(OUT / "diffbind_insample_summary.tsv", sep="\t", index=False, float_format="%.4f")
    print("written", sorted(p.name for p in OUT.iterdir()))


if __name__ == "__main__":
    main()
