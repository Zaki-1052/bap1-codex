# research/investigations/ub_composition/esc_control/code/summarize_esc.py
"""Shares, spike-calibrated changes and scale-free contrasts for the ESC positive control.

Inputs: the scratch tally from esc_composition.py counts (library x mode x mask x chrom x stratum x
class*4+overlay), Astra's spike table conway_ev_scales.tsv and per-block fly counts in read_meta, and
the cerebellar date effects from ../../results/date_effects.tsv (primary Opus, read-only).

Definitions (per library l, class group G):
  share[l,G]      = n[l,G] / n[l, all readable classes]                       (no normalization)
  rx[l,G]         = n[l,G] * 1e6 * fly(input) / (fly(IP) * mouse(input))      (Astra's ChIP-Rx scale;
                    mouse(input) counts all mouse contigs; rx_factor column of conway_ev_scales.tsv)
  fly[l,G]        = n[l,G] * 1e6 / fly(IP)                                     (IP spike only, no input term)
  enrich[l,G]     = share[l,G] / share[input of same genotype, G]
Genotype effects are log2(KO/WT) within submission pair (rep1 = first GEO submission, rep2 = second),
then averaged over the two pairs, like the cerebellar mean over collection dates.
Contrast A-B = effect(A) - effect(B) is identical under every library-wide scale (share, rx, fly).
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parents[1]
RES = HERE / "results"
COUNTS = None  # set in main from --peaks
SCRATCH = Path("/data2/codex/work/scratch/opus/esc_control")
SCALES = Path("/data2/codex/research/investigations/polycomb/results/conway_ev_scales.tsv")
READ_META = Path("/data2/codex/work/retained/polycomb/conway/full/read_meta")
CEREB = Path("/data2/codex/research/investigations/ub_composition/results/date_effects.tsv")

CLASSES = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only"]
MASKS = ["esc", "lab", "gaps"]
MODES = ["all", "unique"]
CHROMS = [f"chr{i}" for i in range(1, 20)]
GROUPS = CLASSES + ["quiet", "outside_peaks", "flank_pc", "flank_act", "quiet_deep", "quiet_near", "readable"]
PAIRS = {  # mark: [(pair label, WT gsm, KO gsm)], from conway_ev_spike.tsv
    "ub": [("rep1", "GSM4958827", "GSM4958828"), ("rep2", "GSM5315894", "GSM5315864")],
    "tri": [("rep1", "GSM4958831", "GSM4958832"), ("rep2", "GSM5315895", "GSM5315865")],
    "di": [("rep1", "GSM5315896", "GSM5315866"), ("rep2", "GSM5315897", "GSM5315867")],
    "input": [("rep1", "GSM4958823", "GSM4958824")],
}
INPUT = {"vec_wt": "GSM4958823", "vec_ko": "GSM4958824"}
CONTRASTS = [("me3_only", "quiet"), ("active", "quiet"), ("flank", "quiet"), ("me3_only", "active"),
             ("quiet_deep", "me3_only"), ("quiet_inter", "quiet_genic")]


def group_counts(c):
    """c[..., 32] (class*4+overlay) -> dict of group arrays over the leading axes."""
    x = c.reshape(c.shape[:-1] + (8, 4))
    g = {cl: x[..., i, :].sum(-1) for i, cl in enumerate(CLASSES)}
    g["unreadable"] = x[..., 7, :].sum(-1)
    g["quiet"] = g["quiet_inter"] + g["quiet_genic"]
    g["outside_peaks"] = g["quiet"] + g["flank"]
    g["flank_pc"] = x[..., 2, 1].copy() + x[..., 2, 3]            # flank within 5 kb of H3K27me3/H2AK119ub peaks
    g["flank_act"] = x[..., 2, 0].copy() + x[..., 2, 2]           # flank near H3K27ac peaks only
    deep = x[..., 0:2, 2].sum(-1) + x[..., 0:2, 3].sum(-1)        # quiet with no peak within 25 kb
    g["quiet_deep"] = deep
    g["quiet_near"] = g["quiet"] - deep
    g["readable"] = sum(g[cl] for cl in CLASSES)
    return g


def load():
    z = np.load(COUNTS)
    s = pd.read_csv(SCALES, sep="\t")
    if list(z["gsm"]) != s.gsm.tolist():
        raise RuntimeError("library order in counts differs from conway_ev_scales.tsv")
    fly_blocks = {}
    for r in s.itertuples():
        b = json.loads((READ_META / f"{r.run_accession}_blocks.json").read_text())["byblock"]["fly"]
        if sum(b) != r.fly_only:
            raise RuntimeError(f"{r.gsm}: per-block fly counts do not sum to fly_only")
        fly_blocks[r.gsm] = np.asarray(b, dtype=float)
    return z["counts"], z["territory"], s, fly_blocks


def library_table(counts, terr, s):
    rows = []
    for i, r in enumerate(s.itertuples()):
        for j, mode in enumerate(MODES):
            for m, mask in enumerate(MASKS):
                g = group_counts(counts[i, j, m].sum(axis=(0, 1)))
                t = group_counts(terr[m].sum(axis=0))
                for name in GROUPS + ["unreadable"]:
                    n = int(g[name])
                    rows.append(dict(gsm=r.gsm, title=r.title, cell=r.cell, mark=r.mark, rep=r.rep, mode=mode, mask=mask,
                                     group=name, n=n, readable=int(g["readable"]),
                                     share=n / g["readable"] if name != "unreadable" else np.nan,
                                     territory_bp=int(t[name]),
                                     territory_share=t[name] / t["readable"] if name != "unreadable" else np.nan,
                                     rx_factor=r.rx_factor, fly_ip=r.fly_only, cal_rx=n * r.rx_factor,
                                     cal_fly=n * 1e6 / r.fly_only))
    d = pd.DataFrame(rows)
    d["cal_rx_per_mb"] = d.cal_rx / (d.territory_bp / 1e6)
    inp = d[d.mark == "input"].set_index(["cell", "mode", "mask", "group"]).share
    d["input_share"] = [inp.get((c, mo, ma, gr), np.nan) for c, mo, ma, gr in zip(d.cell, d["mode"], d["mask"], d.group)]
    d["enrich"] = d.share / d.input_share
    return d


def pair_table(lib):
    key = lib.set_index(["gsm", "mode", "mask", "group"])
    rows = []
    for mark, pairs in PAIRS.items():
        for label, wt, ko in pairs:
            for mode in MODES:
                for mask in MASKS:
                    for gr in GROUPS:
                        a, b = key.loc[(wt, mode, mask, gr)], key.loc[(ko, mode, mask, gr)]
                        rows.append(dict(mark=mark, pair=label, wt=wt, ko=ko, mode=mode, mask=mask, group=gr,
                                         n_wt=a.n, n_ko=b.n, share_wt=a.share, share_ko=b.share,
                                         log2_share=np.log2(b.share / a.share),
                                         log2_rx=np.log2(b.cal_rx / a.cal_rx),
                                         log2_fly=np.log2(b.cal_fly / a.cal_fly),
                                         log2_enrich=np.log2(b.enrich / a.enrich),
                                         rx_per_mb_wt=a.cal_rx_per_mb, rx_per_mb_ko=b.cal_rx_per_mb))
    return pd.DataFrame(rows)


def contrast_value(g_wt, g_ko, a, b):
    """log2 KO/WT of (A share / B share); scale-free."""
    return np.log2(g_ko[a] / g_ko[b]) - np.log2(g_wt[a] / g_wt[b])


def jackknife(counts, s, fly_blocks):
    """Per pair and contrast: full value, delete-one-chromosome range, delete-one-stratum SE (technical
    sampling within these libraries), plus the same for the log2 rx change of the total readable signal."""
    idx = {g: i for i, g in enumerate(s.gsm)}
    rows = []
    for mark, pairs in PAIRS.items():
        if mark == "input":
            continue
        for label, wt, ko in pairs:
            for j, mode in enumerate(MODES):
                for m, mask in enumerate(MASKS):
                    cw, ck = counts[idx[wt], j, m], counts[idx[ko], j, m]   # chrom x stratum x 32
                    full_w, full_k = group_counts(cw.sum(axis=(0, 1))), group_counts(ck.sum(axis=(0, 1)))
                    for a, b in CONTRASTS:
                        full = contrast_value(full_w, full_k, a, b)
                        chrom = [contrast_value(group_counts(np.delete(cw, k, 0).sum(axis=(0, 1))),
                                                group_counts(np.delete(ck, k, 0).sum(axis=(0, 1))), a, b)
                                 for k in range(len(CHROMS))]
                        strat = np.array([contrast_value(group_counts(np.delete(cw, k, 1).sum(axis=(0, 1))),
                                                         group_counts(np.delete(ck, k, 1).sum(axis=(0, 1))), a, b)
                                          for k in range(cw.shape[1])])
                        n = strat.size
                        se = np.sqrt((n - 1) / n * ((strat - strat.mean()) ** 2).sum())
                        rows.append(dict(mark=mark, pair=label, mode=mode, mask=mask, contrast=f"{a}-{b}",
                                         estimate=full, chrom_min=min(chrom), chrom_max=max(chrom),
                                         stratum_se=se))
    return pd.DataFrame(rows)


def spike_block_se(counts, s, fly_blocks):
    """Delete-one-stratum SE of the log2 rx change in total readable signal, using per-block mouse and
    fly counts. Input fly/mouse are held fixed (one input per genotype)."""
    idx = {g: i for i, g in enumerate(s.gsm)}
    sc = s.set_index("gsm")
    rows = []
    for mark in ["ub", "tri", "di"]:
        for label, wt, ko in PAIRS[mark]:
            mw = counts[idx[wt], 0, 0].sum(axis=0)   # stratum x 32
            mk = counts[idx[ko], 0, 0].sum(axis=0)
            rw = group_counts(mw)["readable"].astype(float)
            rk = group_counts(mk)["readable"].astype(float)
            fw, fk = fly_blocks[wt], fly_blocks[ko]
            cr_w, cr_k = sc.loc[wt, "control_ratio"], sc.loc[ko, "control_ratio"]
            def val(keep):
                return np.log2((rk[keep].sum() / fk[keep].sum() / cr_k) / (rw[keep].sum() / fw[keep].sum() / cr_w))
            full = val(np.ones(16, bool))
            loo = np.array([val(np.arange(16) != k) for k in range(16)])
            se = np.sqrt(15 / 16 * ((loo - loo.mean()) ** 2).sum())
            rows.append(dict(mark=mark, pair=label, log2_rx_readable_blockfly=full, stratum_se=se,
                             fly_wt=fw.sum(), fly_ko=fk.sum()))
    return pd.DataFrame(rows)


def cross_pairs(lib):
    key = lib[(lib["mode"] == "all") & (lib["mask"] == "esc")].set_index(["gsm", "group"])
    rows = []
    for mark in ["ub", "tri"]:
        wts = [p[1] for p in PAIRS[mark]]
        kos = [p[2] for p in PAIRS[mark]]
        for i, wt in enumerate(wts):
            for k, ko in enumerate(kos):
                r = dict(mark=mark, wt=wt, ko=ko, wt_rep=i + 1, ko_rep=k + 1, same_submission=i == k)
                for gr in ["me3_only", "quiet", "active", "flank", "quiet_deep"]:
                    r[f"{gr}_log2_share"] = np.log2(key.loc[(ko, gr)].share / key.loc[(wt, gr)].share)
                    r[f"{gr}_log2_rx"] = np.log2(key.loc[(ko, gr)].cal_rx / key.loc[(wt, gr)].cal_rx)
                r["me3_only-quiet"] = r["me3_only_log2_share"] - r["quiet_log2_share"]
                rows.append(r)
    return pd.DataFrame(rows)


def background(lib):
    """Fraction of each IP library that looks like its input in deep quiet chromatin:
    f = share_IP(quiet_deep) / share_input(quiet_deep). Under a two-component model in which specific
    signal contributes nothing to deep quiet bins, f is the input-like (background) fraction."""
    d = lib[(lib["mode"] == "all") & (lib["mask"] == "esc") & (lib.group == "quiet_deep") & (lib.mark != "input")]
    return d[["gsm", "title", "cell", "mark", "rep", "share", "input_share", "enrich", "cal_rx_per_mb"]].rename(
        columns={"enrich": "input_like_fraction_f"})


def cerebellum_mapping(esc_eff):
    """Re-express the cerebellar share effects under alternative global (per-nucleus) scale changes.
    Exact identity per library: log2 calibrated(G) = log2 share(G) + log2 calibrated(readable total)."""
    c = pd.read_csv(CEREB, sep="\t", dtype={"date": str})
    c = c[c.mark == "H2AK119ubLate"]
    groups = ["me3_only", "quiet", "quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent"]
    share = c[groups].mean()
    ub_total = esc_eff.loc[esc_eff.group == "readable", ["pair", "log2_rx"]].set_index("pair").log2_rx
    scen = [("constant total (cerebellar western: little change)", 0.0),
            ("total chosen so Polycomb domains are unchanged", float(-share["me3_only"])),
            ("ESC rep1 calibrated total change", float(ub_total["rep1"])),
            ("ESC rep2 calibrated total change", float(ub_total["rep2"]))]
    rows = []
    for name, g in scen:
        r = dict(scenario=name, log2_total=g)
        for gr in groups:
            r[gr] = share[gr] + g
        r["me3_only-quiet"] = share["me3_only"] - share["quiet"]
        rows.append(r)
    per_date = c[["date"] + groups].assign(**{"me3_only-quiet": c.me3_only - c.quiet})
    return pd.DataFrame(rows), per_date


def main():
    import argparse
    global RES, COUNTS
    ap = argparse.ArgumentParser()
    ap.add_argument("--peaks", choices=["nonvector", "ev1", "ev2"], default="nonvector")
    a = ap.parse_args()
    suffix = "" if a.peaks == "nonvector" else f"_{a.peaks}"
    COUNTS = SCRATCH / f"esc_counts{suffix}.npz"
    if a.peaks != "nonvector":
        RES = HERE / "results" / f"peakset_{a.peaks}"
    RES.mkdir(parents=True, exist_ok=True)
    counts, terr, s, fly_blocks = load()
    lib = library_table(counts, terr, s)
    lib.to_csv(RES / "library_shares.tsv", sep="\t", index=False)
    pairs = pair_table(lib)
    pairs.to_csv(RES / "pair_effects.tsv", sep="\t", index=False)
    # Scale-invariance check: contrasts identical on share, rx and fly scales.
    for mark in ["ub", "tri", "di"]:
        p = pairs[pairs.mark == mark].set_index(["pair", "mode", "mask", "group"])
        for a, b in CONTRASTS:
            for col in ["log2_share", "log2_rx", "log2_fly"]:
                v = p[col].xs(a, level="group") - p[col].xs(b, level="group")
                if col == "log2_share":
                    ref = v
                np.testing.assert_allclose(v.to_numpy(), ref.to_numpy(), atol=1e-12)
    summ = (pairs.groupby(["mark", "mode", "mask", "group"])[["log2_share", "log2_rx", "log2_fly", "log2_enrich"]]
            .agg(["mean", "min", "max"]))
    summ.columns = [f"{a}_{b}" for a, b in summ.columns]
    summ.reset_index().to_csv(RES / "effect_summary.tsv", sep="\t", index=False)
    jk = jackknife(counts, s, fly_blocks)
    jk.to_csv(RES / "contrasts.tsv", sep="\t", index=False)
    spike_block_se(counts, s, fly_blocks).to_csv(RES / "spike_block_se.tsv", sep="\t", index=False)
    cross_pairs(lib).to_csv(RES / "cross_pairs.tsv", sep="\t", index=False)
    background(lib).to_csv(RES / "background_fraction.tsv", sep="\t", index=False)
    ub = pairs[(pairs.mark == "ub") & (pairs["mode"] == "all") & (pairs["mask"] == "esc")]
    mapping, per_date = cerebellum_mapping(ub)
    mapping.to_csv(RES / "cerebellum_mapping.tsv", sep="\t", index=False)
    per_date.to_csv(RES / "cerebellum_date_effects_used.tsv", sep="\t", index=False)
    # Spike scale check against conway_ev_spike.tsv style (all mouse contigs vs autosomes).
    sc = s.set_index("gsm")
    chk = []
    for mark in ["ub", "tri", "di"]:
        for label, wt, ko in PAIRS[mark]:
            r = pairs[(pairs.mark == mark) & (pairs.pair == label) & (pairs["mode"] == "all") &
                             (pairs["mask"] == "esc") & (pairs.group == "readable")].iloc[0]
            chk.append(dict(mark=mark, pair=label, log2_rx_readable=r.log2_rx,
                            log2_rx_astra=np.log2(sc.loc[ko, "rx"] / sc.loc[wt, "rx"]),
                            log2_autosome_over_allmouse=np.log2((sc.loc[ko, "autosomes"] / sc.loc[ko, "mouse_only"]) /
                                                                (sc.loc[wt, "autosomes"] / sc.loc[wt, "mouse_only"])),
                            log2_readable_over_autosome=np.log2((r.n_ko / sc.loc[ko, "autosomes"]) /
                                                                (r.n_wt / sc.loc[wt, "autosomes"]))))
    pd.DataFrame(chk).to_csv(RES / "spike_scale_check.tsv", sep="\t", index=False)
    # Console summary for the log.
    pd.set_option("display.width", 220)
    for mark in ["ub", "tri", "di", "input"]:
        v = pairs[(pairs.mark == mark) & (pairs["mode"] == "all") & (pairs["mask"] == "esc")]
        print(f"\n=== {mark}: log2 KO/WT by pair (mode all, mask esc)")
        print(v.pivot_table(index="group", columns="pair", values=["log2_share", "log2_rx"]).round(3).loc[GROUPS].to_string())
    print("\n=== contrasts (share = rx = fly), mode all / mask esc")
    print(jk[(jk["mode"] == "all") & (jk["mask"] == "esc")].round(3).to_string(index=False))
    print("\n=== cerebellum mapping")
    print(mapping.round(3).to_string(index=False))
    print(pd.DataFrame(chk).round(4).to_string(index=False))


if __name__ == "__main__":
    main()
