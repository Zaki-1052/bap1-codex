# research/investigations/ub_composition/sensitivity/code/summarize_variants.py
"""Date-paired log2 mutant/control share ratios for every sensitivity variant.

Share of class c in library l = fragments in c / fragments in readable classes (same rule as
../../code/summarize.py). Within each collection date: mean log2(share) over mutant libraries minus
mean log2(share) over control libraries. Dates are the experimental units (4 for the lab index;
3 single pairs for the full-mm10 comparison). No pooling of libraries across dates.

Writes tables to ../results/ (see README.md for the list).
"""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

CLASSES = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only", "unreadable"]
READABLE = CLASSES[:7]
META = Path("/data2/codex/research/investigations/fragments/results/public_metadata.tsv")
PRIMARY = Path("/data2/codex/research/investigations/ub_composition/results/date_effects.tsv")
TIER_NAMES = {0: "no_gene", 1: "genic_unmatched", 2: "genic_filtered", 3: "genic_T1_low", 4: "genic_T2_mid", 5: "genic_T3_top"}
DIST_NAMES = ["in_peak", "0-0.5kb", "0.5-1kb", "1-2kb", "2-5kb", "5-10kb", "10-20kb", "20-50kb", "50-100kb",
              "100-200kb", "200-500kb", ">500kb"]
NDIST = len(DIST_NAMES)
FULL_PAIRS = ["SRR37101563", "SRR37101567", "SRR37101568", "SRR37101569", "SRR37101574", "SRR37101575"]


def decode_main(df):
    c = df.code.to_numpy()
    df = df.assign(lab=c % 8, ovl=(c // 8) % 4, dac=(c // 32) % NDIST, tierN=(c // (32 * NDIST)) % 6,
                   tierT=(c // (32 * NDIST * 6)) % 6)
    return df


def load(counts_dir):
    parts = [pd.read_csv(p, sep="\t") for p in sorted(Path(counts_dir).glob("*_SRR*.tsv.gz"))]
    cnt = pd.concat(parts, ignore_index=True)
    rec = pd.DataFrame([json.loads(p.read_text()) for p in sorted(Path(counts_dir).glob("*_SRR*.json"))])
    terr = pd.read_csv(Path(counts_dir) / "territory.tsv", sep="\t")
    meta = pd.read_csv(META, sep="\t", dtype=str)[["run_accession", "public_name", "collection_date", "sex", "age"]]
    meta = meta.rename(columns={"run_accession": "srr", "collection_date": "date"})
    meta["genotype"] = np.where(meta.public_name.str.contains("Mut"), "mut", "ctrl")
    return cnt, rec, terr, meta


def effects(tab, meta):
    """tab: index srr, columns = groups, values = shares. Returns per-date log2 mut/ctrl."""
    s = tab.join(meta.set_index("srr")[["date", "genotype"]])
    rows = []
    for d, sub in s.groupby("date"):
        if set(sub.genotype) != {"ctrl", "mut"}:
            continue
        r = {"date": d, "n_ctrl": int((sub.genotype == "ctrl").sum()), "n_mut": int((sub.genotype == "mut").sum())}
        with np.errstate(divide="ignore"):
            lm = np.log2(sub.loc[sub.genotype == "mut", tab.columns].astype(float)).mean()
            lc = np.log2(sub.loc[sub.genotype == "ctrl", tab.columns].astype(float)).mean()
        dd = (lm - lc).replace([np.inf, -np.inf], np.nan)
        r.update(dd.to_dict())
        rows.append(r)
    return pd.DataFrame(rows)


def long_effects(e, setting, extra=None):
    lf = e.melt(id_vars=["date", "n_ctrl", "n_mut"], var_name="group", value_name="log2_mut_ctrl")
    lf.insert(0, "setting", setting)
    if extra:
        for k, v in extra.items():
            lf.insert(1, k, v)
    return lf


def summarise(lf, keys):
    g = lf.groupby(keys + ["group"], sort=False).log2_mut_ctrl
    out = g.agg(mean_over_dates="mean", sd_over_dates="std", min_date="min", max_date="max",
                n_dates="count").reset_index()
    out["n_dates_negative"] = g.apply(lambda x: int((x < 0).sum())).to_numpy()
    return out


def class_table(sub, labcol="lab", denom_mask=None):
    """Counts by class per library -> shares of readable plus derived groups."""
    t = sub.groupby(["srr", labcol])["count"].sum().unstack(fill_value=0)
    t = t.reindex(columns=range(8), fill_value=0)
    t.columns = CLASSES
    tot = t[READABLE].sum(axis=1)
    s = t[READABLE].div(tot, axis=0)
    s["quiet"] = s.quiet_inter + s.quiet_genic
    s["outside_peaks"] = s.quiet + s.flank
    return s, tot


def add_contrast(e):
    e["me3_only_minus_quiet"] = e["me3_only"] - e["quiet"]
    e["me3_only_minus_quiet_inter"] = e["me3_only"] - e["quiet_inter"]
    return e


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--counts", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    cnt, rec, terr, meta = load(a.counts)
    lab = cnt[cnt.mapping == "lab"]
    rec.merge(meta, on="srr").to_csv(out / "library_receipts.tsv", sep="\t", index=False)

    # ---------- validation: primary definition reproduces ../../results/date_effects.tsv ----------
    m = decode_main(lab[(lab.variant == "q30_dedup") & (lab.scheme == "main")])
    s, tot = class_table(m)
    ov = m.groupby(["srr", "ovl"])["count"].sum().unstack(fill_value=0).reindex(columns=range(4), fill_value=0)
    for k, i in [("ov_up", 1), ("ov_down", 2), ("ov_invariant", 3)]:
        s[k] = ov[i] / tot
    e0 = effects(s, meta)
    prim = pd.read_csv(PRIMARY, sep="\t", dtype={"date": str})
    prim = prim[prim.mark == "H2AK119ubLate"].set_index("date")
    cols = [c for c in prim.columns if c not in ("mark", "n_ctrl", "n_mut")]
    diff = (e0.set_index("date")[cols] - prim[cols]).abs().to_numpy().max()
    pd.DataFrame([{"check": "q30_dedup main vs primary date_effects (H2AK119ubLate)", "max_abs_diff": diff,
                   "n_dates": len(e0)}]).to_csv(out / "validation.tsv", sep="\t", index=False)
    if diff > 1e-12:
        raise SystemExit(f"primary definition does not reproduce the primary table: max diff {diff}")
    print("validation max abs diff", diff)

    # ---------- (a)-(c) read filters ----------
    allf = []
    shares_out = []
    for v in sorted(lab.variant.unique()):
        m = decode_main(lab[(lab.variant == v) & (lab.scheme == "main")])
        s, tot = class_table(m)
        ov = m.groupby(["srr", "ovl"])["count"].sum().unstack(fill_value=0).reindex(columns=range(4), fill_value=0)
        for k, i in [("ov_up", 1), ("ov_down", 2), ("ov_invariant", 3)]:
            s[k] = ov[i] / tot
        e = add_contrast(effects(s, meta))
        allf.append(long_effects(e, v))
        ss = s.copy()
        ss["readable_total"] = tot
        ss.insert(0, "variant", v)
        shares_out.append(ss.reset_index())
    lf = pd.concat(allf, ignore_index=True)
    lf.to_csv(out / "filters_date_effects.tsv", sep="\t", index=False)
    summarise(lf, ["setting"]).to_csv(out / "filters_summary.tsv", sep="\t", index=False)
    pd.concat(shares_out).merge(meta, on="srr").to_csv(out / "filters_library_shares.tsv", sep="\t", index=False)

    # ---------- (d) flank radius ----------
    fl = lab[(lab.variant == "q30_dedup") & (lab.scheme == "flank")].copy()
    fl["lab2k"] = fl.code % 8
    fl["lab20k"] = fl.code // 8
    rows = []
    tr = []
    t_main = decode_main(terr[terr.scheme == "main"].rename(columns={"bins": "count"}).assign(srr="T"))
    t_fl = terr[terr.scheme == "flank"].assign(lab2k=lambda d: d.code % 8, lab20k=lambda d: d.code // 8)
    for radius, frame, col, tframe in [(2000, fl, "lab2k", t_fl), (5000, decode_main(lab[(lab.variant == "q30_dedup") & (lab.scheme == "main")]), "lab", t_main),
                                       (20000, fl, "lab20k", t_fl)]:
        s, _ = class_table(frame, col)
        e = add_contrast(effects(s, meta))
        rows.append(long_effects(e, f"flank_{radius}bp"))
        tt = tframe.groupby(col)["bins" if "bins" in tframe else "count"].sum().reindex(range(8), fill_value=0)
        tr.append(pd.DataFrame({"flank_bp": radius, "class": CLASSES, "bp": (tt.to_numpy() * 50)}))
    lfd = pd.concat(rows, ignore_index=True)
    lfd.to_csv(out / "flank_date_effects.tsv", sep="\t", index=False)
    summarise(lfd, ["setting"]).to_csv(out / "flank_summary.tsv", sep="\t", index=False)
    trr = pd.concat(tr, ignore_index=True)
    readable_bp = trr[trr["class"] != "unreadable"].groupby("flank_bp").bp.sum()
    trr["fraction_of_readable"] = trr.bp / trr.flank_bp.map(readable_bp)
    trr.loc[trr["class"] == "unreadable", "fraction_of_readable"] = np.nan
    trr.to_csv(out / "flank_territory.tsv", sep="\t", index=False)

    # ---------- (e) full mm10 versus laboratory index, 3 single pairs ----------
    fxa = cnt[(cnt.scheme == "fullx") & cnt.srr.isin(FULL_PAIRS) & cnt.variant.isin(["q30_dedup", "q1_dedup"])].copy()
    fxa["labfull"] = fxa.code % 8
    fxa["lablab"] = fxa.code // 8
    fxa["hidden"] = (fxa.lablab == 7) & (fxa.labfull != 7)
    rows = []
    hidden_rows = []
    # q30_dedup is the primary filter; q1_dedup admits multi-mapping reads (MAPQ 1-29) that land in repeats
    for variant, mapping in [(v, mp) for v in ["q30_dedup", "q1_dedup"] for mp in ["lab", "full"]]:
        pre = "" if variant == "q30_dedup" else "q1__"
        sub = fxa[(fxa.mapping == mapping) & (fxa.variant == variant)]
        for labels, col in [("lab_labels", "lablab"), ("full_labels", "labfull")]:
            s, tot = class_table(sub, col)
            e = add_contrast(effects(s, meta))
            rows.append(long_effects(e, f"{pre}{mapping}_map__{labels}"))
        # full labels split into lab-readable and lab-hidden territory
        t = sub.groupby(["srr", "labfull", "hidden"])["count"].sum().unstack([1, 2], fill_value=0)
        tot = sub[sub.labfull != 7].groupby("srr")["count"].sum()
        sh = {}
        for i, c in enumerate(READABLE):
            for h, tag in [(False, "labreadable"), (True, "labhidden")]:
                sh[f"{c}__{tag}"] = (t[(i, h)] if (i, h) in t.columns else 0) / tot
        sh = pd.DataFrame(sh)
        sh["quiet__labreadable"] = sh["quiet_inter__labreadable"] + sh["quiet_genic__labreadable"]
        sh["quiet__labhidden"] = sh["quiet_inter__labhidden"] + sh["quiet_genic__labhidden"]
        sh["all__labhidden"] = sh[[c for c in sh.columns if c.endswith("labhidden") and not c.startswith("quiet__")]].sum(axis=1)
        e = effects(sh, meta)
        e["me3_only__labreadable_minus_quiet__labreadable"] = e["me3_only__labreadable"] - e["quiet__labreadable"]
        rows.append(long_effects(e, f"{pre}{mapping}_map__full_labels_split"))
        hs = sh.copy()
        hs.insert(0, "mapping", mapping)
        hs.insert(0, "variant", variant)
        hidden_rows.append(hs.reset_index())
    # primary lab mapping and lab labels for the same three pairs, from the main scheme (sanity)
    lfe = pd.concat(rows, ignore_index=True)
    lfe.to_csv(out / "fullmm10_date_effects.tsv", sep="\t", index=False)
    summarise(lfe, ["setting"]).to_csv(out / "fullmm10_summary.tsv", sep="\t", index=False)
    pd.concat(hidden_rows).merge(meta, on="srr").to_csv(out / "fullmm10_library_shares_split.tsv", sep="\t", index=False)
    tf = terr[terr.scheme == "fullx"].assign(labfull=lambda d: d.code % 8, lablab=lambda d: d.code // 8)
    tf["bp"] = tf.bins * 50
    terr_full = tf.groupby("labfull").apply(lambda d: pd.Series({
        "bp_full_labels": d.bp.sum(),
        "bp_hidden_by_lab_mask": d.loc[(d.lablab == 7), "bp"].sum(),
        "bp_lab_readable": d.loc[(d.lablab != 7), "bp"].sum()}), include_groups=False).reset_index()
    terr_full["class"] = [CLASSES[i] for i in terr_full.labfull]
    tl = tf.groupby("lablab").bp.sum()
    terr_full["bp_lab_labels"] = [tl.get(i, 0) for i in terr_full.labfull]
    terr_full["fraction_hidden"] = terr_full.bp_hidden_by_lab_mask / terr_full.bp_full_labels
    terr_full.drop(columns="labfull").to_csv(out / "fullmm10_territory.tsv", sep="\t", index=False)
    xt = tf.pivot_table(index="lablab", columns="labfull", values="bp", aggfunc="sum", fill_value=0)
    xt.index = [f"lab_{CLASSES[i]}" for i in xt.index]
    xt.columns = [f"full_{CLASSES[i]}" for i in xt.columns]
    xt.to_csv(out / "fullmm10_territory_crosstab_bp.tsv", sep="\t")

    # ---------- (f) quiet chromatin split by control RNA expression ----------
    m = decode_main(lab[(lab.variant == "q30_dedup") & (lab.scheme == "main")])
    tm = t_main
    tread = tm.loc[tm.lab != 7, "count"].sum()
    rows = []
    terr_rows = []
    tot = m[m.lab != 7].groupby("srr")["count"].sum()
    for tcol in ["tierN", "tierT"]:
        groups = {}
        tgroups = {}
        sel_q = (m.lab == 0) | (m.lab == 1)
        tq = (tm.lab == 0) | (tm.lab == 1)
        groups["quiet_intergenic"] = m[sel_q & (m[tcol] == 0)]
        tgroups["quiet_intergenic"] = tm[tq & (tm[tcol] == 0)]
        for t, name in TIER_NAMES.items():
            if t == 0:
                continue
            groups[f"quiet_{name}"] = m[sel_q & (m[tcol] == t)]
            tgroups[f"quiet_{name}"] = tm[tq & (tm[tcol] == t)]
        groups["quiet_genic_expressed_T3"] = m[sel_q & (m[tcol] == 5)]
        groups["quiet_genic_low_or_not_T1T2filtered"] = m[sel_q & m[tcol].isin([2, 3, 4])]
        tgroups["quiet_genic_expressed_T3"] = tm[tq & (tm[tcol] == 5)]
        tgroups["quiet_genic_low_or_not_T1T2filtered"] = tm[tq & tm[tcol].isin([2, 3, 4])]
        # all genic bins outside control H3K27me3 (bivalent/me3_only) and unreadable, any class
        nm = ~m.lab.isin([5, 6, 7])
        tnm = ~tm.lab.isin([5, 6, 7])
        for t, name in TIER_NAMES.items():
            groups[f"nonme3_{name}"] = m[nm & (m[tcol] == t)]
            tgroups[f"nonme3_{name}"] = tm[tnm & (tm[tcol] == t)]
        sh = pd.DataFrame({k: v.groupby("srr")["count"].sum() for k, v in groups.items()}).fillna(0).div(tot, axis=0)
        # consistency: quiet genic tiers sum to quiet_genic
        qg = m[m.lab == 1].groupby("srr")["count"].sum() / tot
        qsum = sh[[f"quiet_{TIER_NAMES[t]}" for t in range(1, 6)]].sum(axis=1)
        if (qg - qsum).abs().max() > 1e-12 or ((m[m.lab == 0][tcol] > 0).any()) or ((m[m.lab == 1][tcol] == 0).any()):
            raise SystemExit(f"{tcol}: tier split does not reproduce quiet_genic / quiet_inter")
        e = effects(sh, meta)
        e["T3_minus_T1"] = e["quiet_genic_T3_top"] - e["quiet_genic_T1_low"]
        e["T3_minus_intergenic"] = e["quiet_genic_T3_top"] - e["quiet_intergenic"]
        rows.append(long_effects(e, tcol))
        for k, v in tgroups.items():
            terr_rows.append({"ranking": tcol, "group": k, "bp": int(v["count"].sum()) * 50,
                              "fraction_of_readable": v["count"].sum() / tread})
    lfx = pd.concat(rows, ignore_index=True)
    lfx.to_csv(out / "expression_date_effects.tsv", sep="\t", index=False)
    summarise(lfx, ["setting"]).to_csv(out / "expression_summary.tsv", sep="\t", index=False)
    pd.DataFrame(terr_rows).to_csv(out / "expression_territory.tsv", sep="\t", index=False)

    # ---------- (g) distance to the nearest control H3K27ac peak ----------
    gene_sets = {"intergenic": lambda d: d.tierN == 0, "genic": lambda d: d.tierN > 0,
                 "genic_T3_top": lambda d: d.tierN == 5, "genic_other": lambda d: d.tierN.between(1, 4)}
    excl = {"all_readable": lambda d: d.lab != 7,
            "excl_ctrl_me3": lambda d: ~d.lab.isin([5, 6, 7]),
            "excl_ctrl_me3_and_diffbind_ub": lambda d: ~d.lab.isin([5, 6, 7]) & ~d.ovl.isin([1, 2]),
            # quiet classes only (>= 5 kb from every control peak of any mark) and no DiffBind ub peak of any kind
            "quiet_only_no_diffbind": lambda d: d.lab.isin([0, 1]) & (d.ovl == 0)}
    rows = []
    dens = []
    tsh = m.assign(genotype=m.srr.map(meta.set_index("srr").genotype), date=m.srr.map(meta.set_index("srr").date))
    for ex, fe in excl.items():
        for gs, fg in gene_sets.items():
            sub = m[fe(m) & fg(m)]
            tsub = tm[fe(tm) & fg(tm)]
            c = sub.groupby(["srr", "dac"])["count"].sum().unstack(fill_value=0).reindex(columns=range(NDIST), fill_value=0)
            sh = c.div(tot, axis=0).replace(0, np.nan)
            sh.columns = DIST_NAMES
            e = effects(sh, meta)
            rows.append(long_effects(e, gs, {"exclusion": ex}))
            tb = tsub.groupby("dac")["count"].sum().reindex(range(NDIST), fill_value=0)
            tfrac = tb / tread
            enr = sh.div(tfrac.to_numpy(), axis=1)  # share / territory share = density relative to genome average
            enr = enr.join(meta.set_index("srr")[["date", "genotype"]])
            with np.errstate(divide="ignore", invalid="ignore"):
                g = enr.groupby(["date", "genotype"])[DIST_NAMES].apply(lambda x: np.exp(np.log(x).mean()))
            g = g.reset_index().melt(id_vars=["date", "genotype"], var_name="distance", value_name="enrichment_vs_readable_mean")
            g.insert(0, "gene_set", gs)
            g.insert(0, "exclusion", ex)
            g["territory_bp"] = g.distance.map(dict(zip(DIST_NAMES, tb.to_numpy() * 50)))
            dens.append(g)
    lfg = pd.concat(rows, ignore_index=True)
    lfg = lfg.rename(columns={"setting": "gene_set", "group": "distance"})
    lfg.to_csv(out / "distance_date_effects.tsv", sep="\t", index=False)
    lfg2 = lfg.rename(columns={"distance": "group"})
    summarise(lfg2, ["exclusion", "gene_set"]).rename(columns={"group": "distance"}).to_csv(
        out / "distance_summary.tsv", sep="\t", index=False)
    pd.concat(dens).to_csv(out / "distance_enrichment_by_genotype.tsv", sep="\t", index=False)
    print("done")


if __name__ == "__main__":
    main()
