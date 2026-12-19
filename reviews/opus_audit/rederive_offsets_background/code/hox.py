# research/reviews/opus_audit/rederive_offsets_background/code/hox.py
"""Blind re-derivation, part (c): Hox signal-fraction diagnostic.

For each mutant/control pair: share s = unique MAPQ>=30 fragments with midpoint in the
region / readable total; territory t = readable bins in the region / readable bins.
R_c = (s_mut - t_c) / (s_ctrl - t_c) (mutant/control ratio of excess share over
territory); adj = log2(R_hox / R_quiet), quiet = quiet_genic + quiet_inter.
raw = log2(s_hox,mut / s_hox,ctrl).

Hox regions (build_bins.py): primary "span" = per cluster, min start - 10 kb to max
end + 10 kb of GENCODE vM25 genes named Hox[a-d]<n>; alternative "gene" = union of
each such gene +/- 10 kb (drops the Hoxb13-Hoxb9 gap).

Pairs: numbered public pairs (CtrlN/MutN) for adult and P12 H2AK119ub and H3K27me3;
lab index pairs 1/2, 3/4, 5/6 (prep 260810) and 9/10 (prep 260430) for RING1B.
Sensitivity: all re-pairings within same-date 2 v 2 groups, and date units (geometric
mean share within date).
"""
import argparse
import glob
import itertools
import sys
import time

import numpy as np
import pandas as pd


def log(msg):
    print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), msg, flush=True)


CL7 = ["me3_only", "bivalent", "active", "ub_other", "flank", "quiet_genic", "quiet_inter"]
ASSAYS = {
    "adult_ub": ("H2AK119ubLate", range(1, 7)),
    "P12_ub": ("H2AK119ubEarly", range(1, 5)),
    "P12_me3": ("H3K27me3Early", range(1, 5)),
    "adult_me3": ("H3K27me3Late", range(1, 5)),
}
RING = [("RING1B_260810_1_ctrl", "RING1B_260810_2_mut"), ("RING1B_260810_3_ctrl", "RING1B_260810_4_mut"),
        ("RING1B_260810_5_ctrl", "RING1B_260810_6_mut"), ("RING1B_260430_9_ctrl", "RING1B_260430_10_mut")]


def pair_stats(c, m, tr, region):
    out = {}
    for reg in (region, "quiet"):
        if reg == "quiet":
            sc = (c.quiet_genic + c.quiet_inter) / c.readable_total
            sm = (m.quiet_genic + m.quiet_inter) / m.readable_total
        else:
            sc, sm = c[reg] / c.readable_total, m[reg] / m.readable_total
        t = tr[reg]
        out[reg] = dict(s_ctrl=sc, s_mut=sm, t=t, R=(sm - t) / (sc - t), raw=np.log2(sm / sc),
                        enrich_ctrl=sc / t)
    adj = np.log2(out[region]["R"] / out["quiet"]["R"])
    return dict(raw_hox=out[region]["raw"], raw_quiet=out["quiet"]["raw"], R_hox=out[region]["R"],
                R_quiet=out["quiet"]["R"], adj=adj, hox_enrich_ctrl=out[region]["enrich_ctrl"],
                hox_count_ctrl=int(c[region]), hox_count_mut=int(m[region]))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args()
    cnt = pd.concat([pd.read_csv(f, sep="\t") for f in sorted(glob.glob(f"{a.outdir}/shards/counts_*.tsv"))]).set_index("name")
    terr = pd.read_csv(f"{a.outdir}/territory_ubctrl.tsv", sep="\t").set_index("chrom").loc["autosomes"]
    rb = terr["readable_bins"]
    tr = {c: terr[c] / rb for c in CL7}
    tr["quiet"] = tr["quiet_genic"] + tr["quiet_inter"]
    tr["hoxspan"] = terr["hox_span_bins"] / rb
    tr["hoxgene"] = terr["hox_gene_bins"] / rb
    log(f"Hox span: {int(terr['hox_span_bins'])*50} readable bp, territory {tr['hoxspan']:.6f}; "
        f"gene union: {int(terr['hox_gene_bins'])*50} bp, territory {tr['hoxgene']:.6f}; quiet territory {tr['quiet']:.6f}")

    pairs = {k: [(f"{p}Ctrl{i}", f"{p}Mut{i}") for i in r] for k, (p, r) in ASSAYS.items()}
    pairs["RING1B"] = RING
    rows = []
    for region in ("hoxspan", "hoxgene"):
        for assay, pl in pairs.items():
            for ci, mi in pl:
                c, m = cnt.loc[ci], cnt.loc[mi]
                if str(c.date) != str(m.date):
                    raise ValueError(f"{ci}/{mi} span dates")
                rows.append(dict(region=region, assay=assay, ctrl=ci, mut=mi, date=c.date,
                                 **pair_stats(c, m, tr, region)))
    P = pd.DataFrame(rows)
    P.to_csv(f"{a.outdir}/hox_pairs.tsv", sep="\t", index=False)
    S = P.groupby(["region", "assay"]).agg(n_pairs=("adj", "size"), adj_mean=("adj", "mean"),
                                            adj_negative=("adj", lambda x: int((x < 0).sum())),
                                            raw_hox_mean=("raw_hox", "mean"),
                                            raw_hox_negative=("raw_hox", lambda x: int((x < 0).sum())),
                                            R_quiet_mean=("R_quiet", "mean"))
    S.to_csv(f"{a.outdir}/hox_summary.tsv", sep="\t")
    log("pairs:\n" + P.to_string())
    log("summary:\n" + S.to_string())

    # Re-pairings within 2 v 2 dates (primary span region)
    rep = []
    for assay, (pre, rng) in ASSAYS.items():
        names = [f"{pre}Ctrl{i}" for i in rng] + [f"{pre}Mut{i}" for i in rng]
        sub = cnt.loc[names]
        groups = []
        for date, g in sub.groupby("date"):
            cs = sorted(n for n in g.index if "Ctrl" in n); ms = sorted(n for n in g.index if "Mut" in n)
            if len(cs) != len(ms):
                raise ValueError(f"{assay} {date}: unequal groups")
            groups.append([list(zip(cs, perm)) for perm in itertools.permutations(ms)])
        for combo in itertools.product(*groups):
            pl = [p for grp in combo for p in grp]
            adj = [pair_stats(cnt.loc[c], cnt.loc[m], tr, "hoxspan")["adj"] for c, m in pl]
            rep.append(dict(assay=assay, pairing="; ".join(f"{c[-5:]}/{m[-4:]}" for c, m in pl),
                            adj_mean=np.mean(adj), adj_negative=int(np.sum(np.array(adj) < 0)), n=len(adj)))
    # RING1B 260810: 3 v 3 permutations
    cs = ["RING1B_260810_1_ctrl", "RING1B_260810_3_ctrl", "RING1B_260810_5_ctrl"]
    ms = ["RING1B_260810_2_mut", "RING1B_260810_4_mut", "RING1B_260810_6_mut"]
    for perm in itertools.permutations(ms):
        pl = list(zip(cs, perm)) + [RING[3]]
        adj = [pair_stats(cnt.loc[c], cnt.loc[m], tr, "hoxspan")["adj"] for c, m in pl]
        rep.append(dict(assay="RING1B", pairing="; ".join(f"{c.split('_')[2]}/{m.split('_')[2]}" for c, m in pl),
                        adj_mean=np.mean(adj), adj_negative=int(np.sum(np.array(adj) < 0)), n=len(adj)))
    R = pd.DataFrame(rep)
    R.to_csv(f"{a.outdir}/hox_repairings.tsv", sep="\t", index=False)
    log("re-pairings:\n" + R.to_string())

    # Date units: geometric mean of shares within date per genotype
    du = []
    for assay, (pre, rng) in list(ASSAYS.items()) + [("RING1B", (None, None))]:
        if assay == "RING1B":
            names = [n for pr in RING for n in pr]
        else:
            names = [f"{pre}Ctrl{i}" for i in rng] + [f"{pre}Mut{i}" for i in rng]
        sub = cnt.loc[names].copy()
        sub["cond"] = ["ctrl" if ("Ctrl" in n or n.endswith("ctrl")) else "mut" for n in sub.index]
        for date, g in sub.groupby("date"):
            def gm(cond, reg):
                gg = g[g.cond == cond]
                if reg == "quiet":
                    s = (gg.quiet_genic + gg.quiet_inter) / gg.readable_total
                else:
                    s = gg[reg] / gg.readable_total
                return float(np.exp(np.log(s).mean()))
            Rh = (gm("mut", "hoxspan") - tr["hoxspan"]) / (gm("ctrl", "hoxspan") - tr["hoxspan"])
            Rq = (gm("mut", "quiet") - tr["quiet"]) / (gm("ctrl", "quiet") - tr["quiet"])
            du.append(dict(assay=assay, date=date, n_ctrl=int((g.cond == "ctrl").sum()), n_mut=int((g.cond == "mut").sum()),
                           raw_hox=np.log2(gm("mut", "hoxspan") / gm("ctrl", "hoxspan")), adj=np.log2(Rh / Rq)))
    D = pd.DataFrame(du)
    D.to_csv(f"{a.outdir}/hox_dates.tsv", sep="\t", index=False)
    log("date units:\n" + D.to_string() + "\n" + D.groupby("assay")[["raw_hox", "adj"]].mean().to_string())


if __name__ == "__main__":
    sys.exit(main())
