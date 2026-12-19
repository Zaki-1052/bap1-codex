# research/reviews/opus_audit/factcheck/code/panelB_composition.py
"""What is inside the bin set plotted in main-figure panel B, by distance stratum?

Panel B (ub_composition/code/figure_main.py) plots sensitivity/results/distance_date_effects.tsv rows with
exclusion == "excl_ctrl_me3_and_diffbind_ub", defined in sensitivity/code/summarize_variants.py as
  ~lab.isin([5, 6, 7]) & ~ovl.isin([1, 2])
i.e. every readable bin except control H3K27me3 peaks (me3_only, bivalent) and DiffBind ub up/down peaks.
OPUS_REPORT.md says "Beyond 5 kb the bins are unmarked chromatin." This script measures, per distance
stratum and gene set, the fraction of territory and of control adult H2AK119ub fragments in that set that is
(a) quiet with no DiffBind overlay, (b) quiet inside a DiffBind invariant peak, (c) flank, (d) ub_other,
(e) active. Inputs are the delegate's existing territory and per-library count tables (read only).
Main scheme code = lab + 8*(ovl + 4*(dac + 12*(tierN + 6*tierT))).
"""
import sys
import numpy as np
import pandas as pd

S = "/data2/codex/research/investigations/ub_composition/sensitivity/results/counts/"
META = "/data2/codex/research/investigations/fragments/results/public_metadata.tsv"
OUT = sys.argv[1]
NDIST = 12
DIST = ["in_peak", "0-0.5kb", "0.5-1kb", "1-2kb", "2-5kb", "5-10kb", "10-20kb", "20-50kb", "50-100kb",
        "100-200kb", "200-500kb", ">500kb"]
LABS = {0: "quiet_inter", 1: "quiet_genic", 2: "flank", 3: "ub_other", 4: "active", 5: "bivalent", 6: "me3_only", 7: "unreadable"}


def decode(df):
    c = df.code.astype(np.int64)
    return df.assign(lab=c % 8, ovl=(c // 8) % 4, dac=(c // 32) % NDIST, tierN=(c // (32 * NDIST)) % 6)


def category(d):
    q = d.lab.isin([0, 1])
    return np.select([q & (d.ovl == 0), q & (d.ovl == 3), d.lab == 2, d.lab == 3, d.lab == 4],
                     ["quiet_no_diffbind", "quiet_in_invariant_peak", "flank", "ub_other", "active"], "other")


terr = decode(pd.read_csv(S + "territory.tsv", sep="\t").query("scheme == 'main'").rename(columns={"bins": "count"}))
meta = pd.read_csv(META, sep="\t")
ctrl = meta[meta.public_name.str.match(r"^H2AK119ubLateCtrl\d$")].run_accession.tolist()
if len(ctrl) != 6:
    raise SystemExit(f"expected 6 adult H2AK119ub control runs, found {ctrl}")
frames = []
for srr in ctrl:
    d = pd.read_csv(S + f"lab_{srr}.tsv.gz", sep="\t")
    d = d[(d.variant == "q30_dedup") & (d.scheme == "main")]
    if d.empty:
        raise SystemExit(f"no q30_dedup main counts for {srr}")
    frames.append(decode(d))
reads = pd.concat(frames)
rows = []
for name, tab in [("territory_bins", terr), ("control_fragments_6libs", reads)]:
    sel = tab[~tab.lab.isin([5, 6, 7]) & ~tab.ovl.isin([1, 2])].copy()  # panel B set
    sel["cat"] = category(sel)
    sel["gene_set"] = np.where(sel.tierN == 0, "intergenic", "genic")
    g = sel.groupby(["gene_set", "dac", "cat"])["count"].sum().unstack(fill_value=0)
    frac = g.div(g.sum(axis=1), axis=0)
    for (gs, dac), r in frac.iterrows():
        rows.append({"measure": name, "gene_set": gs, "distance": DIST[dac], **{k: round(float(v), 4) for k, v in r.items()}})
out = pd.DataFrame(rows)
out.to_csv(OUT, sep="\t", index=False)
pd.set_option("display.width", 220)
print(out[out.distance.isin(["2-5kb", "5-10kb", "10-20kb", "20-50kb", "50-100kb", "200-500kb", ">500kb"])].to_string(index=False))
