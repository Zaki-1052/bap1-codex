# reviews/opus_audit/chipseeker/code/claims.py
"""Condense results/contrasts.tsv.gz into one row per manuscript sentence, per run and geometry.
Cross-age contrasts (3C) combine independent jackknife SEs from the two ages (different animals and peaks)."""
from pathlib import Path
import numpy as np, pandas as pd

R = Path(__file__).resolve().parents[1] / "results"
c = pd.read_csv(R / "contrasts.tsv.gz", sep="\t")
c = c[c.chromset.isin(["chr1-19,X", "chr1-19"])]
B_GEOMS = ["lab_summit", "summit_1to1", "midpoint401", "fullpeak", "lab_summit_excl_flagged"]


def pick(label, cat, gen="B", bins="coarse"):
    g = c[(c.label == label) & (c.category == cat) & (c.gen == gen) & (c.bins == bins)]
    return g


def fmt(r, nm, pct=True):
    s = 100 if pct else 1
    return f"{r[nm]*s:.1f} [{r[nm+'_lo']*s:.1f}, {r[nm+'_hi']*s:.1f}]"


rows = []
SENT = [  # (panel, sentence, label(s), category, statistic(s) that carry the sentence)
    ("1D", "promoters more commonly depleted of H2Aub", ["adult_H2AK119ub"], "Promoter",
     ["share_down", "share_up", "share_inv", "share_all", "down_minus_all", "down_minus_up", "p_down_given_cat",
      "p_up_given_cat", "logOR_down_in_cat", "logOR_up_in_cat"]),
    ("1D", "H2Aub gains most common in introns", ["adult_H2AK119ub"], "Intron",
     ["share_up", "share_inv", "share_all", "up_minus_inv", "up_minus_all", "logOR_up_in_cat"]),
    ("1D", "H2Aub gains especially distal intergenic", ["adult_H2AK119ub"], "Downstream/Intergenic",
     ["share_up", "share_inv", "share_all", "up_minus_inv", "up_minus_all", "logOR_up_in_cat"]),
    ("2D/S3D", "H3K27ac losses more distal intergenic", ["adult_H3K27ac", "P12_H3K27ac", "P12_H3K27ac_0805", "P12_H3K27ac_0514"],
     "Downstream/Intergenic", ["share_down", "share_up", "share_inv", "down_minus_up", "down_minus_inv", "logOR_down_in_cat"]),
    ("2D/S3D", "H3K27ac gains/invariant more promoter", ["adult_H3K27ac", "P12_H3K27ac", "P12_H3K27ac_0805", "P12_H3K27ac_0514"],
     "Promoter", ["share_down", "share_up", "share_inv", "up_minus_inv", "down_minus_inv", "down_minus_up"]),
    ("2D/S3D", "H3K27ac gains/invariant more intron", ["adult_H3K27ac", "P12_H3K27ac", "P12_H3K27ac_0805", "P12_H3K27ac_0514"],
     "Intron", ["share_down", "share_up", "share_inv", "up_minus_inv", "down_minus_inv", "down_minus_up"]),
    ("3C", "early H3K27me3 gains more promoter", ["P12_H3K27me3", "P12_H3K27me3_0805CT"], "Promoter",
     ["share_up", "share_down", "share_inv", "up_minus_inv", "down_minus_up", "logOR_up_in_cat"]),
    ("3C", "early H3K27me3 losses more intronic", ["P12_H3K27me3", "P12_H3K27me3_0805CT"], "Intron",
     ["share_down", "share_up", "share_inv", "down_minus_inv", "down_minus_up"]),
    ("3C", "early H3K27me3 losses more intergenic", ["P12_H3K27me3", "P12_H3K27me3_0805CT"], "Downstream/Intergenic",
     ["share_down", "share_up", "share_inv", "down_minus_inv", "down_minus_up"]),
    ("3C", "adult H3K27me3 losses similar to invariant", ["adult_H3K27me3"], None,
     ["down_minus_inv"]),
    ("S6D", "ATAC gains more promoter", ["adult_ATAC"], "Promoter",
     ["share_up", "share_down", "share_inv", "share_all", "up_minus_inv", "up_minus_all", "logOR_up_in_cat"]),
    ("S6D", "ATAC losses more intronic", ["adult_ATAC"], "Intron",
     ["share_down", "share_up", "share_inv", "down_minus_inv", "down_minus_all", "logOR_down_in_cat"]),
    ("S6D", "ATAC losses more intergenic", ["adult_ATAC"], "Downstream/Intergenic",
     ["share_down", "share_up", "share_inv", "down_minus_inv", "down_minus_all", "logOR_down_in_cat"]),
]
for panel, sent, labels, cat, stats in SENT:
    cats = [cat] if cat else ["Promoter", "Exon/UTR", "Intron", "Downstream/Intergenic"]
    for lab in labels:
        for cc in cats:
            g = c[(c.label == lab) & (c.category == cc) & (c.bins == "coarse")]
            for _, r in g.iterrows():
                d = dict(panel=panel, sentence=sent, gen=r.gen, label=lab, geometry=r.geometry, tss=r.tss,
                         chromset=r.chromset, category=cc, n_up=r.n_up, n_down=r.n_down, n_inv=r.n_inv,
                         k_up=r.k_up, k_down=r.k_down, k_inv=r.k_inv)
                for s in stats:
                    d[s] = r[s]; d[s + "_lo"] = r[s + "_lo"]; d[s + "_hi"] = r[s + "_hi"]
                rows.append(d)
out = pd.DataFrame(rows)
out.to_csv(R / "claims_table.tsv", sep="\t", index=False)

# 3C cross-age contrasts: adult minus P12 shares, per class and category (independent ages)
x = []
pairs = [("B", "adult_H3K27me3", "B", "P12_H3K27me3"), ("A", "adult_H3K27me3", "A", "P12_H3K27me3_0805CT")]
for ga, la, gp, lp in pairs:
    for geo_a, geo_p in ([("lab_summit", "lab_summit"), ("fullpeak", "fullpeak"), ("summit_1to1", "summit_1to1")]
                         if ga == "B" else [("window401", "window401")]):
        for tss in (1000, 3000):
            for cc in ["Promoter", "Exon/UTR", "Intron", "Downstream/Intergenic"]:
                a = c[(c.gen == ga) & (c.label == la) & (c.geometry == geo_a) & (c.tss == tss) & (c.category == cc) &
                      (c.bins == "coarse") & (c.chromset == "chr1-19,X")]
                p = c[(c.gen == gp) & (c.label == lp) & (c.geometry == geo_p) & (c.tss == tss) & (c.category == cc) &
                      (c.bins == "coarse") & (c.chromset == "chr1-19,X")]
                if a.empty or p.empty:
                    continue
                a, p = a.iloc[0], p.iloc[0]
                for s in ["share_up", "share_down", "share_inv"]:
                    se = np.sqrt(((a[s + "_hi"] - a[s + "_lo"]) / 3.92) ** 2 + ((p[s + "_hi"] - p[s + "_lo"]) / 3.92) ** 2)
                    d = a[s] - p[s]
                    x.append(dict(gen=ga, adult=la, p12=lp, geometry=geo_a, tss=tss, category=cc, stat=s,
                                  adult_share=a[s], p12_share=p[s], adult_minus_p12=d, lo=d - 1.96 * se, hi=d + 1.96 * se))
pd.DataFrame(x).to_csv(R / "h3k27me3_cross_age.tsv", sep="\t", index=False)
print(out.shape, len(x))
