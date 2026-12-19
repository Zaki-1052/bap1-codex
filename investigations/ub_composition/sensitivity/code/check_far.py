# research/investigations/ub_composition/sensitivity/code/check_far.py
"""Is the distance-resolved me3_only versus quiet comparison driven by a few chromosomes or Cre regions?

Primary filter (MAPQ>=30, deduplicated), 12 lab-index adult H2AK119ub libraries. For classes me3_only (6),
quiet (0, 1) and ub_other (3), counts are kept per chromosome x distance class x Math1-Cre-region flag
(mariner_hi-c/tads/cre_artifact_blacklist.bed). Then, per distance class:
  * all autosomes; * excluding the Cre regions; * leave-one-chromosome-out (min and max of the 4-date mean).
Within-library denominators cancel in the me3_only - quiet difference, so raw counts are used.
"""
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

BIN = 50
R = Path("/data2/codex/work/retained/opus/ub_composition")
FRAG = Path("/data2/codex/work/retained/fragments")
CRE = Path("/data2/codex/repos/mariner_hi-c/tads/cre_artifact_blacklist.bed")
META = Path("/data2/codex/research/investigations/fragments/results/public_metadata.tsv")
HERE = Path(__file__).resolve().parent.parent
LIBS = ["SRR37101563", "SRR37101564", "SRR37101565", "SRR37101566", "SRR37101567", "SRR37101568",
        "SRR37101569", "SRR37101570", "SRR37101572", "SRR37101573", "SRR37101574", "SRR37101575"]
DIST = ["in_peak", "0-0.5kb", "0.5-1kb", "1-2kb", "2-5kb", "5-10kb", "10-20kb", "20-50kb", "50-100kb",
        "100-200kb", "200-500kb", ">500kb"]
GROUP = {0: "quiet", 1: "quiet", 3: "ub_other", 6: "me3_only"}


def main():
    zb = np.load(R / "labels_50bp.npz")
    ze = np.load(R / "labels_50bp_extra.npz")
    cre = pd.read_csv(CRE, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"])
    code = {}
    terr = []
    for k in range(1, 20):
        c = f"chr{k}"
        lab = zb[f"lab_{c}"].astype(np.int16)
        dac = ze[f"dac_{c}"].astype(np.int16)
        g = np.full(lab.size, -1, dtype=np.int16)
        for l, name in GROUP.items():
            g[lab == l] = {"quiet": 0, "ub_other": 1, "me3_only": 2}[name]
        crf = np.zeros(lab.size, dtype=np.int16)
        for _, r in cre[cre.chrom == c].iterrows():
            crf[r.start // BIN:(r.end - 1) // BIN + 1] = 1
        cc = np.where(g >= 0, g * 24 + dac * 2 + crf, -1)  # 3 groups x 12 distances x 2 Cre flags
        code[k] = cc
        b = np.bincount(cc[cc >= 0], minlength=72)
        terr += [(k, i, int(v)) for i, v in enumerate(b) if v]
    terr = pd.DataFrame(terr, columns=["ch", "code", "bins"])
    rows = []
    for srr in LIBS:
        t = pq.read_table(FRAG / f"{srr}.parquet", columns=["ch", "left", "span", "mapq"]).to_pandas()
        t = t[t.mapq >= 30].drop_duplicates(["ch", "left", "span"])
        for k, sub in t.groupby("ch"):
            mid = (sub.left.to_numpy(np.int64) + sub.span.to_numpy(np.int64) // 2) // BIN
            cc = code[int(k)][np.minimum(mid, code[int(k)].size - 1)]
            b = np.bincount(cc[cc >= 0], minlength=72)
            rows += [(srr, int(k), i, int(v)) for i, v in enumerate(b) if v]
        print(srr, len(t), flush=True)
    cnt = pd.DataFrame(rows, columns=["srr", "ch", "code", "count"])
    for df in (cnt, terr):
        df["group"] = np.array(["quiet", "ub_other", "me3_only"])[df.code // 24]
        df["dac"] = (df.code % 24) // 2
        df["cre"] = df.code % 2
    cnt.to_csv(HERE / "results" / "far_check_counts.tsv.gz", sep="\t", index=False)
    meta = pd.read_csv(META, sep="\t", dtype=str).rename(columns={"run_accession": "srr", "collection_date": "date"})
    meta["genotype"] = np.where(meta.public_name.str.contains("Mut"), "mut", "ctrl")
    cnt = cnt.merge(meta[["srr", "date", "genotype"]], on="srr")

    def diff(sub):
        """mean over dates of [log2 mut/ctrl me3_only] - [log2 mut/ctrl quiet] (and ub_other - quiet)."""
        p = sub.groupby(["srr", "date", "genotype", "group"])["count"].sum().unstack("group")
        lg = np.log2(p)
        out = {}
        for grp in ["me3_only", "ub_other"]:
            d = lg[grp] - lg["quiet"]
            e = d.groupby(["date", "genotype"]).mean().unstack("genotype")
            out[grp] = (e["mut"] - e["ctrl"])
        return out

    res = []
    for di in range(5, 12):
        s = cnt[cnt.dac == di]
        tt = terr[terr.dac == di]
        base = diff(s)
        nocre = diff(s[s.cre == 0])
        loco = {g: [] for g in ["me3_only", "ub_other"]}
        for k in range(1, 20):
            ss = s[s.ch != k]
            if ss[ss.group == "me3_only"].empty:
                continue
            dd = diff(ss)
            for g in loco:
                loco[g].append(dd[g].mean())
        for g in ["me3_only", "ub_other"]:
            te = tt[tt.group == g].groupby("ch").bins.sum()
            res.append({"distance": DIST[di], "class_minus_quiet": g, "mean_over_dates": base[g].mean(),
                        "per_date": ",".join(f"{v:+.3f}" for v in base[g]),
                        "excl_cre_regions": nocre[g].mean(), "loco_min": min(loco[g]), "loco_max": max(loco[g]),
                        "territory_Mb": te.sum() * BIN / 1e6,
                        "largest_chrom_fraction": te.max() / te.sum(), "largest_chrom": f"chr{int(te.idxmax())}",
                        "n_chrom_with_territory": int((te > 0).sum()),
                        "cre_territory_Mb": tt[(tt.group == g) & (tt.cre == 1)].bins.sum() * BIN / 1e6})
    out = pd.DataFrame(res)
    out.to_csv(HERE / "results" / "far_check.tsv", sep="\t", index=False)
    print(out.round(3).to_string())


if __name__ == "__main__":
    main()
