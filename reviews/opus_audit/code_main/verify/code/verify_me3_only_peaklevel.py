# research/reviews/opus_audit/code_main/verify/code/verify_me3_only_peaklevel.py
"""Independent check of CM-F6 (verifier of unit code_main).

me3_only in labels_50bp.npz is a bin-level class (H3K27me3-peak bins outside any active-peak bin).
How much me3_only territory and how many control H2AK119ub fragments lie in H3K27me3 peaks that overlap an
active (H3K27ac / H3K4me3 / ATAC) control peak, and what is the adult H2AK119ub date effect for
(a) bin-level me3_only, (b) me3_only restricted to 'pure' peaks (no active overlap, bp-level),
and the domains-minus-quiet contrast for each? Original counts file is used to validate the counter.
Usage: python verify_me3_only_peaklevel.py OUT_PREFIX
"""
import sys
from datetime import datetime, timezone

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

CH = [f"chr{i}" for i in range(1, 20)]
EPI = "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/"
LAB = "/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz"
META = "/data2/codex/research/investigations/fragments/results/public_metadata.tsv"
ORIG = "/data2/codex/research/investigations/ub_composition/results/counts_H2AK119ubLate.tsv"
FR = "/data2/codex/work/retained/fragments/{}.parquet"


def log(*a):
    print(datetime.now(timezone.utc).strftime("%H:%M:%S"), *a, flush=True)


def bed(name):
    d = pd.read_csv(EPI + name, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"], dtype={0: str})
    return d[d.chrom.isin(CH)]


def mixed_me3_peaks(me3, act):
    """me3 peaks with >=1 bp overlap with any active peak (sweep per chromosome)."""
    flags = []
    for c in CH:
        m = me3[me3.chrom == c].sort_values("start")
        a = act[act.chrom == c].sort_values("start")
        # for each me3 peak, any active with a.start < m.end and a.end > m.start
        ast, aen = a.start.to_numpy(), a.end.to_numpy()
        # max active end among actives starting before m.end
        order = np.argsort(ast)
        ast, aen = ast[order], aen[order]
        cummax_end = np.maximum.accumulate(aen) if len(aen) else aen
        k = np.searchsorted(ast, m.end.to_numpy(), side="left")  # actives with start < m.end
        has = np.zeros(len(m), dtype=bool)
        ok = k > 0
        has[ok] = cummax_end[k[ok] - 1] > m.start.to_numpy()[ok]
        flags.append(pd.Series(has, index=m.index))
    return pd.concat(flags)


def main(prefix):
    log("start")
    me3 = bed("K27me3_ctrl.bed")
    act = pd.concat([bed("K27ac_ctrl.bed"), bed("K4me3_ctrl.bed"), bed("ATAC_ctrl.bed")])
    mixed = mixed_me3_peaks(me3, act)
    me3["mixed"] = mixed.reindex(me3.index)
    z = np.load(LAB)
    lab = {c: z[f"lab_{c}"] for c in CH}
    mixbin = {}
    terr = {"me3_only_bp": 0, "me3_only_in_mixed_peaks_bp": 0, "bivalent_bp": 0}
    for c in CH:
        L = lab[c]
        mb = np.zeros(L.size + 1, dtype=np.int32)
        d = me3[(me3.chrom == c) & me3.mixed]
        b0 = d.start.to_numpy() // 50
        b1 = np.minimum((d.end.to_numpy() - 1) // 50 + 1, L.size)
        np.add.at(mb, b0, 1)
        np.add.at(mb, b1, -1)
        mixbin[c] = np.cumsum(mb[:-1]) > 0
        terr["me3_only_bp"] += int((L == 6).sum()) * 50
        terr["me3_only_in_mixed_peaks_bp"] += int(((L == 6) & mixbin[c]).sum()) * 50
        terr["bivalent_bp"] += int((L == 5).sum()) * 50
    log("territory", terr, "frac", terr["me3_only_in_mixed_peaks_bp"] / terr["me3_only_bp"],
        "me3 peaks", len(me3), "mixed", int(me3.mixed.sum()))
    meta = pd.read_csv(META, sep="\t", dtype=str)
    meta = meta[meta.public_name.str.startswith("H2AK119ubLate")]
    orig = pd.read_csv(ORIG, sep="\t", dtype={"date": str}).set_index("srr")
    rows = []
    for _, r in meta.iterrows():
        t = pq.read_table(FR.format(r.run_accession), columns=["ch", "left", "span", "mapq"]).to_pandas()
        t = t[t.mapq >= 30].drop_duplicates(["ch", "left", "span"])
        n = {"readable": 0, "me3_only": 0, "me3_pure": 0, "me3_mixedpart": 0, "quiet": 0}
        for ci in range(1, 20):
            c = f"chr{ci}"
            sub = t[t.ch == ci]
            b = np.minimum((sub.left.to_numpy(np.int64) + sub.span.to_numpy(np.int64) // 2) // 50, lab[c].size - 1)
            lb = lab[c][b]
            mx = mixbin[c][b]
            n["readable"] += int((lb < 7).sum())
            n["me3_only"] += int((lb == 6).sum())
            n["me3_pure"] += int(((lb == 6) & ~mx).sum())
            n["me3_mixedpart"] += int(((lb == 6) & mx).sum())
            n["quiet"] += int(((lb == 0) | (lb == 1)).sum())
        o = orig.loc[r.run_accession]
        n.update({"lib": r.public_name, "date": r.collection_date, "genotype": "mut" if "Mut" in r.public_name else "ctrl",
                  "orig_me3_only": int(o.n_me3_only), "orig_quiet": int(o.n_quiet_inter + o.n_quiet_genic)})
        rows.append(n)
        log(r.public_name, n)
    D = pd.DataFrame(rows)
    D.to_csv(prefix + "_counts.tsv", sep="\t", index=False)
    for k in ["me3_only", "me3_pure", "quiet"]:
        D[f"s_{k}"] = D[k] / D.readable
    eff = []
    for d, g in D.groupby("date"):
        rec = {"date": d}
        for k in ["me3_only", "me3_pure", "quiet"]:
            rec[k] = np.log2(g[g.genotype == "mut"][f"s_{k}"]).mean() - np.log2(g[g.genotype == "ctrl"][f"s_{k}"]).mean()
        eff.append(rec)
    E = pd.DataFrame(eff)
    E["binlevel_minus_quiet"] = E.me3_only - E.quiet
    E["peaklevel_minus_quiet"] = E.me3_pure - E.quiet
    E.to_csv(prefix + "_effects.tsv", sep="\t", index=False)
    print(E.round(4).to_string())
    print("means", E.mean(numeric_only=True).round(4).to_dict())
    ctrl = D[D.genotype == "ctrl"]
    print("ctrl frac of me3_only fragments in mixed peaks", round(ctrl.me3_mixedpart.sum() / ctrl.me3_only.sum(), 4))
    print("counter check: max |me3_only-orig|", int((D.me3_only - D.orig_me3_only).abs().max()),
          "max |quiet-orig|", int((D.quiet - D.orig_quiet).abs().max()))
    log("end")


if __name__ == "__main__":
    main(sys.argv[1])
