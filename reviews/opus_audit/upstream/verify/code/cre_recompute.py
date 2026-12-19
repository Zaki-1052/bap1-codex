# research/reviews/opus_audit/upstream/verify/code/cre_recompute.py
"""Verifier check V2 (UP2): Cre-region territory and the O1/O3 H2AK119ub effects with and without it.

Written independently of the auditor's cre_exclusion.py / compartment_cre.py and of Opus's
composition.py / compartment_summary.py (none of them are imported). Inputs:
  labels   /data2/codex/work/retained/opus/ub_composition/labels_50bp.npz (lab_chrN arrays, 50 bp bins;
           codes 0 quiet_inter, 1 quiet_genic, 2 flank, 3 ub_other, 4 active, 5 bivalent, 6 me3_only, 7 unreadable)
  cre      /data2/codex/repos/mariner_hi-c/tads/cre_artifact_blacklist.bed
  ac peaks /data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/K27ac_ctrl.bed
  frags    adult H2AK119ub public parquets (public_metadata.tsv names starting H2AK119ubLate)
Rules (as described in the O1/O3 Methods): MAPQ>=30, unique (ch,left,span), midpoint bin =
(left + span//2)//50; share = count / readable (codes 0-6) total; per collection date
effect = mean log2 share(mut) - mean log2 share(ctrl); report the mean over dates.
">500 kb" = distance from bin centre (start+25) to the nearest edge of a merged control H3K27ac
interval >= 500,000 bp (my own implementation with bisect over merged intervals).
'nocre' removes Cre-region bins from numerator and denominator.
Usage: python -B cre_recompute.py OUTPREFIX
"""
import sys

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

LAB = "/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz"
CRE = "/data2/codex/repos/mariner_hi-c/tads/cre_artifact_blacklist.bed"
AC = "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/K27ac_ctrl.bed"
META = "/data2/codex/research/investigations/fragments/results/public_metadata.tsv"
FRAG = "/data2/codex/work/retained/fragments"
CHR = [f"chr{i}" for i in range(1, 20)]
NAMES = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only", "unreadable"]


def far_flags(chrom, nb, ac):
    iv = ac[ac.chrom == chrom].sort_values(["start", "end"])
    # merge intervals
    merged = []
    for s, e in zip(iv.start, iv.end):
        if merged and s <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], e)
        else:
            merged.append([s, e])
    m = np.array(merged, dtype=np.int64)
    cen = np.arange(nb, dtype=np.int64) * 50 + 25
    # nearest edge distance: for each centre, distance to closest start or end among merged intervals,
    # zero if inside an interval
    edges = np.sort(np.concatenate([m[:, 0], m[:, 1]]))
    k = np.searchsorted(edges, cen)
    left = np.where(k > 0, cen - edges[np.clip(k - 1, 0, edges.size - 1)], np.iinfo(np.int64).max)
    right = np.where(k < edges.size, edges[np.clip(k, 0, edges.size - 1)] - cen, np.iinfo(np.int64).max)
    d = np.minimum(left, right)
    j = np.searchsorted(m[:, 0], cen, side="right") - 1
    inside = (j >= 0) & (cen < m[np.clip(j, 0, len(m) - 1), 1])
    d[inside] = 0
    return d >= 500000


def main(prefix):
    z = np.load(LAB)
    cre = pd.read_csv(CRE, sep="\t", header=None, names=["chrom", "start", "end", "name"])
    ac = pd.read_csv(AC, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"])
    lab, cremask, far = {}, {}, {}
    terr = []
    for c in CHR:
        L = z[f"lab_{c}"]
        nb = L.size
        cm = np.zeros(nb, dtype=bool)
        for _, r in cre[cre.chrom == c].iterrows():
            cm[r.start // 50:(r.end + 49) // 50] = True
            sub = L[r.start // 50:(r.end + 49) // 50]
            row = {"region": r["name"], "chrom": c, "bins": int(sub.size)}
            row.update({n: int((sub == i).sum()) * 50 for i, n in enumerate(NAMES)})
            terr.append(row)
        lab[c], cremask[c], far[c] = L, cm, far_flags(c, nb, ac)
    T = pd.DataFrame(terr)
    T["quiet_bp"] = T.quiet_inter + T.quiet_genic
    T.to_csv(prefix + "territory.tsv", sep="\t", index=False)
    print(T.to_string(index=False))
    print("quiet bp in all Cre regions:", int(T.quiet_bp.sum()), " quiet bp in block:",
          int(T[T.region == "Math1cre_haplotype_block"].quiet_bp.sum()))
    # quiet >500 kb territory and its Cre part
    qf = sum(int((((lab[c] <= 1)) & far[c]).sum()) for c in CHR) * 50
    qfc = sum(int((((lab[c] <= 1)) & far[c] & cremask[c]).sum()) for c in CHR) * 50
    print("quiet >500kb territory bp:", qf, " of which Cre:", qfc)

    meta = pd.read_csv(META, sep="\t", dtype=str)
    meta = meta[meta.public_name.str.startswith("H2AK119ubLate")].copy()
    if len(meta) != 12:
        raise SystemExit(f"expected 12 adult H2AK119ub libraries, got {len(meta)}")
    recs = []
    for _, r in meta.iterrows():
        t = pq.read_table(f"{FRAG}/{r.run_accession}.parquet", columns=["ch", "left", "span", "mapq"]).to_pandas()
        t = t[t.mapq >= 30].drop_duplicates(["ch", "left", "span"])
        cnt = {}
        for mode in ["withcre", "nocre"]:
            for n in NAMES + ["quiet_far"]:
                cnt[(mode, n)] = 0
        for ch in range(1, 20):
            c = f"chr{ch}"
            s = t[t.ch == ch]
            b = (s.left.to_numpy(np.int64) + s.span.to_numpy(np.int64) // 2) // 50
            if b.size and b.max() >= lab[c].size:
                raise SystemExit(f"midpoint beyond label array on {c}")
            cl = lab[c][b]
            fr = far[c][b]
            ic = cremask[c][b]
            for mode, keep in [("withcre", np.ones(b.size, bool)), ("nocre", ~ic)]:
                bc = np.bincount(cl[keep], minlength=8)
                for i, n in enumerate(NAMES):
                    cnt[(mode, n)] += int(bc[i])
                cnt[(mode, "quiet_far")] += int(((cl[keep] <= 1) & fr[keep]).sum())
        for mode in ["withcre", "nocre"]:
            rec = {"public_name": r.public_name, "date": r.collection_date,
                   "genotype": "mut" if "Mut" in r.public_name else "ctrl", "mode": mode,
                   "n_unique_q30": len(t)}
            rec.update({n: cnt[(mode, n)] for n in NAMES + ["quiet_far"]})
            recs.append(rec)
        print(r.public_name, len(t), file=sys.stderr, flush=True)
    D = pd.DataFrame(recs)
    D.to_csv(prefix + "counts.tsv", sep="\t", index=False)
    readable = NAMES[:7]
    D["tot"] = D[readable].sum(axis=1)
    groups = readable + ["quiet", "quiet_far"]
    D["quiet"] = D.quiet_inter + D.quiet_genic
    for g in groups:
        D["l_" + g] = np.log2(D[g] / D.tot)
    rows = []
    for (mode, date), sub in D.groupby(["mode", "date"]):
        row = {"mode": mode, "date": date}
        for g in groups:
            row[g] = sub[sub.genotype == "mut"]["l_" + g].mean() - sub[sub.genotype == "ctrl"]["l_" + g].mean()
        row["me3_only_minus_quiet"] = row["me3_only"] - row["quiet"]
        rows.append(row)
    E = pd.DataFrame(rows)
    E.to_csv(prefix + "date_effects.tsv", sep="\t", index=False)
    M = E.groupby("mode")[groups + ["me3_only_minus_quiet"]].mean().T
    M["shift_nocre_minus_withcre"] = M["nocre"] - M["withcre"]
    M.to_csv(prefix + "mean_effects.tsv", sep="\t")
    pd.set_option("display.width", 200)
    print(E.round(4).to_string(index=False))
    print(M.round(4).to_string())
    print("share of readable fragments in all three Cre regions, ctrl vs mut:")
    W = D[D["mode"] == "withcre"].set_index("public_name")
    N = D[D["mode"] == "nocre"].set_index("public_name")
    frac = 1 - N.tot / W.tot
    print(frac.groupby(W.genotype).mean().round(5).to_dict())


if __name__ == "__main__":
    main(sys.argv[1])
