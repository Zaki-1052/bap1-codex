# research/reviews/opus_redteam/code/claim3_followup.py
"""Claim 3 follow-ups on the investigator's own maps (quiet, Cre/blacklist excluded, quiet_bp >= 200 kb
after exclusion) plus count_all.py tables:
 a. sex: remove each date's amplitude (regress on the mean of the other dates) before forming
    female-minus-male difference maps; replication across the two disjoint pairings vs the other partitions;
 b. mappability: maps rebuilt from whole-bin fragment counts at MAPQ>=30 and at any MAPQ, compared at the
    20/100 most negative and positive bins;
 c. cross-mark generic component: H3K27ac and H3K27me1 map values at the ub-loss tail, within low-mappability
    bins, and correlation of ub with ac maps by mappability stratum.
"""
import itertools
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import pearsonr

S = Path("/data2/codex/work/scratch/opus/redteam")
OUT = Path("/data2/codex/research/reviews/opus_redteam/results")
INV = "/data2/codex/research/investigations/ub_composition/specific/results/regional_maps_1mb_by_date.tsv.gz"
META = "/data2/codex/research/investigations/fragments/results/public_metadata.tsv"
log = open(OUT / "claim3_followup_log.txt", "w")


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    log.write(s + "\n")


inv = pd.read_csv(INV, sep="\t")
inv = inv[inv.quiet_bp >= 200_000]
ub = inv[inv.mark == "H2AK119ubLate"].pivot_table(index=["chrom", "mb"], columns="date", values="lr").dropna()
dates = list(ub.columns)
sex = {"2023-09-27": "F", "2024-01-03": "M", "2024-07-25": "M", "2025-05-14": "F"}

# ---- a. sex after amplitude removal
res = {}
for d in dates:
    o = ub[[x for x in dates if x != d]].mean(axis=1)
    b = np.polyfit(o, ub[d], 1)
    res[d] = ub[d] - np.polyval(b, o)
R = pd.DataFrame(res)
say("amplitude slopes:", {d: round(np.polyfit(ub[[x for x in dates if x != d]].mean(axis=1), ub[d], 1)[0], 3) for d in dates})
parts = []
for a in itertools.combinations(dates, 2):
    if dates[0] not in a:
        continue
    b = [d for d in dates if d not in a]
    a = list(a)
    for name, M in [("raw", ub), ("amplitude-removed", R)]:
        r1 = pearsonr(M[a[0]] - M[b[0]], M[a[1]] - M[b[1]])[0]
        r2 = pearsonr(M[a[0]] - M[b[1]], M[a[1]] - M[b[0]])[0]
        parts.append({"partition": f"{'+'.join(a)} vs {'+'.join(b)}", "is_sex": all(sex[x] == sex[a[0]] for x in a),
                      "maps": name, "r_pairing1": r1, "r_pairing2": r2, "mean_r": (r1 + r2) / 2})
P = pd.DataFrame(parts)
say(P.round(3).to_string(index=False))
P.to_csv(OUT / "claim3_sex_partitions.tsv", sep="\t", index=False)
sexmap = R[[d for d in dates if sex[d] == "F"]].mean(axis=1) - R[[d for d in dates if sex[d] == "M"]].mean(axis=1)
say(f"amplitude-removed female-minus-male map sd {sexmap.std():.3f}; mean ub map sd {ub.mean(axis=1).std():.3f}")
e = sexmap.sort_values()
say("female-low: " + ", ".join(f"{c}:{m}({v:+.2f})" for (c, m), v in e.head(10).items()))
say("female-high: " + ", ".join(f"{c}:{m}({v:+.2f})" for (c, m), v in e.tail(10).items()))

# ---- b. any-MAPQ vs MAPQ>=30 whole-bin maps
m = pd.read_csv(META, sep="\t", dtype=str)
m = m[m.public_name.str.startswith("H2AK119ubLate")]
m["genotype"] = np.where(m.public_name.str.contains("Mut"), "mut", "ctrl")
C = {s: pd.read_csv(S / f"counts/mb_{s}.tsv.gz", sep="\t").set_index(["chrom", "mb"]) for s in m.run_accession}


def wmap(col):
    out = {}
    for d, g in m.groupby("collection_date"):
        x = {gt: sum(C[s][col] for s in g[g.genotype == gt].run_accession) for gt in ("mut", "ctrl")}
        lr = np.log2((x["mut"] + 0.5) / x["mut"].sum()) - np.log2((x["ctrl"] + 0.5) / x["ctrl"].sum())
        out[d] = lr
    return pd.DataFrame(out).reindex(ub.index).mean(axis=1)


hi = wmap("readable")
anyq = wmap("all_anyq")
mean_ub = ub.mean(axis=1)
say(f"whole-bin maps: r(MAPQ>=30 readable, any MAPQ) = {pearsonr(hi, anyq)[0]:.3f}; r(whole-bin MAPQ>=30, quiet map) = {pearsonr(hi, mean_ub)[0]:.3f}")
for n in [20, 100]:
    lo_ids = mean_ub.sort_values().index[:n]
    hi_ids = mean_ub.sort_values().index[-n:]
    say(f"{n} most negative quiet-map bins: quiet {mean_ub[lo_ids].mean():+.3f}, whole-bin q30 {hi[lo_ids].mean():+.3f}, any-MAPQ {anyq[lo_ids].mean():+.3f}; "
        f"{n} most positive: quiet {mean_ub[hi_ids].mean():+.3f}, q30 {hi[hi_ids].mean():+.3f}, anyq {anyq[hi_ids].mean():+.3f}")

# ---- c. cross-mark at loss tail and by mappability
T = pd.read_csv(OUT / "claim3_mb_table.tsv.gz", sep="\t", index_col=[0, 1])
T = T.reindex(ub.index)
T["ub_inv"] = mean_ub
T["lowq_dec"] = pd.qcut(T.lowq_frac.rank(method="first"), 10, labels=False)
for k in [0, 4, 8, 9]:
    s = T[T.lowq_dec == k]
    say(f"MAPQ<30 decile {k + 1}: n={len(s)}, mean ub {s.ub_inv.mean():+.3f}, r(ub,ac)={pearsonr(s.ub_inv, s.ac)[0]:+.3f}, "
        f"r(ub,me1)={pearsonr(s.ub_inv, s.me1)[0]:+.3f}")
lo100 = T.ub_inv.sort_values().index[:100]
say(f"100 most negative ub bins: ac map {T.loc[lo100, 'ac'].mean():+.3f} (genome sd {T.ac.std():.3f}), me1 {T.loc[lo100, 'me1'].mean():+.3f}, "
    f"k4 {T.loc[lo100, 'k4'].mean():+.3f}; ac map mean at matched-MAPQ<30 bins (deciles 9-10, not in tail) "
    f"{T[(T.lowq_dec >= 8) & ~T.index.isin(lo100)].ac.mean():+.3f}")
log.close()
