# research/reviews/opus_audit/rederive_offsets_background/code/hox_full.py
"""Post-freeze check (written after comparing with Opus): rerun my Hox counting on the full-pair
parquets that other_assays used (P12 H2AK119ub from scratch/opus/other_assays/fragments, P12 H3K27me3
and RING1B from retained/polycomb/bam_fragments), to test whether the small P12/RING1B differences
from the reported Hox values come only from the half-pair opus/fragments parquets."""
import sys, time
sys.path.insert(0, "/data2/codex/research/reviews/opus_audit/rederive_offsets_background/code")
import numpy as np, pandas as pd
from count_shares import one
BINS = "/data2/codex/work/scratch/opus_audit/rederive_offsets_background/bins_ubctrl.npz"
FULL = {}
for g in ("Ctrl", "Mut"):
    for i in range(1, 5):
        FULL[f"H2AK119ubEarly{g}{i}"] = f"/data2/codex/work/scratch/opus/other_assays/fragments/H2AK119ubEarly{g}{i}.parquet"
        FULL[f"H3K27me3Early{g}{i}"] = f"/data2/codex/work/retained/polycomb/bam_fragments/H3K27me3Early{g}{i}.parquet"
        FULL[f"Ring1B{g.lower()}{i}"] = f"/data2/codex/work/retained/polycomb/bam_fragments/Ring1B{g.lower()}{i}.parquet"
def log(m): print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), m, flush=True)
res = []
for name, path in FULL.items():
    out, _ = one(({"path": path, "name": name}, BINS)); res.append(out); log(f"{name} unique {out['n_unique']} readable {out['readable_total']} hox {out['hoxspan']}")
C = pd.DataFrame(res).set_index("name")
C.to_csv("results/hox_full_counts.tsv", sep="\t")
terr = pd.read_csv("results/territory_ubctrl.tsv", sep="\t").set_index("chrom").loc["autosomes"]
rb = terr.readable_bins; th = terr.hox_span_bins / rb; tq = (terr.quiet_genic + terr.quiet_inter) / rb
rows = []
for assay, pairs in {"P12_ub": [(f"H2AK119ubEarlyCtrl{i}", f"H2AK119ubEarlyMut{i}") for i in range(1, 5)],
                     "P12_me3": [(f"H3K27me3EarlyCtrl{i}", f"H3K27me3EarlyMut{i}") for i in range(1, 5)],
                     "RING1B": [(f"Ring1Bctrl{i}", f"Ring1Bmut{i}") for i in range(1, 5)]}.items():
    for c, m in pairs:
        sc = C.loc[c]; sm = C.loc[m]
        sh = lambda r: r.hoxspan / r.readable_total; sq = lambda r: (r.quiet_genic + r.quiet_inter) / r.readable_total
        Rh = (sh(sm) - th) / (sh(sc) - th); Rq = (sq(sm) - tq) / (sq(sc) - tq)
        rows.append(dict(assay=assay, ctrl=c, mut=m, raw_hox=np.log2(sh(sm) / sh(sc)), R_hox=Rh, R_quiet=Rq, adj=np.log2(Rh / Rq)))
P = pd.DataFrame(rows)
P.to_csv("results/hox_full_pairs.tsv", sep="\t", index=False)
pd.set_option("display.width", 200)
log("\n" + P.round(4).to_string())
log("\n" + P.groupby("assay").agg(adj=("adj", "mean"), neg=("adj", lambda x: int((x < 0).sum())), raw=("raw_hox", "mean")).round(4).to_string())
