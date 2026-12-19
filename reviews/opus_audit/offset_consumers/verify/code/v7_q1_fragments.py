# research/reviews/opus_audit/offset_consumers/verify/code/v7_q1_fragments.py
"""Test of the equal-total assumption behind the 'depth scale' in OC-Q1, using raw fragments.

Inputs: Astra's realigned adult public CUT&RUN fragment parquets (/data2/codex/work/retained/fragments/,
ch 1..19 = chr1..chr19, left 0-based, span) for H2AK119ub (6 v 6) and H3K27ac (5 v 5); run-to-sample
mapping from public_metadata.tsv. Unique fragments with MAPQ >= 30; fragment midpoints counted in each clean
autosomal ED9c interval (Astra's etv_ac_loci.tsv.gz). Normalized as counts per million autosomal MAPQ>=30
fragments per kb of interval (CPM/kb). Statistics mirror phenotypes.py:
  library effect = mean log2(mean over sites, mut libs) - mean log2(..., ctrl libs)
  per-site sign  = sign of log2((mean mut + eps)/(mean ctrl + eps)), eps = 0.01 CPM/kb
This scale does not depend on the bigWig totals or the percentile rule. It still assumes equal autosomal
fragment totals per library (a library-share closure), and differs from the tracks in filters (MAPQ,
midpoint vs coverage).
"""
import numpy as np, pandas as pd, pyarrow.parquet as pq
from pathlib import Path
from datetime import datetime, timezone
HERE = Path(__file__).resolve().parents[1]
FR = Path("/data2/codex/work/retained/fragments")
print("start", datetime.now(timezone.utc).isoformat(), flush=True)
loci = pd.read_csv("/data2/codex/research/investigations/nuclear/results/etv_ac_loci.tsv.gz", sep="\t")
loci = loci[loci.clean & loci.autosomal].reset_index(drop=True)
loci["ch"] = loci.chrom.str[3:].astype(int)
meta = pd.read_csv("/data2/codex/research/investigations/fragments/results/public_metadata.tsv", sep="\t", dtype=str)
libs = meta[meta.public_name.str.match(r"^(H2AK119ubLate|H3K27acLate)(Ctrl|Mut)\d$")][["run_accession", "public_name", "collection_date"]]
libs = libs[[ (FR / f"{r}.parquet").exists() for r in libs.run_accession ]].copy()
libs["mark"] = np.where(libs.public_name.str.startswith("H2AK119ub"), "ub", "ac")
libs["condition"] = np.where(libs.public_name.str.contains("Ctrl"), "ctrl", "mut")
print(libs.groupby(["mark", "condition"]).size().to_string(), flush=True)
assert (libs.groupby(["mark", "condition"]).size().reindex([("ac", "ctrl"), ("ac", "mut"), ("ub", "ctrl"), ("ub", "mut")]).to_numpy() == [5, 5, 6, 6]).all()
width_kb = ((loci.end - loci.start) / 1000).to_numpy()
cpm = {}; totals = {}
for r in libs.itertuples():
    t = pq.read_table(FR / f"{r.run_accession}.parquet", columns=["ch", "left", "span", "mapq"]).to_pandas()
    t = t[t.mapq >= 30]
    mid = t.left.to_numpy(np.int64) + t.span.to_numpy(np.int64) // 2
    ch = t.ch.to_numpy()
    totals[r.public_name] = len(t)
    counts = np.zeros(len(loci))
    for c, idx in loci.groupby("ch").indices.items():
        m = np.sort(mid[ch == c])
        counts[idx] = np.searchsorted(m, loci.end.to_numpy()[idx], "left") - np.searchsorted(m, loci.start.to_numpy()[idx], "left")
    cpm[r.public_name] = counts / len(t) * 1e6 / width_kb
    print(r.public_name, r.collection_date, len(t), int(counts.sum()), flush=True)
V = pd.DataFrame(cpm)
rows = []
for mark, L in libs.groupby("mark"):
    ctrl = L.public_name[L.condition == "ctrl"].tolist(); mut = L.public_name[L.condition == "mut"].tolist()
    for direction in ["loss", "gain"]:
        s = (loci.direction == direction).to_numpy()
        lib = np.log2(V.loc[s, ctrl + mut].mean(axis=0))
        site = np.log2((V.loc[s, mut].mean(axis=1) + .01) / (V.loc[s, ctrl].mean(axis=1) + .01))
        rows.append(dict(mark=mark, direction=direction, n=int(s.sum()), n_negative=int((site < 0).sum()),
                         n_positive=int((site > 0).sum()), signal_effect=float(lib[mut].mean() - lib[ctrl].mean())))
    # date-paired version of the library effect
    for direction in ["loss", "gain"]:
        s = (loci.direction == direction).to_numpy()
        per = []
        for d, q in L.groupby("collection_date"):
            c = q.public_name[q.condition == "ctrl"].tolist(); m = q.public_name[q.condition == "mut"].tolist()
            if c and m:
                lib = np.log2(V.loc[s, c + m].mean(axis=0))
                per.append(lib[m].mean() - lib[c].mean())
        rows.append(dict(mark=mark, direction=direction + "_date_paired_mean", n=int(s.sum()), signal_effect=float(np.mean(per)),
                         n_pairs=len(per), pair_values=";".join(f"{v:.3f}" for v in per)))
R = pd.DataFrame(rows)
R.to_csv(HERE / "results/v7_q1_fragments.tsv", sep="\t", index=False, float_format="%.5f")
pd.Series(totals).to_csv(HERE / "results/v7_fragment_totals.tsv", sep="\t", header=["mapq30_autosomal_fragments"])
print(R.to_string(), flush=True)
print("end", datetime.now(timezone.utc).isoformat(), flush=True)
