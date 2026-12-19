# research/investigations/ub_composition/code/background_bound.py
"""O4: upper bound on a uniform (territory-proportional) background fraction in control H2AK119ub libraries.
Enrichment per 1 Mb window = (window reads / readable reads) / (window readable bp / readable bp), over
windows whose readable fraction is at least THRESH (default 0.55; the median window is 0.58 readable because of the lab mask) (lab-masked reference, gaps and Cre regions excluded).
Under uniform background with fraction b, every window's enrichment >= b, so low quantiles bound b."""
import sys
import numpy as np, pandas as pd, pyarrow.parquet as pq
THRESH = float(sys.argv[1]) if len(sys.argv) > 1 else 0.55
CH = [f"chr{i}" for i in range(1, 20)]; BIN = 50; MB = 1_000_000 // BIN
CRE = [("chr6", 64725000, 64735000), ("chr8", 49660000, 49835000), ("chr8", 30000000, 43000000)]
z = np.load("/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz")
lab = {}
for c in CH:
    l = z[f"lab_{c}"].copy()
    for cc, s, e in CRE:
        if cc == c: l[s // BIN:e // BIN + 1] = 7
    lab[c] = l
terr = {c: np.bincount(np.nonzero(lab[c] < 7)[0] // MB, minlength=lab[c].size // MB + 1) for c in CH}
nbins = {c: np.bincount(np.arange(lab[c].size) // MB, minlength=lab[c].size // MB + 1) for c in CH}
tot_terr = sum(t.sum() for t in terr.values())
META = pd.read_csv("/data2/codex/research/investigations/fragments/results/public_metadata.tsv", sep="\t", dtype=str)
rows, per = [], []
for _, r in META[META.public_name.str.startswith("H2AK119ubLate")].iterrows():
    t = pq.read_table(f"/data2/codex/work/retained/fragments/{r.run_accession}.parquet", columns=["ch", "left", "span", "mapq"]).to_pandas()
    t = t[t.mapq >= 30].drop_duplicates(["ch", "left", "span"])
    cnt, readable = {}, 0
    for ch, s in t.groupby("ch"):
        c = f"chr{int(ch)}"; b = np.minimum((s.left.to_numpy(np.int64) + s.span.to_numpy(np.int64) // 2) // BIN, lab[c].size - 1)
        ok = lab[c][b] < 7; readable += int(ok.sum())
        cnt[c] = np.bincount(b[ok] // MB, minlength=lab[c].size // MB + 1)
    enr = []
    for c in CH:
        good = (terr[c] >= THRESH * nbins[c]) & (nbins[c] == MB)
        e = (cnt[c][good] / readable) / (terr[c][good] / tot_terr)
        enr.append(e)
        per += [{"name": r.public_name, "chrom": c, "mb": int(k), "enrichment": float(v)} for k, v in zip(np.nonzero(good)[0], e)]
    e = np.concatenate(enr)
    rows.append({"thresh": THRESH, "name": r.public_name, "genotype": "mut" if "Mut" in r.public_name else "ctrl", "n_windows": e.size,
                 "min": e.min(), "p0.5": np.quantile(e, 0.005), "p1": np.quantile(e, 0.01), "p5": np.quantile(e, 0.05), "median": np.median(e)})
R = pd.DataFrame(rows); R.to_csv(f"results/background_bound_{THRESH}.tsv", sep="\t", index=False)
pd.DataFrame(per).to_csv(f"results/background_bound_windows_{THRESH}.tsv.gz", sep="\t", index=False)
print(R.round(3).to_string(index=False))
print(R.groupby("genotype")[["min", "p0.5", "p1", "p5", "median"]].mean().round(3))
