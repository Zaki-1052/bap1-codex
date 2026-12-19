# reviews/opus_audit/chipseeker/code/gencode_check.py
"""Independent, priority-free annotation of the lab summit windows with GENCODE vM25 (bioframe), to check that
the class contrasts do not depend on the TxDb or on ChIPseeker's priority rules.
Flags per window: tss1kb = any GENCODE transcript TSS within 1 kb of the window (ChIPseeker-like promoter),
genic = window overlaps any gene, intergenic = neither tss1kb nor genic (approximates Distal Intergenic).
Converts DiffBind 1-based inclusive coordinates to 0-based half-open (start-1)."""
from pathlib import Path
import gzip, numpy as np, pandas as pd, bioframe as bf

S = Path("/data2/codex/work/scratch/opus_audit/chipseeker")
R = Path(__file__).resolve().parents[1] / "results"
GTF = Path("/data2/codex/repos/mariner_hi-c/abc/reference/gencode.vM25.annotation.gtf.gz")
CHROMS = [f"chr{i}" for i in range(1, 20)] + ["chrX"]

rows = []
with gzip.open(GTF, "rt") as h:
    for line in h:
        if line.startswith("#"):
            continue
        f = line.split("\t", 8)
        if f[2] not in ("gene", "transcript"):
            continue
        rows.append((f[0], int(f[3]) - 1, int(f[4]), f[6], f[2]))
g = pd.DataFrame(rows, columns=["chrom", "start", "end", "strand", "feature"])
g = g[g.chrom.isin(CHROMS)]
tx = g[g.feature == "transcript"]
tss = pd.DataFrame(dict(chrom=tx.chrom, start=np.where(tx.strand == "+", tx.start, tx.end - 1)))
tss["end"] = tss.start + 1
tss = tss.drop_duplicates()
genes = g[g.feature == "gene"][["chrom", "start", "end"]]

r = pd.read_csv(S / "regions.tsv.gz", sep="\t", usecols=["gen", "label", "row", "cls", "geometry", "chr", "start", "end"],
                low_memory=False)
r = r[r.geometry.isin(["lab_summit", "window401"]) & r.chr.isin(CHROMS)].copy()
w = pd.DataFrame(dict(chrom=r.chr.values, start=r.start.values - 1, end=r.end.values, idx=np.arange(len(r))))
near = bf.overlap(bf.expand(w, pad=1000), tss, how="inner", return_index=True)["index"].dropna().unique().astype(int)
gen_hit = bf.overlap(w, genes, how="inner", return_index=True)["index"].dropna().unique().astype(int)
r["tss1kb"] = 0; r.iloc[near, r.columns.get_loc("tss1kb")] = 1
r["genic"] = 0; r.iloc[gen_hit, r.columns.get_loc("genic")] = 1
r["intergenic"] = ((r.tss1kb == 0) & (r.genic == 0)).astype(int)


def jack(df, col, a, b):
    """share(col | cls a) - share(col | cls b) with leave-one-chromosome-out jackknife."""
    def stat(d):
        return d[d.cls == a][col].mean() - d[d.cls == b][col].mean()
    est = stat(df)
    reps = np.array([stat(df[df.chr != c]) for c in df.chr.unique()])
    n = len(reps)
    se = np.sqrt((n - 1) / n * ((reps - reps.mean()) ** 2).sum())
    return est, est - 1.96 * se, est + 1.96 * se


out = []
for (gen, lab), d in r.groupby(["gen", "label"]):
    for col in ["tss1kb", "intergenic", "genic"]:
        rec = dict(gen=gen, label=lab, flag=col)
        for c in ["up", "down", "invariant"]:
            h = d[d.cls == c]
            rec[f"n_{c}"], rec[f"k_{c}"] = len(h), int(h[col].sum())
            rec[f"share_{c}"] = h[col].mean() if len(h) else np.nan
        for a, b in [("down", "invariant"), ("up", "invariant"), ("down", "up")]:
            if (d.cls == a).sum() and (d.cls == b).sum():
                e, lo, hi = jack(d, col, a, b)
                rec[f"{a}_minus_{b}"], rec[f"{a}_minus_{b}_lo"], rec[f"{a}_minus_{b}_hi"] = e, lo, hi
        out.append(rec)
o = pd.DataFrame(out)
o.to_csv(R / "gencode_vM25_check.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
print(o.round(3).to_string(index=False))
