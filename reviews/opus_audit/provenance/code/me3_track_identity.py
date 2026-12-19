# /data2/codex/research/reviews/opus_audit/provenance/code/me3_track_identity.py
# Which public adult H3K27me3 library does each plotted /data/rs_256/genomewide_plots/H3K27me3{ctrl,mut}N.bw
# correspond to? Correlate log(1+signal) in 10 kb bins on chr19 (excluding empty bins) between each plotted
# track and each realigned public fragment set (MAPQ>=30, unique, midpoint counts). Also reports the
# Math1-Cre footprint pairing. Read-only.
import glob, numpy as np, pandas as pd, pyBigWig, pyarrow.parquet as pq, datetime
B = 10_000; CH = "chr19"; L = 61_431_566; n = L // B
META = pd.read_csv("/data2/codex/research/investigations/fragments/results/public_metadata.tsv", sep="\t", dtype=str).set_index("run_accession")
print("UTC", datetime.datetime.now(datetime.timezone.utc).isoformat())
pub = {}
for f in sorted(glob.glob("/data2/codex/work/retained/opus/fragments_me3_adult/*.parquet")):
    srr = f.split("/")[-1][:-8]
    t = pq.read_table(f, columns=["ch", "left", "span", "mapq"], filters=[("ch", "=", 19)]).to_pandas()
    t = t[t.mapq >= 30].drop_duplicates(["left", "span"])
    m = (t.left.to_numpy(np.int64) + t.span.to_numpy(np.int64) // 2) // B
    pub[META.loc[srr, "public_name"] + "|" + META.loc[srr, "collection_date"]] = np.bincount(m[m < n], minlength=n)[:n].astype(float)
plot = {}
for g in ["ctrl", "mut"]:
    for i in range(1, 5):
        p = f"/data/rs_256/genomewide_plots/H3K27me3{g}{i}.bw"
        bw = pyBigWig.open(p)
        v = np.array(bw.stats(CH, 0, n * B, type="mean", nBins=n), dtype=float); v[np.isnan(v)] = 0
        plot[f"H3K27me3{g}{i}.bw"] = v; bw.close()
keep = np.ones(n, bool)
for v in list(pub.values()) + list(plot.values()): keep &= v > 0
rows = []
for a, va in plot.items():
    for b, vb in pub.items():
        rows.append((a, b, np.corrcoef(np.log1p(va[keep]), np.log1p(vb[keep]))[0, 1]))
df = pd.DataFrame(rows, columns=["plotted", "public", "r"])
piv = df.pivot(index="plotted", columns="public", values="r")
pd.set_option("display.width", 250)
print(piv.round(4).to_string())
print("\nbest match per plotted track:")
print(df.loc[df.groupby("plotted").r.idxmax()].to_string(index=False))
df.to_csv("results/me3_track_identity.tsv", sep="\t", index=False)
