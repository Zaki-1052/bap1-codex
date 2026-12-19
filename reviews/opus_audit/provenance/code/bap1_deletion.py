# /data2/codex/research/reviews/opus_audit/provenance/code/bap1_deletion.py
# Bap1 floxed-exon deletion test from aligned fragments. In Bap1 f/f; Math1-Cre cerebellum most nuclei
# (granule neurons) lack the floxed interval, so fragments over it fall relative to the flanking gene
# parts. Intervals are Astra's marker coordinates (investigations/cohorts/results/marker_coordinates.tsv):
# deleted chr14:31,254,032-31,256,791; flanks chr14:31,251,449-31,253,575 and 31,257,288-31,259,944.
# Statistic: (deleted fragments / deleted length) / (flank fragments / flank length), MAPQ>=30 unique,
# midpoint assignment. Read-only.
import glob, pyarrow.parquet as pq, pandas as pd, numpy as np, datetime
D = (31254032, 31256791); L = (31251449, 31253575); R = (31257288, 31259944)
META = "/data2/codex/research/investigations/fragments/results/public_metadata.tsv"
meta = pd.read_csv(META, sep="\t", dtype=str).set_index("run_accession")
files = sorted(glob.glob("/data2/codex/work/retained/fragments/*.parquet") +
               glob.glob("/data2/codex/work/retained/opus/fragments_me3_adult/*.parquet"))
print("UTC", datetime.datetime.now(datetime.timezone.utc).isoformat())
rows = []
for f in files:
    srr = f.split("/")[-1].replace(".parquet", "")
    t = pq.read_table(f, columns=["ch", "left", "span", "mapq"], filters=[("ch", "=", 14)]).to_pandas()
    t = t[t.mapq >= 30].drop_duplicates(["left", "span"])
    m = t.left.to_numpy(np.int64) + t.span.to_numpy(np.int64) // 2
    n = lambda a: int(((m >= a[0]) & (m < a[1])).sum())
    nd, nf = n(D), n(L) + n(R)
    flen = (L[1] - L[0]) + (R[1] - R[0])
    ratio = (nd / (D[1] - D[0])) / (nf / flen) if nf > 0 else float("nan")
    r = meta.loc[srr]
    rows.append(dict(srr=srr, public_name=r["public_name"], collection_date=r["collection_date"],
                     n_deleted=nd, n_flanks=nf, ratio=round(ratio, 3)))
df = pd.DataFrame(rows).sort_values("public_name")
df.to_csv("results/bap1_deletion_fragments.tsv", sep="\t", index=False)
print(df.to_string(index=False))
