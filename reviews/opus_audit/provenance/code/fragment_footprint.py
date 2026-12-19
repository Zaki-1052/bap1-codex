# /data2/codex/research/reviews/opus_audit/provenance/code/fragment_footprint.py
# Math1-Cre footprint from aligned fragments (Opus/Astra realignments of the public FASTQs):
# fragments with midpoint in chr6:64,733,500-64,735,000 (Atoh1 3' region carried by the transgene)
# versus a local 2 Mb background (chr6:63,733,500-65,735,000 excluding 64,715,000-64,745,000).
# Reports all-MAPQ and MAPQ>=30 unique-fragment versions. Inputs are read-only parquet files with
# columns ch (1-based autosome number), left (0-based start), span, mapq. Library labels come from the
# public SRA metadata table. Read-only.
import sys, glob, pyarrow.parquet as pq, pandas as pd, numpy as np, datetime
FS, FE = 64733500, 64735000; BS, BE = 63733500, 65735000; XS, XE = 64715000, 64745000
META = "/data2/codex/research/investigations/fragments/results/public_metadata.tsv"
meta = pd.read_csv(META, sep="\t", dtype=str).set_index("run_accession")
files = sorted(glob.glob("/data2/codex/work/retained/fragments/*.parquet") +
               glob.glob("/data2/codex/work/retained/opus/fragments_me3_adult/*.parquet"))
print("UTC", datetime.datetime.now(datetime.timezone.utc).isoformat())
rows = []
for f in files:
    srr = f.split("/")[-1].replace(".parquet", "")
    t = pq.read_table(f, columns=["ch", "left", "span", "mapq"], filters=[("ch", "=", 6)]).to_pandas()
    mid = t.left.to_numpy(np.int64) + t.span.to_numpy(np.int64) // 2
    def ratio(sel):
        m = mid[sel]
        fp = ((m >= FS) & (m < FE)).sum()
        bg = (((m >= BS) & (m < XS)) | ((m >= XE) & (m < BE))).sum()
        bglen = (XS - BS) + (BE - XE)
        return int(fp), int(bg), (fp / (FE - FS)) / (bg / bglen) if bg > 0 else float("nan")
    fa, ba, ra = ratio(np.ones(len(t), bool))
    q = t.mapq.to_numpy() >= 30
    tq = t[q].drop_duplicates(["left", "span"])
    midq = tq.left.to_numpy(np.int64) + tq.span.to_numpy(np.int64) // 2
    m = midq; fq = int(((m >= FS) & (m < FE)).sum()); bq = int((((m >= BS) & (m < XS)) | ((m >= XE) & (m < BE))).sum())
    rq = (fq / (FE - FS)) / (bq / ((XS - BS) + (BE - XE))) if bq > 0 else float("nan")
    r = meta.loc[srr] if srr in meta.index else None
    rows.append(dict(srr=srr, public_name=(r["public_name"] if r is not None else "NA"),
                     collection_date=(r["collection_date"] if r is not None else "NA"),
                     sex=(r["sex"] if r is not None else "NA"),
                     fp_all=fa, bg_all=ba, ratio_all=round(ra, 2), fp_q30u=fq, bg_q30u=bq, ratio_q30u=round(rq, 2)))
df = pd.DataFrame(rows).sort_values("public_name")
df.to_csv("results/fragment_footprint.tsv", sep="\t", index=False)
print(df.to_string(index=False))
