# /data2/codex/research/reviews/opus_audit/provenance/verify/code/v2_footprint.py
# Verifier check for PROV-4/PROV-5 key numbers. Recompute the Math1-Cre (Atoh1 3' region) footprint and the Bap1
# floxed-interval counts with choices that differ from the auditor's:
#   * fragments counted if they OVERLAP the window (auditor: midpoint inside);
#   * background = all of chr6 outside +-200 kb of the window (auditor: local 2 Mb minus 30 kb);
#   * two read sets: all fragments, and MAPQ>=30 with coordinate de-duplication.
# Footprint = (fragments overlapping window / window length) / (background fragments / background length).
# Inputs: realigned public fragment parquets (Astra/Opus, read-only). Library labels: public_metadata.tsv.
import glob, datetime, numpy as np, pandas as pd, pyarrow.parquet as pq
W = (64733500, 64735000); EXC = (W[0] - 200_000, W[1] + 200_000); CHR6_LEN = 149_736_546
D = (31254032, 31256791); FL = [(31251449, 31253575), (31257288, 31259944)]
META = pd.read_csv("/data2/codex/research/investigations/fragments/results/public_metadata.tsv", sep="\t", dtype=str).set_index("run_accession")
files = sorted(glob.glob("/data2/codex/work/retained/fragments/*.parquet") + glob.glob("/data2/codex/work/retained/opus/fragments_me3_adult/*.parquet"))
print("UTC", datetime.datetime.now(datetime.timezone.utc).isoformat())
rows = []
for f in files:
    srr = f.split("/")[-1][:-8]
    name = META.loc[srr, "public_name"]
    if not (name.startswith("H2AK119ubLate") or name.startswith("H3K27me3Late")):
        continue
    t6 = pq.read_table(f, columns=["ch", "left", "span", "mapq"], filters=[("ch", "=", 6)]).to_pandas()
    t14 = pq.read_table(f, columns=["ch", "left", "span", "mapq"], filters=[("ch", "=", 14)]).to_pandas()
    out = dict(srr=srr, public_name=name, date=META.loc[srr, "collection_date"])
    for tag, sel in [("all", lambda t: t), ("q30u", lambda t: t[t.mapq >= 30].drop_duplicates(["left", "span"]))]:
        t = sel(t6); s = t.left.to_numpy(np.int64); e = s + t.span.to_numpy(np.int64)
        fp = int(((s < W[1]) & (e > W[0])).sum())
        bg = int(((e <= EXC[0]) | (s >= EXC[1])).sum())
        bglen = CHR6_LEN - (EXC[1] - EXC[0])
        out[f"fp_{tag}"] = fp; out[f"bg_{tag}"] = bg
        out[f"footprint_{tag}"] = round((fp / (W[1] - W[0])) / (bg / bglen), 1)
        # also the auditor's definition (midpoint in window; local 2 Mb background minus 30 kb), written independently,
        # to show exact reproduction of the reported values alongside the alternative definition above
        mid = s + (e - s) // 2
        fpm = int(((mid >= W[0]) & (mid < W[1])).sum())
        bgm = int((((mid >= 63733500) & (mid < 64715000)) | ((mid >= 64745000) & (mid < 65735000))).sum())
        out[f"footprint_auditor_def_{tag}"] = round((fpm / (W[1] - W[0])) / (bgm / ((64715000 - 63733500) + (65735000 - 64745000))), 2)
        u = sel(t14); s = u.left.to_numpy(np.int64); e = s + u.span.to_numpy(np.int64)
        ov = lambda a, b: int(((s < b) & (e > a)).sum())
        out[f"bap1_del_{tag}"] = ov(*D); out[f"bap1_flank_{tag}"] = sum(ov(*x) for x in FL)
    rows.append(out)
df = pd.DataFrame(rows).sort_values("public_name")
df.to_csv("results/v2_footprint.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print(df.to_string(index=False))
for mk in ["H2AK119ubLate", "H3K27me3Late"]:
    s = df[df.public_name.str.startswith(mk)]
    tgt = "H2AK119ubLateCtrl3" if mk.startswith("H2AK") else "H3K27me3LateCtrl2"
    oc = s[s.public_name.str.contains("Ctrl") & (s.public_name != tgt)]; mu = s[s.public_name.str.contains("Mut")]
    for tag in ["all", "q30u"]:
        print(f"{mk} {tag}: {tgt} footprint {float(s[s.public_name == tgt][f'footprint_{tag}'].iloc[0])}; other ctrls "
              f"{oc[f'footprint_{tag}'].min()}-{oc[f'footprint_{tag}'].max()} (n={len(oc)}); muts {mu[f'footprint_{tag}'].min()}-{mu[f'footprint_{tag}'].max()} (n={len(mu)})")
