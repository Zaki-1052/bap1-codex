# research/reviews/opus_audit/rederive_offsets_background/verify/code/v_class_counts.py
"""Verifier recount of adult H2AK119ub (and adult H3K27me3) fragment shares by class and in the Hox clusters,
for key numbers (b) and (c).
Fragments: MAPQ>=30, duplicates on (ch,left,span) collapsed, assigned by midpoint left+span//2 to the 50 bp bin.
Classes from labels_50bp.npz (0 quiet_inter, 1 quiet_genic, 2 flank, 3 ub_other, 4 active, 5 bivalent,
6 me3_only, 7 unreadable); denominator = readable bins (codes 0-6).
Hox clusters computed here from GENCODE vM25 genes named Hox[a-d]<digits>, min start - 10 kb to max end + 10 kb;
a bin is Hox if any base of the bin lies in the cluster (bins start//50 .. (end-1)//50), and readable.
Usage: python v_class_counts.py ASSAY OUT.tsv   (ASSAY = ub_adult | me3_adult)"""
import sys, time, gzip, re
import numpy as np, pandas as pd, pyarrow.parquet as pq
BIN = 50
assay, out = sys.argv[1], sys.argv[2]
z = np.load("/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz")
META = pd.read_csv("/data2/codex/research/investigations/fragments/results/public_metadata.tsv", sep="\t", dtype=str)
if assay == "ub_adult":
    libs = META[META.public_name.str.match(r"H2AK119ubLate(Ctrl|Mut)\d$")]; fragdir = "/data2/codex/work/retained/fragments"
else:
    libs = META[META.public_name.str.match(r"H3K27me3Late(Ctrl|Mut)\d$")]; fragdir = "/data2/codex/work/retained/opus/fragments_me3_adult"
print("start", time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), assay, flush=True)

# Hox clusters
g = pd.read_csv("/data2/codex/repos/mariner_hi-c/biomodal/downstream/modality/mm10/gencode.vM25.mouse.genes.annotation.bed.gz", sep="\t")
g = g[g.Name.str.match(r"^Hox[a-d]\d+$")].copy()
g["cluster"] = "Hox" + g.Name.str[3].str.upper()
cl = g.groupby("cluster").agg(chrom=("Chromosome", "first"), start=("Start", "min"), end=("End", "max"), n=("Name", "size")).reset_index()
cl["start"] -= 10000; cl["end"] += 10000
print(cl.to_string(index=False), flush=True)
hox = {f"chr{c}": np.zeros(z[f"lab_chr{c}"].size, bool) for c in range(1, 20)}
for r in cl.itertuples():
    hox[f"chr{r.chrom}"][r.start // BIN:(r.end - 1) // BIN + 1] = True
n_hox = sum(int((hox[c] & (z[f"lab_{c}"] < 7)).sum()) for c in hox)
terr = np.zeros(8, np.int64)
for c in hox:
    terr += np.bincount(z[f"lab_{c}"], minlength=8)
n_read = int(terr[:7].sum())
print("readable bins", n_read, "hox readable bins", n_hox, "bp", n_hox * BIN, "t_hox", n_hox / n_read, flush=True)
print("territory shares", dict(zip(range(7), np.round(terr[:7] / n_read, 6))), flush=True)

rows = []
for r in libs.sort_values("number").itertuples():
    t = pq.read_table(f"{fragdir}/{r.run_accession}.parquet", columns=["ch", "left", "span", "mapq"]).to_pandas()
    n_raw = len(t)
    t = t[(t.mapq >= 30) & (t.ch >= 1) & (t.ch <= 19)].drop_duplicates(["ch", "left", "span"])
    cnt = np.zeros(8, np.int64); nh = 0
    mid = (t.left.to_numpy(np.int64) + t.span.to_numpy(np.int64) // 2) // BIN
    chs = t.ch.to_numpy()
    for c in range(1, 20):
        lab = z[f"lab_chr{c}"]; m = mid[chs == c]
        inside = m < lab.size
        lab_m = lab[m[inside]]
        cnt += np.bincount(lab_m, minlength=8)
        cnt[7] += int((~inside).sum())
        nh += int((hox[f"chr{c}"][m[inside]] & (lab_m < 7)).sum())
    row = {"library": r.public_name, "run": r.run_accession, "date": r.collection_date, "n_raw": n_raw,
           "n_q30u_auto": len(t), "readable": int(cnt[:7].sum()), "hox": nh}
    for k, name in enumerate(["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only", "unreadable"]):
        row[name] = int(cnt[k])
    rows.append(row)
    print(r.public_name, row["readable"], row["hox"], time.strftime("%H:%M:%S", time.gmtime()), flush=True)
D = pd.DataFrame(rows)
for k, name in enumerate(["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only"]):
    D[f"t_{name}"] = terr[k] / n_read
D["t_hox"] = n_hox / n_read
D.to_csv(out, sep="\t", index=False)
print(D.iloc[:, :16].to_string(index=False))
print("end", time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
