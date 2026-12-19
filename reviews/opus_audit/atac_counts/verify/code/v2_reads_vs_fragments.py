# /data2/codex/research/reviews/opus_audit/atac_counts/verify/code/v2_reads_vs_fragments.py
# Independent test of finding AC5 ("the full-peak DiffBind table counted each mate as a read").
# Approach (independent of the auditor's parquet recount): for a width-stratified random sample of
# autosomal full-peak regions, count directly from the 12 lab realigned BAMs with pysam
#   reads      = primary mapped alignments with MAPQ>=15 overlapping the region (each mate separately)
#   fragments  = distinct read names among properly paired MAPQ>=15 alignments overlapping the region
# then rebuild DiffBind's DESeq2 library-size concentration (size factor = lib / mean(lib);
# Conc = log2 mean normalized count; DiffBind code pv.normfacsLIB) and compare with the lab Conc columns.
# Prediction if the lab counted mates as reads: offset(lab - fragments) ~ +1 and offset(lab - reads) ~ 0,
# with the fragment offset smaller for the narrowest regions (a fragment can overlap with only one mate).
# A pure scale artefact would give the same offset at every width.
import sys, subprocess
import numpy as np, pandas as pd, pysam

FULL = "/data2/rs_256/hic/cool/mariner_hi-c/peaks/diffbind/ATAC_allATAC_diffbind_results_summit_appended_ap.txt"
B = {f"ATACctrl{i}": f"/data/rs_256/atac_workdir/aligned.aug10/251126_ATAC_adult/sorted_ATACctrl{i}_aligned_reads.bam" for i in range(1, 7)}
B.update({f"ATACmut{i}": f"/data/rs_256/atac_workdir/aligned.aug10/251126_ATAC_adult_mutant/sorted_ATACmut{i}_aligned_reads.bam" for i in range(1, 7)})
SAM = "/data2/codex/work/environments/mariner_env/bin/samtools"
OUT = sys.argv[1]

full = pd.read_csv(FULL, sep="\t")
full["rid"] = np.arange(len(full))
auto = full[~full.Peak_Chr.isin(["chrX", "chrY"])].copy()
bins = [0, 150, 300, 600, 1200, 10**9]
auto["wbin"] = pd.cut(auto.width, bins, right=False)
rng = np.random.default_rng(20261219)
samp = auto.groupby("wbin", observed=True, group_keys=False).apply(
    lambda d: d.iloc[rng.choice(len(d), size=min(150, len(d)), replace=False)])
print("sampled regions per width bin:", samp.wbin.value_counts().sort_index().to_dict(), flush=True)

# library sizes from the BAM index (all mapped reads, all contigs) -- only ratios matter for size factors
lib = {}
for k, p in B.items():
    out = subprocess.run([SAM, "idxstats", p], capture_output=True, text=True, check=True).stdout
    lib[k] = sum(int(l.split("\t")[2]) for l in out.strip().split("\n"))
print("idxstats mapped reads:", lib, flush=True)

rows = []
for k, p in B.items():
    bam = pysam.AlignmentFile(p)
    for r in samp.itertuples():
        s0, e0 = int(r.Peak_Start) - 1, int(r.Peak_End)  # 1-based closed -> 0-based half-open
        nread = 0; frag = set(); nread_pp = 0
        for a in bam.fetch(r.Peak_Chr, s0, e0):
            if a.is_unmapped or a.is_secondary or a.is_supplementary or a.mapping_quality < 15:
                continue
            if a.reference_end is None or a.reference_end <= s0 or a.reference_start >= e0:
                continue
            nread += 1
            if a.is_proper_pair:
                nread_pp += 1
                frag.add(a.query_name)
        rows.append((k, r.rid, nread, nread_pp, len(frag)))
    bam.close()
    print("done", k, flush=True)
c = pd.DataFrame(rows, columns=["lib", "rid", "reads", "reads_pp", "frags"])
c.to_csv(OUT, sep="\t", index=False)

libs = list(B)
geno = np.array(["ctrl"] * 6 + ["mut"] * 6)
L = np.array([lib[k] for k in libs], float)
sf = L / L.mean()
res = samp.set_index("rid")[["width", "wbin", "Conc", "Conc_ctrl", "Conc_mut"]].copy()
for q in ["reads", "reads_pp", "frags"]:
    M = c.pivot(index="rid", columns="lib", values=q)[libs].loc[res.index].to_numpy(float)
    N = M / sf
    res[f"conc_{q}"] = np.log2(N.mean(1))
    res[f"concc_{q}"] = np.log2(N[:, geno == "ctrl"].mean(1))
    res[f"concm_{q}"] = np.log2(N[:, geno == "mut"].mean(1))
    res[f"off_{q}"] = res.Conc - res[f"conc_{q}"]
ok = np.isfinite(res.filter(like="off_")).all(1) & (res.Conc > 3)
print("regions with finite offsets and lab Conc>3:", int(ok.sum()), "of", len(res))
r2 = res[ok]
print("\nMedian lab Conc minus recomputed Conc, by width bin:")
print(r2.groupby("wbin", observed=True)[["off_reads", "off_reads_pp", "off_frags"]].median().round(3).to_string())
print("\nAll sampled regions: median offsets", r2[["off_reads", "off_reads_pp", "off_frags"]].median().round(3).to_dict())
print("Pearson r(lab Conc, recomputed):", {q: round(np.corrcoef(r2.Conc, r2[f"conc_{q}"])[0, 1], 4) for q in ["reads", "frags"]})
# group-level check (Conc_ctrl / Conc_mut)
for g, col in [("ctrl", "Conc_ctrl"), ("mut", "Conc_mut")]:
    pre = "concc_" if g == "ctrl" else "concm_"
    print(g, "median offsets reads/frags:", round((r2[col] - r2[pre + "reads"]).median(), 3), round((r2[col] - r2[pre + "frags"]).median(), 3))
ratio = (c.groupby("rid").reads.sum() / c.groupby("rid").frags.sum()).loc[r2.index]
print("\nreads/fragments ratio by width bin (pooled libraries):")
print(pd.DataFrame({"ratio": ratio, "wbin": r2.wbin}).groupby("wbin", observed=True).ratio.median().round(3).to_string())
res.to_csv(OUT.replace(".tsv", "_conc.tsv"), sep="\t")
